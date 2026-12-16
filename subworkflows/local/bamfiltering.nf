//
// Filter BAMs for mapping quality, length, unmapped etc.
//

include { FILTER_BAM_FRAGMENT_LENGTH                             } from '../../modules/local/filter_bam_fragment_length/main'
include { SAMTOOLS_VIEW  as SAMTOOLS_VIEW_BAM_FILTERING          } from '../../modules/nf-core/samtools/view/main'
include { SAMTOOLS_INDEX as SAMTOOLS_LENGTH_FILTER_INDEX         } from '../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_INDEX as SAMTOOLS_FILTER_INDEX                } from '../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_FLAGSTAT as SAMTOOLS_FLAGSTAT_FILTERED        } from '../../modules/nf-core/samtools/flagstat/main'
include { SAMTOOLS_FASTQ as SAMTOOLS_FASTQ_METAGENOMICS          } from '../../modules/nf-core/samtools/fastq/main'
include { CAT_FASTQ as CAT_FASTQ_METAGENOMICS                    } from '../../modules/nf-core/cat/fastq'
include { SAMTOOLS_FASTQ as SAMTOOLS_FASTQ_SAVEBAMFILTERINGREADS } from '../../modules/nf-core/samtools/fastq/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_NAME_METAGENOMICS          } from '../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_NAME_SAVEBAMFILTERINGREADS } from '../../modules/nf-core/samtools/sort/main'


workflow FILTER_BAM {

    take:
    bam // [ [meta], [bam], [bai/csi] ]

    main:
    ch_multiqc_files  = Channel.empty()
    ch_flagstats_file = Channel.empty()

    //
    // GENOMICS BAM GENERATION
    //

    // Solution to the Wang-Schiffels Problem: Generate length filtered BAM of mapped reads
    // - While it would be slightly more efficient to do this prior length filter
    //   as samtools will be faster, so would reduce data size into slower script,
    //   length_filter doesn't include indexing

    if ( params.bamfiltering_minreadlength != 0  ) {
        FILTER_BAM_FRAGMENT_LENGTH ( bam )

        SAMTOOLS_LENGTH_FILTER_INDEX ( FILTER_BAM_FRAGMENT_LENGTH.out.bam )
        ch_length_filtered_index = SAMTOOLS_LENGTH_FILTER_INDEX.out.index

        ch_bam_for_qualityfilter = FILTER_BAM_FRAGMENT_LENGTH.out.bam.join( ch_length_filtered_index )

    } else {
        ch_bam_for_qualityfilter = bam
    }

    // Generate BAM file of quality filtered and mapped-only reads,
    // optionally retaining unmapped reads, defined in modules.config

    SAMTOOLS_VIEW_BAM_FILTERING ( ch_bam_for_qualityfilter, [[], [], []], [[], []], [[], []], [] ) // fasta isn't needed until we support CRAM

    SAMTOOLS_FILTER_INDEX ( SAMTOOLS_VIEW_BAM_FILTERING.out.bam )
    ch_filtered_bam_index = SAMTOOLS_FILTER_INDEX.out.index

    ch_bam_for_genomics = SAMTOOLS_VIEW_BAM_FILTERING.out.bam.join( ch_filtered_bam_index )

    // Only run if we actually remove mapped reads
    if ( params.bamfiltering_mappingquality != 0 || params.bamfiltering_minreadlength != 0  ) {
        SAMTOOLS_FLAGSTAT_FILTERED ( ch_bam_for_genomics )
        ch_multiqc_files = ch_multiqc_files.mix( SAMTOOLS_FLAGSTAT_FILTERED.out.flagstat )
        ch_flagstats_file = ch_flagstats_file.mix( SAMTOOLS_FLAGSTAT_FILTERED.out.flagstat )
    }

    // FASTQ generation for saving reads (INDEPENDENT of metagenomics)
    // Output of reads is determined parameters are set by parameters for bamfiltering above (see SAMTOOLS_VIEW_BAM_FILTERING module config)
    // Only possible with run_bamfiltering parameter set
    if ( params.bamfiltering_generatefastq ) {
        // samtools fastq only recognises the two reads of a pair when they follow each other in the BAM,
        // so the BAMs of libraries with unmerged read pairs are sorted by read name first (#945)
        ch_filtered_bam_for_fastq = SAMTOOLS_VIEW_BAM_FILTERING.out.bam.branch { meta, _bam ->
            paired: !meta.single_end
            single: true
        }
        SAMTOOLS_SORT_NAME_SAVEBAMFILTERINGREADS ( ch_filtered_bam_for_fastq.paired, [[], [], []], '' )
        SAMTOOLS_FASTQ_SAVEBAMFILTERINGREADS ( ch_filtered_bam_for_fastq.single.mix( SAMTOOLS_SORT_NAME_SAVEBAMFILTERINGREADS.out.bam ), false )
    }

    // FASTQ generation for metagenomics (OR just generation for saving mapped/unmapped reads)
    // - FASTQ generation is now separate from BAM filtering -
    //    No length/quality filtering applies to metagenomic bam files (could be extension)
    //    All bam -> fastq filtering options (-F 4, -f 4 or none) will be dealt with within modules.config

    if ( params.run_metagenomics )  {
        // Execute fastq generation on original bam mapping (independent of above bamfiltering)
        // As above, the BAMs of libraries with unmerged read pairs are sorted by read name first
        ch_bam_for_metagenomics_fastq = bam.map { meta, bam_, _bai -> [ meta, bam_ ] }.branch { meta, _bam ->
            paired: !meta.single_end
            single: true
        }
        SAMTOOLS_SORT_NAME_METAGENOMICS ( ch_bam_for_metagenomics_fastq.paired, [[], [], []], '' )
        SAMTOOLS_FASTQ_METAGENOMICS ( ch_bam_for_metagenomics_fastq.single.mix( SAMTOOLS_SORT_NAME_METAGENOMICS.out.bam ), false )

        // Libraries with unmerged read pairs are screened as pairs (read 1 and read 2 files), their singletons are not screened
        ch_paired_fastq_for_cat_metagenomics = SAMTOOLS_FASTQ_METAGENOMICS.out.fastq.filter { meta, _fastq -> !meta.single_end }

        // Reads without pair information in such libraries come from single-end lanes or input BAMs. The profilers cannot
        // take them together with the pairs, so they are screened on their own, as '<library_id>_unpaired'
        ch_unpaired_fastq_for_metagenomics = SAMTOOLS_FASTQ_METAGENOMICS.out.other
                                        .filter { meta, fastq -> !meta.single_end && fastq.countFastq( limit: 1 ) > 0 }
                                        .map { meta, fastq -> [ meta + [ library_id: "${meta.library_id}_unpaired", single_end: true ], fastq ] }

        if ( params.preprocessing_skippairmerging ) {
            // Splitting of paired vs single end data
            ch_single_fastq_for_cat_metagenomics = SAMTOOLS_FASTQ_METAGENOMICS.out.fastq
                                        .mix(SAMTOOLS_FASTQ_METAGENOMICS.out.singleton)
                                        .mix(SAMTOOLS_FASTQ_METAGENOMICS.out.other)
                                        .groupTuple()
                                        .filter{ it[0].single_end }
            CAT_FASTQ_METAGENOMICS ( ch_single_fastq_for_cat_metagenomics )
            ch_fastq_for_metagenomics = CAT_FASTQ_METAGENOMICS.out.reads.mix( ch_paired_fastq_for_cat_metagenomics )
        }
        else {
            ch_fastq_for_metagenomics = SAMTOOLS_FASTQ_METAGENOMICS.out.other
                                        .filter { meta, _fastq -> meta.single_end }
                                        .mix( ch_paired_fastq_for_cat_metagenomics )
        }

        ch_fastq_for_metagenomics = ch_fastq_for_metagenomics.mix( ch_unpaired_fastq_for_metagenomics )
    } else {
        ch_fastq_for_metagenomics = Channel.empty()
    }

    emit:
    genomics         = ch_bam_for_genomics
    metagenomics     = ch_fastq_for_metagenomics
    flagstat         = ch_flagstats_file    // [ [ meta ], stats ]
    mqc              = ch_multiqc_files

}
