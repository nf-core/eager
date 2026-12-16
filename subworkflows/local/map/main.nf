//
// Prepare reference indexing for downstream
//

include { SEQKIT_SPLIT2                                       } from '../../../modules/nf-core/seqkit/split2/main'
include { FASTQ_ALIGN_BWAALN                                  } from '../../nf-core/fastq_align_bwaaln/main'
include { MAPAD_MAP                                           } from '../../../modules/nf-core/mapad/map/main'
include { BREWERY_ALN                                         } from '../../../modules/nf-core/brewery/aln/main'
include { BWA_MEM                                             } from '../../../modules/nf-core/bwa/mem/main'
include { BOWTIE2_ALIGN                                       } from '../../../modules/nf-core/bowtie2/align/main'
include { SAMTOOLS_MERGE    as SAMTOOLS_MERGE_LANES           } from '../../../modules/nf-core/samtools/merge/main'
include { SAMTOOLS_SORT     as SAMTOOLS_SORT_MERGED_LANES     } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_SORT     as SAMTOOLS_SORT_MAPAD            } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_SORT     as SAMTOOLS_SORT_BREWERY          } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX    as SAMTOOLS_INDEX_MEM             } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_INDEX    as SAMTOOLS_INDEX_BT2             } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_INDEX    as SAMTOOLS_INDEX_MAPAD           } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_INDEX    as SAMTOOLS_INDEX_BREWERY         } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_INDEX    as SAMTOOLS_INDEX_MERGED_LANES    } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_FLAGSTAT as SAMTOOLS_FLAGSTAT_MERGED_LANES } from '../../../modules/nf-core/samtools/flagstat/main'
include { CIRCULARMAPPER                                      } from '../circularmapper/main'

workflow MAP {
    take:
    reads              // [ [meta], [read1, reads2] ] or [ [meta], [read1] ]
    input_bams         // [ [meta], bam ], input BAMs of libraries that are also supplied as FASTQ, to be lane-merged with the mapped reads
    index              // [ [meta], [ index ], [ fasta ] ]
    elogated_index     // [ [meta], circularmapper_elongated_fasta, circularmapper_elongated_index ]
    elongated_chr_list // [ [meta], elongated_chr_list ]

    main:
    ch_multiqc_files  = Channel.empty()

    if ( params.run_fastqsharding ) {

        ch_input_for_sharding = reads

        SEQKIT_SPLIT2( ch_input_for_sharding )

        sharded_reads = SEQKIT_SPLIT2.out.reads
            .transpose()
            .map {
                meta, reads_ ->
                    def new_meta = meta.clone()
                    new_meta.shard_number = reads_.getName().replaceAll(/.*(part_\d+).(?:fastq|fq).gz/, '$1')
                    [ new_meta, reads_ ]
            }
            .groupTuple()

        ch_input_for_mapping = sharded_reads

    } else {
        ch_input_for_mapping = reads
    }

    if ( params.mapping_tool == 'bwaaln' ) {
        ch_index_for_mapping = index.map{ meta, index_, fasta -> [ meta, index_ ] }
        ch_reads_for_mapping = ch_input_for_mapping

        FASTQ_ALIGN_BWAALN ( ch_reads_for_mapping, ch_index_for_mapping )
        ch_mapped_lane_bam = FASTQ_ALIGN_BWAALN.out.bam
                                .map{
                                    // create meta consistent with rest of workflow
                                    meta, bam ->
                                    def new_meta = meta + [ reference: meta.id_index ]
                                [ new_meta, bam ]
                                }

        ch_mapped_lane_bai = FASTQ_ALIGN_BWAALN.out.index

    } else if ( params.mapping_tool == 'bwamem' ) {
        ch_input_for_mapping = ch_input_for_mapping
                            .combine( index )
                            .multiMap {
                                meta, reads_, meta2, index_, fasta ->
                                    def new_meta = meta + [ reference: meta2.id ]
                                    reads: [ new_meta, reads_ ]
                                    index: [ meta2, index_ ]
                                    fasta: [ meta2, fasta ]
                            }

        BWA_MEM ( ch_input_for_mapping.reads, ch_input_for_mapping.index, ch_input_for_mapping.fasta, true )
        ch_mapped_lane_bam = BWA_MEM.out.bam

        SAMTOOLS_INDEX_MEM ( ch_mapped_lane_bam )
        ch_mapped_lane_bai = SAMTOOLS_INDEX_MEM.out.index

    } else if ( params.mapping_tool == 'bowtie2' ) {
        ch_input_for_mapping = ch_input_for_mapping
                            .combine( index.map{ meta, index_, fasta -> [ meta, index_ ] } )
                            .multiMap {
                                meta, reads_, meta2, index_ ->
                                    def new_meta = meta + [ reference: meta2.id ]
                                    reads: [ new_meta, reads_ ]
                                    index: [ meta2, index_ ]
                            }

        BOWTIE2_ALIGN ( ch_input_for_mapping.reads, ch_input_for_mapping.index, [[], []], false, true )
        ch_mapped_lane_bam = BOWTIE2_ALIGN.out.bam

        SAMTOOLS_INDEX_BT2 ( ch_mapped_lane_bam )
        ch_mapped_lane_bai = SAMTOOLS_INDEX_BT2.out.index

    } else if ( params.mapping_tool == 'circularmapper' ) {
        ch_elongated_reference_for_mapping = elogated_index
                            .map {
                                meta, elongated_fasta, elongated_index ->
                                [ meta, elongated_index ]
                                }

        CIRCULARMAPPER( index, ch_elongated_reference_for_mapping, elongated_chr_list, ch_input_for_mapping, params.fasta_circularmapper_elongationfactor )
        ch_mapped_lane_bam      = CIRCULARMAPPER.out.bam
        ch_mapped_lane_bai      = CIRCULARMAPPER.out.bai // [ [ meta ], bai/csi ]
    } else if ( params.mapping_tool == 'mapad' ) {
        ch_input_for_mapping = ch_input_for_mapping
                            .combine( index.map{ meta, index_, fasta -> [ meta, index_ ] } )
                            .multiMap {
                                meta, reads_, meta2, index_ ->
                                    def new_meta = meta + [ reference: meta2.id ]
                                    reads: [ new_meta, reads_ ]
                                    index: [ meta2, index_ ]
                                    strandedness: meta.strandedness=="double"
                            }

        MAPAD_MAP (
                ch_input_for_mapping.reads,
                ch_input_for_mapping.index,
                params.mapping_mapad_p,
                ch_input_for_mapping.strandedness,
                params.mapping_mapad_f,
                params.mapping_mapad_t,
                params.mapping_mapad_d,
                params.mapping_mapad_s,
                params.mapping_mapad_i
                )

        SAMTOOLS_SORT_MAPAD ( MAPAD_MAP.out.bam, [[], [], []], '' )
        ch_mapped_lane_bam = SAMTOOLS_SORT_MAPAD.out.bam

        SAMTOOLS_INDEX_MAPAD ( ch_mapped_lane_bam )
        ch_mapped_lane_bai = SAMTOOLS_INDEX_MAPAD.out.index

    } else if ( params.mapping_tool == 'brewery' ) {
        ch_input_for_mapping = ch_input_for_mapping
                            .combine( index.map{ meta, index_, _fasta -> [ meta, index_ ] } )
                            .multiMap {
                                meta, reads_, meta2, index_ ->
                                    def new_meta = meta + [ reference: meta2.id ]
                                    reads: [ new_meta, reads_ ]
                                    index: [ meta2, index_ ]
                            }

        // BreWeRY aligns single-end, merged and paired-end reads in one pass, writing the reads in input order
        // The reference FASTA is only needed to decode CRAM input, and the reads are always FASTQ here
        BREWERY_ALN ( ch_input_for_mapping.reads, ch_input_for_mapping.index, [[], [], []] )

        SAMTOOLS_SORT_BREWERY ( BREWERY_ALN.out.bam, [[], [], []], '' )
        ch_mapped_lane_bam = SAMTOOLS_SORT_BREWERY.out.bam

        SAMTOOLS_INDEX_BREWERY ( ch_mapped_lane_bam )
        ch_mapped_lane_bai = SAMTOOLS_INDEX_BREWERY.out.index

    }


    // Input BAMs of a library that is also supplied as FASTQ are further lanes of that library (for the reference of the BAM).
    // Their meta has 'reference' and 'id_index', as that of lanes mapped with bwaaln or circularmapper. The other mappers only set 'reference'.
    ch_input_bam_lanes = input_bams
                            .map {
                                meta, bam ->
                                [ params.mapping_tool in ['bwaaln', 'circularmapper'] ? meta : meta - meta.subMap('id_index'), bam ]
                            }

    // Only run merge lanes if we have more than one BAM to merge!
    ch_input_for_lane_merge = ch_mapped_lane_bam
                                .mix( ch_input_bam_lanes )
                                .toSortedList {
                                    a, b ->
                                    a[0]['lane'] <=> b[0]['lane'] ?: a[0]['colour_chemistry'] <=> b[0]['colour_chemistry'] ?: a[0]['shard_number'] <=> b[0]['shard_number']
                                }
                                .flatMap()
                                .map {
                                    meta, bam ->
                                    def new_meta = meta.clone().findAll{ it.key !in ['lane', 'colour_chemistry', 'shard_number'] }
                                    // Group without single_end: lanes of a library differ in it when read pairs were not merged
                                    [ new_meta - new_meta.subMap('single_end'), new_meta, bam ]
                                }
                                .groupTuple()
                                .map {
                                    // A library with at least one paired-end lane is paired-end from here on
                                    _key, metas, bam ->
                                    [ metas[0] + [ single_end: metas.every { lane_meta -> lane_meta.single_end } ], bam ]
                                }
                                .branch {
                                    meta, bam ->
                                        merge: bam.size() > 1
                                        skip: true
                                }

    SAMTOOLS_MERGE_LANES ( ch_input_for_lane_merge.merge.map{ meta, bam -> [ meta, bam, [] ] }, [[], [], [], []], '' )

    // Then mix back merged and single lane libraries for everything downstream
    ch_mergedlanes_for_sorting = ch_input_for_lane_merge.skip
                                    .mix( SAMTOOLS_MERGE_LANES.out.bam )

    SAMTOOLS_SORT_MERGED_LANES ( ch_mergedlanes_for_sorting, [[], [], []], '' )
    ch_mapped_bam = SAMTOOLS_SORT_MERGED_LANES.out.bam

    SAMTOOLS_INDEX_MERGED_LANES( ch_mapped_bam )
    ch_mapped_bai =  SAMTOOLS_INDEX_MERGED_LANES.out.index

    ch_input_for_flagstat = ch_mapped_bam.join( ch_mapped_bai, failOnMismatch: true )

    SAMTOOLS_FLAGSTAT_MERGED_LANES  ( ch_input_for_flagstat )
    ch_multiqc_files = ch_multiqc_files.mix( SAMTOOLS_FLAGSTAT_MERGED_LANES .out.flagstat )

    emit:
    bam        = ch_mapped_bam                            // [ [ meta ], bam ]
    bai        = ch_mapped_bai                            // [ [ meta ], bai/csi ]
    flagstat   = SAMTOOLS_FLAGSTAT_MERGED_LANES .out.flagstat    // [ [ meta ], stats ]
    mqc        = ch_multiqc_files

}
