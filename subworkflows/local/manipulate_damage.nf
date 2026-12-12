//
// Calculate PMD scores, trim, or rescale DNA damage from mapped reads.
//

include { addNewMetaFromAttributes                                } from '../../subworkflows/local/utils_nfcore_eager_pipeline/main'

include { BEDTOOLS_MASKFASTA                                      } from '../../modules/nf-core/bedtools/maskfasta/main'
include { MAPDAMAGE2                                              } from '../../modules/nf-core/mapdamage2/main'
include { PMDTOOLS_FILTER                                         } from '../../modules/nf-core/pmdtools/filter/main'
include { BAMUTIL_TRIMBAM                                         } from '../../modules/nf-core/bamutil/trimbam/main'
include { SAMTOOLS_INDEX    as SAMTOOLS_INDEX_DAMAGE_RESCALED     } from '../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_INDEX    as SAMTOOLS_INDEX_DAMAGE_FILTERED     } from '../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_INDEX    as SAMTOOLS_INDEX_DAMAGE_TRIMMED      } from '../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_FLAGSTAT as SAMTOOLS_FLAGSTAT_DAMAGE_FILTERED  } from '../../modules/nf-core/samtools/flagstat/main'
include { MERGE_LIBRARIES as MERGE_LIBRARIES_DAMAGE_MANIPULATION  } from '../../subworkflows/local/merge_libraries'

// TODO: Add required channels and channel manipulations for reference-dependent bed masking before pmdtools. Requires multi-ref support before implementation.
workflow MANIPULATE_DAMAGE {
    take:
    ch_bam_bai             // [ [ meta ], bam , bai ]
    ch_fasta               // [ [ meta ], fasta ]
    ch_pmd_masking         // [ [ meta ], masked_fasta, bed_for_masking ]

    main:
    ch_rescaled_bams                  = Channel.empty()
    ch_pmd_filtered_bams              = Channel.empty()
    ch_trimmed_bams                   = Channel.empty()
    ch_merged_damage_manipulated_bams = Channel.empty()
    ch_pmd_filtered_flagstat          = Channel.empty() // Only run flagstat on pmd filtered bam, since rescaling and trimming does not change the number of reads
    ch_multiqc_files                  = Channel.empty()


    // Ensure correct reference is associated with each bam_bai pair
    ch_refs = ch_fasta
        .map {
            // Prepend a new meta that contains the meta.id value as the new_meta.reference attribute
            addNewMetaFromAttributes( it, "id" , "reference" , false )
        }

    ch_input_for_damage_manipulation = ch_bam_bai
        .map {
            // Prepend a new meta that contains the meta.reference value as the new_meta.reference attribute
            addNewMetaFromAttributes( it, "reference" , "reference" , false )
        }
        .combine( ch_refs, by: 0 ) // [ [combine_meta], [meta], bam, bai, [ref_meta], fasta ]

    if ( params.run_damagemanipulation_rescale ) {
        ch_mapdamage_prep = ch_input_for_damage_manipulation
            .branch {
                ignore_me, meta, bam, bai, ref_meta, fasta ->
                skip:    meta.damage_treatment == 'full'
                no_skip: true
            }

        ch_skip_rescale = ch_mapdamage_prep.skip
            .map {
                ignore_me, meta, bam, bai, ref_meta, fasta ->
                // Not rescaled, but merged and published together with the rescaled libraries of the sample
                [ meta + [ 'damage_manipulation' : 'rescaled' ], bam, bai ]
            }

        ch_mapdamage_input = ch_mapdamage_prep.no_skip
            .multiMap {
                ignore_me, meta, bam, bai, ref_meta, fasta ->
                    bam: [ meta + [ 'damage_manipulation' : 'rescaled' ], bam ]
                    fasta: fasta
            }

        MAPDAMAGE2( ch_mapdamage_input.bam, ch_mapdamage_input.fasta )

        SAMTOOLS_INDEX_DAMAGE_RESCALED( MAPDAMAGE2.out.rescaled )
        ch_rescaled_index = SAMTOOLS_INDEX_DAMAGE_RESCALED.out.index

        // It may be inappropriate to merge different rescaled libraries (or rescaled and non-rescaled libs) for genotyping/downstream analysis
        // Distinct libraries may have distinct damage models!
        ch_rescaled_bams  = MAPDAMAGE2.out.rescaled.join(ch_rescaled_index)
            .mix(ch_skip_rescale) // Should these be mixed actually, or excluded? Might not make sense to take rescaled and non-rescaled bams togetehr for anything downstream.
    }

    if ( params.run_damagemanipulation_pmdfilter ) {
        ch_masking_prep = ch_pmd_masking
                    .combine( ch_fasta, by: 0 ) // [ [meta], masked_fasta, bed, fasta ]
                    .branch {
                        meta, masked_fasta, bed, fasta ->
                        alreadymasked: masked_fasta != ""
                        tobemasked: masked_fasta == "" && bed != ""
                        nomasking: masked_fasta == "" && bed == ""
                    }

        ch_masking_input = ch_masking_prep.tobemasked
                    .multiMap{
                        meta, masked_fasta, bed, fasta ->
                        bed: [ meta, bed ]
                        fasta: fasta
                    }

        BEDTOOLS_MASKFASTA( ch_masking_input.bed, ch_masking_input.fasta )
        ch_masking_output = BEDTOOLS_MASKFASTA.out.fasta

        ch_already_masked = ch_masking_prep.alreadymasked
                    .map {
                        meta, masked_fasta, bed, fasta ->
                        [ meta, masked_fasta ]
                    }

        ch_no_masking = ch_masking_prep.nomasking
                    .map {
                        meta, masked_fasta, bed, fasta ->
                        [ meta, fasta ]
                    }

        ch_pmd_fastas = ch_masking_output.mix( ch_already_masked, ch_no_masking )
                    .map {
                        // Prepend a new meta that contains the meta.id value as the new_meta.reference attribute
                        addNewMetaFromAttributes( it, "id" , "reference" , false )
                    }

        ch_pmdtools_input = ch_bam_bai
                    .map { addNewMetaFromAttributes( it, "reference" , "reference" , false ) }
                    .combine( ch_pmd_fastas, by: 0 ) // [ [combine_meta], [meta], bam, bai, [ref_meta] fasta ]
                    .multiMap {
                        combine_meta, meta, bam, bai, ref_meta, fasta ->
                        bam: [ meta + [ 'damage_manipulation' : 'pmd' ] , bam, bai ]
                        fasta: fasta
                    }

        PMDTOOLS_FILTER( ch_pmdtools_input.bam, params.damagemanipulation_pmdfilter_threshold, ch_pmdtools_input.fasta )

        SAMTOOLS_INDEX_DAMAGE_FILTERED( PMDTOOLS_FILTER.out.bam )
        ch_filtered_index = SAMTOOLS_INDEX_DAMAGE_FILTERED.out.index

        ch_pmd_filtered_bams = PMDTOOLS_FILTER.out.bam.join( ch_filtered_index )

        SAMTOOLS_FLAGSTAT_DAMAGE_FILTERED( ch_pmd_filtered_bams )
        ch_pmd_filtered_flagstat = SAMTOOLS_FLAGSTAT_DAMAGE_FILTERED.out.flagstat
        ch_multiqc_files         = ch_multiqc_files.mix( SAMTOOLS_FLAGSTAT_DAMAGE_FILTERED.out.flagstat )
    }

    if ( params.run_damagemanipulation_bamutils ) {
        // only run trimming on pmd reads if used downstream in genotyping
        // must be explicilty asked for, since other tools not combined like this (eg mapdamage + trimming)
        if ( params.genotyping_source == 'pmd_trimmed' ) {
            ch_to_trim = ch_pmd_filtered_bams
                .map{
                    meta, bam, bai ->
                    [ meta + ['damage_manipulation' : 'pmd_trimmed'], bam ]
                }
        } else {
            ch_to_trim = ch_bam_bai
                .map {
                    meta, bam, bai ->
                    [ meta + ['damage_manipulation' : 'trimmed'], bam ]
                }
        }

        ch_trimbam_input = ch_to_trim
            .map {
                meta, bam ->
                    def trim_left  = meta.strandedness == 'single' ? ( meta.damage_treatment == 'none' ? params.damagemanipulation_bamutils_trim_single_stranded_none_udg_left  : meta.damage_treatment == 'half' ? params.damagemanipulation_bamutils_trim_single_stranded_half_udg_left  : 0 ) : ( meta.damage_treatment == 'none' ? params.damagemanipulation_bamutils_trim_double_stranded_none_udg_left  : meta.damage_treatment == 'half' ? params.damagemanipulation_bamutils_trim_double_stranded_half_udg_left  : 0 )
                    def trim_right = meta.strandedness == 'single' ? ( meta.damage_treatment == 'none' ? params.damagemanipulation_bamutils_trim_single_stranded_none_udg_right : meta.damage_treatment == 'half' ? params.damagemanipulation_bamutils_trim_single_stranded_half_udg_right : 0 ) : ( meta.damage_treatment == 'none' ? params.damagemanipulation_bamutils_trim_double_stranded_none_udg_right : meta.damage_treatment == 'half' ? params.damagemanipulation_bamutils_trim_double_stranded_half_udg_right : 0 )
                [ meta, bam, trim_left, trim_right ]
            }

        BAMUTIL_TRIMBAM( ch_trimbam_input )

        SAMTOOLS_INDEX_DAMAGE_TRIMMED( BAMUTIL_TRIMBAM.out.bam )
        ch_trimmed_index = SAMTOOLS_INDEX_DAMAGE_TRIMMED.out.index

        ch_trimmed_bams  = BAMUTIL_TRIMBAM.out.bam.join( ch_trimmed_index )
    }

    // SUBWORKFLOW: merge libraries for saving (in final bams) and (potentially) genotyping

    ch_for_merging = ch_rescaled_bams.mix(ch_pmd_filtered_bams).mix(ch_trimmed_bams)

    MERGE_LIBRARIES_DAMAGE_MANIPULATION(ch_for_merging)
    ch_merged_damage_manipulated_bams = MERGE_LIBRARIES_DAMAGE_MANIPULATION.out.bam_bai
    ch_multiqc_files = ch_multiqc_files.mix(MERGE_LIBRARIES_DAMAGE_MANIPULATION.out.mqc) // [ meta, flagstat ], collected in the main workflow

    emit:
    rescaled    = ch_rescaled_bams                  // [ meta, bam, bai ]
    filtered    = ch_pmd_filtered_bams              // [ meta, bam, bai ]
    trimmed     = ch_trimmed_bams                   // [ meta, bam, bai ]
    merged_bams = ch_merged_damage_manipulated_bams // [ meta, bam, bai ] // per-tool
    flagstat    = ch_pmd_filtered_flagstat          // [ meta, flagstat ]
    mqc         = ch_multiqc_files
}
