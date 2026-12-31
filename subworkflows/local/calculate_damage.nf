//
// Calculate damage profile
//

include { addNewMetaFromAttributes           } from '../../subworkflows/local/utils_nfcore_eager_pipeline/main'

include { DAMAGEPROFILERRS_LEGACY            } from '../../modules/nf-core/damageprofilerrs/legacy/main'
include { DAMAGEPROFILERRS_PROFILE           } from '../../modules/nf-core/damageprofilerrs/profile/main'
include { MAPDAMAGE2 as CALCULATE_MAPDAMAGE2 } from '../../modules/nf-core/mapdamage2/main'

workflow CALCULATE_DAMAGE {
    take:
    ch_bam_bai //  [ [ meta ], [ bam ], [ bai ] ]
    fasta       // [ [ meta ], fasta ]
    fasta_fai   // [ [ meta ], fasta_fai ]

    main:
    ch_multiqc_files  = Channel.empty()

    //From deduplicate.nf
    ch_refs = fasta.join(fasta_fai)
        .map {
            // Prepend a new meta that contains the meta.id value as the new_meta.reference attribute
            addNewMetaFromAttributes( it, "id" , "reference" , false )
        }
    // Ensure input bam matches the regions file
    ch_damagetool_input = ch_bam_bai
        .map {
            // Prepend a new meta that contains the meta.reference value as the new_meta.reference attribute
            addNewMetaFromAttributes( it, "reference" , "reference" , false )
        }
        .combine(
                by:0,
                ch_refs
            )
            .multiMap{
                ignore_me, meta, bam, bai, meta2, fasta_, fasta_fai_ ->
                bam: [ meta, bam ]
                bam_bai: [ meta, bam, bai ]
                fasta: fasta_
                fasta_fai: fasta_fai_
                reference: [ meta2, fasta_, fasta_fai_ ]
            }
    // Calculate damage
    if ( params.damagecalculation_tool == 'damageprofiler' ) {
        DAMAGEPROFILERRS_LEGACY(
                ch_damagetool_input.bam,
                ch_damagetool_input.fasta,
                ch_damagetool_input.fasta_fai,
                []
            )
            ch_multiqc_files  = ch_multiqc_files.mix( DAMAGEPROFILERRS_LEGACY.out.results )
    } else if ( params.damagecalculation_tool == 'damageprofiler-rs' ) {
        DAMAGEPROFILERRS_PROFILE(
                ch_damagetool_input.bam_bai,
                ch_damagetool_input.reference,
                [], // regions
                [], // mask_bed
                []  // references_file
            )

        // MultiQC up to 1.35 does not read this file and ignores it
        ch_multiqc_files = ch_multiqc_files.mix( DAMAGEPROFILERRS_PROFILE.out.json )
    } else if ( params.damagecalculation_tool == 'mapdamage' ) {
        CALCULATE_MAPDAMAGE2 ( ch_damagetool_input.bam, ch_damagetool_input.fasta )

        // MultiQC takes the sample name from the results directory name, so pass the whole directory.
        // NOTE: the `folder` output of the module (`*/`) does not emit anything, so derive it from the runtime log.
        ch_multiqc_files = ch_multiqc_files.mix( CALCULATE_MAPDAMAGE2.out.runtime_log.map { meta, runtime_log -> [ meta, runtime_log.parent ] } )
    }

    emit:
    mqc      = ch_multiqc_files
}
