include { METAGENOMICS_COMPLEXITYFILTER } from '../metagenomics_complexityfilter/main'
include { METAGENOMICS_PROFILING        } from '../metagenomics_profiling/main'
include { METAGENOMICS_POSTPROCESSING   } from '../metagenomics_postprocessing/main'

workflow METAGENOMICS {
    take:
    ch_bamfiltered_for_metagenomics
    ch_database
    ch_tax_list
    ch_ncbi_dir

    main:
    // Define channels
    ch_multiqc_files                = Channel.empty()

    //
    // Run the complexity filter subworkflow
    //

    if ( params.run_metagenomics_complexityfilter ) {
        METAGENOMICS_COMPLEXITYFILTER( ch_bamfiltered_for_metagenomics )
        ch_reads_for_metagenomics = METAGENOMICS_COMPLEXITYFILTER.out.fastq
    } else {
        ch_reads_for_metagenomics = ch_bamfiltered_for_metagenomics
    }

    //
    // Run the profiling subworkflow
    //

    METAGENOMICS_PROFILING( ch_reads_for_metagenomics, ch_database )
    ch_multiqc_files = ch_multiqc_files.mix( METAGENOMICS_PROFILING.out.mqc.collect{it[1]}.ifEmpty([]) )

    //
    // Run the post profiling subworkflow (optionally run for malt, mandatory for kraken2/krakenuniq)
    //

    if ( params.run_metagenomics_postprocessing || ['kraken2', 'krakenuniq'].contains(params.metagenomics_profiling_tool) ) {

        METAGENOMICS_POSTPROCESSING ( METAGENOMICS_PROFILING.out.postprocessing_input, ch_tax_list, ch_ncbi_dir )

        // The AMPS output has no meta map
        ch_multiqc_files = ch_multiqc_files.mix( METAGENOMICS_POSTPROCESSING.out.mqc.collect().ifEmpty([]) )
    }


    emit:
    ch_multiqc_files = ch_multiqc_files

}
