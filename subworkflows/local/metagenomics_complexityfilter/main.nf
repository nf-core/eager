include { BBMAP_BBDUK                 } from '../../../modules/nf-core/bbmap/bbduk/main'
include { PRINSEQPLUSPLUS             } from '../../../modules/nf-core/prinseqplusplus/main'


workflow METAGENOMICS_COMPLEXITYFILTER {
    take: ch_bamfiltered_for_metagenomics // [meta, fastq]

    main:

    //
    // Take the selected complexity filter tool
    //

    if (params.metagenomics_complexityfilter_tool == 'bbduk') {
        // Entropy filtering only: no contaminant, barcode, side or recalibration references, no optional outputs
        BBMAP_BBDUK(
            ch_bamfiltered_for_metagenomics,
            [[], []], // contaminants
            [[], []], // barcodes
            [[], []], // sideref
            [[], []], // recal_sam
            [[], []], // recal_matrices
            false,    // save_matched
            false,    // save_singletons
            false,    // save_stats
            false,    // save_hists
            false,    // save_kmers
            false,    // save_side
        )
        ch_reads_for_metagenomics = BBMAP_BBDUK.out.reads
    }
    else if ( params.metagenomics_complexityfilter_tool == 'prinseq' ) {
        PRINSEQPLUSPLUS ( ch_bamfiltered_for_metagenomics )
        ch_reads_for_metagenomics = PRINSEQPLUSPLUS.out.good_reads
    }

    emit:
        fastq    = ch_reads_for_metagenomics
}
