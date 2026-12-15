//
// Classify human mtDNA haplogroups from the genotyped VCFs
//

include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_MTDNA } from '../../modules/nf-core/bcftools/view/main'
include { HAPLOGREP3_CLASSIFY                  } from '../../modules/nf-core/haplogrep3/classify/main'
include { addNewMetaFromAttributes             } from '../../subworkflows/local/utils_nfcore_eager_pipeline/main'

workflow CLASSIFY_MTDNA_HAPLOGROUP {
    take:
    ch_genotypes_vcf        // [ [ meta ], vcf, tbi ]
    ch_mitochondrion_header // [ [ ref_meta ], mitochondrion_header ]

    main:
    ch_mito_header_for_combine = ch_mitochondrion_header
        .map { row ->
            // Prepend a new meta that contains the meta.id value as the new_meta.reference attribute
            addNewMetaFromAttributes( row, "id", "reference", false )
        }

    // Add the name of the mitochondrial contig of the reference of each VCF to its meta, so the VCF can be restricted to that contig.
    // References without a mitochondrion header are not in ch_mitochondrion_header, so their VCFs are dropped here.
    ch_input_for_view = ch_genotypes_vcf
        .map { row ->
            // Prepend a new meta that contains the meta.reference value as the new_meta.reference attribute
            addNewMetaFromAttributes( row, "reference", "reference", false )
        }
        .combine( ch_mito_header_for_combine, by: 0 )
        .map { _combo_meta, meta, vcf, tbi, _ref_meta, mito_header ->
            [ meta + [ mitochondrion_header: mito_header ], vcf, tbi ]
        }

    // Keep only the variants on the mitochondrial contig
    BCFTOOLS_VIEW_MTDNA(
        ch_input_for_view,
        [], // No regions file. The region is given with ext.args
        [], // No targets file
        []  // No samples file
    )

    HAPLOGREP3_CLASSIFY( BCFTOOLS_VIEW_MTDNA.out.vcf )
    ch_haplogroups = HAPLOGREP3_CLASSIFY.out.txt

    emit:
    haplogroups = ch_haplogroups // [ [ meta ], txt ]
}
