//
//  Carry out per-chromosome deduplication
//

include { addNewMetaFromAttributes                        } from '../../subworkflows/local/utils_nfcore_eager_pipeline/main'

include { BUILD_INTERVALS                                 } from '../../modules/local/build_intervals/main'
include { BAM_SPLIT_BY_REGION                             } from '../../subworkflows/nf-core/bam_split_by_region/main'
include { PICARD_MARKDUPLICATES                           } from '../../modules/nf-core/picard/markduplicates/main'
include { DEDUPRS                                         } from '../../modules/nf-core/deduprs/main'
include { SAMTOOLS_MERGE    as SAMTOOLS_MERGE_DEDUPPED    } from '../../modules/nf-core/samtools/merge/main'
include { SAMTOOLS_SORT     as SAMTOOLS_SORT_DEDUPPED     } from '../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX    as SAMTOOLS_INDEX_DEDUPPED    } from '../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_FLAGSTAT as SAMTOOLS_FLAGSTAT_DEDUPPED } from '../../modules/nf-core/samtools/flagstat/main'

workflow DEDUPLICATE {
    take:
    ch_bam_bai  // [ [ meta ], bam , bai ]
    fasta       // [ [ meta ], fasta ]
    fasta_fai   // [ [ meta ], fasta_fai ]

    main:
    ch_multiqc_files  = Channel.empty()

    ch_refs = fasta.join(fasta_fai)
    .map {
        // Prepend a new meta that contains the meta.id value as the new_meta.reference attribute
        addNewMetaFromAttributes( it, "id" , "reference" , false )
    }

    if ( params.deduplication_skipregionsplit ) {

        // No splitting of .bam files by contig, deduplicate all in one
        input_for_deduplication = ch_bam_bai

    } else {

        // Create genomic regions file for splitting the bam before deduplication
        BUILD_INTERVALS( fasta_fai )

        // Prep regions for combining
        ch_intervals_for_join = BUILD_INTERVALS.out.bed
        .map {
            // Replace meta with new meta that contains the meta.id value in the meta.reference attribute only
            addNewMetaFromAttributes( it, "id" , "reference" , true )
        }

        // Ensure input bam matches the regions file
        ch_bam_for_split = ch_bam_bai
            .map {
                // Prepend a new meta that contains the meta.reference value as the new_meta.reference attribute
                addNewMetaFromAttributes( it, "reference" , "reference" , false )
            }
            .combine(
                by: 0,
                ch_intervals_for_join
            )
            .map {
                ignore_me, meta, bam, bai, regions ->
                [ meta, bam, bai, regions ]
            }

        //Split input bam by region
        BAM_SPLIT_BY_REGION( ch_bam_for_split )
        input_for_deduplication = BAM_SPLIT_BY_REGION.out.bam_bai

    }

    if ( params.deduplication_tool == 'markduplicates' ) {

        ch_markduplicates_input = input_for_deduplication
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
                fasta: [ meta2, fasta_, fasta_fai_ ]
            }

            // Dedup each bam
            PICARD_MARKDUPLICATES(
                ch_markduplicates_input.bam,
                ch_markduplicates_input.fasta
            )

            ch_dedupped_bam = PICARD_MARKDUPLICATES.out.bam

    } else if ( params.deduplication_tool == "dedup" ) {
        ch_dedup_input = input_for_deduplication
            .map {
                meta, bam, bai ->
                [ meta, bam ]
            }

        // dedup-rs, the successor of DeDup. BAM input needs no reference (only CRAM input does).
        DEDUPRS( ch_dedup_input, [[], [], []] )

        ch_dedupped_bam = DEDUPRS.out.bam

        // dedup-rs writes one report per genomic region, MultiQC needs one per library and reference
        ch_dedup_report = DEDUPRS.out.json
            .map {
                meta, json ->
                [ meta.findAll{ entry -> entry.key != 'genomic_region' }, json ]
            }
            .groupTuple()
            .collectFile {
                meta, jsons ->
                def name = "${meta.sample_id}_${meta.library_id}_${meta.reference}"
                [ "${name}.dedup.json", combineDeduprsReports( name, jsons ) ]
            }
            .map { report -> [ [ id: report.baseName ], report ] }

        ch_multiqc_files = ch_multiqc_files.mix( ch_dedup_report )
    }

    if ( params.deduplication_skipregionsplit ) {

        // Bams were never split by region, so bypass of re-merging
        ch_input_for_samtools_sort_dedupped = ch_dedupped_bam

    } else {

        // Re-merging of bams-by-contig must take place after deduplciation
        ch_input_for_samtools_merge = ch_dedupped_bam
            .map {
                meta, bam ->
                def meta2 = meta.clone().findAll{ it.key != 'genomic_region' }
                [ meta2, bam ]
            }
            .groupTuple()
            .map {
                // Prepend a new meta that contains the meta.reference value as the new_meta.reference attribute
                addNewMetaFromAttributes( it, "reference" , "reference" , false )
            }
            .combine(
                by:0,
                ch_refs
            )
            .multiMap{
                // bam here is a list of bams
                _ignore_me, merged_meta, merged_bam, reference_meta, reference_fasta, reference_fasta_fai ->
                bam:        [ merged_meta, merged_bam, [] ]
                fasta:      [ reference_meta, reference_fasta, reference_fasta_fai, [] ]
            }

        // Merge the bams for each region into one bam
        SAMTOOLS_MERGE_DEDUPPED(
            ch_input_for_samtools_merge.bam,
            ch_input_for_samtools_merge.fasta,
            ''
        )

        ch_input_for_samtools_sort_dedupped = SAMTOOLS_MERGE_DEDUPPED.out.bam

    }


    // Sort the merged bam and index
    SAMTOOLS_SORT_DEDUPPED ( ch_input_for_samtools_sort_dedupped, [[], [], []], '' )
    ch_dedup_bam  = SAMTOOLS_SORT_DEDUPPED.out.bam

    SAMTOOLS_INDEX_DEDUPPED ( ch_dedup_bam )
    ch_dedup_bai  = SAMTOOLS_INDEX_DEDUPPED.out.index

    // Finally run flagstat on the dedupped bam
    ch_input_for_samtools_flagstat = ch_dedup_bam.join( ch_dedup_bai )

    SAMTOOLS_FLAGSTAT_DEDUPPED(
        ch_input_for_samtools_flagstat
    )

    ch_multiqc_files  = ch_multiqc_files.mix( SAMTOOLS_FLAGSTAT_DEDUPPED.out.flagstat )
    ch_dedup_flagstat = SAMTOOLS_FLAGSTAT_DEDUPPED.out.flagstat

    emit:
    bam         = ch_dedup_bam
    bai         = ch_dedup_bai
    flagstat    = ch_dedup_flagstat
    mqc         = ch_multiqc_files
}

// Add up the read counts of the dedup-rs reports of all genomic regions of a library, and calculate the rates from the sums
def combineDeduprsReports( sample_name, reports ) {
    def regions = reports.collect { report -> new groovy.json.JsonSlurper().parseText( report.text ) }
    def metrics = [ 'total_reads', 'mapped_reads', 'merged_removed', 'forward_removed', 'total_removed', 'reverse_removed' ]
        .collectEntries { metric -> [ metric, regions.sum { region -> region.metrics[metric] as long } ] }
    def kept    = metrics.mapped_reads - metrics.total_removed
    def rates   = [
        dup_rate:      metrics.mapped_reads ? metrics.total_removed / metrics.mapped_reads : 0,
        clusterfactor: kept ? metrics.mapped_reads / kept : 0,
    ]
    def report  = [
        metadata: regions[0].metadata + [ sample_name: sample_name ],
        metrics:  metrics + rates,
    ]
    return groovy.json.JsonOutput.prettyPrint( groovy.json.JsonOutput.toJson( report ) )
}
