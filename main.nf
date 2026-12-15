#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/eager
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/eager
    Website: https://nf-co.re/eager
    Slack  : https://nfcore.slack.com/channels/eager
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { EAGER                   } from './workflows/eager'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_eager_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_eager_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PIPELINE PARAMETERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Types of the pipeline parameters. Nextflow uses them to convert values given on the
// command line, which otherwise all reach the pipeline as strings (`--skip_x false` would be truthy).
// Default values stay in nextflow.config; `?` marks parameters whose default is null.
// Not declared here on purpose: `help` (boolean or string) and the fractional (`number`) parameters.
params {
    // Input/output options
    input: String?
    convert_inputbam: Boolean
    outdir: String?
    email: String?
    multiqc_title: String?

    // Reference genome options
    fasta: String?
    fasta_fai: String?
    fasta_dict: String?
    fasta_mapperindexdir: String?
    fasta_largeref: Boolean
    save_reference: Boolean
    fasta_sheet: String?
    genome: String?
    igenomes_base: String
    igenomes_ignore: Boolean
    fasta_circular_target: String?
    fasta_circularmapper_elongationfactor: Integer
    fasta_circularmapper_elongatedfasta: String?
    fasta_circularmapper_elongatedindex: String?

    // Institutional config options
    custom_config_version: String
    custom_config_base: String
    config_profile_name: String?
    config_profile_description: String?
    config_profile_contact: String?
    config_profile_url: String?

    // Generic options
    version: Boolean
    publish_dir_mode: String
    email_on_fail: String?
    plaintext_email: Boolean
    max_multiqc_email_size: String
    monochrome_logs: Boolean
    multiqc_config: String?
    multiqc_logo: String?
    multiqc_methods_description: String?
    validate_params: Boolean
    pipelines_testdata_base_path: String
    trace_report_suffix: String
    help_full: Boolean
    show_hidden: Boolean

    // Preprocessing
    sequencing_qc_tool: String
    skip_preprocessing: Boolean
    preprocessing_tool: String
    preprocessing_skippairmerging: Boolean
    preprocessing_excludeunmerged: Boolean
    preprocessing_skipadaptertrim: Boolean
    preprocessing_adapter1: String?
    preprocessing_adapter2: String?
    preprocessing_adapterlist: String?
    preprocessing_minlength: Integer
    preprocessing_trim5p: Integer
    preprocessing_trim3p: Integer
    preprocessing_savepreprocessedreads: Boolean
    preprocessing_fastp_complexityfilter: Boolean
    preprocessing_fastp_complexityfilter_threshold: Integer
    preprocessing_fastp_polygtrimmode: String
    preprocessing_fastp_polygfilter_minlength: Integer
    preprocessing_fastp_polyxfilter_minlength: Integer
    preprocessing_adapterremoval_preserve5p: Boolean
    preprocessing_adapterremoval_skipqualitytrimming: Boolean
    preprocessing_adapterremoval_trimbasequalitymin: Integer
    preprocessing_adapterremoval_skipntrimming: Boolean
    preprocessing_adapterremoval_adapteroverlap: Integer
    preprocessing_adapterremoval_qualitymax: Integer

    // Mapping
    run_fastqsharding: Boolean
    fastqsharding_size: Integer
    mapping_tool: String
    mapping_bwaaln_k: Integer
    mapping_bwaaln_l: Integer
    mapping_bwaaln_o: Integer
    mapping_bwamem_k: Integer
    mapping_bowtie2_alignmode: String
    mapping_bowtie2_sensitivity: String
    mapping_bowtie2_n: Integer
    mapping_bowtie2_l: Integer
    mapping_bowtie2_trim5: Integer
    mapping_bowtie2_trim3: Integer
    mapping_bowtie2_maxins: Integer
    mapping_circularmapper_circularfilter: Boolean
    mapping_mapad_ignorebasequal: Boolean
    mapping_mapad_nosearchlimitrecovery: Boolean
    mapping_brewery_mode: String
    mapping_brewery_damage: String

    // BAM Filtering
    run_bamfiltering: Boolean
    bamfiltering_minreadlength: Integer
    bamfiltering_mappingquality: Integer
    bamfiltering_genomicbamfilterflag: Integer
    bamfiltering_retainunmappedgenomicbam: Boolean
    bamfiltering_generatefastq: Boolean
    bamfiltering_savefilteredbams: Boolean

    // Metagenomics
    run_metagenomics: Boolean
    metagenomics_input: String
    metagenomics_input_savefastq: Boolean
    run_metagenomics_complexityfilter: Boolean
    metagenomics_complexityfilter_savefastq: Boolean
    metagenomics_complexityfilter_tool: String
    metagenomics_prinseq_mode: String
    metagenomics_profiling_tool: String?
    metagenomics_profiling_database: String?
    metagenomics_kraken2_savereads: Boolean
    metagenomics_kraken2_savereadclassifications: Boolean
    metagenomics_krakenuniq_ramchunksize: String
    metagenomics_kraken2_saveminimizers: Boolean
    metagenomics_malt_mode: String
    metagenomics_malt_alignmentmode: String
    metagenomics_malt_minpercentidentity: Integer
    metagenomics_malt_toppercent: Integer
    metagenomics_malt_minsupportmode: String
    metagenomics_malt_minsupportreads: Integer
    metagenomics_malt_maxqueries: Integer
    metagenomics_malt_memorymode: String
    metagenomics_malt_savereads: Boolean
    metagenomics_malt_group_size: Integer
    run_metagenomics_postprocessing: Boolean
    metagenomics_maltextract_taxonlist: String?
    metagenomics_maltextract_ncbidir: String?
    metagenomics_maltextract_filter: String
    metagenomics_maltextract_destackingoff: Boolean
    metagenomics_maltextract_downsamplingoff: Boolean
    metagenomics_maltextract_duplicateremovaloff: Boolean
    metagenomics_maltextract_matches: Boolean
    metagenomics_maltextract_megansummary: Boolean
    metagenomics_maltextract_usetopalignment: Boolean

    // Deduplication
    skip_deduplication: Boolean
    deduplication_skipregionsplit: Boolean
    deduplication_tool: String

    // Damage Manipulation
    run_damagemanipulation_rescale: Boolean
    damagemanipulation_rescale_seqlength: Integer
    damagemanipulation_rescale_length_5p: Integer
    damagemanipulation_rescale_length_3p: Integer
    run_damagemanipulation_pmdfilter: Boolean
    damagemanipulation_pmdfilter_threshold: Integer
    damagemanipulation_pmdfilter_masked_reference: String?
    damagemanipulation_pmdfilter_reference_mask: String?
    run_damagemanipulation_bamutils: Boolean
    damagemanipulation_bamutils_trim_double_stranded_none_udg_left: Integer
    damagemanipulation_bamutils_trim_double_stranded_none_udg_right: Integer
    damagemanipulation_bamutils_trim_double_stranded_half_udg_left: Integer
    damagemanipulation_bamutils_trim_double_stranded_half_udg_right: Integer
    damagemanipulation_bamutils_trim_single_stranded_none_udg_left: Integer
    damagemanipulation_bamutils_trim_single_stranded_none_udg_right: Integer
    damagemanipulation_bamutils_trim_single_stranded_half_udg_left: Integer
    damagemanipulation_bamutils_trim_single_stranded_half_udg_right: Integer
    damagemanipulation_bamutils_softclip: Boolean

    // Genotyping
    run_genotyping: Boolean
    genotyping_source: String?
    genotyping_tool: String?
    skip_genotyping_bcftoolsstats: Boolean
    genotyping_reference_ploidy: Integer
    genotyping_pileupcaller_min_base_quality: Integer
    genotyping_pileupcaller_min_map_quality: Integer
    genotyping_pileupcaller_bedfile: String?
    genotyping_pileupcaller_snpfile: String?
    genotyping_pileupcaller_method: String
    genotyping_pileupcaller_transitions_mode: String
    genotyping_gatk_call_conf: Integer
    genotyping_gatk_dbsnp: String?
    genotyping_gatk_ug_downsample: Integer
    genotyping_gatk_ug_out_mode: String
    genotyping_gatk_ug_genotype_mode: String
    genotyping_gatk_ug_keeprealignbam: Boolean
    genotyping_gatk_ug_defaultbasequalities: Integer
    genotyping_gatk_hc_out_mode: String
    genotyping_gatk_hc_emitrefconf: String
    genotyping_freebayes_min_alternate_count: Integer
    genotyping_freebayes_skip_coverage: Integer
    genotyping_angsd_glmodel: String
    genotyping_angsd_glformat: String

    // Mitochondrial to Nuclear Ratio
    run_mtnucratio: Boolean
    mitochondrion_header: String

    // Mapping statistics
    skip_mapstats_preseq: Boolean
    mapstats_preseq_mode: String
    mapstats_preseq_stepsize: Integer
    mapstats_preseq_terms: Integer
    mapstats_preseq_maxextrap: Integer
    mapstats_preseq_bootstrap: Integer
    mapstats_preseq_defects_mode: Boolean
    skip_qualimap: Boolean
    snpcapture_bed: String?

    // (aDNA) Damage Analysis
    skip_damagecalculation: Boolean
    damagecalculation_tool: String
    damagecalculation_xaxis: Integer
    damagecalculation_damageprofiler_length: Integer
    damagecalculation_mapdamage_downsample: Integer

    // Feature Annotation Statistics
    run_mapstats_bedtools: Boolean
    mapstats_bedtools_featurefile: String?

    // Host Removal
    run_hostremoval: Boolean
    hostremoval_mode: String
    hostremoval_input: String

    // Contamination estimation
    run_contaminationestimation_angsd: Boolean
    contaminationestimation_angsd_chrom_name: String
    contaminationestimation_angsd_range_from: Integer
    contaminationestimation_angsd_range_to: Integer
    contaminationestimation_angsd_mapq: Integer
    contaminationestimation_angsd_minq: Integer
    contaminationestimation_angsd_hapmap: String

    // Human Sex Determination
    run_sexdeterrmine: Boolean
    sexdeterrmine_bedfile: String?

    // Consensus sequence
    run_consensus: Boolean
    consensus_tool: String?
    consensus_multivcfanalyzer_write_allele_frequencies: Boolean
    consensus_multivcfanalyzer_min_genotype_quality: Integer
    consensus_multivcfanalyzer_min_base_coverage: Integer
    consensus_multivcfanalyzer_reference_gff_annotations: String?
    consensus_multivcfanalyzer_reference_gff_exclude: String?
    consensus_multivcfanalyzer_snpeff_results: String?

    // mtDNA Haplogroup Classification
    run_mtdnahaplogroup: Boolean
    mtdnahaplogroup_reference: String
    mtdnahaplogroup_haplogrep3_tree: String?
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_EAGER {

    take:
    samplesheet_fastqs // channel: samplesheet read in from --input
    samplesheet_bams
    samplesheet_vcfs

    main:

    //
    // WORKFLOW: Run pipeline
    //
    EAGER (
        samplesheet_fastqs,
        samplesheet_bams,
        samplesheet_vcfs,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )
    emit:
    multiqc_report = EAGER.out.multiqc_report // channel: /path/to/multiqc_report.html
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_EAGER (
        PIPELINE_INITIALISATION.out.samplesheet_fastqs,
        PIPELINE_INITIALISATION.out.samplesheet_bams,
        PIPELINE_INITIALISATION.out.samplesheet_vcfs
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NFCORE_EAGER.out.multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
