//
// Subworkflow with functionality specific to the nf-core/eager pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'
include { easterEgg                 } from '../../nf-core/utils_nfcore_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/eager ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/eager/blob/main/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through input
    //
    ch_samplesheet = channel.fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
                                    .map {
                                        meta, r1, r2, bam, vcf ->
                                            meta.single_end = meta.pairment == "single" ? true : false
                                            meta.id = meta.sample_id
                                        [ meta, r1, r2, bam, vcf ]
                                    }

    ch_samplesheet_for_branch = ch_samplesheet
                                    .branch {
                                        meta, r1, r2, bam, vcf ->
                                            bam: bam.toString().endsWith(".bam")
                                            vcf: vcf.toString().endsWith(".vcf.gz")
                                            fastq: true
                                    }

    ch_samplesheet_fastqs = ch_samplesheet_for_branch.fastq
                                .map {
                                    meta, r1, r2, bam, vcf ->
                                        def reads = meta.single_end ? [ r1 ] : [ r1, r2 ]
                                    [ meta - meta.subMap('pairment', 'bam_reference_id'), reads ]
                                }

    ch_samplesheet_bams = ch_samplesheet_for_branch.bam
                            .map {
                                meta, r1, r2, bam, vcf ->
                                    meta.reference = meta.bam_reference_id
                                    meta.id_index = meta.bam_reference_id
                                [ meta - meta.subMap('pairment', 'bam_reference_id'), bam ]
                            }

    ch_samplesheet_vcfs = ch_samplesheet_for_branch.vcf
                            .map {
                                meta, r1, r2, bam, vcf ->
                                    meta.reference = meta.vcf_reference_id
                                    meta.id_index = meta.vcf_reference_id
                                [ meta - meta.subMap('pairment', 'vcf_reference_id'), vcf ]
                            }

    // Extra validation
    // - Only paired end specified when R2 provided
    // - No single-ended data allowed when using dedup
    // - No paired-end data with MALT when pairs are not merged (--skip_preprocessing)
    ch_samplesheet_for_branch.fastq
        .map {
            meta, r1, r2, bam, vcf ->
                if ( meta.pairment == "single" && r2 != [] ) {
                    exit 1, "[nf-core] ERROR: Validation of 'input' file failed. Reads 2 cannot be provided when sequencing pairment is set to 'single'."
                }
                if ( meta.pairment == "paired" && r2 == [] ) {
                    exit 1, "[nf-core] ERROR: Validation of 'input' file failed. Reads 2 have to be provided when sequencing pairment is set to 'paired'."
                }
                if ( meta.pairment == "single" && params.deduplication_tool == "dedup" ) {
                    exit 1, "[nf-core] ERROR: Invalid input/parameter combination. '--deduplication_tool' cannot be 'dedup' on runs that include SE data. Use 'markduplicates' for runs with both SE and PE data or separate SE and PE data into separate runs."
                }
                if ( meta.pairment == "paired" && params.skip_preprocessing && params.run_metagenomics && params.metagenomics_profiling_tool == "malt" ) {
                    exit 1, "[nf-core] ERROR: Invalid input/parameter combination. MALT cannot accept separated read pair information, so paired-end FASTQs cannot be screened with '--skip_preprocessing'. Merge the read pairs (remove '--skip_preprocessing') or use another '--metagenomics_profiling_tool'."
                }
            [ meta, r1, r2, bam, vcf ]
        }

    // - Warn about single-stranded libraries with unmerged read pairs when genotyping with pileupCaller:
    //   its --singleStrandMode does not remove the damage in unmerged R2 reads (https://github.com/stschiff/sequenceTools/issues/24). Without transitions, damage does not matter.
    def keeps_unmerged_reads = params.skip_preprocessing || params.preprocessing_skippairmerging || !params.preprocessing_excludeunmerged
    if ( params.run_genotyping && params.genotyping_tool == 'pileupcaller' && params.genotyping_pileupcaller_transitions_mode == 'AllSites' && keeps_unmerged_reads ) {
        ch_samplesheet_for_branch.fastq
            .filter { meta, _r1, _r2, _bam, _vcf -> meta.pairment == "paired" && meta.strandedness == "single" }
            .map { meta, _r1, _r2, _bam, _vcf -> meta.library_id }
            .unique()
            .toSortedList()
            .subscribe { library_ids ->
                if ( library_ids ) {
                    log.warn("[nf-core/eager] WARNING: pileupCaller cannot remove ancient DNA damage from unmerged reads of single-stranded, paired-end libraries, so damage artefacts could end up in the called genotypes. This affects: ${library_ids.join(', ')}. To avoid this, only use merged reads (--preprocessing_excludeunmerged, without --preprocessing_skippairmerging or --skip_preprocessing), or leave out transitions altogether (--genotyping_pileupcaller_transitions_mode 'SkipTransitions').")
                }
            }
    }

    // - Only single-ended specified for BAM files
    ch_samplesheet_for_branch.bam
        .map {
            meta, r1, r2, bam, vcf ->
                if ( meta.pairment == "paired" && bam != [] ) {
                    exit 1, "[nf-core] ERROR: Validation of 'input' file failed. Sequencing pairment has to be 'single' when BAM files are provided."
                }
            [ meta, r1, r2, bam, vcf ]
        }

    // - Only single-ended specified for VCF files
    ch_samplesheet_for_branch.vcf
        .map {
            meta, r1, r2, bam, vcf ->
                if ( meta.pairment == "paired" && vcf != [] ) {
                    exit 1, "[nf-core] ERROR: Validation of 'input' file failed. Sequencing pairment has to be 'single' when VCF files are provided."
                }
            [ meta, r1, r2, bam, vcf ]
        }

    // - Only one damage treatment per library of a sample: its FASTQ and BAM rows are merged into one BAM, which is processed with one treatment
    ch_samplesheet_for_branch.fastq
        .mix( ch_samplesheet_for_branch.bam )
        .map {
            meta, _r1, _r2, _bam, _vcf ->
            [ meta.subMap('sample_id', 'library_id'), meta.damage_treatment ]
        }
        .groupTuple()
        .map { meta, damage_treatments ->
                if ( damage_treatments.toList().unique().size() > 1 ) {
                    exit 1, "[nf-core] ERROR: Validation of 'input' file failed. Library '${meta.library_id}' of sample '${meta.sample_id}' has more than one damage treatment (${damage_treatments.toList().unique().join(', ')}). All FASTQ and BAM rows of a library must have the same damage treatment."
                }
            [ meta, damage_treatments ]
        }

    // - No single- and double-stranded libraries with same sample ID
    ch_samplesheet_test = ch_samplesheet
                            .map {
                                meta, r1, r2, bam, vcf ->
                                [ meta.subMap('sample_id'), meta.subMap('strandedness') ]
                            }
                            .groupTuple()
                            .map { meta, singlestrand ->
                                    if ( singlestrand.toList().unique().size() > 1 ) {
                                        exit 1, "[nf-core] ERROR: Validation of 'input' file failed. Sample IDs can only be identical if library strandedness is identical."
                                    }
                                [ meta, singlestrand ]
                            }

    // - No libraries with multiple UDG treatments (UDG treatment done as part of library generation)
    ch_samplesheet_test = ch_samplesheet
                            .map {
                                meta, r1, r2, bam, vcf ->
                                [ meta.subMap('sample_id', 'library_id'), meta.subMap('damage_treatment') ]
                            }
                            .groupTuple()
                            .map { meta, damage_treatment ->
                                    if ( damage_treatment.toList().unique().size() > 1 ) {
                                        exit 1, "[nf-core] ERROR: Validation of 'input' file failed. Library '${meta.library_id}' of sample '${meta.sample_id}' has more than one UDG treatment. Library IDs can only have a single UDG treatment across lanes."
                                    }
                                [ meta, damage_treatment ]
                            }

    emit:
    samplesheet_fastqs = ch_samplesheet_fastqs
    samplesheet_bams   = ch_samplesheet_bams
    samplesheet_vcfs   = ch_samplesheet_vcfs
    versions           = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)
        easterEgg(monochrome_logs)
    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    if ( !params.fasta                                    && !params.fasta_sheet                    ) { exit 1, "[nf-core/eager] ERROR: Neither FASTA file --fasta nor reference sheet --fasta_sheet have been provided."}
    if ( params.fasta                                     && params.fasta_sheet                     ) { exit 1, "[nf-core/eager] ERROR: A FASTA file --fasta and a reference sheet --fasta_sheet have been provided. These parameters are mutually exclusive."}
    if ( params.preprocessing_adapterlist                 && params.preprocessing_skipadaptertrim   ) { log.warn("[nf-core/eager] WARNING: --preprocessing_skipadaptertrim will override --preprocessing_adapterlist. Adapter trimming will be skipped!") }
    if ( params.deduplication_tool == 'dedup'             && ! params.preprocessing_excludeunmerged ) { exit 1, "[nf-core/eager] ERROR: DeDup (dedup-rs) can only be used on collapsed (i.e. merged) PE reads without singletons. If you want to use DeDup, please provide --preprocessing_excludeunmerged. For all other cases, please set --deduplication_tool to 'markduplicates'."}
    if ( params.bamfiltering_retainunmappedgenomicbam     && params.bamfiltering_mappingquality > 0 ) { exit 1, ("[nf-core/eager] ERROR: You cannot both retain unmapped reads and perform quality filtering, as unmapped reads have a mapping quality of 0. Pick one or the other functionality.") }
    if ( params.bamfiltering_retainunmappedgenomicbam     && ((params.bamfiltering_genomicbamfilterflag as Integer) & 4) != 0 ) { exit 1, ("[nf-core/eager] ERROR: You cannot both retain unmapped reads with --bamfiltering_retainunmappedgenomicbam and remove them with --bamfiltering_genomicbamfilterflag ${params.bamfiltering_genomicbamfilterflag}, as this flag includes 4 (read unmapped). Pick one or the other functionality.") }
    if ( params.bamfiltering_generatefastq                && ! params.run_bamfiltering              ) { exit 1, ("[nf-core/eager] ERROR: --bamfiltering_generatefastq will NOT generate a fastq file unless BAM filtering is turned on with `--run_bamfiltering`") }
    if ( params.genotyping_source == 'trimmed'            && ! params.run_damagemanipulation_bamutils ) { exit 1, ("[nf-core/eager] ERROR: --genotyping_source cannot be 'trimmed' unless BAM trimming is turned on with `--run_damagemanipulation_bamutils`.") }
    if ( params.genotyping_source == 'pmd'                && ! params.run_damagemanipulation_pmdfilter ) { exit 1, ("[nf-core/eager] ERROR: --genotyping_source cannot be 'pmd' unless PMD-filtering is turned on with `--run_damagemanipulation_pmdfilter`.") }
    if ( params.genotyping_source == 'rescaled'           && ! params.run_damagemanipulation_rescale ) { exit 1, ("[nf-core/eager] ERROR: --genotyping_source cannot be 'rescaled' unless aDNA damage rescaling is turned on with `--run_damagemanipulation_rescale`.") }
    if ( params.genotyping_source == 'pmd_trimmed'        && ! ( params.run_damagemanipulation_pmdfilter && params.run_damagemanipulation_bamutils ) ) { exit 1, ("[nf-core/eager] ERROR: --genotyping_source cannot be 'pmd_trimmed' unless PMD-filtering is turned on with `--run_damagemanipulation_pmdfilter` and BAM trimming is turned on with `--run_damagemanipulation_bamutils`.") }
    if ( params.metagenomics_complexityfilter_tool == 'prinseq' && params.metagenomics_prinseq_mode == 'dust' && params.metagenomics_complexityfilter_entropy != 0.3 ) {
        if (params.metagenomics_prinseq_dustscore == 0.5) { exit 1, ("[nf-core/eager] ERROR: Metagenomics: You picked PRINSEQ++ with 'dust' mode but provided an entropy score. Please specify a dust filter threshold using the --metagenomics_prinseq_dustscore flag") }
    }
    if ( params.metagenomics_complexityfilter_tool == 'prinseq'  && params.metagenomics_prinseq_mode == 'entropy' && params.metagenomics_prinseq_dustscore != 0.5 ) {
        if (params.metagenomics_complexityfilter_entropy == 0.3) { exit 1, ("[nf-core/eager] ERROR: Metagenomics: You picked PRINSEQ++ with 'entropy' mode but provided a dust score. Please specify an entropy filter threshold using the --metagenomics_complexityfilter_entropy flag") }
    }
    if (
        params.run_metagenomics_postprocessing &&
        params.metagenomics_profiling_tool == 'malt' &&
        (
            !params.metagenomics_maltextract_taxonlist ||
            !params.metagenomics_maltextract_ncbidir
        )
    ){ exit 1, ("[nf-core/eager] ERROR: Metagenomics: You picked MALT with postprocessing but didnt provided required input files. Please provide the --metagenomics_maltextract_taxonlist and --metagenomics_maltextract_ncbidir flags") }
    if ( params.run_metagenomics                && ( params.preprocessing_skippairmerging || params.skip_preprocessing ) ) { log.warn("[nf-core/eager] WARNING: --preprocessing_skippairmerging or --skip_preprocessing selected in combination for metagenomics! Paired end samples will be screened as read pairs, and all their singletons will be discarded prior to input for metagenomics screening! This may be inappropriate for metaphlan, which does not utilize paired-end information!") }
    if ( params.run_metagenomics                && params.preprocessing_skippairmerging        && params.metagenomics_profiling_tool == 'malt' ) { exit 1, ("[nf-core/eager] ERROR: --preprocessing_skippairmerging selected in combination with MALT for metagenomics! MALT cannot accept separated read pair information, please remove --preprocessing_skippairmerging parameter.") }
    if ( params.run_genotyping                  && ! params.genotyping_tool             ) { exit 1, ("[nf-core/eager] ERROR: --run_genotyping was specified, but no --genotyping_tool was specified.") }
    if ( params.run_genotyping                  && ! params.genotyping_source           ) { exit 1, ("[nf-core/eager] ERROR: --run_genotyping was specified, but no --genotyping_source was specified.") }
    if ( params.genotyping_source == 'raw'      && ( params.run_damagemanipulation_bamutils || params.run_damagemanipulation_pmdfilter || params.run_damagemanipulation_rescale ) ) { log.warn("[nf-core/eager] WARNING: --genotyping_source is set to 'raw' AND damage correction carried out (rescaling, filtering, or trimming). The output of these tools will NOT be utilized for genotyping!") }
    if ( ( params.genotyping_source == 'rescaled' || params.genotyping_source == 'pmd_trimmed' || params.genotyping_source == 'pmd' ) && ! params.genotyping_use_unmerged_libraries ) { log.warn("[nf-core/eager] WARNING: Combining multiple libraries with rescaled damage for genotyping may be inappropriate!") }
    if ( params.fasta                           && params.run_genotyping                       && params.genotyping_tool == 'pileupcaller' && ! (params.genotyping_pileupcaller_bedfile || params.genotyping_pileupcaller_snpfile ) ) { exit 1, ("[nf-core/eager] ERROR: Genotyping with pileupcaller requires both '--genotyping_pileupcaller_bedfile' AND '--genotyping_pileupcaller_snpfile' to be provided.") }
    if ( params.fasta                           && params.mapping_tool == "circularmapper"     && !params.fasta_circular_target ) { exit 1, ("[nf-core/eager] ERROR: Mapping with circularmapper requires --fasta_circular_target to be provided.") }
    if ( params.run_consensus                   && ! params.consensus_tool              ) { exit 1, ("[nf-core/eager] ERROR: --run_consensus was specified, but no --consensus_tool was specified.") }
    if ( params.run_consensus                   && params.consensus_tool == 'multivcfanalyzer' && ( ! params.run_genotyping || params.genotyping_tool != 'ug' ) ) { exit 1, ("[nf-core/eager] ERROR: Consensus sequence generation with multivcfanalyzer requires genotyping to be turned on with `--run_genotyping` and --genotyping_tool to be 'ug'.") }
    if ( params.run_mtdnahaplogroup             && ( ! params.run_genotyping || ! ( params.genotyping_tool in ['ug', 'hc', 'freebayes'] ) ) ) { exit 1, ("[nf-core/eager] ERROR: mtDNA haplogroup classification (--run_mtdnahaplogroup) requires genotyping to be turned on with `--run_genotyping` and --genotyping_tool to be one that produces VCF files: 'ug', 'hc' or 'freebayes'.") }
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // In-text citations of the tools used in a run, selected by the parameters that activate each tool.
    // Keep in sync with toolBibliographyText() and CITATIONS.md
    def text_seq_qc = [
        "Sequencing quality control was carried out with",
        params.sequencing_qc_tool == "falco" ? "Falco (de Sena Brandine and Smith 2021)." : "FastQC (Andrews 2010).",
    ].join(' ').trim()

    def text_preprocessing = [
        "Adapter removal and read preprocessing were performed with",
        params.preprocessing_tool == "adapterremoval" ? "AdapterRemoval (Schubert et al. 2016)." : "fastp (Chen et al. 2018).",
    ].join(' ').trim()

    def text_reference_indexing = "Where not supplied, reference genome indices were generated with the selected mapper, SAMtools (Li et al. 2009) and Picard (Broad Institute 2019)."

    def text_sharding = "FASTQ files were split prior to mapping with SeqKit (Shen et al. 2016)."

    def text_mapping = [
        "Reads were mapped to the reference genome with",
        params.mapping_tool == "bwaaln" ? "BWA aln (Li and Durbin 2009)," : "",
        params.mapping_tool == "bwamem" ? "BWA-MEM (Li 2013)," : "",
        params.mapping_tool == "bowtie2" ? "Bowtie 2 (Langmead and Salzberg 2012)," : "",
        params.mapping_tool == "circularmapper" ? "BWA aln (Li and Durbin 2009) and CircularMapper (Peltzer et al. 2016)," : "",
        params.mapping_tool == "mapad" ? "mapAD (Heide and Kelso 2025)," : "",
        params.mapping_tool == "brewery" ? "BreWeRY (Renaud 2026)," : "",
        "and alignments were processed with SAMtools (Li et al. 2009).",
    ].join(' ').trim()

    def text_deduplication = [
        "PCR duplicates were removed with",
        params.deduplication_tool == "dedup" ? "dedup-rs (Peltzer 2026), a port of DeDup (Peltzer et al. 2016)." : "Picard MarkDuplicates (Broad Institute 2019).",
    ].join(' ').trim()

    def text_mapstats = [
        "Mapping statistics were generated with endorS.py (Fellows Yates et al. 2021),",
        !params.skip_mapstats_preseq ? "Preseq (Daley and Smith 2013)," : "",
        !params.skip_qualimap ? "Qualimap (Okonechnikov et al. 2016)," : "",
        params.run_mapstats_bedtools ? "BEDTools (Quinlan and Hall 2010)," : "",
        params.run_mtnucratio ? "MTNucRatioCalculator (Peltzer et al. 2016)," : "",
        ".",
    ].join(' ').trim()

    def text_damage_calculation = [
        "Ancient DNA damage patterns were calculated with",
        params.damagecalculation_tool == "mapdamage" ? "mapDamage2 (Jónsson et al. 2013)." : "DamageProfiler (Neukamm et al. 2021).",
    ].join(' ').trim()

    def text_damage_manipulation = [
        "Ancient DNA damage manipulation was performed with",
        params.run_damagemanipulation_rescale ? "mapDamage2 (Jónsson et al. 2013)," : "",
        params.run_damagemanipulation_pmdfilter ? "PMDtools (Skoglund et al. 2014)," : "",
        params.run_damagemanipulation_pmdfilter && params.damagemanipulation_pmdfilter_reference_mask && !params.damagemanipulation_pmdfilter_masked_reference ? "BEDTools (Quinlan and Hall 2010)," : "",
        params.run_damagemanipulation_bamutils ? "BamUtil (Jun et al. 2015)," : "",
        ".",
    ].join(' ').trim()

    def text_sexdeterrmine = "Genetic sex was determined with Sex.DetERRmine (Lamnidis et al. 2018)."

    def text_contamination = "Nuclear contamination was estimated with ANGSD (Korneliussen et al. 2014, Rasmussen et al. 2011)."

    def text_genotyping = [
        "Genotyping was performed with",
        params.genotyping_tool == "ug" ? "GATK UnifiedGenotyper (DePristo et al. 2011)," : "",
        params.genotyping_tool == "hc" ? "GATK HaplotypeCaller (Poplin et al. 2017)," : "",
        params.genotyping_tool == "freebayes" ? "FreeBayes (Garrison and Marth 2012)," : "",
        params.genotyping_tool == "pileupcaller" ? "pileupCaller (Schiffels 2026) and EigenStratDatabaseTools (Lamnidis, unpublished)," : "",
        params.genotyping_tool == "angsd" ? "ANGSD (Korneliussen et al. 2014)," : "",
        params.genotyping_tool in ["ug", "freebayes"] || (params.genotyping_tool == "hc" && (!params.skip_genotyping_bcftoolsstats || params.run_mtdnahaplogroup)) ? "BCFtools (Li 2011)," : "",
        ".",
    ].join(' ').trim()

    def text_consensus = "SNP tables and SNP alignments were generated with MultiVCFAnalyzer (Bos et al. 2014)."

    def text_mtdnahaplogroup = "Human mitochondrial haplogroups were classified with Haplogrep 3 (Schönherr et al. 2023)."

    def text_metagenomics = [
        "Metagenomic screening was carried out with",
        params.run_metagenomics_complexityfilter && params.metagenomics_complexityfilter_tool == "bbduk" ? "BBDuk (Bushnell et al. 2017)," : "",
        params.run_metagenomics_complexityfilter && params.metagenomics_complexityfilter_tool == "prinseq" ? "PRINSEQ++ (Cantu et al. 2019)," : "",
        params.metagenomics_profiling_tool == "malt" ? "MALT (Vågene et al. 2018)," : "",
        params.metagenomics_profiling_tool == "malt" && params.run_metagenomics_postprocessing ? "MaltExtract and AMPS from HOPS (Hübler et al. 2019), MEGAN (Huson et al. 2016)," : "",
        params.metagenomics_profiling_tool == "metaphlan" ? "MetaPhlAn (Blanco-Míguez et al. 2023)," : "",
        params.metagenomics_profiling_tool == "kraken2" ? "Kraken2 (Wood et al. 2019)," : "",
        params.metagenomics_profiling_tool == "krakenuniq" ? "KrakenUniq (Breitwieser et al. 2018)," : "",
        params.run_metagenomics_postprocessing || params.metagenomics_profiling_tool in ["kraken2", "krakenuniq"] ? "TAXPASTA (Beber et al. 2023)," : "",
        ".",
    ].join(' ').trim()

    def citation_text = [
        "Tools used in the workflow included:",
        text_seq_qc,
        !params.skip_preprocessing ? text_preprocessing : "",
        !params.fasta_fai || !params.fasta_dict || !params.fasta_mapperindexdir ? text_reference_indexing : "",
        params.run_fastqsharding ? text_sharding : "",
        text_mapping,
        !params.skip_deduplication ? text_deduplication : "",
        text_mapstats,
        !params.skip_damagecalculation ? text_damage_calculation : "",
        params.run_damagemanipulation_rescale || params.run_damagemanipulation_pmdfilter || params.run_damagemanipulation_bamutils ? text_damage_manipulation : "",
        params.run_sexdeterrmine ? text_sexdeterrmine : "",
        params.run_contaminationestimation_angsd ? text_contamination : "",
        params.run_genotyping ? text_genotyping : "",
        params.run_consensus && params.consensus_tool == "multivcfanalyzer" ? text_consensus : "",
        params.run_mtdnahaplogroup ? text_mtdnahaplogroup : "",
        params.run_metagenomics ? text_metagenomics : "",
        "Pipeline results statistics were summarised with MultiQC (Ewels et al. 2016).",
    ].join(' ').trim().replaceAll("[,|.] +\\.", ".").replaceAll(" {2,}", " ")

    return citation_text
}

def toolBibliographyText() {
    // Bibliography entries for the tools cited by toolCitationText(), with the same conditions.
    // An entry shared by several tools is listed once, with the conditions of all of them.
    def run_pmd_masking = params.run_damagemanipulation_pmdfilter && params.damagemanipulation_pmdfilter_reference_mask && !params.damagemanipulation_pmdfilter_masked_reference
    def run_complexityfilter = params.run_metagenomics && params.run_metagenomics_complexityfilter
    def run_malt = params.run_metagenomics && params.metagenomics_profiling_tool == "malt"
    def run_taxpasta = params.run_metagenomics && (params.run_metagenomics_postprocessing || params.metagenomics_profiling_tool in ["kraken2", "krakenuniq"])

    def text_seq_qc = [
        params.sequencing_qc_tool == "falco" ? "<li>de Sena Brandine, G., & Smith, A. D. (2021). Falco: high-speed FastQC emulation for quality control of sequencing data. F1000Research, 8, 1874. doi: <a href='https://doi.org/10.12688/f1000research.21142.2'>10.12688/f1000research.21142.2</a></li>" : "<li>Andrews, S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data. URL: <a href='https://www.bioinformatics.babraham.ac.uk/projects/fastqc/'>https://www.bioinformatics.babraham.ac.uk/projects/fastqc/</a></li>",
    ].join(' ').trim()

    def text_preprocessing = [
        params.preprocessing_tool == "adapterremoval" ? "<li>Schubert, M., Lindgreen, S., & Orlando, L. (2016). AdapterRemoval v2: rapid adapter trimming, identification, and read merging. BMC Research Notes, 9, 88. doi: <a href='https://doi.org/10.1186/s13104-016-1900-2'>10.1186/s13104-016-1900-2</a></li>" : "<li>Chen, S., Zhou, Y., Chen, Y., & Gu, J. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics, 34(17), i884–i890. doi: <a href='https://doi.org/10.1093/bioinformatics/bty560'>10.1093/bioinformatics/bty560</a></li>",
    ].join(' ').trim()

    def text_mapping = [
        params.run_fastqsharding ? "<li>Shen, W., Le, S., Li, Y., & Hu, F. (2016). SeqKit: A Cross-Platform and Ultrafast Toolkit for FASTA/Q File Manipulation. PLOS ONE, 11(10), e0163962. doi: <a href='https://doi.org/10.1371/journal.pone.0163962'>10.1371/journal.pone.0163962</a></li>" : "",
        params.mapping_tool in ["bwaaln", "circularmapper"] ? "<li>Li, H., & Durbin, R. (2009). Fast and accurate short read alignment with Burrows-Wheeler transform. Bioinformatics, 25(14), 1754–1760. doi: <a href='https://doi.org/10.1093/bioinformatics/btp324'>10.1093/bioinformatics/btp324</a></li>" : "",
        params.mapping_tool == "bwamem" ? "<li>Li, H. (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv, arXiv:1303.3997. doi: <a href='https://doi.org/10.48550/arXiv.1303.3997'>10.48550/arXiv.1303.3997</a></li>" : "",
        params.mapping_tool == "bowtie2" ? "<li>Langmead, B., & Salzberg, S. L. (2012). Fast gapped-read alignment with Bowtie 2. Nature Methods, 9(4), 357–359. doi: <a href='https://doi.org/10.1038/nmeth.1923'>10.1038/nmeth.1923</a></li>" : "",
        params.mapping_tool == "mapad" ? "<li>Heide, J. C., & Kelso, J. (2025). mpieva/mapAD [Computer software]. Zenodo. doi: <a href='https://doi.org/10.5281/zenodo.7836925'>10.5281/zenodo.7836925</a></li>" : "",
        params.mapping_tool == "brewery" ? "<li>Renaud, G. (2026). BreWeRY: fast and accurate ancient DNA mapping using a Burrows-Wheeler encoding of RYmers. bioRxiv. doi: <a href='https://doi.org/10.64898/2026.11.28.769906'>10.64898/2026.11.28.769906</a></li>" : "",
        "<li>Li, H., Handsaker, B., Wysoker, A., Fennell, T., Ruan, J., Homer, N., Marth, G., Abecasis, G., Durbin, R., & 1000 Genome Project Data Processing Subgroup. (2009). The Sequence Alignment/Map format and SAMtools. Bioinformatics, 25(16), 2078–2079. doi: <a href='https://doi.org/10.1093/bioinformatics/btp352'>10.1093/bioinformatics/btp352</a></li>",
        !params.fasta_fai || !params.fasta_dict || !params.fasta_mapperindexdir || (!params.skip_deduplication && params.deduplication_tool != "dedup") ? "<li>Broad Institute (2019). Picard Toolkit. URL: <a href='https://broadinstitute.github.io/picard/'>https://broadinstitute.github.io/picard/</a></li>" : "",
        !params.skip_deduplication && params.deduplication_tool == "dedup" ? "<li>Peltzer, A. (2026). dedup-rs: merged-read aware PCR duplicate removal for ancient DNA. URL: <a href='https://github.com/apeltzer/dedup-rs'>https://github.com/apeltzer/dedup-rs</a></li>" : "",
        params.mapping_tool == "circularmapper" || (!params.skip_deduplication && params.deduplication_tool == "dedup") || params.run_mtnucratio ? "<li>Peltzer, A., Jäger, G., Herbig, A., Seitz, A., Kniep, C., Krause, J., & Nieselt, K. (2016). EAGER: efficient ancient genome reconstruction. Genome Biology, 17(1), 60. doi: <a href='https://doi.org/10.1186/s13059-016-0918-z'>10.1186/s13059-016-0918-z</a></li>" : "",
    ].join(' ').trim()

    def text_mapstats = [
        "<li>Fellows Yates, J. A., Lamnidis, T. C., Borry, M., Andrades Valtueña, A., Fagernäs, Z., Clayton, S., Garcia, M. U., Neukamm, J., & Peltzer, A. (2021). Reproducible, portable, and efficient ancient genome reconstruction with nf-core/eager. PeerJ, 9, e10947. doi: <a href='https://doi.org/10.7717/peerj.10947'>10.7717/peerj.10947</a></li>",
        !params.skip_mapstats_preseq ? "<li>Daley, T., & Smith, A. D. (2013). Predicting the molecular complexity of sequencing libraries. Nature Methods, 10(4), 325–327. doi: <a href='https://doi.org/10.1038/nmeth.2375'>10.1038/nmeth.2375</a></li>" : "",
        !params.skip_qualimap ? "<li>Okonechnikov, K., Conesa, A., & García-Alcalde, F. (2016). Qualimap 2: advanced multi-sample quality control for high-throughput sequencing data. Bioinformatics, 32(2), 292–294. doi: <a href='https://doi.org/10.1093/bioinformatics/btv566'>10.1093/bioinformatics/btv566</a></li>" : "",
        params.run_mapstats_bedtools || run_pmd_masking ? "<li>Quinlan, A. R., & Hall, I. M. (2010). BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics, 26(6), 841–842. doi: <a href='https://doi.org/10.1093/bioinformatics/btq033'>10.1093/bioinformatics/btq033</a></li>" : "",
    ].join(' ').trim()

    def text_damage = [
        !params.skip_damagecalculation && params.damagecalculation_tool != "mapdamage" ? "<li>Neukamm, J., Peltzer, A., & Nieselt, K. (2021). DamageProfiler: fast damage pattern calculation for ancient DNA. Bioinformatics, 37(20), 3652–3653. doi: <a href='https://doi.org/10.1093/bioinformatics/btab190'>10.1093/bioinformatics/btab190</a></li>" : "",
        (!params.skip_damagecalculation && params.damagecalculation_tool == "mapdamage") || params.run_damagemanipulation_rescale ? "<li>Jónsson, H., Ginolhac, A., Schubert, M., Johnson, P. L. F., & Orlando, L. (2013). mapDamage2.0: fast approximate Bayesian estimates of ancient DNA damage parameters. Bioinformatics, 29(13), 1682–1684. doi: <a href='https://doi.org/10.1093/bioinformatics/btt193'>10.1093/bioinformatics/btt193</a></li>" : "",
        params.run_damagemanipulation_pmdfilter ? "<li>Skoglund, P., Northoff, B. H., Shunkov, M. V., Derevianko, A. P., Pääbo, S., Krause, J., & Jakobsson, M. (2014). Separating endogenous ancient DNA from modern day contamination in a Siberian Neandertal. Proceedings of the National Academy of Sciences, 111(6), 2229–2234. doi: <a href='https://doi.org/10.1073/pnas.1318934111'>10.1073/pnas.1318934111</a></li>" : "",
        params.run_damagemanipulation_bamutils ? "<li>Jun, G., Wing, M. K., Abecasis, G. R., & Kang, H. M. (2015). An efficient and scalable analysis framework for variant extraction and refinement from population-scale DNA sequence data. Genome Research, 25(6), 918–925. doi: <a href='https://doi.org/10.1101/gr.176552.114'>10.1101/gr.176552.114</a></li>" : "",
    ].join(' ').trim()

    def text_sexdeterrmine = [
        "<li>Lamnidis, T. C., Majander, K., Jeong, C., Salmela, E., Wessman, A., Moiseyev, V., Khartanovich, V., Balanovsky, O., Ongyerth, M., Weihmann, A., Sajantila, A., Kelso, J., Pääbo, S., Onkamo, P., Haak, W., Krause, J., & Schiffels, S. (2018). Ancient Fennoscandian genomes reveal origin and spread of Siberian ancestry in Europe. Nature Communications, 9(1), 5018. doi: <a href='https://doi.org/10.1038/s41467-018-07483-5'>10.1038/s41467-018-07483-5</a></li>",
    ].join(' ').trim()

    def text_angsd = [
        "<li>Korneliussen, T. S., Albrechtsen, A., & Nielsen, R. (2014). ANGSD: Analysis of Next Generation Sequencing Data. BMC Bioinformatics, 15, 356. doi: <a href='https://doi.org/10.1186/s12859-014-0356-4'>10.1186/s12859-014-0356-4</a></li>",
        params.run_contaminationestimation_angsd ? "<li>Rasmussen, M., Guo, X., Wang, Y., Lohmueller, K. E., Rasmussen, S., Albrechtsen, A., Skotte, L., Lindgreen, S., Metspalu, M., Jombart, T., et al. (2011). An Aboriginal Australian Genome Reveals Separate Human Dispersals into Asia. Science, 334(6052), 94–98. doi: <a href='https://doi.org/10.1126/science.1211177'>10.1126/science.1211177</a></li>" : "",
    ].join(' ').trim()

    def text_genotyping = [
        params.genotyping_tool == "ug" ? "<li>DePristo, M. A., Banks, E., Poplin, R., Garimella, K. V., Maguire, J. R., Hartl, C., Philippakis, A. A., del Angel, G., Rivas, M. A., Hanna, M., McKenna, A., Fennell, T. J., Kernytsky, A. M., Sivachenko, A. Y., Cibulskis, K., Gabriel, S. B., Altshuler, D., & Daly, M. J. (2011). A framework for variation discovery and genotyping using next-generation DNA sequencing data. Nature Genetics, 43(5), 491–498. doi: <a href='https://doi.org/10.1038/ng.806'>10.1038/ng.806</a></li>" : "",
        params.genotyping_tool == "hc" ? "<li>Poplin, R., Ruano-Rubio, V., DePristo, M. A., Fennell, T. J., Carneiro, M. O., Van der Auwera, G. A., Kling, D. E., Gauthier, L. D., Levy-Moonshine, A., Roazen, D., Shakir, K., Thibault, J., Chandran, S., Whelan, C., Lek, M., Gabriel, S., Daly, M. J., Neale, B., MacArthur, D. G., & Banks, E. (2017). Scaling accurate genetic variant discovery to tens of thousands of samples. bioRxiv, 201178. doi: <a href='https://doi.org/10.1101/201178'>10.1101/201178</a></li>" : "",
        params.genotyping_tool == "freebayes" ? "<li>Garrison, E., & Marth, G. (2012). Haplotype-based variant detection from short-read sequencing. arXiv, arXiv:1207.3907. doi: <a href='https://doi.org/10.48550/arXiv.1207.3907'>10.48550/arXiv.1207.3907</a></li>" : "",
        params.genotyping_tool == "pileupcaller" ? "<li>Schiffels, S. (2026). PileupCaller: A command-line tool to sample genotypes from low-coverage sequencing data of ancient DNA. Journal of Open Source Software, 11(121), 8634. doi: <a href='https://doi.org/10.21105/joss.08634'>10.21105/joss.08634</a></li>" : "",
        params.genotyping_tool == "pileupcaller" ? "<li>Lamnidis, T. C. (Unpublished). EigenStratDatabaseTools. URL: <a href='https://github.com/TCLamnidis/EigenStratDatabaseTools'>https://github.com/TCLamnidis/EigenStratDatabaseTools</a></li>" : "",
        params.genotyping_tool in ["ug", "freebayes"] || (params.genotyping_tool == "hc" && (!params.skip_genotyping_bcftoolsstats || params.run_mtdnahaplogroup)) ? "<li>Li, H. (2011). A statistical framework for SNP calling, mutation discovery, association mapping and population genetical parameter estimation from sequencing data. Bioinformatics, 27(21), 2987–2993. doi: <a href='https://doi.org/10.1093/bioinformatics/btr509'>10.1093/bioinformatics/btr509</a></li>" : "",
    ].join(' ').trim()

    def text_consensus = [
        "<li>Bos, K. I., Harkins, K. M., Herbig, A., Coscolla, M., et al. (2014). Pre-Columbian mycobacterial genomes reveal seals as a source of New World human tuberculosis. Nature, 514(7523), 494–497. doi: <a href='https://doi.org/10.1038/nature13591'>10.1038/nature13591</a></li>",
    ].join(' ').trim()

    def text_mtdnahaplogroup = [
        "<li>Schönherr, S., Weissensteiner, H., Kronenberg, F., & Forer, L. (2023). Haplogrep 3 - an interactive haplogroup classification and analysis platform. Nucleic Acids Research, 51(W1), W263–W268. doi: <a href='https://doi.org/10.1093/nar/gkad284'>10.1093/nar/gkad284</a></li>",
    ].join(' ').trim()

    def text_metagenomics = [
        run_complexityfilter && params.metagenomics_complexityfilter_tool == "bbduk" ? "<li>Bushnell, B., Rood, J., & Singer, E. (2017). BBMerge – Accurate paired shotgun read merging via overlap. PLOS ONE, 12(10), e0185056. doi: <a href='https://doi.org/10.1371/journal.pone.0185056'>10.1371/journal.pone.0185056</a></li>" : "",
        run_complexityfilter && params.metagenomics_complexityfilter_tool == "prinseq" ? "<li>Cantu, V. A., Sadural, J., & Edwards, R. (2019). PRINSEQ++, a multi-threaded tool for fast and efficient quality control and preprocessing of sequencing datasets. PeerJ Preprints, 7, e27553v1. doi: <a href='https://doi.org/10.7287/peerj.preprints.27553v1'>10.7287/peerj.preprints.27553v1</a></li>" : "",
        run_malt ? "<li>Vågene, Å. J., Herbig, A., Campana, M. G., Robles García, N. M., Warinner, C., Sabin, S., Spyrou, M. A., Andrades Valtueña, A., Huson, D., Tuross, N., Bos, K. I., & Krause, J. (2018). Salmonella enterica genomes from victims of a major sixteenth-century epidemic in Mexico. Nature Ecology & Evolution, 2(3), 520–528. doi: <a href='https://doi.org/10.1038/s41559-017-0446-6'>10.1038/s41559-017-0446-6</a></li>" : "",
        run_malt && params.run_metagenomics_postprocessing ? "<li>Hübler, R., Key, F. M., Warinner, C., Bos, K. I., Krause, J., & Herbig, A. (2019). HOPS: automated detection and authentication of pathogen DNA in archaeological remains. Genome Biology, 20(1), 280. doi: <a href='https://doi.org/10.1186/s13059-019-1903-0'>10.1186/s13059-019-1903-0</a></li>" : "",
        run_malt && params.run_metagenomics_postprocessing ? "<li>Huson, D. H., Beier, S., Flade, I., Górska, A., El-Hadidi, M., Mitra, S., Ruscheweyh, H.-J., & Tappu, R. (2016). MEGAN Community Edition - Interactive Exploration and Analysis of Large-Scale Microbiome Sequencing Data. PLOS Computational Biology, 12(6), e1004957. doi: <a href='https://doi.org/10.1371/journal.pcbi.1004957'>10.1371/journal.pcbi.1004957</a></li>" : "",
        params.run_metagenomics && params.metagenomics_profiling_tool == "metaphlan" ? "<li>Blanco-Míguez, A., Beghini, F., Cumbo, F., McIver, L. J., Thompson, K. N., Zolfo, M., Manghi, P., Dubois, L., Huang, K. D., Thomas, A. M., et al. (2023). Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4. Nature Biotechnology, 41(11), 1633–1644. doi: <a href='https://doi.org/10.1038/s41587-023-01688-w'>10.1038/s41587-023-01688-w</a></li>" : "",
        params.run_metagenomics && params.metagenomics_profiling_tool == "kraken2" ? "<li>Wood, D. E., Lu, J., & Langmead, B. (2019). Improved metagenomic analysis with Kraken 2. Genome Biology, 20(1), 257. doi: <a href='https://doi.org/10.1186/s13059-019-1891-0'>10.1186/s13059-019-1891-0</a></li>" : "",
        params.run_metagenomics && params.metagenomics_profiling_tool == "krakenuniq" ? "<li>Breitwieser, F. P., Baker, D. N., & Salzberg, S. L. (2018). KrakenUniq: confident and fast metagenomics classification using unique k-mer counts. Genome Biology, 19(1), 198. doi: <a href='https://doi.org/10.1186/s13059-018-1568-0'>10.1186/s13059-018-1568-0</a></li>" : "",
        run_taxpasta ? "<li>Beber, M. E., Borry, M., Stamouli, S., & Fellows Yates, J. A. (2023). TAXPASTA: TAXonomic Profile Aggregation and STAndardisation. Journal of Open Source Software, 8(87), 5627. doi: <a href='https://doi.org/10.21105/joss.05627'>10.21105/joss.05627</a></li>" : "",
    ].join(' ').trim()

    def reference_text = [
        text_seq_qc,
        !params.skip_preprocessing ? text_preprocessing : "",
        text_mapping,
        text_mapstats,
        text_damage,
        params.run_sexdeterrmine ? text_sexdeterrmine : "",
        params.run_contaminationestimation_angsd || (params.run_genotyping && params.genotyping_tool == "angsd") ? text_angsd : "",
        params.run_genotyping ? text_genotyping : "",
        params.run_consensus && params.consensus_tool == "multivcfanalyzer" ? text_consensus : "",
        params.run_mtdnahaplogroup ? text_mtdnahaplogroup : "",
        text_metagenomics,
        "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047–3048. doi: <a href='https://doi.org/10.1093/bioinformatics/btw354'>10.1093/bioinformatics/btw354</a></li>",
    ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}

def grabUngzippedExtension(infile) {

    def split_name = infile.toString().tokenize('.')
    def output = split_name.reverse().first() == 'gz' ? split_name.reverse()[1,0].join('.') : split_name.reverse()[0]

    return '.' + output

}

/*
This function can be applied to the contents of a channel row-by-row with a .map operator.
It assumes that the first element of the channel row is a map of metadata. It will then create a new metadata map
that consists of the source_attributes of the original metadata map, but named after the corresponding target_attributes.
The new metadata map is then prepended to the channel row, becoming the new first element.
If the remove flag is set to true, then the original metadata map is removed from the channel row.

Example:
ch_my_channel=Channel.of( [ [id:'id', sample_id:'sample_id', single_end:true, reference:"hs37d5" ], "bam", "bai" ] )

ch_my_channel.map{ row -> addNewMetaFromAttributes(row, "id", "new_attribute", false) }
// This will create a new channel with the following rows:
[ [ new_attribute: 'id' ], [id:'id', sample_id:'sample_id', single_end:true, reference:"hs37d5" ], "bam", "bai" ]

ch_my_channel.map{ row -> addNewMetaFromAttributes(row, ["id", "single_end"], ["new_attribute", "endedness"] , true) }
// This will create a new channel with the following rows:
[ [ new_attribute: 'id' , endedness: true ], "bam", "bai" ]

*/
def addNewMetaFromAttributes( ArrayList row, Object source_attributes, Object target_attributes, boolean remove = false) {
    def meta = row[0]
    def meta2 = [:]

    // Read in target and source attributes and create a mapping between them
    // Option A: both attributes are Strings
    if ((source_attributes instanceof String) && (target_attributes instanceof String)) {
            meta2[target_attributes] = meta[source_attributes]

    } else if ((source_attributes instanceof List) && (target_attributes instanceof List)) {
        if (source_attributes.size() == target_attributes.size()) {
            (0..<source_attributes.size()).each { i ->
                // Option B: Both are lists of same size
                meta2[target_attributes[i]] = meta[source_attributes[i]]
            }
        } else {
            // Option C: Both lists, but uneven. Error.
            throw new IllegalArgumentException("Error: The target_attributes and source_attributes lists do not have the same size.")
        }
    } else {
        // Option D: Not both the same type or acceptable types. Error.
        throw new IllegalArgumentException("Error: target_attributes and source_attributes must be of same type (both Strings or both Lists).")
    }

    def new_row = [ meta2 ] + row

    // If replace is true, then remove the old meta
    if (remove && new_row.size() > 1) {
        new_row.remove(1)
    }

    return new_row
}
