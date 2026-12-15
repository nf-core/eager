# nf-core/eager: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/eager/usage](https://nf-co.re/eager/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

Eager is a workflow designed for reproducible, portable, and efficient ancient genome reconstruction.

It is a complete end-to-end pipeline that takes raw FASTQ files as input and produces a variety of outputs, including mapped BAM files, genotypes, quality control and aDNA authenticity metrics.
Given the inherent heterogeneity of ancient DNA data and their uses, eager is designed to be flexible and modular, allowing users to run only the steps they need for their specific analysis.
Although primarily designed for ancient DNA, it is possible to configure eager for use with modern DNA data as well.

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline.
Use this parameter to specify its location.
It has to be a comma- or tab-separated file (with the extension `.csv` or `.tsv`) with a header row, as shown in the examples below.
See [Full samplesheet](#full-samplesheet) for a description of all columns.

```bash
--input '<path to samplesheet file>'
```

### Multiple runs of the same sample

The `sample_id` identifiers have to be the same when you have re-sequenced the same sample more than once e.g. to increase sequencing depth.
Likewise, the `library_id` has to be the same for all sequencing runs of the same library.
Each row is preprocessed and mapped separately; the BAM files of all lanes of a library are then merged after mapping, and the BAM files of all libraries of a sample are merged after deduplication.

The combination of `library_id` and `lane` must be unique, so give each sequencing run of a library its own `lane` number (if a library was sequenced twice on lanes with the same number, e.g. on two different flow cells, simply number them `1` and `2`).
All libraries of the same sample must have the same `strandedness`.

Below is an example for the same sample sequenced across 3 lanes:

```csv title="samplesheet.csv"
sample_id,library_id,lane,colour_chemistry,pairment,strandedness,damage_treatment,r1,r2,bam,bam_reference_id
CONTROL_REP1,CONTROL_REP1_LIB1,1,4,paired,double,none,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz,,
CONTROL_REP1,CONTROL_REP1_LIB1,2,4,paired,double,none,AEG588A1_S1_L003_R1_001.fastq.gz,AEG588A1_S1_L003_R2_001.fastq.gz,,
CONTROL_REP1,CONTROL_REP1_LIB1,3,4,paired,double,none,AEG588A1_S1_L004_R1_001.fastq.gz,AEG588A1_S1_L004_R2_001.fastq.gz,,
```

### Supplying BAM input

It is possible to also supply BAM files as input to nf-core/eager.
To do so, you can specify the path to the BAM file in the `bam` column of the samplesheet, along with the corresponding `bam_reference_id` (e.g. `hs37d5`).
This can allow you to skip earlier steps of the pipeline (preprocessing and mapping) when desired - e.g. when re-processing public data.
You can also convert input BAM files back to FASTQ files to re-undergo preprocessing and mapping.
This may be desired when you want to standardise the mapping parameters between your own and previously published data.

The `bam_reference_id` must match the `reference_name` of a reference in the reference sheet (or, when a single FASTA is given with `--fasta`, the name of the FASTA file without its extension), so that the pipeline knows which reference the reads were mapped to.

You can also convert input BAM files back to FASTQ files with `--convert_inputbam`, so that they undergo preprocessing and mapping again.
This may be desired when you want to standardise the mapping parameters between your own and previously published data.
Be careful of biases that may come from re-processing: the BAM files may already be clipped, or may only contain the reads that mapped with other settings.

You will still need to fill the `pairment` column of the samplesheet for BAM files, and it must always be `single`: rows with a BAM file and `pairment` set to `paired` are rejected.
BAM files are therefore always treated as single-end data, also when they are converted back to FASTQ.

A library can be supplied as FASTQ and as BAM at the same time: give the FASTQ and BAM rows the same `sample_id` and `library_id` (and the same `strandedness` and `damage_treatment`), and different `lane` values. If the BAM files are not converted back to FASTQ, they are merged with the mapped FASTQ lanes of that library for the reference given in `bam_reference_id`, in the same way as lanes are merged, and the library is filtered, deduplicated and reported once. The read groups of input BAM files are kept as they are. Picard MarkDuplicates only compares reads of the same read group library, so duplicates between the reads from the FASTQ files and the reads of a BAM file are only removed if the read group of the BAM file has `LB:<library_id>`, as the reads mapped by the pipeline have. If it does not, use `--convert_inputbam` to map the reads of the BAM files again with the FASTQ files.

### Full samplesheet

The pipeline will detect whether a sample is single- or paired-end, sequenced using 2-colour or 4-colour chemistry, and/or damage-treated using the information provided in the samplesheet.
A valid samplesheet must contain the columns `sample_id`, `library_id`, `lane`, `colour_chemistry`, `pairment`, `strandedness`, and `damage_treatment`, as well as at least one of `r1` (+`r2`), `bam`, or `vcf` (see table below for descriptions).
If you are supplying BAM or VCF files, you must also provide the `bam_reference_id` or `vcf_reference_id` column respectively.
A table containing the descriptions of each column is provided below.
Any columns that are not provided in the samplesheet are assumed to be empty.
Beyond those columns, the samplesheet can have as many columns as you desire, which will be ignored by the pipeline.

A final samplesheet file consisting of both single- and paired-end data may look something like the one below.
This is for 6 samples, where the library of `TREATMENT_REP3` has been sequenced twice.

```csv title="samplesheet.csv"
sample_id,library_id,lane,colour_chemistry,pairment,strandedness,damage_treatment,r1,r2
CONTROL_REP1,CONTROL_REP1_LIB1,1,4,paired,double,none,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
CONTROL_REP2,CONTROL_REP2_LIB1,1,4,paired,double,none,AEG588A2_S2_L002_R1_001.fastq.gz,AEG588A2_S2_L002_R2_001.fastq.gz
CONTROL_REP3,CONTROL_REP3_LIB3,1,4,paired,double,none,AEG588A3_S3_L002_R1_001.fastq.gz,AEG588A3_S3_L002_R2_001.fastq.gz
TREATMENT_REP1,TREATMENT_REP1_LIB1,1,4,single,double,none,AEG588A4_S4_L003_R1_001.fastq.gz,
TREATMENT_REP2,TREATMENT_REP2_LIB1,1,4,single,double,none,AEG588A5_S5_L003_R1_001.fastq.gz,
TREATMENT_REP3,TREATMENT_REP3_LIB1,1,4,single,double,none,AEG588A6_S6_L003_R1_001.fastq.gz,
TREATMENT_REP3,TREATMENT_REP3_LIB1,2,4,single,double,none,AEG588A6_S6_L004_R1_001.fastq.gz,
```

| Column             | Description                                                                                                                                                                                                                                                              |
| ------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `sample_id`        | Custom sample name. This entry will be identical for multiple sequencing libraries/runs from the same sample. Must not contain spaces.                                                                                                                                   |
| `library_id`       | Custom library name. This entry will be identical for multiple sequencing runs from the same library. Must not contain spaces.                                                                                                                                           |
| `lane`             | The lane number (an integer) of the sequencing run the data belongs to. The combination of `library_id` and `lane` must be unique.                                                                                                                                       |
| `colour_chemistry` | The colour chemistry of the sequencer used in the production of the data: `2` for two-colour chemistry (e.g. Illumina NextSeq, NovaSeq), `4` for four-colour chemistry (e.g. Illumina HiSeq, MiSeq, or BGI). Used to decide whether poly-G tails are trimmed with fastp. |
| `pairment`         | Whether the reads are paired-end or single-end. Must be one of `paired` or `single`. Must be `single` for BAM and VCF input. `paired` requires `r2`, and `single` must not have `r2`.                                                                                    |
| `strandedness`     | The strandedness of the aDNA libraries. Unless the data was produced using single-stranded library preparation, this field should be set to `double`. Must be one of `double` or `single`. All libraries of a sample must have the same strandedness.                    |
| `damage_treatment` | The type of damage treatment (UDG treatment) applied to the libraries. Must be one of `none`, `half`, or `full`.                                                                                                                                                         |
| `r1`               | Full path to FastQ file for Illumina short reads 1. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz".                                                                                                                                               |
| `r2`               | Full path to FastQ file for Illumina short reads 2. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz". Requires `r1`.                                                                                                                                |
| `bam`              | Full path to BAM file, with the extension ".bam".                                                                                                                                                                                                                        |
| `bam_reference_id` | Name of the reference the BAM file was mapped to, which must match a reference name given to the pipeline. Required for (and only allowed with) BAM input files.                                                                                                         |
| `vcf`              | Full path to a gzipped VCF file (extension ".vcf.gz"). These VCF files are only used for consensus calling with MultiVCFAnalyzer, where they are analysed together with the VCF files produced by the pipeline.                                                          |
| `vcf_reference_id` | Name of the reference the VCF file was produced against, which must match a reference name given to the pipeline. Required for (and only allowed with) VCF input files.                                                                                                  |

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

## Reference input

nf-core/eager supports two methods of supplying reference FASTA files.
The first is a direct path to a single FASTA file with optional prebuilt indices (via `--fasta`, `--fasta_fai`, `--fasta_dict`, etc.), and the second is via a reference sheet.

Providing a reference sheet to `--fasta_sheet` allows users to align their input reads independently to _multiple_ reference genomes in the same run.
The reference sheet must be in the format of a comma- or tab-separated table, and the file extension must be `csv` or `tsv` respectively.

In addition to including the path to the FASTA, the reference sheet can also be used to specify paths to pre-built indices of each reference (namely, `.fai` from `samtools faidx`, `.dict` from `picard CreateSequenceDictionary`, and/or a directory pointing to a directory containing the indices for the given mapper - e.g. created with `bwa index`).
Additionally, many other reference-specific parameters can be supplied in the reference sheet, allowing users to provide a separate set of parameters for each reference genome.

Note that passing a reference sheet to the pipeline with `--fasta_sheet` will _override_ any corresponding directly-supplied reference-related parameters (e.g. `--fasta_fai`, `--fasta_dict`).

Any columns that are not provided in the reference sheet are assumed to be empty.
Beyond those columns, the reference sheet can have as many columns as you desire, which will be ignored by the pipeline.

An example of a reference sheet in `csv` format is as follows:

```txt
reference_name,fasta,fai,dict,mapper_index,circular_target,mitochondrion_header
Mammoth_MT_Krause,/<path>/<to>/data/Mammoth_MT_Krause.fasta,/<path>/<to>/data/Mammoth_MT_Krause.fasta.fai,/<path>/<to>/data/Mammoth_MT_Krause.dict,/<path>/<to>/data/,NC_007596.2,NC_007596.2
Human_MT,/<path>/<to>/data/Human_MT.fasta.gz,,,,,
```

Only the `reference_name`, and `fasta` columns are mandatory, whereas all other cells can be empty depending on your context.

| Header                                               | Required | Description                                                                                                                 |
| ---------------------------------------------------- | -------- | --------------------------------------------------------------------------------------------------------------------------- |
| reference_name                                       | Yes      | Name of the reference to be used in file names and nextflow console log.                                                    |
| fasta                                                | Yes      | Path to FASTA of reference. Can be optionally gzipped.                                                                      |
| fai                                                  | No       | Optional path to pre-build SAMtools `fai` index file corresponding to the FASTA.                                            |
| dict                                                 | No       | Optional path to pre-build picard `dict` index file corresponding to the FASTA.                                             |
| mapper_index                                         | No       | Optional path to _directory_ containing pre-build mapper index files corresponding to the FASTA.                            |
| circular_target                                      | No       | Optional string, and only required for CircularMapper, with name of entry in FASTA to extend (up to first space in header). |
| circularmapper_elongatedfasta                        | No       | Optional path to an already elongated FASTA file for CircularMapper.                                                        |
| circularmapper_elongatedindex                        | No       | Optional path to pre-build index of the elongated FASTA file for CircularMapper.                                            |
| mitochondrion_header                                 | No       | Optional string with the name of the mitochondrial entry in the FASTA, required for MTNucRatio and Haplogrep3.              |
| snpcapture_bed                                       | No       | Optional path to BED file with SNP capture positions, only required for QualiMap.                                           |
| pileupcaller_bedfile                                 | No       | Optional path to BED file with SNP capture positions for genotyping with pileupCaller. Requires `pileupcaller_snpfile`.     |
| pileupcaller_snpfile                                 | No       | Optional path to EIGENSTRAT SNP panel file (`.snp`) for genotyping with pileupCaller. Requires `pileupcaller_bedfile`.      |
| hapmap_file                                          | No       | Optional path to HapMap files for contamination estimation with ANGSD.                                                      |
| pmdtools_masked_fasta                                | No       | Optional path to masked FASTA files for PMDtools.                                                                           |
| pmdtools_bed_for_masking                             | No       | Optional path to SNP capture BED file to mask the reference for PMDtools.                                                   |
| sexdeterrmine_snp_bed                                | No       | Optional path to SNP capture bed files for genetic sex estimation with SexDetERRmine.                                       |
| bedtools_feature_file                                | No       | Optional path to feature file for coverage calculation with bedtools.                                                       |
| genotyping_reference_ploidy                          | No       | Optional integer to specify organism ploidy for genotyping with GATK or FreeBayes.                                          |
| genotyping_gatk_dbsnp                                | No       | Optional path to SNP annotation file for genotyping with GATK.                                                              |
| consensus_multivcfanalyzer_reference_gff_annotations | No       | Optional path to the reference genome annotations in '.gff' format.                                                         |
| consensus_multivcfanalyzer_reference_gff_exclude     | No       | Optional path to the positions to be excluded by MultiVCFAnalyzer, in '.bed' format.                                        |
| consensus_multivcfanalyzer_reference_snpeff_results  | No       | Optional path to existing SnpEff results ('.txt') for MultiVCFAnalyzer.                                                     |

The reference sheet and `--fasta` are mutually exclusive: supply exactly one of them.

Files for `fai`, `dict`, `mapper_index` will be generated by the pipeline for you if not specified.
Similarly, if `--mapping_tool 'circularmapper'` is specified, but `circularmapper_elongatedfasta` and/or `circularmapper_elongatedindex` are not specified, the pipeline will generate these for you.
In such cases, it is a good idea to then update your reference sheet with the paths to these files for future runs of the pipeline, so that they do not need to be generated again.

A real-world example could look as follows, where a user-supplied `.dict` file and `circular_target` and `mitochondrion_header` are not specified:

```txt
reference_name,fasta,fai,dict,mapper_index,circular_target,mitochondrion_header
tannerella_forsythia,/home/james/data/reference/tannerella_forstythia.fasta,/home/james/data/reference/tannerella_forstythia.fasta.fai,,/home/james/data/reference/,,
```

> ⚠️ The `mapper_index` directory must only contain the index files of the one reference: the mappers find the index by its file extension (e.g. `.amb` for BWA, `.rev.1.bt2` for Bowtie 2), not by its name. It is good practice to name the index files after the FASTA, as the pipeline itself does (e.g. `Mammoth_MT_Krause.amb` for `Mammoth_MT_Krause.fasta`).

## Preprocessing

### fastp: poly-G and poly-X trimming

Illumina sequencers with two-colour chemistry (e.g. NextSeq and NovaSeq) read 'no signal' as a G. When there is nothing left to sequence, as is common for the short molecules of ancient DNA, the read ends in a run of Gs that was never part of the molecule: a poly-G tail. These tails inflate the reported GC content and can cause problems during mapping. fastp can cut them off the 3' end of the reads, and can do the same for tails made of any other single base (poly-X, e.g. poly-A).

Three parameters control this. They are only used when preprocessing is done with fastp (`--preprocessing_tool fastp`, the default):

| Parameter                                     | Default   | What it does                                                                                                                                                                                                |
| --------------------------------------------- | --------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--preprocessing_fastp_polygtrimmode`         | `2colour` | Which libraries get poly-G tails trimmed: `none`, `2colour` or `all` (see the next table).                                                                                                                  |
| `--preprocessing_fastp_polygfilter_minlength` | `10`      | Minimum length of a poly-G tail for it to be trimmed. Always given to fastp as `--poly_g_min_len <value>`; it has no effect on libraries for which poly-G trimming is off.                                  |
| `--preprocessing_fastp_polyxfilter_minlength` | `0`       | Minimum length of a poly-X tail for it to be trimmed. `0` means no poly-X trimming. Any higher value adds `--trim_poly_x --poly_x_min_len <value>` for all libraries, regardless of their colour chemistry. |

The poly-G mode is combined with the `colour_chemistry` column of the samplesheet (`2` or `4`), and every fastp task gets exactly one of two fastp flags:

| `--preprocessing_fastp_polygtrimmode` | Libraries with `colour_chemistry` 2 | Libraries with `colour_chemistry` 4 |
| ------------------------------------- | ----------------------------------- | ----------------------------------- |
| `2colour` (default)                   | `--trim_poly_g`                     | `--disable_trim_poly_g`             |
| `all`                                 | `--trim_poly_g`                     | `--trim_poly_g`                     |
| `none`                                | `--disable_trim_poly_g`             | `--disable_trim_poly_g`             |

The pipeline always sets the flag itself and never leaves the decision to fastp. Without either flag, fastp guesses the chemistry from the start of the name of the first read only. fastp 1.4.0, the version used by the pipeline, takes read names starting with e.g. `@NB`, `@VH`, `@LH`, or simply `@A`, as two-colour data. This misses two-colour data with other read names, such as downloads from the SRA (`@SRR...`), and it also trims four-colour data whose read names happen to start with `@A` (e.g. the HiSeq reads of the pipeline's test data). The list of recognised names also differs between fastp versions (0.23.4 only knew `@NS`, `@NB`, `@NDX` and `@A0`). Make sure that the `colour_chemistry` column of your samplesheet is correct, as it is the only information used.

> ⚠️ Poly-X trimming removes a tail of any single base, including G. With `--preprocessing_fastp_polyxfilter_minlength` above 0, poly-G tails are therefore also removed from libraries that are excluded from poly-G trimming (4-colour libraries in `2colour` mode, all libraries in `none` mode).

If both are turned on, fastp trims the poly-G tail first and the poly-X tail after that. A read ending in a poly-A stretch followed by a poly-G tail loses both; a read ending in a poly-G stretch followed by a poly-A tail only loses the poly-A tail.

With `--preprocessing_tool adapterremoval` the three parameters are accepted but ignored, without a warning: AdapterRemoval has no poly-G or poly-X trimming, so these tails stay in the reads.

For example, to trim poly-G tails from all libraries whatever their colour chemistry, and poly-X tails of 12 or more bases (the fastp command lines then contain `--trim_poly_g --poly_g_min_len 10 --trim_poly_x --poly_x_min_len 12`):

```bash
nextflow run nf-core/eager -profile docker --input samplesheet.tsv --fasta reference.fasta --outdir ./results \
    --preprocessing_fastp_polygtrimmode all \
    --preprocessing_fastp_polyxfilter_minlength 12
```

To switch poly-G trimming off for all libraries (the fastp command lines then contain `--disable_trim_poly_g --poly_g_min_len 10`):

```bash
nextflow run nf-core/eager -profile docker --input samplesheet.tsv --fasta reference.fasta --outdir ./results \
    --preprocessing_fastp_polygtrimmode none
```

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/eager --input ./samplesheet.csv --outdir ./results --fasta ./reference.fasta -profile docker
```

This will launch the pipeline with the `docker` configuration profile.
See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Pipeline parameters must be given on the command line (`--<parameter>`) or with `-params-file`.
> Do **not** set them in a custom config file given with `-c <file>`, neither in a top-level `params {}` block nor in a `params {}` block inside a profile.
> This worked in nf-core/eager 2, but in nf-core/eager 3 such parameters are **silently ignored in parts of the pipeline**: the run finishes without an error and the parameter is shown as set in the run summary, but tool arguments and the selection of files to publish were already fixed before the custom config was read ([nextflow-io/nextflow#2662](https://github.com/nextflow-io/nextflow/issues/2662)).
>
> Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

For example, a custom config given with `-c` that contains

```groovy
params {
    preprocessing_savepreprocessedreads = true
    preprocessing_minlength             = 30
}
```

does not cause an error, but the preprocessed reads are not saved to the results directory and reads are still filtered with the default minimum length of 25.
The same settings in a params file work as expected:

```yaml title="params.yaml"
preprocessing_savepreprocessedreads: true
preprocessing_minlength: 30
```

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/eager -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
fasta: './reference.fasta'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version.
When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since.
To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/eager
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data.
This ensures that a specific version of the pipeline code and software are used when you run your pipeline.
If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/eager releases page](https://github.com/nf-core/eager/releases) and find the latest pipeline version - numeric only (eg. `3.0.0`).
Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 3.0.0`.
Of course, you can switch to another version by changing the number after the `-r` flag.

This version number, together with the version of all tools used within the pipeline, will be logged at the bottom of the MultiQC report.
This will help you know what you used when you look back in the future, and aids in reproducibility.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such parameter files (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Example analyses

The commands below are starting points for common types of analyses.
They only show the parameters that matter for each analysis; adjust the values to your data, and see the [parameters page](https://nf-co.re/eager/parameters) for all options.
Replace `<version>` with the [release](https://github.com/nf-core/eager/releases) you want to use, and `docker` with the profile for your system.

### Human population genetics on SNP capture data

Typical for ancient human DNA enriched for the 1240K SNP panel, with half-UDG treated libraries, mapped against the hs37d5 human reference:

```bash
nextflow run nf-core/eager -r <version> -profile docker \
    --input samplesheet.tsv \
    --outdir ./results \
    --fasta hs37d5.fa.gz \
    --snpcapture_bed 1240K.pos.list_hs37d5.0based.bed \
    --mapping_tool bwaaln \
    --run_bamfiltering \
    --bamfiltering_minreadlength 30 \
    --bamfiltering_mappingquality 25 \
    --run_damagemanipulation_bamutils \
    --damagemanipulation_bamutils_trim_double_stranded_half_udg_left 2 \
    --damagemanipulation_bamutils_trim_double_stranded_half_udg_right 2 \
    --run_genotyping \
    --genotyping_tool pileupcaller \
    --genotyping_source trimmed \
    --genotyping_pileupcaller_bedfile 1240K.pos.list_hs37d5.0based.bed \
    --genotyping_pileupcaller_snpfile 1240K.snp \
    --run_sexdeterrmine \
    --sexdeterrmine_bedfile 1240K.pos.list_hs37d5.0based.bed \
    --run_contaminationestimation_angsd \
    --run_mtnucratio
```

- `--snpcapture_bed` adds on-target coverage statistics of the SNP panel to the QualiMap results.
- The ends of the reads are trimmed with bamUtil to remove most damage-induced C to T changes, and these trimmed BAM files are genotyped (`--genotyping_source trimmed`).
  Set the number of bases to trim with the `--damagemanipulation_bamutils_trim_*` parameters of each library type in your samplesheet (e.g. `..._none_udg_...` for non-UDG libraries).
  For non-UDG libraries, you may prefer `--genotyping_pileupcaller_transitions_mode SkipTransitions` over trimming.
- The sex determination, nuclear contamination estimation (on the X chromosome, for males) and mitochondrial-to-nuclear ratio expect the chromosome names of hs37d5 (`X`, `Y`, `MT`); see `--contaminationestimation_angsd_chrom_name` and `--mitochondrion_header` for other references.

To also classify the mitochondrial haplogroups, genotype with a tool that produces VCF files instead, e.g. `--genotyping_tool ug --genotyping_source trimmed --run_mtdnahaplogroup`.

### Pathogen genome reconstruction

Mapping to one or more bacterial reference genomes, genotyping with GATK UnifiedGenotyper and building SNP alignments for phylogenetics with MultiVCFAnalyzer.
The references are supplied in a [reference sheet](#reference-input), which can also hold a BED or GFF file of genes of interest in the `bedtools_feature_file` column (e.g. virulence factors), for which coverage statistics are computed:

```bash
nextflow run nf-core/eager -r <version> -profile docker \
    --input samplesheet.tsv \
    --outdir ./results \
    --fasta_sheet reference_sheet.csv \
    --mapping_tool bwaaln \
    --mapping_bwaaln_n 0.1 \
    --run_bamfiltering \
    --bamfiltering_mappingquality 37 \
    --run_mapstats_bedtools \
    --run_genotyping \
    --genotyping_tool ug \
    --genotyping_source raw \
    --genotyping_gatk_ug_out_mode EMIT_ALL_SITES \
    --run_consensus \
    --consensus_tool multivcfanalyzer
```

- A stricter `--mapping_bwaaln_n` (here 0.1, default 0.01) and a high mapping quality threshold reduce the number of reads from related environmental bacteria that map to the reference.
- MultiVCFAnalyzer needs a call for every position of the reference to tell reference calls apart from positions without coverage, hence `EMIT_ALL_SITES`. It only supports VCF files of GATK UnifiedGenotyper with the default (diploid) ploidy, and uses the allele frequencies to call homozygous and heterozygous positions (see the `--consensus_multivcfanalyzer_*` parameters).
- VCF files of previously published genomes can be added to the SNP alignment with the `vcf` column of the samplesheet.

### Metagenomic screening

Screening the reads that did not map to the reference (e.g. the human genome) for pathogens with MALT, and authenticating the hits with HOPS (MaltExtract and its postprocessing):

```bash
nextflow run nf-core/eager -r <version> -profile docker \
    --input samplesheet.tsv \
    --outdir ./results \
    --fasta hs37d5.fa.gz \
    --run_metagenomics \
    --metagenomics_input unmapped \
    --run_metagenomics_complexityfilter \
    --metagenomics_complexityfilter_tool bbduk \
    --metagenomics_profiling_tool malt \
    --metagenomics_profiling_database /path/to/malt_database/ \
    --run_metagenomics_postprocessing \
    --metagenomics_maltextract_taxonlist taxa_of_interest.txt \
    --metagenomics_maltextract_ncbidir /path/to/HOPS/Resources/
```

- The complexity filter removes low-complexity reads, which often give false-positive hits.
- The database must have been built for the profiler you use: a MALT database cannot be used with Kraken2, and vice versa. Databases can be given as a directory or as a `.tar.gz` archive of a directory.
- For a quick overview of the taxonomic composition of the samples, use `--metagenomics_profiling_tool kraken2` (or `krakenuniq` or `metaphlan`) with a database for that tool; MaltExtract and its taxon list and NCBI files are then not needed.
- MALT cannot be combined with `--preprocessing_skippairmerging`.

### Re-processing published BAM files

To reprocess BAM files of previously published data with the same settings as your own data, list them in the `bam` column of the samplesheet, with `pairment` set to `single` and the name of the reference in `bam_reference_id`:

```csv title="samplesheet.csv"
sample_id,library_id,lane,colour_chemistry,pairment,strandedness,damage_treatment,r1,r2,bam,bam_reference_id
PUBLISHED1,PUBLISHED1_LIB1,1,4,single,double,half,,,/path/to/PUBLISHED1.bam,hs37d5
```

and add `--convert_inputbam`, so that the reads are converted back to FASTQ and go through preprocessing and mapping again.
Without `--convert_inputbam`, the BAM files enter the pipeline after mapping (and are only filtered, deduplicated, etc.).
The `bam_reference_id` must match the reference name (here, the FASTA `hs37d5.fa.gz` given with `--fasta`).

### Modern DNA

For modern (or very well preserved) DNA, ancient DNA specific steps can be turned off and settings for longer reads used:

```bash
nextflow run nf-core/eager -r <version> -profile docker \
    --input samplesheet.tsv \
    --outdir ./results \
    --fasta reference.fasta \
    --mapping_tool bwamem \
    --skip_damagecalculation \
    --run_genotyping \
    --genotyping_tool hc \
    --genotyping_source raw
```

GATK HaplotypeCaller (`hc`) performs local re-assembly and is the preferred genotyper for higher-coverage modern data, while BWA mem is better suited to longer reads than BWA aln.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile.
Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time.
For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on your `PATH`.
This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

Below is a list of profiles that are available across nf-core pipelines:

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
  - nf-core/eager also has further test profiles that each test a different part of the pipeline: `test_minimal`, `test_modern`, `test_microbial`, `test_shortdna`, `test_humanpopgen`, `test_long`, `test_merging` and `test_full` (a full-size test run on AWS)
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline.
Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously.
For input to be considered the same, not only the names must be identical but the files' contents as well.
For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`.
Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command).
See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests.
Each step in the pipeline has a default set of requirements for number of CPUs, memory and time.
For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original).
If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool.
By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects.
However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom tool arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository.
Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter.
You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs.
The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session.
The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~/.bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
