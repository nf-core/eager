process FILTER_BAM_FRAGMENT_LENGTH {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b8b63c83b0ef6fcd3248a54aebdd8cf4e65f604859f0101ffde660da4ebfe8a/data'
        : 'community.wave.seqera.io/library/pysam_python:b77a00b51f3817a6'}"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*filtered.bam"), emit: bam
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //g'"), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('pysam'), eval("python -c 'import pysam; print(pysam.__version__)'"), topic: versions, emit: versions_pysam

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    filter_bam_fragment_length.py \\
        -a \\
        $args \\
        -o ${prefix}_lengthonly \\
        $bam
    """

}
