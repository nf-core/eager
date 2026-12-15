process HOST_REMOVAL {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/47/47c5e51ab114f31d2d8a1b1fe864c2d60bcf127288ba4e3ef054d941f134519b/data'
        : 'community.wave.seqera.io/library/pysam_python_xopen:74e0a8cd39828c65'}"

    input:
    tuple val(meta), path(bam), path(bai), val(meta_fastqs), path(fastqs) // [ meta_bam, bam, bai,  meta_fastqs, fastqs ]

    output:
    tuple val(meta), path("*.fq.gz"), emit: fastqs
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //g'"), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('pysam'), eval("python -c 'import pysam; print(pysam.__version__)'"), topic: versions, emit: versions_pysam
    tuple val("${task.process}"), val('xopen'), eval("python -c 'import xopen; print(xopen.__version__)'"), topic: versions, emit: versions_xopen

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}_${meta.reference}"
    def fastqs_input = [fastqs].flatten().sort().size() > 1 ? "${fastqs[0]} -rev ${fastqs[1]}" : "${fastqs[0]}"
    def output_r2 = [fastqs].flatten().sort().size() > 1 ? "-or ${prefix}_hostremoved.r2.fq.gz" : ''

    """
    extract_map_reads.py \\
        $args \\
        $output_r2 \\
        -of ${prefix}_hostremoved.r1.fq.gz \\
        -t $task.cpus \\
        $bam \\
        $fastqs_input
    """

}
