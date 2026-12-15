process HOST_REMOVAL {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::xopen=1.1.0 bioconda::pysam=0.16.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-adbddd275b72bafc166f5c77e6b1a8c3d200cfe7:2c601eb41a331051f5d90b147919a69ac4e17e19-0' :
        'quay.io/biocontainers/mulled-v2-adbddd275b72bafc166f5c77e6b1a8c3d200cfe7:2c601eb41a331051f5d90b147919a69ac4e17e19-0' }"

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
