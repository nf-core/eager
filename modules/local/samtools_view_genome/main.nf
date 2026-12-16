process SAMTOOLS_VIEW_GENOME {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c6/c64937e8a7560f7f2ac245c4919b5c8434788ec35ab296d7bdd0dfe76acbfdea/data'
        : 'community.wave.seqera.io/library/samtools:1.17--8162cdfe9657e51f'}"

    input:
    tuple val(meta), path(input), path(index)

    output:
    tuple val(meta), path("genome.txt"), emit: genome
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    samtools \\
        view \\
        --threads ${task.cpus-1} \\
        -H \\
        $input | grep '@SQ' | sed 's#@SQ\tSN:\\|LN:##g' > genome.txt
    """
}
