process BUILD_INTERVALS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c1/c1819ccdfcaef475099e8c9c789698ba515311326887600c7465e375a00463fd/data'
        : 'community.wave.seqera.io/library/gawk:5.1.0--e2a485f195d5814e'}"

    input:
    tuple val(meta), path(index)

    output:
    tuple val(meta), path("*.bed")  , emit: bed
    tuple val("${task.process}"), val('gawk'), eval("awk -Wversion | sed '1!d; s/.*Awk //; s/,.*//'"), topic: versions, emit: versions_gawk

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix   = task.ext.prefix ?: "${meta.id}"

    """
    awk -v FS='\t' -v OFS='\t' '{ print \$1 }' ${index} > ${prefix}.bed
    """
}
