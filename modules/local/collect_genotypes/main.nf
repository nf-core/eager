process COLLECT_GENOTYPES {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/cc/cc4c80ef7e01b0f9b10fc0e1eedcdaa0f1b7afad37fe21330dc71f474fc5959e/data'
        : 'community.wave.seqera.io/library/python:3.8.3--b7387422bfbf7dac'}"

    input:
    tuple val(meta), path(geno), path(snp), path(ind)

    output:
    tuple val(meta), path("*.geno"), path("*.snp"), path("*.ind")  , emit: collected
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //g'"), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('collect_genotypes.py'), eval("collect_genotypes.py -v"), topic: versions, emit: versions_collectgenotypes

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix   = task.ext.prefix ?: "${meta.id}"
    // If there are multiple genotype datasets, then merge them, else just rename the output for consistency.
    if ( geno.toList().size() == 1 ) {
        """
            mv ${geno[0]} ${prefix}.geno
            mv ${snp[0]}  ${prefix}.snp
            mv ${ind[0]}  ${prefix}.ind
        """
    } else {
        """
            collect_genotypes.py \
                --genoFn1 ${geno[0]} \
                --snpFn1 ${snp[0]} \
                --indFn1 ${ind[0]} \
                --genoFn2 ${geno[1]} \
                --snpFn2 ${snp[1]} \
                --indFn2 ${ind[1]} \
                --output ${prefix}
        """
    }
}
