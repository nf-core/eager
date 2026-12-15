process PRINT_CONTAMINATION_ANGSD {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/cc/cc4c80ef7e01b0f9b10fc0e1eedcdaa0f1b7afad37fe21330dc71f474fc5959e/data'
        : 'community.wave.seqera.io/library/python:3.8.3--b7387422bfbf7dac'}"

    input:
    path angsd_output

    output:
    path "nuclear_contamination.txt"     , emit: txt
    path "nuclear_contamination_mqc.json", emit: json
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //g'"), topic: versions, emit: versions_python

    when:
    params.run_contaminationestimation_angsd

    script:

    """
    print_x_contamination.py ${angsd_output.join(' ')}
    """
}
