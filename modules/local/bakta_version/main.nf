process BAKTA_VERSION {
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // Keep environment.yml identical to modules/nf-core/bakta/bakta, so that the reported version is the one that ran.
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/31/31b96cec758592ad5917757b52a68e0405454cfa1fce13fbac323580a0d77763/data'
        : 'community.wave.seqera.io/library/bakta_diamond:f9ccf7b708a6e453'}"

    output:
    tuple val("${task.process}"), val('bakta'), eval("HOME=\$PWD bakta --version 2>&1 | sed -n 's/^bakta //p'"), emit: versions_bakta, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    """

    stub:
    """
    """
}
