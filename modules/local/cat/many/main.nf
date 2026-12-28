process CAT_MANY {
    tag "${meta.id}"
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b0/b0703134887d6a2003c6366ada8e3d375f5cbbe853784ea29efbea41a0bd1f51/data'
        : 'community.wave.seqera.io/library/cat_many:075cb3cd7aa5da36'}"

    input:
    val(meta)
    path(files2cat), stageAs: 'input/*'

    output:
    tuple val(meta), path("*.gz"), emit: concatenated_files
    tuple val("${task.process}"), val('pigz'), eval('pigz --version 2>&1 | sed "s/^pigz //"'), emit: versions_pigz, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def outfile = "${prefix}.gz"

    """
    echo "Concatenating files..."
    for file in ./input/*; do
        if [ -f "\$file" ]; then
            if [[ "\$file" == *.gz ]]; then
                zcat "\$file" | sed -e '\$a\\' >> temp_concatenated
            else
                sed -e '\$a\\' "\$file" >> temp_concatenated
            fi
        fi
    done

    echo "Compressing concatenated file..."
    pigz -c temp_concatenated > ${outfile}

    echo "Cleaning up..."
    rm temp_concatenated
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.gz
    """
}
