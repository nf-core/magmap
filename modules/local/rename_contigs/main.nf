process RENAME_CONTIGS {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b3/b39b9e8ef673112e1fde8a773af4da24dd4db33bb1dd2a7fc6b3da08652d1ce3/data'
        : 'community.wave.seqera.io/library/seqkit_gzip_sed:d90d4f7f61c72a95'}"

    input:
    tuple val(meta), path(contigs)

    output:
    tuple val(meta), path("${prefix}.renamed.fna.gz"), emit: renamed_contigs
    tuple val("${task.process}"), val('seqkit'), eval('seqkit version | sed "s/seqkit v//" | sed "s/ Build.*//"'), emit: versions_seqkit, topic: versions

    script:
    prefix     = task.ext.prefix ?: meta.id
    def prefix_md5 = prefix.md5().substring(0,9)

    """
    seqkit replace -p "^" -r "${prefix_md5}_" $contigs | gzip -c > ${prefix}.renamed.fna.gz
    """

    stub:
    prefix = task.ext.prefix ?: meta.id
    """
    cat /dev/null | gzip -c > ${prefix}.renamed.fna.gz
    """
}
