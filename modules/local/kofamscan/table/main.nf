process KOFAMSCAN_TABLE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/49/498237f352949de7db2cfa09e94c74cf163f384fdcfd9bada64f8894f5cdb72c/data'
        : 'community.wave.seqera.io/library/gzip_findutils_coreutils_grep_pruned:33522e12f75d26df'}"

    input:
    tuple val(meta), path(tsvs, stageAs: 'tsvs/')

    output:
    tuple val(meta), path("${prefix}.kofamscan.tsv.gz"), emit: tsv
    tuple val("${task.process}"), val('gzip'), eval('gzip --version 2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "orf\tko\tthrshld\tscore\tevalue\tko_definition\tabove_threshold" | gzip -c > ${prefix}.kofamscan.tsv.gz

    find tsvs -name "*.tsv.gz" -print0 \\
        | sort -z \\
        | xargs -0 zcat \\
        | { grep -av '^#' || true; } \\
        | awk -F'\\t' -v OFS='\\t' '{ gsub(/^"|"\$/, "", \$7); print \$2, \$3, \$4, \$5, \$6, \$7, (\$1 == "*" ? "true" : "false") }' \\
        | gzip -c >> ${prefix}.kofamscan.tsv.gz
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "orf\tko\tthrshld\tscore\tevalue\tko_definition\tabove_threshold" | gzip -c > ${prefix}.kofamscan.tsv.gz
    """
}
