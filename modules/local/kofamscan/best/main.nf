// Quote a value as a single-quoted SQL string literal.
def sqlq(v) {
    return "'" + v.toString().replace("'", "''") + "'"
}

process KOFAMSCAN_BEST {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/cd/cd7d0da2bb0f6330fddab5800d48a8247534d3e6de09f7837352f37531ddd6b6/data'
        : 'community.wave.seqera.io/library/duckdb-cli_gzip:a540b313d4430581'}"

    input:
    tuple val(meta), path(tsv)

    output:
    tuple val(meta), path("${prefix}.kofamscan_best.tsv.gz"), emit: tsv
    tuple val("${task.process}"), val('duckdb'), eval("duckdb -noheader -list -c 'SELECT substr(version(), 2)'"), topic: versions, emit: versions_duckdb

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def sql = """\
        SET threads=${task.cpus};
        SET memory_limit='${(task.memory.toMega() * 0.8) as long}MB';
        SET temp_directory='.';
        COPY (
            SELECT *
            FROM read_csv(${sqlq(tsv)}, delim='\\t', header=true, all_varchar=true)
            QUALIFY row_number() OVER (PARTITION BY orf ORDER BY above_threshold DESC, CAST(score AS DOUBLE) DESC, ko) = 1
            ORDER BY orf
        ) TO ${sqlq("${prefix}.kofamscan_best.tsv.gz")} (FORMAT csv, DELIMITER '\\t', HEADER);
"""
    // The quoted heredoc body is not expanded by the shell; its delimiter is the body's own hash.
    def tag = "SQL_${sql.md5()}"
    """
    duckdb <<'${tag}'
${sql}${tag}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "orf\tko\tthrshld\tscore\tevalue\tko_definition\tabove_threshold" | gzip -c > ${prefix}.kofamscan_best.tsv.gz
    """
}
