process PROKKAGFF2TSV {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/86/86e68068a032cb4bd245a3b8daf11537849ece48b536f45ce618e03de4b9a2b9/data'
        : 'community.wave.seqera.io/library/prokkagff2tsv:db0fd0ea1136a0a8'}"

    input:
    tuple val(meta), path(gff)

    output:
    tuple val(meta), path("${outfile}"), emit: tsv
    path "versions.yml"                , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    outfile = "${prefix}/${prefix}.prokka-annotations.tsv.gz"

    """
    #!/usr/bin/env Rscript

    library(data.table)
    library(dtplyr)
    library(dplyr)
    library(tidyr)
    library(readr)
    library(stringr)

    dir.create('${prefix}')

    fread(
        cmd = "zgrep -P '^[^#].*\\t' $gff",
        header = FALSE,
        col.names = c('contig', 'gene_caller', 'feature', 'start', 'end', 'a', 'strand', 'b', 'c')
    ) %>%
        separate_rows(c, sep = ';') %>%
        separate(c, c('k', 'v'), sep = '=') %>%
        pivot_wider(names_from = k, values_from = v) %>%
        select(-a, -b) %>%
        rename_all(str_to_lower) %>%
            mutate(
        db_xref   = if ("db_xref" %in% names(.)) db_xref else if ("dbxref" %in% names(.)) dbxref else NA_character_,
        gene      = if ("gene" %in% names(.)) gene else NA_character_,
        ec_number = if ("ec_number" %in% names(.)) ec_number else NA_character_
        ) %>%
        mutate(
            ec_number = if_else(
                is.na(ec_number) & str_detect(db_xref, 'EC:'),
                str_replace(db_xref, '.*EC:([0-9.-]+).*', '\\\\1'),
                ec_number
            )
        ) %>%
        transmute(
            locus_tag = id, ftype = feature, length = abs(start - end) + 1, gene, ec_number,
            cog = ifelse(str_detect(db_xref, 'COG'), str_replace(db_xref, '.*COG:(COG[0-9]+).*', '\\\\1'), NA),
            product
        ) %>%
        as.data.table() %>%
        write_tsv("${outfile}")

    writeLines(
        c(
            "\\"${task.process}\\":",
            paste0("    R: ", paste0(R.Version()[c("major","minor")], collapse = ".")),
            paste0("    data.table: ", packageVersion("data.table")),
            paste0("    dtplyr: "    , packageVersion("dtplyr")),
            paste0("    dplyr: "     , packageVersion("dplyr")),
            paste0("    tidyr: "     , packageVersion("tidyr")),
            paste0("    readr: "     , packageVersion("readr"))
        ),
        "versions.yml"
    )
    """
}
