process COLLECT_ANNOTATORVERSIONS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/49/498237f352949de7db2cfa09e94c74cf163f384fdcfd9bada64f8894f5cdb72c/data'
        : 'community.wave.seqera.io/library/gzip_findutils_coreutils_grep_pruned:33522e12f75d26df'}"

    input:
    tuple val(meta), path(genomes) // accno, annotator ('prokka', 'bakta' or 'provided GFF') and source, tab separated, no header
    path(logs, stageAs: 'prokka/*') // <accno>.log.gz of the genomes annotated with Prokka
    path(gffs, stageAs: 'bakta/*') // <accno>.gff3.gz of the genomes annotated with Bakta

    output:
    tuple val(meta), path("${prefix}.annotator_versions.tsv.gz"), emit: tsv
    tuple val(meta), path("${prefix}.annotator_versions_mqc.tsv"), emit: multiqc
    tuple val("${task.process}"), val('gzip'), eval('gzip --version 2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # head closes the pipe early, which pipefail would turn into a failure
    first_lines() {
        { zcat "\$1" || true; } | head -n "\$2"
    }

    printf 'accno\\tannotator\\tversion\\tdatabase\\tsource\\n' > ${prefix}.annotator_versions.tsv

    while IFS=\$'\\t' read -r accno annotator source; do
        version=""
        database=""
        case "\$annotator" in
            prokka)
                version=\$(first_lines prokka/"\$accno".log.gz 1 | sed -n 's/.*This is prokka //p')
                ;;
            bakta)
                header=\$(first_lines bakta/"\$accno".gff3.gz 10)
                version=\$(sed -n 's/^# Software: v//p' <<< "\$header")
                database=\$(sed -n 's/^# Database: v//p' <<< "\$header")
                ;;
        esac
        printf '%s\\t%s\\t%s\\t%s\\t%s\\n' "\$accno" "\$annotator" "\${version:-unknown}" "\$database" "\$source"
    done < ${genomes} >> ${prefix}.annotator_versions.tsv

    cat <<-END_HEADER > ${prefix}.annotator_versions_mqc.tsv
    # id: 'annotator_versions'
    # section_name: 'Annotator versions'
    # description: 'Number of genomes per annotator and version, for Bakta also per database. Genomes that came with a GFF have no recorded tool. See summary_tables/${prefix}.annotator_versions.tsv.gz for the version of each genome.'
    # plot_type: 'table'
    END_HEADER

    printf 'annotation\\tn_genomes\\n' >> ${prefix}.annotator_versions_mqc.tsv
    awk -F'\\t' -v OFS='\\t' '
        NR > 1 {
            key = \$2 == "provided GFF" ? \$2 ", " \$3 : \$2 " " \$3
            if (\$4 != "") key = key " (db " \$4 ")"
            n[key]++
        }
        END { for (key in n) print key, n[key] }
    ' ${prefix}.annotator_versions.tsv | sort >> ${prefix}.annotator_versions_mqc.tsv

    gzip -n ${prefix}.annotator_versions.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo | gzip -n > ${prefix}.annotator_versions.tsv.gz
    touch ${prefix}.annotator_versions_mqc.tsv
    """
}
