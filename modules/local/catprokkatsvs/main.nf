process CATPROKKATSVS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/31/31d186b603ad50011809e5e68c0a87dbe846a499ee19d1f4d3e3fad9cd11cc7e/data'
        : 'community.wave.seqera.io/library/pigz_findutils_grep_sed:91837d39582429e5'}"

    input:
    tuple val(meta), path(tsvs, stageAs: 'tsvs/')

    output:
    tuple val(meta), path("${outfile}.gz"), emit: tsv
    tuple val("${task.process}"), val('pigz'), eval('pigz --version 2>&1 | sed "s/^pigz //"'), emit: versions_pigz, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    outfile = "${prefix}.prokka-annotations.tsv"
    """
    echo "orf\tftype\tlength\tgene\tec_number\tcog\tproduct" > ${outfile}

    find tsvs -name "*.tsv.gz" | xargs unpigz -c | grep -v '^locus_tag' | grep -v '\tgene\t' >> ${outfile}

    pigz ${outfile}
    """

    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    outfile = "${prefix}.prokka-annotations.tsv"
    """
    echo $args
    touch ${outfile}.gz
    """
}
