process CHECK_DUPLICATES {
    label 'process_low'
    tag "${meta.id}"

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4f/4fdc2bcbefc96cf1fea9df8f0d1904528d7313c40ad71118c25606709c4b777a/data'
        : 'community.wave.seqera.io/library/grep_gzip_sed_coreutils:1581b91c4df98add'}"

    input:
    tuple val(meta), path(fnas, stageAs: 'contigs/*')

    output:
    stdout                        emit: duplicate_genomes
    path "${outfile}"           , emit: genomes_with_duplicates
    tuple val("${task.process}"), val('zgrep'), eval('zgrep --version | sed "s/.*/1.5/" | head -n 1'), emit: versions_zgrep, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix  = task.ext.prefix ?: meta.id
    outfile = "${prefix}.genomes_with_duplicates.txt"

    """
    zgrep -h '>' $fnas | sort | uniq -d > dupl_contig_names.txt
    zgrep -l -x -F -f dupl_contig_names.txt $fnas | sed 's:contigs/::' | sort -u > ${outfile} || touch ${outfile}
    cat ${outfile}
    """

    stub:
    """
    touch ${outfile}
    cat ${outfile}
    """
}
