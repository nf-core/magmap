process GENOMES2ORFS {
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4f/4fdc2bcbefc96cf1fea9df8f0d1904528d7313c40ad71118c25606709c4b777a/data'
        : 'community.wave.seqera.io/library/grep_gzip_sed_coreutils:1581b91c4df98add'}"

    input:
    tuple val(meta), path(gffs, stageAs: 'gffs/*')

    output:
    tuple val(meta), path(outfile), emit: genomes2orfs
    tuple val("${task.process}"), val('sed'), eval('sed --version 2>&1 | grep "^sed" | sed "s/^.* //"'), emit: versions_sed, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix  = task.ext.prefix ?: "${meta.id}"
    outfile = "${prefix}.genomes2orfs.tsv.gz"

    """
    echo -e "accno\tgenome\torf" | gzip -c > ${outfile}

    for f in ${gffs}; do
        fn=\$(basename \$f .gff.gz)
        fn=\$(basename \$fn .gff)
        fn=\$(basename \$fn .gff3.gz)
        fn=\$(basename \$fn .gff3)
        ac=\$(echo \$fn | sed 's/\\(G.._[0-9.]\\+\\)_.*/\\1/')

        if [ -f "\$f" ] && [ "\${f##*.}" = "gz" ]; then
            zcat "\$f"
        else
            cat "\$f"
        fi | grep -oP '(?<=[\\t;]ID=)[^;\\r]+' | \
            sed "s/^/\$ac\\t\$fn\\t/" | gzip -c >> ${outfile}
    done
    """

    stub:
    prefix  = task.ext.prefix ?: "${meta.id}"
    outfile = "${prefix}.genomes2orfs.tsv.gz"
    """
    echo "" | gzip -c > ${outfile}
    """
}
