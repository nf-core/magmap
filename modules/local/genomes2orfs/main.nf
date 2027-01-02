process GENOMES2ORFS {
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/4f/4fdc2bcbefc96cf1fea9df8f0d1904528d7313c40ad71118c25606709c4b777a/data'
        : 'community.wave.seqera.io/library/grep_gzip_sed_coreutils:1581b91c4df98add'}"

    input:
    tuple val(meta), path(gffs, stageAs: 'gffs/*')
    val features

    output:
    tuple val(meta), path(outfile), emit: genomes2orfs
    tuple val("${task.process}"), val('sed'), eval('sed --version 2>&1 | grep "^sed" | sed "s/^.* //"'), emit: versions_sed, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix  = task.ext.prefix ?: "${meta.id}"
    outfile = "${prefix}.genomes2orfs.tsv.gz"
    def counted = features.tokenize(',').join('|')

    """
    echo -e "accno\tgenome\torf" | gzip -c > ${outfile}

    for f in ${gffs}; do
        fn=\$(basename \$f .gff.gz)
        fn=\$(basename \$fn .gff)
        fn=\$(basename \$fn .gff3.gz)
        fn=\$(basename \$fn .gff3)
        ac=\$(echo \$fn | sed 's/\\(G.._[0-9.]\\+\\)_.*/\\1/')

        # A feature in several parts has one row per part with the same ID
        zcat -f "\$f" | grep -oP '(?<=[\\t;]ID=)[^;\\r]+' | LC_ALL=C sort -u | \
            sed "s/^/\$ac\\t\$fn\\t/" | gzip -c >> ${outfile}

        zcat -f "\$f" | { grep -P '^[^#][^\\t]*\\t[^\\t]*\\t(${counted})\\t' || true; } | \
            { grep -oP '(?<=[\\t;]ID=)[^;\\r]+' || true; } >> counted_ids.txt
    done

    # featureCounts merges features with the same ID, and each genome with that ID then gets the total
    zcat ${outfile} | sed 1d | cut -f3 | LC_ALL=C sort -T . | uniq -d > repeated_ids.txt
    LC_ALL=C sort -T . -u counted_ids.txt | LC_ALL=C comm -12 - repeated_ids.txt > shared_ids.txt
    if [ -s shared_ids.txt ]; then
        id=\$(head -n 1 shared_ids.txt)
        genomes=\$(zcat ${outfile} | grep -P "\\t\\Q\$id\\E\$" | cut -f2 | LC_ALL=C sort | paste -sd, -)
        echo "ERROR: \$(wc -l < shared_ids.txt) IDs of counted features are also used in another genome, for example '\$id' in \$genomes." >&2
        echo "Their read counts would be wrong. Remove genome_gff for these genomes in --genomeinfo, so that the pipeline annotates them, or make the IDs unique." >&2
        exit 1
    fi
    """

    stub:
    prefix  = task.ext.prefix ?: "${meta.id}"
    outfile = "${prefix}.genomes2orfs.tsv.gz"
    """
    echo "" | gzip -c > ${outfile}
    """
}
