# nf-core/magmap: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.5.0 - [yyyy-mm-dd]

### `Added`

- [#353](https://github.com/nf-core/magmap/pull/353), [#354](https://github.com/nf-core/magmap/pull/354) - With `--save_unaligned`, the reads without a hit in the selected genomes are saved to `bbmap/unaligned/`, and a samplesheet and a params file for nf-core/taxprofiler are written to `downstream_samplesheets/`. Closes [#278](https://github.com/nf-core/magmap/issues/278) (by @erikrikarddaniel, reviewed by @vagkaratzas and @atrigila)
- [#350](https://github.com/nf-core/magmap/pull/350) - With `--run_annotator_version_scan`, the Prokka or Bakta version behind the annotation of each genome used in the run, reused or new, is written to `summary_tables/magmap.annotator_versions.tsv.gz`, and MultiQC shows the number of genomes per version. Closes [#346](https://github.com/nf-core/magmap/issues/346) (by @erikrikarddaniel, reviewed by @atrigila)
- [#349](https://github.com/nf-core/magmap/pull/349) - The mapping rate of each sample is printed to the log, for example `[BBMap] sample1: 26.3716% mapped`, as soon as its alignment finishes, so that a long run can be watched while it is going. Closes [#339](https://github.com/nf-core/magmap/issues/339) (by @erikrikarddaniel, reviewed by @vagkaratzas)
- [#345](https://github.com/nf-core/magmap/pull/345) - A two-run mode for caches on another machine. A run with `--stop_after_selection` selects the genomes, writes `selection/cache_manifest.tsv` with the genome files, the Prokka and Bakta directories and the KofamScan result files the run needs, and stops before it downloads or annotates anything. `bin/magmap_sync_cache.sh` copies those entries with rsync, from either machine, and the same command without the option and with `-resume` continues. Closes [#342](https://github.com/nf-core/magmap/issues/342) (by @erikrikarddaniel, reviewed by @vagkaratzas)
- [#335](https://github.com/nf-core/magmap/pull/335) - `summary_tables/magmap.overall_stats.tsv.gz` has a column `n_kofamscan` with the summed read counts of CDSs with a KofamScan hit above the KO threshold, per sample, unless `--skip_kofamscan` is used or `CDS` is not in `--features` (by @erikrikarddaniel, reviewed by @leapicard)
- [#331](https://github.com/nf-core/magmap/pull/331) - Remote genomes selected by Sourmash that are missing from the NCBI assembly summaries, lack an `ftp_path` there or fail to download are now reported with a warning and in `sourmash/missing_accessions.tsv`. Before, they were left out of the run without notice. Closes [#263](https://github.com/nf-core/magmap/issues/263) (by @erikrikarddaniel, reviewed by @IceGreb).

### `Changed`

- [#357](https://github.com/nf-core/magmap/pull/357) - Correct the usage and output documentation and parameter help texts, and add a note on the memory BBMap needs (by @erikrikarddaniel)
- [#355](https://github.com/nf-core/magmap/pull/355) - The metro map shows the current pipeline, among other things the `gffread` step with its protein FASTA and Bakta, and has a dark version for dark mode. The files are renamed to `docs/images/nf-core-magmap_metro_map_{light,dark}.svg`, and the PNG is removed. Closes [#269](https://github.com/nf-core/magmap/issues/269) (by @erikrikarddaniel, reviewed by @mazzalab)
- [#344](https://github.com/nf-core/magmap/pull/344) - `KOFAMSCAN_BEST` and `KOFAMSCAN_TABLE` run in Wave containers with conda lock files. `KOFAMSCAN_TABLE` used a plain `gzip` BioContainers image, and its `environment.yml` now declares every command the script calls (`find`, `sort`, `xargs`, `zcat`, `grep` and `awk`); it now reports gzip 1.13, not 1.11. `KOFAMSCAN_BEST` gets `gzip` in its environment for its stub. Part of [#325](https://github.com/nf-core/magmap/issues/325) (by @erikrikarddaniel, reviewed by @vagkaratzas)
- [#343](https://github.com/nf-core/magmap/pull/343) - `BAKTA_VERSION` and `PROKKA_VERSION` have conda lock files. `PROKKA_VERSION` keeps sharing the `PROKKA` image. `BAKTA_VERSION` moves to a new Wave image of the same environment, and now reads only the `bakta` line of `bakta --version`, because the new image prints a Python `SyntaxWarning` to stderr. Part of [#325](https://github.com/nf-core/magmap/issues/325) (by @erikrikarddaniel, reviewed by @vagkaratzas)
- [#341](https://github.com/nf-core/magmap/pull/341) - `GENOMES2ORFS` runs in a Wave container built from its `environment.yml`, with conda lock files, and the environment now declares every command the script calls (`grep`, `gzip`, `sed` and `basename`). Before, it used a plain `ubuntu` image and the environment held only `sed`. Part of [#325](https://github.com/nf-core/magmap/issues/325) (by @erikrikarddaniel, reviewed by @jfy133)
- [#340](https://github.com/nf-core/magmap/pull/340) - `TIDYVERSE_JOINHMMRANKACCNO`, `TIDYVERSE_SELECTANNOTATOR`, `TIDYVERSE_JOINMETADATA`, `TIDYVERSE_SELECTGENOMESPECIES`, `COLLECT_GENOMESELECTION` and `COLLECT_UNASSIGNEDCOUNTS` run in Wave containers built from their own `environment.yml`, with conda lock files. Before, five of them shared one image, and none had lock files. Part of [#325](https://github.com/nf-core/magmap/issues/325) (by @erikrikarddaniel, reviewed by @atrigila)
- [#337](https://github.com/nf-core/magmap/pull/337) - `CAT_MANY`, `CATPROKKATSVS`, `CHECK_DUPLICATES`, `PROKKAGFF2TSV` and `RENAME_CONTIGS` run in Wave containers with conda lock files, and their `environment.yml` now declares every command the script calls (`zgrep`, `sed`, `find`, `zcat` and others). Before, they used BioContainers images (`CHECK_DUPLICATES` a plain `ubuntu` one), or, for `PROKKAGFF2TSV`, an unlocked Wave image. `CHECK_DUPLICATES` now reports the installed `zgrep` version (1.13), not a fixed 1.5. `RENAME_CONTIGS` still fails with `-profile arm64`, because seqkit 2.3.1 has no aarch64 build. Part of [#325](https://github.com/nf-core/magmap/issues/325) (by @erikrikarddaniel, reviewed by @kroy3)
- [#330](https://github.com/nf-core/magmap/pull/330) - Memory use for `summary_tables/magmap.overall_stats.tsv.gz` no longer grows with the size of the counts table (by @erikrikarddaniel, reviewed by @vagkaratzas)
- [#329](https://github.com/nf-core/magmap/pull/329) - MultiQC now shows the FastQC results of the trimmed reads in a section "FastQC (trimmed)", beside the raw reads in "FastQC (raw)". Before, the report held only the raw reads. Closes [#320](https://github.com/nf-core/magmap/issues/320) (by @erikrikarddaniel, reviewed by @pinin4fjords).

### `Fixed`

- [#362](https://github.com/nf-core/magmap/pull/362) - Read counts from gff files where an `ID` occurs more than once, as in those that NCBI distributes, are no longer multiplied. A CDS in several parts is counted once, and the run stops if the `ID` of a counted feature is also used in another genome (by @erikrikarddaniel, reviewed by @vagkaratzas)
- [#356](https://github.com/nf-core/magmap/pull/356) - Document that reused annotations can come from different versions of Prokka or Bakta, and that the software versions in the MultiQC report are those of the current run. Closes [#229](https://github.com/nf-core/magmap/issues/229) (by @lucian-garz, reviewed by @erikrikarddaniel)
- [#352](https://github.com/nf-core/magmap/pull/352) - With `--species_preference completeness` or `gtdb`, `TIDYVERSE_SELECTGENOMESPECIES` no longer fails when the `--checkm_metadata` collection is empty. Closes [#348](https://github.com/nf-core/magmap/issues/348) (by @shaaravraghu, reviewed by @erikrikarddaniel).
- [#347](https://github.com/nf-core/magmap/pull/347) - Two genomes that share a contig name are now found even if the rest of the header differs, as when an assembler appends `flag=... len=...`. Before, only identical header lines counted, and such a duplicate reached the BBMap index. Concatenated files that lack a final newline no longer lose their line break: the last line of one file was joined to the first line of the next. Closes [#338](https://github.com/nf-core/magmap/issues/338) (by @erikrikarddaniel, reviewed by @vagkaratzas)
- [#333](https://github.com/nf-core/magmap/pull/333) - Only genomes that share a whole contig name are renamed and annotated again. Before, a genome was also picked if one of its contig names merely contained a duplicated one, e.g. `contig_10` when two other genomes had `contig_1`, and its gff file was ignored. (by @erikrikarddaniel, reviewed by @IceGreb)
- [#333](https://github.com/nf-core/magmap/pull/333) - `summary_tables/magmap.genomes2orfs.tsv.gz` lists feature identifiers as written in the gff files. Before, the `gene` rows of Prokka gff files appeared with truncated identifiers ending in `_`, and identifiers with lowercase letters, dots or hyphens were truncated or left out, together with their counts. (by @erikrikarddaniel, reviewed by @IceGreb)
- [#333](https://github.com/nf-core/magmap/pull/333) - The first feature of a gff file is no longer missing from `summary_tables/magmap.prokka-annotations.tsv.gz` when it was mistaken for a header line. (by @erikrikarddaniel, reviewed by @IceGreb)
- [#330](https://github.com/nf-core/magmap/pull/330) - With `--featurecounts_fraction`, the read count per feature type in `summary_tables/magmap.overall_stats.tsv.gz` is the sum of the fractional counts, instead of `NA` (by @erikrikarddaniel, reviewed by @vagkaratzas)
- [#328](https://github.com/nf-core/magmap/pull/328) - A custom `--gtdb_metadata` table now loses only GTDB's `RS_` or `GB_` prefix from its accessions, not any two leading characters followed by `_`, so e.g. `my_bin1` matches the `accno` in `--genomeinfo`. A table that relied on another two-character prefix being removed must now include it in `accno`. Closes [#314](https://github.com/nf-core/magmap/issues/314) (by @erikrikarddaniel, reviewed by @IceGreb).

### `Dependencies`

| Tool      | Previous version | New version      |
| --------- | ---------------- | ---------------- |
| findutils | -                | 4.10.0           |
| gzip      | 1.11, 1.13, 1.14 | 1.13, 1.14, 1.15 |
| htslib    | 1.24             | 1.24, 1.25       |
| samtools  | 1.24             | 1.24, 1.25       |
| sed       | 4.8, 4.9         | 4.8, 4.9, 4.10   |

### `Deprecated`

- [#329](https://github.com/nf-core/magmap/pull/329) - `--skip_qc` is deprecated in favour of `--skip_fastqc`, which has the same effect. `--skip_qc` is removed in 2.0. Closes [#319](https://github.com/nf-core/magmap/issues/319) (by @erikrikarddaniel, reviewed by @pinin4fjords).

## v1.4.0 - [2026-12-16]

### `Added`

- [#300](https://github.com/nf-core/magmap/pull/300) - Annotate the proteins of each genome with KofamScan, one genome at a time with the result stored in `--kofamscan_store_dir`, write all hits to `summary_tables/magmap.kofamscan.tsv.gz` and the best hit of each protein, preferring hits above the KO's threshold, to `summary_tables/magmap.kofamscan_best.tsv.gz`. The column `above_threshold` marks the hits that reach the threshold. Skip it with `--skip_kofamscan`, part of [#164](https://github.com/nf-core/magmap/issues/164) (by @erikrikarddaniel, reviewed by @piplus2).
- [#279](https://github.com/nf-core/magmap/pull/279) - Search the proteins of the selected genomes with HMM profiles given with `--hmmdir` or `--hmmfiles`, writing ranked hits with genome accessions to `summary_tables/magmap.hmmrank.tsv.gz`, closes [#34](https://github.com/nf-core/magmap/issues/34) (by @danilodileo, reviewed by @erikrikarddaniel).

### `Changed`

- [#304](https://github.com/nf-core/magmap/pull/304) - With `--genomeset_mode sample`, build the BBMap index inside the alignment task of each sample instead of in a separate task, which saves a wait in the queue per sample and the write and read of the index on the shared file system. `--bbmap_save_index` has no effect in this mode. Closes [#282](https://github.com/nf-core/magmap/issues/282) (by @erikrikarddaniel, reviewed by @Joon-Klaps).
- [#296](https://github.com/nf-core/magmap/pull/296) - Template updated to nf-core/tools 4.2.2 (by @erikrikarddaniel, reviewed by @mashehu)
- [#286](https://github.com/nf-core/magmap/pull/286) - Update nf-core modules and subworkflows: FastQC 0.13.0, and new container builds for the hmmer, seqtk, sourmash and samtools modules (by @danilodileo, reviewed by @mashehu).
- [#281](https://github.com/nf-core/magmap/pull/281) - Remove two redundant `.first()` calls that made Nextflow warn (by @erikrikarddaniel, reviewed by @piplus2).

### `Fixed`

- [#321](https://github.com/nf-core/magmap/pull/321) - Correct the README: MultiQC includes the QC of the raw reads, not of the trimmed reads (by @erikrikarddaniel, reviewed by @vagkaratzas).
- [#317](https://github.com/nf-core/magmap/pull/317) - `--clip_r1`, `--clip_r2`, `--three_prime_clip_r1` and `--three_prime_clip_r2` are now passed to Trim Galore!, and `--save_trimmed` saves the trimmed reads in `trimgalore/`. Before, they were accepted but had no effect. `--trim_reads` no longer fails when given on the command line. Closes [#312](https://github.com/nf-core/magmap/issues/312) (by @erikrikarddaniel, reviewed by @FelixKrueger).
- [#316](https://github.com/nf-core/magmap/pull/316) - `--skip_fastqc` and `--skip_qc` now skip FastQC on both the raw and the trimmed reads. Before, the raw reads were always checked, and twice when FastQC was not skipped. Closes [#313](https://github.com/nf-core/magmap/issues/313) (by @erikrikarddaniel, reviewed by @IceGreb).
- [#315](https://github.com/nf-core/magmap/pull/315) - Correct the usage and output documentation, parameter help texts, an error message and the tool citations (by @erikrikarddaniel, reviewed by @mashehu)
- [#311](https://github.com/nf-core/magmap/pull/311) - With `--species_preference completeness` or `gtdb`, keep genomes whose species is unknown, e.g. because they are missing from the metadata files, instead of dropping them without a message. Also ignore FASTA extensions in the `--gtdbtk_metadata` and `--checkm_metadata` identifiers when comparing species (by @erikrikarddaniel, reviewed by @mashehu).
- [#310](https://github.com/nf-core/magmap/pull/310) - Give `BBMAP_INDEX` and `BBMAP_ALIGN` 12 cpus, 200 GB and 16 h. Their `label = "process_high_memory"` in `conf/modules.config` never took effect, so they got 72 GB and 36 GB, below the 154 GB and 115 GB peaks measured on a run with 64 samples. With `--genomeset_mode sample` the alignment task also builds the index. Closes [#309](https://github.com/nf-core/magmap/issues/309) (by @erikrikarddaniel, reviewed by @FelixKrueger).
- [#308](https://github.com/nf-core/magmap/pull/308) - Give `CUSTOM_COLLECTFEATURECOUNTS` 6 cpus, 36 GB and 8 h, the resources of `process_medium`, instead of the 2 cpus, 12 GB and 4 h of `process_low`. On a run with 109M ORFs the CDS step needs 28.9 GB and was killed at 12 GB and again at 24 GB. Closes [#307](https://github.com/nf-core/magmap/issues/307) (by @erikrikarddaniel, reviewed by @nictru).
- [#306](https://github.com/nf-core/magmap/pull/306) - Run `DUCKDB_JOINFEATURECOUNTSACCNO` with the `process_medium` label instead of `process_single`. With 6 GB the join of the CDS counts ran out of memory on a run with 109M ORFs, where it needs 9.3 GB, and DuckDB's own memory limit makes the task exit without a retry. Closes [#303](https://github.com/nf-core/magmap/issues/303) (by @erikrikarddaniel, reviewed by @piplus2).
- [#294](https://github.com/nf-core/magmap/pull/294) - Stop passing a genome fasta to the samtools sort and stats steps. With `--genomeset_mode sample` each BAM could get another sample's fasta, which changed on every resume and made `SAMTOOLS_STATS` rerun. The first resume after this change reruns the samtools steps and what depends on them. Closes [#293](https://github.com/nf-core/magmap/issues/293) (by @erikrikarddaniel, reviewed by @eduard-watchmaker).
- [#292](https://github.com/nf-core/magmap/pull/292) - Read `NA` as missing when converting summary tables to Parquet with `--save_parquet`. An `NA` after the first 20480 rows of a numeric column made the conversion fail, and an earlier one made the column text (by @erikrikarddaniel, reviewed by @prototaxites).
- [#291](https://github.com/nf-core/magmap/pull/291) - Launch the AWS tests with `seqeralabs/action-seqera-launch` and the v2 syntax parser, and stop uploading the debug log as an artifact (by @erikrikarddaniel, reviewed by @piplus2).

### `Dependencies`

| Tool      | Previous version | New version |
| --------- | ---------------- | ----------- |
| awscli    | -                | 2.36.42     |
| fastqc    | 0.12.1           | 0.13.0      |
| hmmer     | -                | 3.4         |
| kofamscan | -                | 1.3.0       |
| nf-schema | 2.7.2            | 2.7.3       |
| nft-utils | 1.2.0            | 1.2.1       |
| seqtk     | -                | 1.4         |

### `Deprecated`

## v1.3.1 - [2026-10-22]

### `Added`

### `Changed`

- [#284](https://github.com/nf-core/magmap/pull/284) - Split and join the feature counts of each sample in DuckDB instead of R, which keeps memory use bounded on large genome collections and stops these steps from running out of memory, closes [#283](https://github.com/nf-core/magmap/issues/283) (by @erikrikarddaniel, reviewed by @danilodileo).
- [#284](https://github.com/nf-core/magmap/pull/284) - Update `custom/collectfeaturecounts` and `custom/collectstats`, which now handle one input file at a time, so memory use no longer grows with the number of samples, and `CUSTOM_COLLECTFEATURECOUNTS` runs with the `process_low` label instead of `process_high` (by @erikrikarddaniel, reviewed by @piplus2).

### `Fixed`

- [#287](https://github.com/nf-core/magmap/pull/287) - Boolean and numeric parameters are typed in `main.nf`, so a value given on the command line such as `--skip_fastqc false` is accepted and a wrong one is rejected at launch, and a parameter the pipeline does not define is now an error instead of a warning (by @erikrikarddaniel).
- [#277](https://github.com/nf-core/magmap/pull/277) - Accept Apptainer as well as Singularity when local modules choose their container, closes [#265](https://github.com/nf-core/magmap/issues/265) (by @danilodileo, reviewed by @erikrikarddaniel).

### `Dependencies`

### `Deprecated`

## v1.3.0 - [2026-10-08]

### `Added`

- [#257](https://github.com/nf-core/magmap/pull/257) - Add `proteins/magmap.proteins.faa.gz`, a protein FASTA of all selected genomes, translating CDSs with gffread for genomes that come with a gff file, closes [#236](https://github.com/nf-core/magmap/issues/236) (by @erikrikarddaniel, reviewed by @LouisLeNezet).
- [#251](https://github.com/nf-core/magmap/pull/251) - Add `Unassigned_NoFeatures`/`Unassigned_Ambiguity` columns to `overall_stats.tsv.gz`, closes [#220](https://github.com/nf-core/magmap/issues/220) (by @erikrikarddaniel, reviewed by @nschan).

### `Changed`

- [#267](https://github.com/nf-core/magmap/pull/267) - Update nf-core modules and subworkflows (by @erikrikarddaniel, reviewed by @vagkaratzas).
- [#267](https://github.com/nf-core/magmap/pull/267) - Trim Galore! now runs with the default `process_medium` resources instead of 1 GB of memory, which could get it killed for running out of memory on real data (by @erikrikarddaniel, reviewed by @vagkaratzas).
- [#264](https://github.com/nf-core/magmap/pull/264) - Link between the pipeline's own docs pages with relative links, so readers stay on the docs version they are browsing, closes [#249](https://github.com/nf-core/magmap/issues/249) (by @erikrikarddaniel).
- [#262](https://github.com/nf-core/magmap/pull/262) - Filter the NCBI assembly summaries (`--remote_genome_sources`) down to the selected remote genomes in a process, instead of parsing them all in the Nextflow head process, closes [#258](https://github.com/nf-core/magmap/issues/258) (by @erikrikarddaniel, reviewed by @vagkaratzas).
- [#259](https://github.com/nf-core/magmap/pull/259) - Only download and parse the NCBI assembly summaries (`--remote_genome_sources`) when `--indexes` is given; they were read on every run, adding minutes to runs that never fetch remote genomes (by @erikrikarddaniel).
- [#251](https://github.com/nf-core/magmap/pull/251) - Run FeatureCounts once per sample across all requested feature types together instead of once per (sample, feature type). A read overlapping features of different types is now counted as `Unassigned_Ambiguity` rather than for each type, so counts for smaller feature types, e.g. tRNA, can be lower than in earlier versions. The per-sample files in `featurecounts/` are now named `<SAMPLE>.featureCounts.tsv` and hold all feature types, instead of one `<SAMPLE>.<FEATURE>.featureCounts.tsv` per feature type (by @erikrikarddaniel, reviewed by @nschan).
- [#250](https://github.com/nf-core/magmap/pull/250) - Reduce the `sourmash_genome_selection`/`species_preference` nf-test data from 7 to 3 archaeal species, cutting per-scenario Prokka annotation load and CI runtime, closes [#246](https://github.com/nf-core/magmap/issues/246) (by @erikrikarddaniel).
- [#248](https://github.com/nf-core/magmap/pull/248) - Replace the local `COLLECT_FEATURECOUNTS` module with the shared `nf-core/modules` component `custom/collectfeaturecounts` ([#237](https://github.com/nf-core/magmap/issues/237), by @erikrikarddaniel).
- [#243](https://github.com/nf-core/magmap/pull/243) - Document why BBMap, rather than e.g. Bowtie2, is used for read mapping in `docs/usage.md` (by @erikrikarddaniel).
- [#242](https://github.com/nf-core/magmap/pull/242) - Replace the local `COLLECT_STATS` module with the shared `nf-core/modules` component `custom/collectstats` ([#237](https://github.com/nf-core/magmap/issues/237), by @erikrikarddaniel, reviewed by @danilodileo).
- [#238](https://github.com/nf-core/magmap/pull/238) - Split the genome-accession join out of `COLLECT_FEATURECOUNTS` into a new local module, `TIDYVERSE_JOINFEATURECOUNTSACCNO`, in preparation for sharing feature-count aggregation logic with other pipelines ([#237](https://github.com/nf-core/magmap/issues/237), by @erikrikarddaniel).

### `Fixed`

- [#273](https://github.com/nf-core/magmap/pull/273) - Pin `nf-schema@2.7.2` in the AWS full-size test launch config, whose own `plugins` block replaced the pipeline's and let `nf-schema` 3.0.0 load, which broke `paramsSummaryLog` (by @erikrikarddaniel).
- [#261](https://github.com/nf-core/magmap/pull/261) - Reject `--genomeinfo` accessions ending in a FASTA extension, which made Prokka fail, closes [#260](https://github.com/nf-core/magmap/issues/260) (by @erikrikarddaniel, reviewed by @vagkaratzas).
- [#261](https://github.com/nf-core/magmap/pull/261) - Ignore FASTA extensions in `--gtdbtk_metadata` and `--checkm_metadata` identifiers, so e.g. `bin_1.fa` matches `bin_1`, and warn at startup about `--genomeinfo` genomes missing from them (by @erikrikarddaniel, reviewed by @vagkaratzas).
- [#261](https://github.com/nf-core/magmap/pull/261) - `--genomeinfo` FASTA file names must now end in `.fa`, `.fna` or `.fasta`, optionally followed by `.gz`; a broken pattern let names like `genome.fa.bak` through (by @erikrikarddaniel, reviewed by @vagkaratzas).
- [#256](https://github.com/nf-core/magmap/pull/256) - Populate the MultiQC report's methods-description tool citations/bibliography, which had always rendered blank, closes [#231](https://github.com/nf-core/magmap/issues/231) (by @erikrikarddaniel).
- [#255](https://github.com/nf-core/magmap/pull/255) - Fix flaky pipeline-level nf-test snapshots caused by non-deterministic software-versions key order, closes [#253](https://github.com/nf-core/magmap/issues/253) (by @erikrikarddaniel).
- [#245](https://github.com/nf-core/magmap/pull/245) - Stop the pipeline crashing on any run when NCBI's live remote genome catalog contains a suppressed/replaced assembly with a missing `ftp_path` field; such genomes are now skipped instead, closes [#244](https://github.com/nf-core/magmap/issues/244) (by @erikrikarddaniel).

### `Dependencies`

| Tool      | Previous version | New version |
| --------- | ---------------- | ----------- |
| nft-utils | 0.0.3            | 1.2.0       |
| gffread   | -                | 0.12.7      |
| gawk      | -                | 5.3.1       |
| gzip      | -                | 1.13        |
| r-base    | 4.3.1            | 4.5.3       |
| r-dplyr   | 1.1.4            | 1.2.1       |
| r-dtplyr  | 1.3.2            | 1.3.3       |
| r-readr   | 2.1.5            | 2.2.0       |
| r-stringr | 1.5.2            | 1.6.0       |

### `Deprecated`

## v1.2.0 - [2026-08-11]

### `Added`

- [#219](https://github.com/nf-core/magmap/pull/219) - Add `--save_parquet` to also write the summary tables in Parquet format, alongside the default gzipped TSV (by @erikrikarddaniel).
- [#217](https://github.com/nf-core/magmap/pull/217) - Add `--annotator` parameter to allow Bakta as an alternative to Prokka for genomes lacking a gff (`prokka`, `bakta_supported_only` or `bakta_all`), with `--bakta_db` and `--bakta_store_dir` controlling the Bakta database and annotation output locations (by @erikrikarddaniel).
- [#212](https://github.com/nf-core/magmap/pull/212) - Add `--species_preference` parameter to allow choice of genome representing a species (by @erikrikarddaniel).
- [#212](https://github.com/nf-core/magmap/pull/212) - Add summary of selected genomes to MultiQC report (by @erikrikarddaniel).

### `Changed`

- [#223](https://github.com/nf-core/magmap/pull/223) - Template update for nf-core/tools version 4.1.0, and update nf-core modules and subworkflows (by @erikrikarddaniel).
- [#222](https://github.com/nf-core/magmap/pull/222) - Define TPM calculation in docs/output.md (by @erikrikarddaniel).
- [#215](https://github.com/nf-core/magmap/pull/215) - Template update for nf-core/tools version 4.0.3, and update nf-core modules and subworkflows (by @erikrikarddaniel).
- [#212](https://github.com/nf-core/magmap/pull/212) - Do not publish Sourmash signature files (`*.sig` and `*.sig.zip`) even with `--sourmash_save_sourmash` (by @erikrikarddaniel).

### `Fixed`

- [#228](https://github.com/nf-core/magmap/pull/228) - Stop `COLLECT_GENOMESELECTION` from embedding every genome accession into the generated R source; read them from the already-published `bbmap/*.genomes.txt` files instead. Also fixes a syntax error when a genome set has no genomes (by @erikrikarddaniel).
- [#230](https://github.com/nf-core/magmap/pull/230) - Document that genomes reused from `--prokka_store_dir`/`--bakta_store_dir` across runs may have been annotated with different tool versions, not reflected in the collated `versions.yml`/MultiQC report ([#229](https://github.com/nf-core/magmap/issues/229), by @erikrikarddaniel).
- [#223](https://github.com/nf-core/magmap/pull/223) - Keep the locally-reported Prokka version (`PROKKA_VERSION`) in sync with the vendored module's actual version, and reuse its container instead of a near-duplicate one (by @erikrikarddaniel).
- [#222](https://github.com/nf-core/magmap/pull/222) - Fix brittle R code in `COLLECT_STATS`/`COLLECT_GENOMESELECTION` ([#218](https://github.com/nf-core/magmap/issues/218), by @erikrikarddaniel).
- [#222](https://github.com/nf-core/magmap/pull/222) - Fix an intermittent `ConcurrentModificationException` in `COLLECT_GENOMESELECTION` caused by two channel subscribers sharing a mutable genome-accession list (by @erikrikarddaniel).
- [#217](https://github.com/nf-core/magmap/pull/217) - Report the Prokka version in the collated `versions.yml`/MultiQC report; it was silently never being collected (by @erikrikarddaniel).
- [#215](https://github.com/nf-core/magmap/pull/215) - Fix a CI issue affecting Singularity/Apptainer test jobs (by @erikrikarddaniel).
- [#210](https://github.com/nf-core/magmap/pull/210) - Update nf-schema and remove genomes param warning (by @erikrikarddaniel).

### `Dependencies`

| Tool       | Previous version | New version |
| ---------- | ---------------- | ----------- |
| MultiQC    | 1.34             | 1.35        |
| Samtools   | 1.23.1           | 1.24        |
| trimgalore | 2.1.0            | 2.3.0       |
| Nextflow   | 25.10.4          | 26.04.0     |
| Prokka     | 1.14.6           | 1.15.6      |
| Bakta      | -                | 1.12.0      |
| DuckDB     | -                | 1.5.5       |

### `Deprecated`

## v1.1.0 - [2026-05-28]

### `Added`

- [#199](https://github.com/nf-core/magmap/pull/199) - update template v4.0.2, created with the [nf-core](https://nf-co.re/) template (by @danilodileo, reviewed by @erikrikarddaniel).
- [#189](https://github.com/nf-core/magmap/pull/189) - Add genome `accno` field to counts tables (by @erikrikarddaniel).
- [#188](https://github.com/nf-core/magmap/pull/188) - Add the possibility to run mapping with sample-specific genome sets (by @erikrikarddaniel).

### `Fixed`

- [#201](https://github.com/nf-core/magmap/pull/201) - Changed name inside featureCounts output in order to obtain multiQC output for each feature (issue [#200](https://github.com/nf-core/magmap/issue/200), by @danilodileo).
- [#198](https://github.com/nf-core/magmap/pull/198) - Update the --indexes parameter so it takes a list of indexes (issue [#200](https://github.com/nf-core/magmap/pull/201); by @danilodileo).
- [#197](https://github.com/nf-core/magmap/pull/197) - Fix bug in sample-specific genome set mode (by @erikrikarddaniel).
- [#186](https://github.com/nf-core/magmap/pull/186) - Update pipeline to use topic channels for tool versions (by @erikrikarddaniel).
- [#186](https://github.com/nf-core/magmap/pull/186) - Make sure `nextflow lint` works for the pipeline (by @erikrikarddaniel).
- [#186](https://github.com/nf-core/magmap/pull/186) - Update pipeline to nf-core template v.3.5.2 (by @erikrikarddaniel).
- [#178](https://github.com/nf-core/magmap/pull/178) - Make sure output from samtools is saved in `<outdir>`.

### `Dependencies`

| Tool       | Previous version | New version |
| ---------- | ---------------- | ----------- |
| MultiQC    | 1.32             | 1.33        |
| Subread    | 2.0.6            | 2.1.1       |
| trimgalore | 0.6.10           | 2.1.0       |
| Samtools   | 1.22.1           | 1.23.1      |

### `Deprecated`

## v1.0.0 - [2025-11-28]

Initial release of nf-core/magmap, created with the [nf-core](https://nf-co.re/) template.
