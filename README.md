<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-magmap_logo_dark.png">
    <img alt="nf-core/magmap" src="docs/images/nf-core-magmap_logo_light.png">
  </picture>
</h1>

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/nf-core/magmap)
[![GitHub Actions CI Status](https://github.com/nf-core/magmap/actions/workflows/nf-test.yml/badge.svg)](https://github.com/nf-core/magmap/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/nf-core/magmap/actions/workflows/linting.yml/badge.svg)](https://github.com/nf-core/magmap/actions/workflows/linting.yml)[![AWS CI](https://img.shields.io/badge/CI%20tests-full%20size-FF9900?labelColor=000000&logo=Amazon%20AWS)](https://nf-co.re/magmap/results)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.17752714-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.17752714)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/nf-core/magmap)

[![Get help on Slack](http://img.shields.io/badge/slack-nf--core%20%23magmap-4A154B?labelColor=000000&logo=slack)](https://nfcore.slack.com/channels/magmap)[![Follow on Bluesky](https://img.shields.io/badge/bluesky-%40nf__core-1185fe?labelColor=000000&logo=bluesky)](https://bsky.app/profile/nf-co.re)[![Follow on Mastodon](https://img.shields.io/badge/mastodon-nf__core-6364ff?labelColor=FFFFFF&logo=mastodon)](https://mstdn.science/@nf_core)[![Watch on YouTube](http://img.shields.io/badge/youtube-nf--core-FF0000?labelColor=000000&logo=youtube)](https://www.youtube.com/c/nf-core)

## Introduction

**nf-core/magmap** is a bioinformatics best-practice analysis pipeline that maps reads to (large) collections of genomes.
Its main outputs are tables with quantification of features (genes) in genomes which can be analyzed in R, Python or by other pipelines such as [**nf-core/differentialabundance**](https://nf-co.re/differentialabundance).
It is mainly meant for metatranscriptomes and metagenomes, but can be used for other types of samples where mapping to contigs is relevant.
The [**nf-core/rnaseq**](https://nf-co.re/rnaseq) pipeline is similar in purpose, but meant for single organisms with reference genomes and annotations, in practice eukaryotic model organisms.

Before running this pipeline, consider running [**nf-core/taxprofiler**](https://nf-co.re/taxprofiler) to get a view of whether the community composition in your samples fits **nf-core/magmap** and its focus on prokaryotic genomes.

The pipeline is built using [Nextflow](https://www.nextflow.io), a workflow tool to run tasks across multiple compute infrastructures in a very portable manner. It uses Docker/Singularity containers making installation trivial and results highly reproducible. The [Nextflow DSL2](https://www.nextflow.io/docs/latest/dsl2.html) implementation of this pipeline uses one container per process which makes it much easier to maintain and update software dependencies. Where possible, these processes have been submitted to and installed from [nf-core/modules](https://github.com/nf-core/modules) in order to make them available to all nf-core pipelines, and to everyone within the Nextflow community!

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-magmap_metro_map_dark.svg">
  <img alt="nf-core/magmap workflow metro map" src="docs/images/nf-core-magmap_metro_map_light.svg">
</picture>

1. Read QC ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
2. Quality trimming and adapters removal for raw reads ([`Trim Galore!`](https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/))
3. Optionally, remove reads matching a set of sequences, e.g. rRNA, with [`BBduk`](https://sourceforge.net/projects/bbmap/) (`--sequence_filter`)
4. Select reference genomes based on k-mer signatures in reads with [`sourmash`](https://sourmash.readthedocs.io/en/latest/)
5. Annotate selected genomes lacking a gff file with [`Prokka`](https://github.com/tseemann/prokka) or [`Bakta`](https://github.com/oschwengers/bakta) ([`--annotator`](https://nf-co.re/magmap/parameters/#annotator))
   and translate the CDSs of genomes with a gff file ([`gffread`](https://github.com/gpertea/gffread)) to produce a protein FASTA of all selected genomes
   and annotate the proteins of each genome with KEGG Orthology ([`KofamScan`](https://github.com/takaram/kofam_scan), skipped with [`--skip_kofamscan`](https://nf-co.re/magmap/parameters/#skip_kofamscan))
   and, optionally, search the proteins with HMM profiles ([`HMMER`](http://hmmer.org/), [`--hmmdir`](https://nf-co.re/magmap/parameters/#hmmdir) or [`--hmmfiles`](https://nf-co.re/magmap/parameters/#hmmfiles))
6. Quantification of genes identified in selected reference genomes:
   1. Generate index of assembly ([`BBmap index`](https://sourceforge.net/projects/bbmap/))
   2. Mapping cleaned reads to the assembly for quantification ([`BBmap`](https://sourceforge.net/projects/bbmap/))
   3. Get raw counts per each gene present in the genomes ([`Featurecounts`](http://subread.sourceforge.net)) -> TSV table with collected featurecounts output
7. Optionally, save the reads without a hit in the selected genomes, with input files for [nf-core/taxprofiler](https://nf-co.re/taxprofiler) (`--save_unaligned`)
8. Collect pipeline statistics per sample in a summary table
9. Overall summary of tools output, including QC of the raw and the trimmed reads ([`MultiQC`](http://multiqc.info/))

## Quick Start

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
CONTROL_REP2,AEG588A1_S2_L002_R1_001.fastq.gz,AEG588A1_S2_L002_R2_001.fastq.gz
```

Each row represents a fastq file (single-end) or a pair of fastq files (paired end).

And, if you want to map to a set of your own genomes, a genome information file looking like this:

`genomeinfo.csv`:

```csv
accno,genome_fna,genome_gff
genome1,path/to/genome1.fna.gz,path/to/genome1.gff.gz
genome2,path/to/genome2.fna.gz,path/to/genome2.gff.gz
genome3,path/to/genome3.fna.gz,path/to/genome3.gff.gz
```

Each row represents a genome FASTA file, with or without a GFF file.

Now, you can run the pipeline using:

```bash
nextflow run nf-core/magmap --input samplesheet.csv --genomeinfo genomeinfo.csv --outdir <OUTDIR> -profile <docker/singularity/podman/shifter/charliecloud/conda/institute>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

For more details and further functionality, please refer to the [usage documentation](https://nf-co.re/magmap/usage) and the [parameter documentation](https://nf-co.re/magmap/parameters).

## Pipeline output

To see the results of an example test run with a full size dataset refer to the [results](https://nf-co.re/magmap/results) tab on the nf-core website pipeline page.
For more details about the output files and reports, please refer to the
[output documentation](https://nf-co.re/magmap/output).

## Credits

nf-core/magmap was originally written by Danilo Di Leo [@danilodileo](https://github.com/danilodileo), Emelie Nilsson [@emnilsson](https://github.com/emnilsson) and Daniel Lundin [@erikrikarddaniel](https://github.com/erikrikarddaniel).

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

For further information or help, don't hesitate to get in touch on the [Slack `#magmap` channel](https://nfcore.slack.com/channels/magmap) (you can join with [this invite](https://nf-co.re/join/slack)).

## Citations

If you use nf-core/magmap for your analysis, please cite it using the following doi: [10.5281/zenodo.17752714](https://doi.org/10.5281/zenodo.17752714).

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
