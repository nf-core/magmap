# nf-core/magmap: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/magmap/usage](https://nf-co.re/magmap/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Table of Contents

- [Introduction](#introduction)
- [Running the workflow](#running-the-workflow)
  - [Quickstart](#quickstart)
  - [Samplesheet input](#samplesheet-input)
  - [Multiple runs of the same sample](#multiple-runs-of-the-same-sample)
  - [Full samplesheet](#full-samplesheet)
  - [Genome input](#genome-input)
  - [Genome index input](#genome-index-input)
    - [Keeping the caches on another machine](#keeping-the-caches-on-another-machine)
  - [Genome metadata input](#genome-metadata-input)
    - [GTDB metadata](#gtdb-metadata)
    - [GTDB-Tk metadata](#gtdb-tk-metadata)
    - [CheckM/CheckM2 metadata](#checkmcheckm2-metadata)
  - [Check duplicates](#check-duplicates)
  - [Remove contaminants from samples](#remove-contaminants-from-samples)
  - [Sourmash](#sourmash)
    - [Selection of genomes per species](#selection-of-genomes-per-species)
  - [Genome annotation](#genome-annotation)
    - [Choosing an annotator: Prokka or Bakta](#choosing-an-annotator-prokka-or-bakta)
    - [Recording annotator versions](#recording-annotator-versions)
  - [KofamScan](#kofamscan)
  - [HMM profile search](#hmm-profile-search)
  - [Multimapping](#Multimapping)
  - [Watching the mapping rate](#watching-the-mapping-rate)
  - [Unaligned reads and nf-core/taxprofiler](#unaligned-reads-and-nf-coretaxprofiler)
  - [Feature quantification](#feature-quantification)
    - [Output formats](#output-formats)
- [Running the pipeline](#running-the-pipeline)
  - [Updating the pipeline](#updating-the-pipeline)
  - [Reproducibility](#reproducibility)
- [Core Nextflow arguments](#core-nextflow-arguments)
  - [`-profile`](#-profile)
  - [`-resume`](#-resume)
  - [`-c`](#-c)
- [Custom configuration](#custom-configuration)
  - [Resource requests](#resource-requests)
  - [Custom Containers](#custom-containers)
  - [Custom Tool Arguments](#custom-tool-arguments)
  - [nf-core/configs](#nf-core/configs)
- [Running in the background](#running-in-the-background)
- [Nextflow memory requirements](#nextflow-memory-requirements)

## Introduction

**nf-core/magmap** is a workflow designed for mapping metatranscriptomic and metagenomic reads onto a group of genomes.
The collection of genomes can either be specified directly using a table (see the [`--genomeinfo` parameter](https://nf-co.re/magmap/parameters/#genomeinfo)) or be the result of filtering with Sourmash.
The latter can use either the genomes specified by `--genomeinfo`, a "sketch index" pointing to genomes available for instance at NCBI (see the [`--indexes` parameter](https://nf-co.re/magmap/parameters/#indexes)) or a combination, to identify a smaller set to map to.
Genome files provided with `--genomeinfo` must include contigs in fasta format and optionally gff files (Prokka or Bakta format).
Any genome for which a gff file is missing will be annotated with Prokka or Bakta, depending on the [`--annotator` parameter](#choosing-an-annotator-prokka-or-bakta).
The pipeline can take output files from CheckM, CheckM2 and GTDB-Tk as input, and will provide processed output from these tools.
Note that the pipeline can map to any collection of genomes, including single cell genomes and isolates.

## Running the workflow

### Quickstart

A typical command for running the workflow is:

```bash
nextflow run nf-core/magmap -profile docker --outdir results/ --input samples.csv --genomeinfo localgenomes.csv
```

### Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It must be a comma-separated file with 3 columns, and a header row as shown in the examples below

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2
T0a,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
T0b,AEG588A2_S2_L002_R1_001.fastq.gz,AEG588A2_S2_L002_R2_001.fastq.gz
T0c,AEG588A3_S3_L002_R1_001.fastq.gz,AEG588A3_S3_L002_R2_001.fastq.gz
```

### Multiple runs of the same sample

The `sample` identifiers have to be the same when you have re-sequenced the same sample more than once e.g. to increase sequencing depth. The pipeline will concatenate the raw reads before performing any downstream analysis. Below is an example for the same sample sequenced across 3 lanes:

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
CONTROL_REP1,AEG588A1_S1_L003_R1_001.fastq.gz,AEG588A1_S1_L003_R2_001.fastq.gz
CONTROL_REP1,AEG588A1_S1_L004_R1_001.fastq.gz,AEG588A1_S1_L004_R2_001.fastq.gz
```

### Full samplesheet

The pipeline will auto-detect whether a sample is single- or paired-end using the information provided in the samplesheet. The samplesheet can have as many columns as you desire, however, there is a strict requirement for the first 3 columns to match those defined in the table below.

A final samplesheet file consisting of both single- and paired-end data may look something like the one below. This is for 6 samples, where `TREATMENT_REP3` has been sequenced twice.

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
CONTROL_REP2,AEG588A2_S2_L002_R1_001.fastq.gz,AEG588A2_S2_L002_R2_001.fastq.gz
CONTROL_REP3,AEG588A3_S3_L002_R1_001.fastq.gz,AEG588A3_S3_L002_R2_001.fastq.gz
TREATMENT_REP1,AEG588A4_S4_L003_R1_001.fastq.gz,
TREATMENT_REP2,AEG588A5_S5_L003_R1_001.fastq.gz,
TREATMENT_REP3,AEG588A6_S6_L003_R1_001.fastq.gz,
TREATMENT_REP3,AEG588A6_S6_L004_R1_001.fastq.gz,
```

| Column    | Description                                                                                                                                                                            |
| --------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`  | Custom sample name. This entry will be identical for multiple sequencing libraries/runs from the same sample. Spaces in sample names are automatically converted to underscores (`_`). |
| `fastq_1` | Full path to FastQ file for Illumina short reads 1. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz".                                                             |
| `fastq_2` | Full path to FastQ file for Illumina short reads 2. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz".                                                             |

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

### Genome input

A second file input is the genome input sheet, which is specified with the option [`--genomeinfo`](https://nf-co.re/magmap/parameters/#genomeinfo).
This file is a `.csv` file and it can contain three columns: `accno`, `genome_fna`, `genome_gff`.
The first two are mandatory, while the third, `genome_gff`, is not.

```csv title="samplesheet.csv"
accno,genome_fna,genome_gff
GCA_002688505,./genomes/GCA_002688505.fna,./genomes/GCA_002688505.gff
GCA_002688515,./genomes/GCA_002688515.fna,
```

> [!NOTE]
> The pipeline assumes gff files have the same format as is output by Prokka or Bakta.

Any genome used by the pipeline for which a gff file is not found will be annotated with Prokka and/or Bakta to produce a gff file, see [Choosing an annotator: Prokka or Bakta](#choosing-an-annotator-prokka-or-bakta).

| Column       | Description                                                                                                                                                                        |
| ------------ | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `accno`      | Identifier of the genome, e.g. its accession number or bin name. Cannot end with a FASTA extension (`.fa`, `.fna`, `.fasta`), see [Genome metadata input](#genome-metadata-input). |
| `genome_fna` | Full path to Fasta file that contains nucleotide sequences of your genome. File can be gzipped and have the extension ".fna.gz" or "fna".                                          |
| `genome_gff` | Full path to gff file of your genome. File can be gzipped and have the extension ".gff.gz" or ".gff".                                                                              |

### Genome index input

In addition to, or instead of, providing a genome file with genomes to map to, you can provide a [Sourmash](https://sourmash.readthedocs.io/en/latest/) index file that points to genomes.
Sourmash will be run using the index files and matching genomes will be downloaded, annotated with Prokka and/or Bakta, and mapped to by the pipeline.
For this to work, entries in the Sourmash index need to point to NCBI assemblies with accessions in the format: `GC[A-Z]_[0-9]+\.[0-9]+`.
The index input ([`--indexes`](https://nf-co.re/magmap/parameters/#indexes) is used by Sourmash to select genomes that can be downloaded in a second step and added to the pipeline.
See also [Sourmash](#sourmash) below.

Particular examples of Sourmash index files are those prepared by the authors of Sourmash, which can be found [here](https://sourmash.readthedocs.io/en/latest/databases.html).

By default, all genomes identified from indices will be mapped to for all samples.
Particularly in cases where a lot of genomes are identified and they differ considerably between samples, it can be beneficial to instead map to only the genomes identified for each sample.
This is determined by the `--genomeset_mode` parameter that can be set to either `joint` (default, every sample is mapped to the same set of genomes) or `sample` (every sample is mapped to its own set of genomes).
`sample` requires `--indexes`, and only the remote genomes differ between samples: all genomes from `--genomeinfo` that are used in the run are mapped to by every sample.

#### Remote genome sources

Genomes are by default fetched from NCBI using genome information files provided through the [`--remote_genome_sources`](https://nf-co.re/magmap/parameters/#remote_genome_sources) parameter.
This is a comma-separated list of paths to NCBI-style genome information files, containing at least the columns `#assembly_accession` and `ftp_path`.
The `#assembly_accession` needs to match the identifiers used in the Sourmash indexes.
By default, two NCBI files are used: `assembly_summary_refseq.txt` and `assembly_summary_genbank.txt`.
Since the index files mentioned above provided by the [Sourmash authors](https://sourmash.readthedocs.io/en/latest/) use NCBI identifiers, the genome information files from NCBI work with them.

```bash
nextflow run nf-core/magmap -profile docker --outdir results/ --input samples.csv --genomeinfo localgenomes.csv --indexes 'https://farm.cse.ucdavis.edu/~ctbrown/sourmash-db/gtdb-rs214/gtdb-rs214-reps.k21.sbt.zip'
```

Note, more than one index file can be provided, separated by commas.

#### Genome data will be directed to a specific directory

All genomes potentially downloaded as part of the Sourmash process, will be output in the directory specified with [`--genome_store_dir`](https://nf-co.re/magmap/parameters/#genome_store_dir) (`magmap_genomes` by default).  
Similarly, the output from Prokka annotation of genomes will be stored in the directory specified with [`--prokka_store_dir`](https://nf-co.re/magmap/parameters/#prokka_store_dir) (`magmap_prokka` by default), and the output from Bakta annotation in [`--bakta_store_dir`](https://nf-co.re/magmap/parameters/#bakta_store_dir) (`magmap_bakta` by default); see [Choosing an annotator: Prokka or Bakta](#choosing-an-annotator-prokka-or-bakta).
The output from KofamScan is stored in [`--kofamscan_store_dir`](https://nf-co.re/magmap/parameters/#kofamscan_store_dir) (`magmap_kofamscan` by default) in the same way.
On subsequent runs, any genome file or Prokka/Bakta/KofamScan annotation files found in the specified directories will be skipped from download and/or annotation.
Since annotating genomes is computationally relatively expensive, we recommend that you _reuse these directories_ between pipeline runs.
Reused annotations can come from different versions of Prokka or Bakta.
See [Recording annotator versions](#recording-annotator-versions).
If you create storage directories that you can access from the directories from which you run the pipeline, just symlink the storage directories to the pipeline run directory or give the full path to the `--genome_store_dir`, `--prokka_store_dir`, `--bakta_store_dir` and `--kofamscan_store_dir` parameters.
The Bakta database itself is handled the same way: point [`--bakta_db`](https://nf-co.re/magmap/parameters/#bakta_db) (`magmap_bakta_db` by default) at a directory, and the pipeline downloads a database into it the first time and reuses it on subsequent runs.
To skip the download, point it at a directory that already holds a database, for example one fetched with `bakta_db download`.

> [!WARNING]
> These caches are keyed purely by each genome's `accno`, on the assumption that the same accno means the same genome across runs.
> That is always true for remote genomes, since NCBI accessions are globally unique and tied to fixed content.
> For your own genomes provided via `--genomeinfo`, `accno` is whatever you write in that column.
> If you reuse an accno for a genuinely different genome in a later run, the pipeline will silently reuse the old cached Prokka/Bakta annotation instead of re-annotating (this also affects Bakta's contig and feature names, which are derived from `accno` too; see [Choosing an annotator: Prokka or Bakta](#choosing-an-annotator-prokka-or-bakta)).
> Keep local genome accessions unique across runs and projects, or clear the relevant subdirectory of the store dir before reusing an accno for different content.

> [!NOTE]
> By default, the pipeline will try to download genomes from NCBI five times to allow for temporary errors.
> After five attempts, any file that was not properly downloaded will be ignored and processing continues.

#### Keeping the caches on another machine

If the genome and annotation caches live on a different machine than the one that runs the pipeline, copy only the entries a run needs instead of the whole caches.
This takes three steps.

1. **Run to the end of the genome selection.**
   Run the pipeline as usual with [`--stop_after_selection`](https://nf-co.re/magmap/parameters/#stop_after_selection) added.
   The run selects the genomes and stops, before it downloads any remote genome and before annotation and mapping.
   It writes `selection/cache_manifest.tsv` to the output directory, a table with the columns `store` and `relpath` (relative to that store directory).
   The stores are `genomes` (files in `--genome_store_dir`), `prokka` and `bakta` (one directory per genome in `--prokka_store_dir` and `--bakta_store_dir`, named after the genome's `accno`) and `kofamscan` (one file per genome in `--kofamscan_store_dir`, unless `--skip_kofamscan`).
   The Bakta and KofamScan databases are not listed.
   Genomes from `--genomeinfo` are not in the genome store, so their files must exist on the pipeline machine at the paths in the genome sheet.
   The `prokka` and `bakta` rows cover only genomes without a GFF file.

2. **Copy the listed entries.**
   Download the script that comes with the pipeline on the machine where you run it.
   Use the release tag of the pipeline version you run, or `dev` for the development version:

   ```bash
   curl -O https://raw.githubusercontent.com/nf-core/magmap/dev/bin/magmap_sync_cache.sh
   chmod +x magmap_sync_cache.sh
   ```

   The script wraps `rsync --files-from` and needs `ssh` access in the direction you use.
   On the pipeline machine, fetch the entries from the cache machine with `--pull`:

   ```bash
   ./magmap_sync_cache.sh --pull --host user@cache-machine --manifest results/selection/cache_manifest.tsv \
       --genome_dir /hpc/magmap_genomes --prokka_dir /hpc/magmap_prokka --kofamscan_dir /hpc/magmap_kofamscan \
       --remote_genome_dir /data/magmap_genomes --remote_prokka_dir /data/magmap_prokka --remote_kofamscan_dir /data/magmap_kofamscan
   ```

   Give a directory pair for each store the manifest lists, and leave out the stores it does not list.

   If the pipeline machine cannot reach the cache machine, copy the manifest to the cache machine and send the entries from there with `--push`, and the name of the pipeline machine as `--host`.
   Give the directory of each store in the manifest on this machine (`--genome_dir`, `--prokka_dir`, `--bakta_dir`, `--kofamscan_dir`) and on the other (`--remote_genome_dir`, `--remote_prokka_dir`, `--remote_bakta_dir`, `--remote_kofamscan_dir`).
   The directories on the other machine have no default, because the two machines do not have to be organised alike.
   The script copies what exists at the source and lists the entries that are missing there at the end.

3. **Run the pipeline again.**
   Use the same command as in step 1, from the same directory and with the same parameters, but without `--stop_after_selection` and with `-resume`.
   The store parameters must point at the directories the script copied to (`--genome_store_dir`, `--prokka_store_dir`, `--bakta_store_dir` and `--kofamscan_store_dir`, the same values as in step 1).
   The selection is cached, and the pipeline finds the copied genomes and annotations in the stores.
   It downloads and annotates the genomes that are missing there, as usual.
   The KofamScan database, and the Bakta database if Bakta annotates any genome, are downloaded on this machine the first time they are used.

### Genome metadata input

**nf-core/magmap** accepts three types of metadata files that provides information about the genomes that you will use in the pipeline:
output from CheckM/CheckM2 and GTDB-Tk as well as standard GTDB metadata files.
The pipeline will merge the tables and summarise the information for easy access.

Metadata is joined to your genomes by identifier, so the identifiers in the GTDB-Tk and CheckM/CheckM2 files must match the `accno` column of `--genomeinfo`.
FASTA extensions (`.fa`, `.fna`, `.fasta`, optionally followed by `.gz`, in any case) in metadata identifiers are ignored, so e.g. `bin_1.fa` in a GTDB-Tk summary matches `bin_1`.
A genome can instead be described by `--gtdb_metadata` if it is a GTDB genome, using its accession without the `RS_`/`GB_` prefix as `accno`.
The pipeline checks this before starting and warns about genomes that could not be found; their metadata columns will be empty.
The check covers every `--genomeinfo` genome, including ones that Sourmash later leaves out.
If a genome is missing from the GTDB-Tk or CheckM/CheckM2 files, the check looks for it in the `--gtdb_metadata` files.
These files are large, and the check reads them on the machine running Nextflow, which can slow down the start of a run.

#### (1) GTDB metadata

With the `--gtdb_metadata` parameter, you can supply a file like the GTDB metadata files provided on their official [website](https://gtdb.ecogenomic.org/), e.g. [`bac120_metadata_r220.tsv.gz`](https://data.ace.uq.edu.au/public/gtdb/data/releases/release220/220.0/bac120_metadata_r220.tsv.gz).
You can either use their files directly or make a custom one.
If you want to make your own table, make it tab-separated with the following columns: `accession`, `checkm_completeness`, `checkm_contamination`, `checkm_strain_heterogeneity`, `contig_count`, `genome_size`, `gtdb_genome_representative`, `gtdb_representative`, `gtdb_taxonomy`.
The pipeline removes GTDB's `RS_`/`GB_` prefixes from `accession` before matching it with `accno`.
Any other prefix is kept, so give it in `accno` as well.

#### (2) GTDB-Tk metadata

This file should be formatted like the GTDB-Tk output, [see the GTDB-Tk documentation](https://ecogenomics.github.io/GTDBTk/files/summary.tsv.html) and is passed to the pipeline with `--gtdbtk_metadata`.
In practice, the pipeline will look for the fields `user_genome` and `classification`.

#### (3) CheckM/CheckM2 metadata

This file should be formatted like the CheckM or CheckM2 output, [see this example CheckM2 `checkm2.quality_report.tsv` file](https://github.com/nf-core/test-datasets/blob/magmap/testdata/checkm2.quality_report.tsv) and is passed to the pipeline with `--checkm_metadata`.
In practice, the pipeline will look for the name of the genome as the first column, and then the following columns: `Completeness`, `Contamination`, and `Genome_Size` or `Genome size (bp)`.
`Strain heterogeneity` and `# contigs` from CheckM are also handled.

### Preferring local or remote genomes for the same species

If you provide your own genomes with `--genomeinfo` _and_ let Sourmash fetch remote genomes with `--indexes`, the same species can end up represented twice: once by your genome, once by a genome fetched from NCBI/GTDB.
`--species_preference` controls how this is resolved, and requires both `--gtdb_metadata` (species, and for `completeness`/`gtdb`, completeness/contamination, for the remote candidates) and `--gtdbtk_metadata` (species for your local genomes); the pipeline will stop with an error if either is missing.
Genomes that can't be matched to a GTDB species (e.g. missing from `--gtdb_metadata`/`--gtdbtk_metadata`) are always kept rather than silently dropped.

- `all` (default): keeps every genome Sourmash selects, local or remote.
- `local`: drops any remote candidate genome that represents the same GTDB species as one of your already-selected local genomes, before it is downloaded. The local genome is never dropped.
- `completeness`: additionally requires `--checkm_metadata` (completeness/contamination for your local genomes). For a duplicated species, keeps whichever genome, local or remote, has the higher CheckM completeness, and drops the other, even if that means dropping the local genome.
- `gtdb`: same as `completeness` but ranks genomes by GTDB's own species-representative criterion, `completeness - 5 * contamination`, instead of completeness alone.

For `completeness`/`gtdb`, a genome missing completeness or contamination data is always kept rather than compared and potentially dropped.
Ties go to the local genome.

> [!NOTE]
> To make sure you only get one genome per species, you need to make sure that your local database only contains one genome per species and use a remote Sourmash index with one genome per species.

Keeping multiple genomes for the same species (the default, `all`) means reads from that species can map ambiguously across them.
See [Multimapping](#multimapping) below for how the pipeline handles that.

### Check duplicates

The pipeline checks for contig names that occur more than once among the genomes given with `--genomeinfo`, since they would make counts ambiguous.
In a genome with such a name, every contig gets a prefix derived from the genome's `accno`.
A gff file given for a renamed genome no longer matches its contigs, so the pipeline ignores it and annotates the genome again.

### Remove contaminants from samples

The pipeline can remove potential contaminant sequences (e.g. rRNA sequences with the SILVA database) from samples using BBduk.
Specify a fasta file, gzipped or not, with the [`--sequence_filter`](parameters/#sequence_filter) `<sequences>.fasta` parameter.
For further documentation, see the [BBduk official website](https://jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/bbduk-guide/).

```bash
nextflow run nf-core/magmap -profile docker --outdir results/ --input samples.csv --genomeinfo localgenomes.csv --sequence_filter path/to/file
```

> [!NOTE]
> In our experience, removing rRNA and other abundant non-mRNA sequences from samples prior to mapping is more important than one might think.
> Even if in theory, rRNA reads should map to rRNA genes, be properly quantified and not influence quantification of CDS features, we have observed
> that this assumption not always holds.

### Sourmash

With [Sourmash](https://sourmash.readthedocs.io/en/latest/index.html) you can filter the genomes to be used by magmap in the mapping step.
This function is optional but can speed up the process and is controlled by the [`--skip_sourmash` parameter](parameters/#skip_sourmash) (true by default).
It can also allow identification of remote genomes that match samples in the run, see [Genome index input](#genome-index-input) above.

> [!NOTE]
> `--skip_sourmash` only affects filtering of user-provided genomes. One or more provided indexes will always be evaluated with Sourmash.

```bash
nextflow run nf-core/magmap -profile docker --outdir results/ --input samples.csv --genomeinfo localgenomes.csv --skip_sourmash false
```

#### Selection of genomes per species

If you mix your own genomes (specified with `--genomeinfo`) with remote genomes (via `--indexes`), you are likely to encounter genomes from the two sets that represent the same species.
By default, all genomes will be selected, but this can be modified with the `--species_preference` parameter so that only one genome is selected for each species.

| species_preference | Selection preference                                                |
| ------------------ | ------------------------------------------------------------------- |
| all (default)      | Select all genomes for a species                                    |
| local              | Prefer local genome(s)                                              |
| completeness       | Prefer the most complete genome                                     |
| gtdb               | Prefer the genome with the highest completeness - 5 x contamination |

For `local` you must provide species information via `--gtdbtk_metadata` and `--gtdb_metadata`, and for the other two you must also provide CheckM/CheckM2 information via `--checkm_metadata`.
In case there are ties for `completeness` or `gtdb`, local genome(s) will be preferred.

### Genome annotation

The pipeline calls features (genes/ORFs) from genomes lacking a gff file using [Prokka](https://github.com/tseemann/prokka) and/or [Bakta](https://github.com/oschwengers/bakta), both of which provide a gff as output for downstream analysis as well as functional annotation of ORFs.
Output is placed in subdirectories under the directory specified with [`--prokka_store_dir`](parameters/#prokka_store_dir)/[`--bakta_store_dir`](parameters/#bakta_store_dir) as described [above](#genome-data-will-be-directed-to-a-specific-directory).

#### Choosing an annotator: Prokka or Bakta

By default, every genome lacking a gff is annotated with Prokka.
Bakta [was designed to annotate Bacteria only](https://github.com/oschwengers/bakta#readme), with no option to change this, so using it for Archaea is not officially supported, even though some users may want to risk it anyway, particularly when Archaea are rare in their samples.
The [`--annotator`](https://nf-co.re/magmap/parameters/#annotator) parameter controls this:

| annotator (default: `prokka`) | Behaviour                                                                                                                                              |
| ----------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `prokka`                      | Every genome lacking a gff is annotated with Prokka.                                                                                                   |
| `bakta_supported_only`        | Genomes classified as Bacteria are annotated with Bakta; everything else (Archaea, and genomes whose domain can't be determined) falls back to Prokka. |
| `bakta_all`                   | Every genome lacking a gff is annotated with Bakta, including Archaea; unsupported by Bakta, at the user's own risk.                                   |

`bakta_supported_only` and `bakta_all` both require [`--bakta_db`](https://nf-co.re/magmap/parameters/#bakta_db) (see [above](#genome-data-will-be-directed-to-a-specific-directory)).
`bakta_supported_only` additionally determines each genome's domain from `--gtdb_metadata` (remote/GTDB genomes) and `--gtdbtk_metadata` (your local genomes); the same files used for [`--species_preference`](#preferring-local-or-remote-genomes-for-the-same-species).
If a genome's domain can't be determined (e.g. it's missing from both), it's routed to Prokka rather than dropped or errored on, and the pipeline prints a warning listing which genomes this happened for.

```bash
nextflow run nf-core/magmap -profile docker --outdir results/ --input samples.csv --genomeinfo localgenomes.csv --annotator bakta_supported_only --bakta_db /path/to/bakta_db
```

#### Recording annotator versions

Annotations in [`--prokka_store_dir`](https://nf-co.re/magmap/parameters/#prokka_store_dir) and [`--bakta_store_dir`](https://nf-co.re/magmap/parameters/#bakta_store_dir) are reused without checking how they were made, so one run can use genomes annotated with different versions of Prokka or Bakta.
The software versions in the MultiQC report are those of the tools in the current run.
Reused annotations can come from other versions.
With [`--run_annotator_version_scan`](https://nf-co.re/magmap/parameters/#run_annotator_version_scan), the pipeline reads the version behind each annotation, from the Prokka log or the header of the Bakta GFF file.
It writes `summary_tables/magmap.annotator_versions.tsv.gz`, with the columns `accno`, `annotator`, `version`, `database` (Bakta only) and `source`, and adds a table with the number of genomes per version to the MultiQC report.
`source` is `store` for an annotation file older than the start of the run, which includes one made by an earlier attempt of a resumed run, `this_run` for a newer one, and `genomeinfo` for a genome with a GFF in `--genomeinfo`.
The tool behind such a GFF is not recorded, so its version is `unknown`.
A genome from `--genomeinfo` whose contigs had to be renamed is annotated again, and is listed with `prokka` or `bakta`.

The pipeline only reports the versions.
To annotate a genome again with the current version, delete its directory in the store directory and run again.

### KofamScan

By default, the pipeline assigns KEGG Orthology (KO) identifiers to the proteins of every selected genome with [KofamScan](https://github.com/takaram/kofam_scan).
The first run downloads the KOfam database into [`--kofam_dbpath`](https://nf-co.re/magmap/parameters/#kofam_dbpath) (`magmap_kofam_db` by default), and later runs reuse it.
Changing `--kofam_ko_list_url` or `--kofam_profiles_url` does not replace a database that is already there, and results in `--kofamscan_store_dir` are reused too.
To use another database, give a new directory to both `--kofam_dbpath` and `--kofamscan_store_dir`.
Skip the step with [`--skip_kofamscan`](https://nf-co.re/magmap/parameters/#skip_kofamscan).
See [the output docs](output.md#kofamscan) for the results.

### HMM profile search

The pipeline can search the proteins of all selected genomes with HMM profiles, for example from [Pfam](https://www.ebi.ac.uk/interpro/entry/pfam/).
Give the profiles in one of two ways:

- [`--hmmdir`](https://nf-co.re/magmap/parameters/#hmmdir): a directory with one profile per file. [`--hmmpattern`](https://nf-co.re/magmap/parameters/#hmmpattern) selects the files, by default `*.hmm`.
- [`--hmmfiles`](https://nf-co.re/magmap/parameters/#hmmfiles): a comma-separated list of profile files.

```bash
--hmmfiles 'PF00154.hmm,PF00009.hmm'
```

Each profile is searched with `hmmsearch` against `proteins/magmap.proteins.faa.gz`.
The hits of all profiles are ranked per protein by score, and each hit gets the accession of the genome it belongs to.
The pipeline names each profile after its file name without the `.hmm` or `.hmm.gz` extension, so every file needs a unique name.
The pipeline stops with an error if two files give the same name.

### Multimapping

A read can align equally well to more than one target sequence whenever the genome collection contains genomes similar enough that the read could plausibly have come from any of them.
This happens most often when [`--species_preference`](#preferring-local-or-remote-genomes-for-the-same-species) is left at its default (`all`) and multiple genomes representing the same species are kept side by side; it can also happen across genomes of different species that happen to share conserved regions, regardless of `--species_preference`.
Choosing a stricter `--species_preference` (`local`, `completeness` or `gtdb`) reduces multimapping by dropping redundant same-species genomes down to one representative, but that comes at the cost of losing whatever strain-level resolution the discarded genomes would have provided.
There is a direct tradeoff between fewer ambiguous reads and keeping enough closely related genomes to tell strains apart.
If your downstream analysis cares about that resolution, prefer `--species_preference all` and rely on the settings below to control how the ambiguity itself is handled.

The pipeline maps reads with BBMap rather than Bowtie2, which failed to index a soil metagenome in [Bushnell's benchmark](https://www.osti.gov/biblio/1241166) (LBNL-7065E, 2014).

If there are several possible alignments, BBMap align will, by default, assign a read to only one target sequence.
The pipeline supports all four possible BBMap values for this option:

| bbmap_ambiguous | Behaviour                            |
| --------------- | ------------------------------------ |
| best            | Use the first best site              |
| toss            | Consider unmapped                    |
| random          | Select one top-scoring site randomly |
| all             | Retain all top-scoring sites         |

The default is 'best'.
With `all`, featureCounts by default counts each alignment of a read as one read.
With [`--featurecounts_fraction`](https://nf-co.re/magmap/parameters/#featurecounts_fraction), each of a read's _n_ alignments counts as 1/_n_.
A typical command line for multiple alignment will then look like:

```bash
nextflow run nf-core/magmap -profile docker --outdir results/ --input samples.csv --genomeinfo localgenomes.csv --skip_sourmash false --bbmap_ambiguous all
```

### Watching the mapping rate

The pipeline prints each sample's mapping rate when its alignment finishes, for example `[BBMap] sample1: 26.3716% mapped`.
On a long run, `grep '\[BBMap\]' .nextflow.log` shows how the samples map so far.
A low rate can mean that the genomes selected for the sample do not represent it well.
The rate shown is that of read 1.
With `--genomeset_mode sample` the index differs per sample, so only some samples may be low.
A resumed run prints the rate of every cached sample again.

### Unaligned reads and nf-core/taxprofiler

Reads without a hit in the selected genomes come from organisms that are missing from the genome collection, including eukaryotes and viruses.
With `--save_unaligned`, these reads are written to `<outdir>/bbmap/unaligned/`.
A pair is kept only when neither mate has a hit.

Keep the following in mind:

- "Unaligned" means no hit at `--bbmap_minid` (default 0.9), so reads from organisms with a related, but not identical, genome in the collection are included.
- With `--genomeset_mode sample`, each sample is aligned to its own genome set, so "unaligned" is relative to that set.
  A sample with no selected genome is not aligned, so it has no unaligned reads file and no row in the samplesheet.
- With `--bbmap_ambiguous toss`, reads with more than one best hit are included too.

The pipeline also writes input files for [nf-core/taxprofiler](https://nf-co.re/taxprofiler) to `<outdir>/downstream_samplesheets/`: a samplesheet and a params file that points to it.
The files follow the samplesheet format of nf-core/taxprofiler 2.0.1, so pin that version.
You supply the databases and choose the profilers:

```bash
nextflow run nf-core/taxprofiler -r 2.0.1 -profile docker \
    -params-file <outdir>/downstream_samplesheets/taxprofiler_params.yml \
    --databases databases.csv --run_kraken2 --outdir <taxprofiler outdir>
```

The reads are already trimmed, so the params file turns off short read QC in nf-core/taxprofiler.
With `--skip_trimming`, the reads are as you gave them; add `--perform_shortread_qc` if they need trimming.

To profile all reads instead, give nf-core/taxprofiler your raw reads.

### Feature quantification

Genome features are quantified in a two-step process.
By default the features are CDS, rRNA, tRNA and tmRNA; control this with [`--features`](parameters/#features).
First, reads are mapped to a concatenated set of genome contigs.
Second, the mapping output is processed by featureCounts, run once per sample for all requested feature types together, to produce feature specific count tables.
A read overlapping features of different types, for example a tRNA inside a CDS, is therefore not counted for any of them.
It is counted as `Unassigned_Ambiguity` in `magmap.overall_stats.tsv.gz` instead.

Before version 1.3.0, featureCounts ran once per feature type, so such a read was counted for each type it overlapped.
Counts for the smaller feature types, such as tRNA, can be lower in version 1.3.0 and later than in earlier versions.
In the pipeline's test data, the tRNA total fell from 34 to 12 reads and the tmRNA total from 4 to 2.

### Output formats

The summary tables described in [the output docs](output.md#summary-tables) are always written as gzipped TSV.
With [`--save_parquet`](https://nf-co.re/magmap/parameters/#save_parquet), the same tables are also written as [Parquet](https://parquet.apache.org/) files alongside the TSVs.
This is useful when loading them into tools like [DuckDB](https://duckdb.org/) or [Polars](https://pola.rs/), which query the columnar, typed format without parsing the whole file first.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/magmap --input ./samplesheet.csv --outdir ./results --genomeinfo ./genomes.csv -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow.log       # Log file from Nextflow
magmap_genomes/     # Directory with downloaded genomes; the path can be changed with `--genome_store_dir`
magmap_prokka/      # Directory with Prokka-annotated genomes; the path can be changed with `--prokka_store_dir`
magmap_bakta/       # Directory with Bakta-annotated genomes; the path can be changed with `--bakta_store_dir`
magmap_bakta_db/    # Directory with the Bakta database; the path can be changed with `--bakta_db`
magmap_kofamscan/   # Directory with KofamScan results; the path can be changed with `--kofamscan_store_dir`
magmap_kofam_db/    # Directory with the KOfam database; the path can be changed with `--kofam_dbpath`
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/magmap -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/magmap
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/magmap releases page](https://github.com/nf-core/magmap/releases) and find the latest pipeline version - numeric only (eg. `1.4.0`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.4.0`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

BBMap is sized for large genome collections: indexing and alignment each request 200 GB of memory, 12 CPUs and 16 hours.
If your computer or cluster has less, cap the requests with `resourceLimits` in a custom config.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organization are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
