# nf-core/magmap: Output

## Introduction

This document describes the output produced by the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and the results are organized as follows:

- [Summary tables](#summary-tables) - Tab separated tables ready for further analysis in tools like R and Python
- [Proteins](#proteins) - Protein sequences of all selected genomes
- [Concatenated genomes](#concatenated-genomes) - Genome FASTA and GFF files, concatenated (optional)
- [Module output](#module-output)
  - [Preprocessing](#preprocessing)
    - [FastQC](#fastqc) - Read quality control
    - [Trim galore!](#trim-galore) - Adapter and quality trimming
    - [BBduk](#bbduk) - Filter out sequences from samples that match sequences in a user-provided fasta file (optional)
  - [Filtering genomes](#filtering-genomes) - Generate a list of genomes that will be used for the mapping
  - [Prokka](#prokka) - Output from Prokka
  - [Bakta](#bakta) - Output from Bakta
  - [KofamScan](#kofamscan) - Output from KofamScan
  - [HMMER](#hmmer) - Output from the HMM profile search (optional)
  - [Genome fetching](#genome-fetching) - Genomes fetched from remote sources
  - [Quantification of genome features](#quantification-of-genome-features)
    - [BBmap](#bbmap) - Output from BBmap
    - [FeatureCounts](#featurecounts) - Output from FeatureCounts
    - [Samtools](#samtools) - Output from Samtools
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution
- [MultiQC](#multiqc) - Aggregate report describing results

## Summary tables

Consistently named and formatted output tables in TSV format ready for further analysis.
With [`--save_parquet`](https://nf-co.re/magmap/parameters/#save_parquet), the same tables are also written as [Parquet](https://parquet.apache.org/) files, alongside the TSVs.

<details markdown="1">
<summary>Output files</summary>

- `summary_tables/`
  - `magmap.overall_stats.tsv.gz`: Overall statistics from the pipeline, e.g. number of reads, number of called ORFs, number of reads mapping back to contigs/ORFs etc.
    The columns `Unassigned_NoFeatures` and `Unassigned_Ambiguity` give the number of mapped reads featureCounts could not assign to a feature, because they overlapped none or more than one.
    Unless `--skip_kofamscan` is used or `CDS` is not in `--features`, `n_kofamscan` gives the summed read counts of CDSs with a KofamScan hit above the KO threshold, i.e. with `above_threshold` set to `true` in `magmap.kofamscan.tsv.gz`.
    It is a sum of the same counts as in the `CDS` column, so a read that maps to several places is counted once per alignment, unless `--featurecounts_fraction` is used.
  - `magmap.<FEATURE>.counts.tsv.gz`: Read counts and TPMs for `FEATURE` per ORF and sample. TPMs are calculated as: `r = count/length; tpm = r/sum(r)` over each sample, i.e. a length-corrected relative abundance.
  - `magmap.genome_metadata.tsv.gz`: Genome metadata from GTDB, GTDB-Tk and CheckM/CheckM2 if provided by the user.
  - `magmap.genome_selection.tsv.gz`: Per genome set (one per sample when `--genomeset_mode sample` is used, a single set otherwise), which genomes were selected and whether each originated from `--genomeinfo` (local) or was fetched from NCBI (remote).
  - `magmap.annotator_versions.tsv.gz`: With `--run_annotator_version_scan`, one row per genome with `accno`, `annotator` (`prokka`, `bakta` or `provided GFF`), `version`, `database` (Bakta only) and `source` (`this_run`, `store` or `genomeinfo`).
  - `magmap.genomes2orfs.tsv.gz`: Translation table from ORF identifiers to genome identifiers, with each identifier listed once per genome.
  - `magmap.prokka-annotations.tsv.gz`: Annotation details extracted from GFF files.
  - `magmap.kofamscan.tsv.gz`: Unless `--skip_kofamscan` is used, one row per protein and KEGG Orthology (KO) hit, from [KofamScan](https://github.com/takaram/kofam_scan).
    The columns are the ORF identifier, KO, the KO's score threshold, score, e-value, KO definition and `above_threshold`.
    `above_threshold` is `true` for the hits KofamScan marks with an `*`, i.e. those that reach the KO's threshold.
    The table also keeps the other hits.
  - `magmap.kofamscan_best.tsv.gz`: The same columns, with one row per protein: the hit with the highest `score` among those above threshold.
    A protein without such a hit keeps its highest-scoring hit, with `above_threshold` set to `false`.
    A tie goes to the KO with the lowest identifier.
    Keep the rows with `above_threshold` set to `true` to use only the assignments KofamScan considers significant.
  - `magmap.hmmrank.tsv.gz`: With `--hmmdir` or `--hmmfiles`, one row per protein and HMM profile with a hit.
    The columns are the genome accession (`accno`), genome name, ORF identifier, profile, profile name from the HMM file, e-value, score and rank.
    `rank` is 1 for the profile with the highest score for that protein.
  - `*.parquet`: with `--save_parquet`, a Parquet copy of each of the above (same basename, `.parquet` extension instead of `.tsv.gz`).

</details>

## Proteins

One protein FASTA file holds the proteins of all genomes selected for mapping.
Each protein is named by its CDS ID, which is also its ORF identifier in the summary tables.
For genomes annotated by Prokka or Bakta, the proteins come from the annotation output.
For genomes that came with a gff file, [gffread](https://github.com/gpertea/gffread) translates the CDSs.
gffread uses the standard genetic code, so a protein with an alternative start codon (e.g. GTG or TTG) begins with V or L instead of M.

<details markdown="1">
<summary>Output files</summary>

- `proteins/`
  - `magmap.proteins.faa.gz`: Protein FASTA, one record per CDS.

</details>

## Concatenated genomes

With [`--save_concatenated_genomes`](https://nf-co.re/magmap/parameters/#save_concatenated_genomes), the concatenated genome FASTA files and GFF files are saved.

<details markdown="1">
<summary>Output files</summary>

- `concatenate/`
  - `all.gz`, or `<SAMPLE>.gz` for each sample with `--genomeset_mode sample`: the contigs of the genomes in the BBMap index, in FASTA format.
  - `genomes.gz`: the GFF files of all selected genomes.

</details>

## Module output

### Preprocessing

#### FastQC

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/). The pipeline runs FastQC on the raw reads, once per input fastq file or pair, unless `--skip_fastqc` is set (`--skip_qc` is a deprecated alias).

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics for your untrimmed raw fastq files.

</details>

#### Trim galore!

[Trim Galore!](https://github.com/FelixKrueger/TrimGalore) trims adapter sequences and low-quality bases from the reads.

<details markdown="1">
<summary>Output files</summary>

- `trimgalore/`: directory containing log files with retained reads, trimming percentage, etc. for each sample.
  - `*trimming_report.txt`: report of read numbers that pass trimgalore.
  - `*.fq.gz`: trimmed reads. Only saved with `--save_trimmed`.
  - `fastqc/*_fastqc.html`: FastQC reports for the trimmed reads. Not produced with `--skip_fastqc` or `--skip_qc` (deprecated, same effect).

</details>

#### BBduk

[BBduk](https://jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/bbduk-guide/) is a filtering tool that removes specific sequences from the samples using a reference fasta file.
BBduk is built-in tool from BBmap.
It runs with [`--sequence_filter`](https://nf-co.re/magmap/parameters/#sequence_filter), and none of its output files are saved.
The number of reads left after filtering is in the `n_non_contaminated` column of `summary_tables/magmap.overall_stats.tsv.gz`.

### Filtering genomes

The Sourmash program can be used to prefilter genomes so that only genomes likely to be represented among the reads are passed to mapping.
In addition, Sourmash can be used to fetch remote genomes, see [usage docs](usage.md#genome-index-input).
No output from Sourmash is saved to `<outdir>` by default; the output is only used to select genomes for further processing.
Use [`--sourmash_save_sourmash`](https://nf-co.re/magmap/parameters/#sourmash_save_sourmash) to copy the `*.csv.gz` and `*.sbt.zip` output files (`*.sig` and `*.sig.zip` are not saved under `<outdir>` even with this parameter).

<details markdown="1">
<summary>Output files</summary>

- `sourmash/`
  - `*.csv.gz`: Comma-separated file with Sourmash statistics.
  - `missing_accessions.tsv`: Written when `--indexes` is used. Tab-separated file with the columns `accno` and `reason` for each selected remote genome that is not in the results. Holds only the header if all were fetched. A run with `--stop_after_selection` fetches nothing, so it lists no failed downloads; the run without it rewrites the file.

</details>

A remote genome selected by Sourmash is fetched only if the NCBI assembly summaries in [`--remote_genome_sources`](https://nf-co.re/magmap/parameters/#remote_genome_sources) hold a row for it with an `ftp_path`, and the download from there succeeds.
A genome that fails either step is left out of the run, with a warning, and listed in `sourmash/missing_accessions.tsv` with one of these reasons:

- `not in the assembly summaries` or `no ftp_path in the assembly summary`: typical causes are an index that is older than the summaries, accession names that are not from NCBI, and an index with `GCA_` accessions while `--remote_genome_sources` lists only the RefSeq (`GCF_`) summary, or the reverse.
- `download failed`: all attempts to fetch the genome failed. Running again with `-resume` tries it again.

### Prokka

[Prokka](https://github.com/tseemann/prokka) identifies ORFs in genomes for which a gff file is not provided and [`--annotator`](https://nf-co.re/magmap/parameters/#annotator) routes to it.
See [Bakta](#bakta) below for the alternative.
In addition to calling ORFs (done with Prodigal) Prokka will functionally annotate the ORFs.
To make it easier to reuse already annotated genomes in other projects, output from Prokka is directed to subdirectories of the directory specified with the [`--prokka_store_dir` parameter](https://nf-co.re/magmap/parameters/#prokka_store_dir) (by default `magmap_prokka` in the working directory for the pipeline run).
Genomes already found in the directory specified, will be skipped by the Prokka step.

<details markdown="1">
<summary>Output files</summary>

- `magmap_prokka/`
  - `<accno>/`
    - `*.ffn.gz`: nucleotide fasta file output
    - `*.faa.gz`: amino acid fasta file output
    - `*.gff.gz`: genome feature file output

</details>

### Bakta

[Bakta](https://github.com/oschwengers/bakta) is an alternative to Prokka for genomes lacking a gff, selected with [`--annotator bakta_supported_only` or `--annotator bakta_all`](https://nf-co.re/magmap/parameters/#annotator).
See [Choosing an annotator: Prokka or Bakta](usage.md#choosing-an-annotator-prokka-or-bakta) in the usage docs.
Bakta is only designed to annotate Bacteria; `bakta_supported_only` keeps Archaea (and genomes it can't classify by domain) on Prokka, while `bakta_all` sends everything to Bakta regardless.
As with Prokka, output is directed to subdirectories of the directory specified with [`--bakta_store_dir`](https://nf-co.re/magmap/parameters/#bakta_store_dir) (by default `magmap_bakta`), and genomes already found there are skipped.
The Bakta database itself is downloaded once into [`--bakta_db`](https://nf-co.re/magmap/parameters/#bakta_db) (by default `magmap_bakta_db`) and reused on subsequent runs.

<details markdown="1">
<summary>Output files</summary>

- `magmap_bakta/`
  - `<accno>/`
    - `*.ffn.gz`: nucleotide fasta file output
    - `*.faa.gz`: amino acid fasta file output
    - `*.gff3.gz`: genome feature file output
    - `*.tsv.gz`, `*.txt.gz`, `*.json.gz`, `*.embl.gz`, `*.gbff.gz`, `*.hypotheticals.*.gz`: Bakta's other native output formats

</details>

> [!WARNING]
> `--prokka_store_dir`/`--bakta_store_dir` are reused across pipeline runs; genomes already found there are skipped rather than re-annotated (see above).
> This means genomes accumulated in a store directory over time may have been annotated with _different_ versions of Prokka or Bakta, even though only a single, current version is reported in the collated `versions.yml`/MultiQC report.
> With [`--run_annotator_version_scan`](https://nf-co.re/magmap/parameters/#run_annotator_version_scan), the pipeline reports the version behind the annotation of each genome.
> See [Recording annotator versions](usage.md#recording-annotator-versions) in the usage docs.

### HMMER

With `--hmmdir` or `--hmmfiles`, [HMMER](http://hmmer.org/) `hmmsearch` searches the proteins of all selected genomes with each HMM profile.
The ranked hits are in `summary_tables/magmap.hmmrank.tsv.gz`, see [Summary tables](#summary-tables).

<details markdown="1">
<summary>Output files</summary>

- `hmmer/`
  - `<PROFILE>.tbl.gz`: hmmsearch per-sequence hit table for each profile.
  - `hits/<PROFILE>.fa.gz`: Protein FASTA, written with [seqtk](https://github.com/lh3/seqtk), with the proteins for which the profile has the highest score (`rank` 1 in `magmap.hmmrank.tsv.gz`).
    A protein with hits to several profiles is only in the file of its best profile.

</details>

### KofamScan

[KofamScan](https://github.com/takaram/kofam_scan) searches the proteins of each selected genome with the KOfam HMM profiles to assign KEGG Orthology (KO) identifiers.
It runs for every genome, also those that came with a gff file, and is skipped with [`--skip_kofamscan`](https://nf-co.re/magmap/parameters/#skip_kofamscan).
As for Prokka, the output of each genome is directed to the directory specified with [`--kofamscan_store_dir`](https://nf-co.re/magmap/parameters/#kofamscan_store_dir) (by default `magmap_kofamscan`), and genomes already found there are skipped.
The KOfam database is downloaded once into [`--kofam_dbpath`](https://nf-co.re/magmap/parameters/#kofam_dbpath) (by default `magmap_kofam_db`) and reused on subsequent runs.
The table with the hits of all genomes is in `summary_tables/magmap.kofamscan.tsv.gz`, see [Summary tables](#summary-tables).

<details markdown="1">
<summary>Output files</summary>

- `magmap_kofamscan/`
  - `<accno>.<source>.kofamscan.tsv.gz`: KofamScan's `detail-tsv` output for one genome, where `<source>` is `prokka`, `bakta` or `gffread`, the tool that made the proteins.

</details>

> [!WARNING]
> Genomes found in `--kofamscan_store_dir` are not annotated again, also after the KOfam database has been updated or the proteins of a genome have changed, for example after editing its GFF.
> The file name holds the tool that made the proteins, so switching between Prokka, Bakta and a GFF given with `--genomeinfo` annotates the genome again.
> Remove the files of the genomes to annotate again, or start from an empty store directory.

### Genome fetching

When the pipeline is run with one or more index files passed to [`--indexes`](https://nf-co.re/magmap/parameters/#indexes), remote genomes will be identified and downloaded to the directory specified by [`--genome_store_dir`](https://nf-co.re/magmap/parameters/#genome_store_dir) (by default `magmap_genomes` in the working directory for the pipeline run).
The exact behaviour is affected also by [--genomeset_mode](https://nf-co.re/magmap/parameters/#genomeset_mode) and [--species_preference](https://nf-co.re/magmap/parameters/#species_preference).

<details markdown="1">
<summary>Output files</summary>

- `bbmap/`
  - `*.genomes.txt`: Selected genomes, either for all samples or per sample depending on the `--genomeset_mode` parameter setting.
- `selection/`
  - `cache_manifest.tsv`: Written only with `--stop_after_selection`. The genome store files, the Prokka and Bakta store directories and the KofamScan result files that the run uses, with the columns `store` and `relpath`; see [Keeping the caches on another machine](usage.md#keeping-the-caches-on-another-machine).

</details>

### Quantification of genome features

#### BBmap

[BBMap](https://sourceforge.net/projects/bbmap/) is a splice-aware global aligner for DNA and RNA sequencing reads. It provides detailed alignment statistics including mapped read counts, insert size distribution, and error rates. For further reading and documentation see the [BBMap documentation](https://jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/bbmap-guide/).

Only logs and a manifest of the genome accessions included in each index are saved by default from the BBmap step.
To save the `.bam` files, use `--bbmap_save_bam`; to save the index, use `--bbmap_save_index`.
With `--genomeset_mode sample`, the index is built inside the alignment task of each sample and is not saved, so `--bbmap_save_index` has no effect.
With `--save_unaligned`, the reads without a hit are saved, together with input files for nf-core/taxprofiler, see [usage docs](usage.md#unaligned-reads-and-nf-coretaxprofiler).

<details markdown="1">
<summary>Output files</summary>

- `bbmap/`
  - `bam/`
    - `<SAMPLE>.bam`: bam file for `SAMPLE`
  - `logs/`
    - `<SAMPLE>.bbmap.log`: BBmap log for `SAMPLE`
  - `unaligned/` (with `--save_unaligned`)
    - `<SAMPLE>.unaligned_1.fastq.gz` and `<SAMPLE>.unaligned_2.fastq.gz`: pairs where neither mate has a hit
    - `<SAMPLE>.unaligned.fastq.gz`: reads without a hit, for single-end samples
  - `<SAMPLE or "all">.genomes.txt`: genome accessions included in the BBMap index used for `SAMPLE` (`--genomeset_mode sample`) or for the whole run (`all`, `--genomeset_mode joint`)
- `downstream_samplesheets/` (with `--save_unaligned`)
  - `taxprofiler_samples.csv`: nf-core/taxprofiler samplesheet of the unaligned reads
  - `taxprofiler_params.yml`: nf-core/taxprofiler params file pointing to the samplesheet

</details>

#### FeatureCounts

[featureCounts](https://subread.sourceforge.net/) is a highly efficient read summarization program that counts mapped reads for genomic features such as genes and transcripts. It provides read count matrices that serve as input for downstream differential expression analysis. For further reading and documentation see the [featureCounts documentation](https://subread.sourceforge.net/featureCounts.html).

<details markdown="1">
<summary>Output files</summary>

- `featurecounts/`
  - `<SAMPLE>.featureCounts.tsv`: Counts for `SAMPLE`, for all feature types together
  - `<SAMPLE>.featureCounts.tsv.summary`: Summary of counts for `SAMPLE`

</details>

#### Samtools

[Samtools](https://www.htslib.org) is a suite of programs for interacting with high-throughput sequencing data. It provides statistics on alignment quality, coverage, and read duplication. For further reading and documentation see the [Samtools documentation](http://www.htslib.org/doc/). The pipeline saves Samtools statistics for each alignment.

<details markdown="1">
<summary>Output files</summary>

- `samtools/`
  - `<SAMPLE>.flagstat`: Flagstat statistics for `SAMPLE`
  - `<SAMPLE>.idxstats`: Idxstats statistics for `SAMPLE`
  - `<SAMPLE>.stats`: Stats statistics for `SAMPLE`

</details>

## Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report_<timestamp>.html`, `execution_timeline_<timestamp>.html`, `execution_trace_<timestamp>.txt` and `pipeline_dag_<timestamp>.html`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `nf_core_magmap_software_mqc_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameters are used when running the pipeline.
  - Parameters used by the pipeline run: `params_<timestamp>.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.

### MultiQC

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

> [!NOTE]
> The report has one FastQC section for the raw reads, "FastQC (raw)", and one for the trimmed reads, "FastQC (trimmed)".
> The raw reads may contain adapter sequence and regions with low quality.
> Neither section is present with `--skip_fastqc`, and the trimmed section is also absent with `--skip_trimming`.
> The sections are split by the file names Trim Galore gives its FastQC reports, so a sample id that ends in `_trimmed` or `_val` can end up in the wrong section.
> A custom `--multiqc_config` is applied on top of the pipeline's own config, so the split stays.

The report also includes a "Genome selection" table with the number of local (user-provided) and remote (NCBI-fetched) genomes selected per genome set: one row per sample when `--genomeset_mode sample` is used, a single row for the whole run otherwise.
See `summary_tables/magmap.genome_selection.tsv.gz` for the full per-genome breakdown.

With `--run_annotator_version_scan`, an "Annotator versions" table gives the number of genomes per annotator and version, and for Bakta also per database.
