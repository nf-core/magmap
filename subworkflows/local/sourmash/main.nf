//
// Select genomes from the downstream analysis that are identified by Sourmash
//

include { SOURMASH_GATHER as GATHER_USER_GENOMES   } from '../../../modules/nf-core/sourmash/gather/main'
include { SOURMASH_GATHER as GATHER_REMOTE_GENOMES } from '../../../modules/nf-core/sourmash/gather/main'
include { SOURMASH_SKETCH as GENOME_SKETCH         } from '../../../modules/nf-core/sourmash/sketch/main'
include { SOURMASH_INDEX  as GENOME_INDEX          } from '../../../modules/nf-core/sourmash/index/main'
include { SOURMASH_SKETCH as SAMPLE_SKETCH         } from '../../../modules/nf-core/sourmash/sketch/main'
include { WGET as WGET_GENOME                      } from '../../../modules/nf-core/wget/main'
include { ASSEMBLYSUMMARY_FILTER                   } from '../../../modules/local/assemblysummary/filter/main'
include { TIDYVERSE_SELECTGENOMESPECIES            } from '../../../modules/local/tidyverse/selectgenomespecies/main'

workflow SOURMASH {
    take:
        ch_sample_reads             // Fastq files with reads for each sample [ val(meta), [ path(reads) ] ]
        ch_indexes                  // List of Sourmash indexes [ path(index) ]
        index_list                  // Value of the indexes param, used for if clauses
        ch_user_genomeinfo          // User provided genomes [ accno:, genome_fna:, genome_gff: ]
        ch_remote_genome_sources    // Paths to genome information in NCBI format, i.e. containing at least the assembly_accession and ftp_path fields: path(csvfile)
        species_preference          // String: 'all', 'local', 'completeness' or 'gtdb' to indicate preferred genome for a species
        ch_gtdb_metadata            // GTDB metadata files, used to resolve remote genome species and completeness/contamination
        ch_gtdbtk_metadata          // GTDB-Tk output files, used to resolve local genome species
        ch_checkm_metadata          // CheckM/CheckM2 output files, used to resolve local genome completeness/contamination
        ksize                       // K-mer size to use: val(odd_int)
        skip_sourmash               // Boolean that controls whether user-provided genomes are sketched, indexed and used in gathering genomes
        stop_after_selection        // Boolean: list the selected remote genomes by their URL instead of downloading them
        outdir                      // String: output directory

    main:
        ch_sample_sigs = channel.empty()
        if ( index_list || ! skip_sourmash ) {
            SAMPLE_SKETCH(ch_sample_reads, true)
            ch_sample_sigs = SAMPLE_SKETCH.out.signatures
        }

        ch_joint_user_genomes = ch_user_genomeinfo   // Narrowed to the Sourmash matches unless skip_sourmash
        if ( ! skip_sourmash ) {
            GENOME_SKETCH(ch_user_genomeinfo.map { it -> [ [ id: it.accno ], it.genome_fna ] }, true)

            ch_genome_sigs = GENOME_SKETCH.out.signatures
                .collect { _meta, sig -> sig }
                .map { sigs -> [ [ id: 'local-genomes' ], sigs ] }

            GENOME_INDEX(ch_genome_sigs, ksize)

            GATHER_USER_GENOMES(ch_sample_sigs, ch_genome_sigs, true, true, true, true)

            ch_joint_user_genomes = ch_user_genomeinfo
                .map { genome -> [ [ genome.accno ], genome ] }
                .join(
                    GATHER_USER_GENOMES.out.result
                        .map { _meta, csv -> csv }
                        .splitCsv( sep: ',', header: true, quote: '"')
                        .map { genome -> [ [ genome.name ], [ accno: genome.name ] ] }
                        .unique()
                )
                .map { g -> g[1] }
        }

        // May be narrowed down further below if species_preference is 'completeness' or 'gtdb',
        // in which case a local genome can lose out to a better-scoring remote one
        ch_joint_user_genomes_kept = ch_joint_user_genomes

        ch_joint_filtered_genomes  = ch_joint_user_genomes_kept
        ch_sample_filtered_genomes = ch_joint_user_genomes_kept
        ch_remote_genome_files     = channel.empty()

        if ( index_list ) {
            // One gather per sample and index: a single call with several samples and indexes
            // does not return the full set of hits.
            def i = -1
            ch_gather = ch_sample_sigs
                .combine(
                    ch_indexes.map { index -> i += 1; [ [ id: String.format("remoteidx_%02d", i) ], index ] }
                )

            GATHER_REMOTE_GENOMES(
                ch_gather.map { it -> [ it[0], it[1] ] },
                ch_gather.map { it -> [ it[2], it[3] ] },
                true, true, true, true
            )

            // The genomes that were selected by sourmash can either be local genomes provided by the user
            // with --genomeinfo, or genomes we need to fetch from NCBI

            // 1. Find the remote genomes that were selected
            // 1.1 Sample-specific set, "sample"
            ch_sample_remote_genomes = GATHER_REMOTE_GENOMES.out.result
                .splitCsv( sep: ',', header: true, quote: '"')
                .map { meta, genome ->
                    def matcher = ( genome.name =~ /^(GC[A-Z]_[0-9]+\.[0-9]+)/ )
                    return matcher ?
                        [ id: meta.id, accno: matcher[0][0] ] :
                        [ id: meta.id, accno: genome.name ]
                }

            // 1.2 Total set, "joint"
            ch_joint_remote_genomes = ch_sample_remote_genomes
                .map { g -> [ accno: g.accno ] }
                .unique()

            // If asked to prefer a genome per species, select which of the local/remote
            // candidates for each duplicated species to keep, before fetching remote ones.
            // 'local' never drops a local genome; 'completeness'/'gtdb' can.
            ch_joint_remote_genomes_for_fetch = ch_joint_remote_genomes
            if ( species_preference in ['local', 'completeness', 'gtdb'] ) {
                ch_local_accessions = ch_joint_user_genomes
                    .collectFile(name: 'local_accessions.txt', newLine: true) { g -> g.accno }
                ch_remote_candidates = ch_joint_remote_genomes
                    .collectFile(name: 'remote_candidates.txt', newLine: true) { g -> g.accno }

                TIDYVERSE_SELECTGENOMESPECIES(
                    ch_local_accessions,
                    ch_remote_candidates,
                    ch_gtdbtk_metadata.collect().ifEmpty([]),
                    ch_gtdb_metadata.collect().ifEmpty([]),
                    ch_checkm_metadata.collect().ifEmpty([]),
                    species_preference
                )

                ch_joint_remote_genomes_for_fetch = ch_joint_remote_genomes
                    .map { g -> [ g.accno, g ] }
                    .join(
                        TIDYVERSE_SELECTGENOMESPECIES.out.kept_remote
                            .splitText() { it.trim() }
                            .filter { it }
                            .map { accno -> [ accno, true ] }
                    )
                    .map { g -> g[1] }

                ch_joint_user_genomes_kept = ch_joint_user_genomes
                    .map { g -> [ g.accno, g ] }
                    .join(
                        TIDYVERSE_SELECTGENOMESPECIES.out.kept_local
                            .splitText() { it.trim() }
                            .filter { it }
                            .map { accno -> [ accno, true ] }
                    )
                    .map { g -> g[1] }
            }

            // 2. Fetch NCBI genomes
            ASSEMBLYSUMMARY_FILTER(
                ch_joint_remote_genomes_for_fetch
                    .collectFile(name: 'remote_accessions.txt', newLine: true) { g -> g.accno },
                ch_remote_genome_sources.collect()
            )

            ch_ncbi_genomeinfo = ASSEMBLYSUMMARY_FILTER.out.tsv
                .splitCsv(header: true, sep: '\t')
                .map { row ->
                    [
                        accno: row.accno,
                        genome_fna: "${row.ftp_path}/${row.ftp_path - ~/\/$/ - ~/.*\//}_genomic.fna.gz",
                        genome_gff: ""
                    ]
                }

            ch_genomes_to_fetch = ch_joint_remote_genomes_for_fetch
                .map { genome -> [ [ genome.accno ] ] }
                .join(
                    ch_ncbi_genomeinfo
                        .map { genome -> [ [ genome.accno ], genome ] }
                )
                .map { genome -> [ [ id: genome[1].accno ], genome[1].genome_fna ] }

            if ( stop_after_selection ) {
                // The URL names the file the download would store, so the genome is listed without fetching it
                ch_remote_genome_files = ch_genomes_to_fetch.map { meta, url -> [ meta, file(url, glob: false) ] }
            } else {
                WGET_GENOME(ch_genomes_to_fetch)
                ch_remote_genome_files = WGET_GENOME.out.outfile
            }

            // WGET_GENOME ignores a download that keeps failing, so compare what was asked for with what arrived.
            // unique(): an accession found in two summaries has two rows, which the join would count as one failure.
            ch_failed_downloads = channel.empty()
            if ( !stop_after_selection ) {
                ch_failed_downloads = ch_ncbi_genomeinfo
                    .map { genome -> [ genome.accno, true ] }
                    .unique()
                    .join(ch_remote_genome_files.map { meta, _fna -> [ meta.id, true ] }, remainder: true)
                    .filter { row -> !row[2] }
                    .map { row -> [ accno: row[0], reason: 'download failed' ] }
            }

            // An index can hit a --genomeinfo genome too. That one is in the results although there is nothing to fetch.
            ch_missing_genomes = ASSEMBLYSUMMARY_FILTER.out.missing
                .splitCsv(header: true, sep: '\t')
                .mix(ch_failed_downloads)
                .combine(ch_joint_user_genomes_kept.map { g -> g.accno }.toList().map { accnos -> [ accnos.toSet() ] })
                .filter { row, local_accnos -> !(row.accno in local_accnos) }
                .map { row, _local_accnos -> row }
                .toList()

            ch_missing_genomes
                .map { rows -> ([ 'accno\treason' ] + rows.collect { row -> "${row.accno}\t${row.reason}" }.sort()).join('\n') + '\n' }
                .collectFile(name: 'missing_accessions.tsv', storeDir: "${outdir}/sourmash")

            ch_missing_genomes
                .filter { rows -> rows }
                .subscribe { rows ->
                    def shown = rows.take(10).collect { row -> "${row.accno} (${row.reason})" }.join(', ')
                    log.warn("${rows.size()} selected remote genome(s) are left out: ${shown}${rows.size() > 10 ? ', ...' : ''}. All are listed in sourmash/missing_accessions.tsv in the output directory.")
                }

            // Make a cartesian product of samples and the (possibly species-filtered) user
            // genomes, i.e. surviving user genomes are provided to all samples
            ch_sample_user_genomes_kept = ch_sample_reads
                .map { sample -> [ id: sample[0].id ] }
                .combine(ch_joint_user_genomes_kept)

            // 3. Mix the local and the newly fetched NCBI genomes
            // 3.1 Sample specific sets
            ch_sample_filtered_genomes = ch_sample_remote_genomes
                .map { g -> [ [ id: g.accno ], g ] }
                .combine(ch_remote_genome_files, by: 0)
                .map { g -> [ [  id: g[1].id ], [ accno: g[1].accno, g_fna: g[2] ] ] }
                .mix(ch_sample_user_genomes_kept)

            // 3.2 Total set, "joint"
            ch_joint_filtered_genomes = ch_joint_user_genomes_kept
                .mix(
                    ch_remote_genome_files
                        .map { genome -> [ accno: genome[0].id, genome_fna: genome[1] ] }
                )
        }

        // Accessions of local genomes kept in the run (one run-wide list), used to tell
        // local and remote genomes apart in the genome-selection MultiQC summary
        ch_local_accessions_kept = ch_joint_user_genomes_kept
            .map { g -> g.accno }
            .collect()
            .ifEmpty([])

    emit:
        joint_filtered_genomes  = ch_joint_filtered_genomes
        sample_filtered_genomes = ch_sample_filtered_genomes
        local_accessions        = ch_local_accessions_kept
        remote_genome_files     = ch_remote_genome_files // [ val(meta), path(fna) ] of the remote genomes; in stop mode the files are remote URLs and nothing is downloaded
}
