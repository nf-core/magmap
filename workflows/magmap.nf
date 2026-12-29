/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { BAKTA                                   } from '../subworkflows/local/bakta'
include { BAM_SORT_STATS_SAMTOOLS                } from '../subworkflows/nf-core/bam_sort_stats_samtools'
include { BBMAP_ALIGN                            } from '../modules/nf-core/bbmap/align'
include { BBMAP_BBDUK                            } from '../modules/nf-core/bbmap/bbduk'
include { CAT_FASTQ            	                 } from '../modules/nf-core/cat/fastq'
include { CAT_MANY as CAT_FAA                    } from '../modules/local/cat/many'
include { CAT_MANY as CAT_GFF                    } from '../modules/local/cat/many'
include { GENOMES2ORFS                           } from '../modules/local/genomes2orfs'
include { CATPROKKATSVS        	                 } from '../modules/local/catprokkatsvs'
include { CHECK_DUPLICATES                       } from '../modules/local/check_duplicates'
include { COLLECT_ANNOTATORVERSIONS               } from '../modules/local/collect/annotatorversions'
include { COLLECT_GENOMESELECTION                } from '../modules/local/collect/genomeselection'
include { COLLECT_UNASSIGNEDCOUNTS               } from '../modules/local/collect/unassignedcounts'
include { CREATE_BBMAP_INDEX                     } from '../subworkflows/local/create_bbmap_index'
include { CUSTOM_COLLECTFEATURECOUNTS            } from '../modules/nf-core/custom/collectfeaturecounts/main'
include { CUSTOM_COLLECTSTATS                    } from '../modules/nf-core/custom/collectstats/main'
include { CUSTOM_COUNTANNOTATED                  } from '../modules/nf-core/custom/countannotated/main'
include { DUCKDB_JOINFEATURECOUNTSACCNO          } from '../modules/local/duckdb/joinfeaturecountsaccno'
include { DUCKDB_SPLITFEATURECOUNTS              } from '../modules/local/duckdb/splitfeaturecounts'
include { DUCKDB_TABLE2PARQUET                   } from '../modules/nf-core/duckdb/table2parquet'
include { FASTA_HMMSEARCH_RANK_FASTAS            } from '../subworkflows/nf-core/fasta_hmmsearch_rank_fastas'
include { FASTQC                                 } from '../modules/nf-core/fastqc'
include { FASTQC_TRIMGALORE                      } from '../subworkflows/local/fastqc_trimgalore'
include { GFFREAD                                } from '../modules/nf-core/gffread'
include { methodsDescriptionText                 } from '../subworkflows/local/utils_nfcore_magmap_pipeline'
include { MULTIQC                                } from '../modules/nf-core/multiqc'
include { paramsSummaryMap                       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc                   } from '../subworkflows/nf-core/utils_nfcore_pipeline/'
include { PIPELINE_COMPLETION                    } from '../subworkflows/local/utils_nfcore_magmap_pipeline'
include { PIPELINE_INITIALISATION                } from '../subworkflows/local/utils_nfcore_magmap_pipeline'
include { PROKKA                                 } from '../modules/nf-core/prokka'
include { PROKKA_VERSION                         } from '../modules/local/prokka_version'
include { PROKKAGFF2TSV                          } from '../modules/local/prokkagff2tsv'
include { RENAME_CONTIGS                         } from '../modules/local/rename_contigs'
include { softwareVersionsToYAML                 } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { KOFAMSCAN                              } from '../subworkflows/local/kofamscan'
include { SAMTOOLS_FASTQ                          } from '../modules/nf-core/samtools/fastq'
include { SOURMASH                               } from '../subworkflows/local/sourmash'
include { SUBREAD_FEATURECOUNTS as FEATURECOUNTS } from '../modules/nf-core/subread/featurecounts'
include { TIDYVERSE_JOINHMMRANKACCNO             } from '../modules/local/tidyverse/joinhmmrankaccno'
include { TIDYVERSE_JOINMETADATA                 } from '../modules/local/tidyverse/joinmetadata/'
include { TIDYVERSE_SELECTANNOTATOR              } from '../modules/local/tidyverse/selectannotator/'
include { validateInputSamplesheet               } from '../subworkflows/local/utils_nfcore_magmap_pipeline'
include { bbmapMappedPercent                     } from '../subworkflows/local/utils_nfcore_magmap_pipeline'
include { annotationSource                       } from '../subworkflows/local/utils_nfcore_magmap_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow MAGMAP {

    take:
    ch_samplesheet              // channel: samplesheet read in from --input
    ch_genomeinfo               // channel: genome information sheet read in from --genomeinfo
    ch_remote_genome_sources    // channel: paths to NCBI-style genome summary files
    ch_indexes                  // channel: user-provided Sourmash indexes
    index_list                  //  string: value of the indexes params, used for if clauses in the SOURMASH subworkflow
    sequence_filter             //  string: fasta file for BBDuk
    ch_gtdb_metadata            // channel: GTDB metadata files
    ch_gtdbtk_metadata          // channel: GTDB-Tk metadata files
    ch_checkm_metadata          // channel: CheckM/CheckM2 metadata files
    genomeset_mode              //  string: Either 'joint' for mapping samples against all genomes, or 'sample' to map to sample-specific sets
    species_preference          //  string: 'all' to select all genomes for a species or 'local', 'completeness' or 'gtdb' to prefer one according to different criteria
    annotator                   //  string: 'prokka', 'bakta_supported_only' or 'bakta_all'; which tool(s) to annotate genomes lacking a GFF with
    skip_sourmash               // boolean: run Sourmash or not
    stop_after_selection        // boolean: write the cache manifest after genome selection and stop
    skip_kofamscan              // boolean: skip the KofamScan annotation of the proteins
    run_annotator_version_scan  // boolean: record the annotator version of each genome
    save_unaligned              // boolean: save reads without a hit and write nf-core/taxprofiler input files
    kofam_ko_list_url           //  string: URL or path of the KOfam ko_list.gz file
    kofam_profiles_url          //  string: URL or path of the KOfam profiles.tar.gz archive
    sourmash_ksize              // integer
    ch_features                 // channel: list of feature types to call
    ch_hmms                     // channel: [ val(meta), path(hmm) ]: HMM profiles to search the proteins with
    skip_fastqc                 // boolean
    skip_qc                     // boolean
    skip_trimming               // boolean
    save_parquet                // boolean: also write summary tables as Parquet
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir                      //  string: output directory

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // Check presence of duplicates contigs in the local genome collection
    //
    ch_check_duplicates = ch_genomeinfo
        .collect { g -> g.genome_fna }
        .map { g -> [ [ id: "local-genomes" ], g ] }

    CHECK_DUPLICATES(ch_check_duplicates)

    ch_duplicates = CHECK_DUPLICATES.out.duplicate_genomes
        .flatMap { it -> it.tokenize('\n') }
        .map { fname -> [ fname.replaceAll(/.*\//, ''), true ] }
    ch_genomes_pre_renaming = ch_genomeinfo
        .map { row -> [ row.genome_fna.getName(), row ] }
        .join(ch_duplicates, remainder: true)
        .map { row -> [ row[1], row[2] ] }
        .branch { row ->
            needs_renaming: row[1]
                return row[0]
            names_ok:       true
                return row[0]
        }

    RENAME_CONTIGS(
        ch_genomes_pre_renaming.needs_renaming
            .map { g -> [ [ id: g.accno ], g.genome_fna ] }
    )

    ch_genomes_post_renaming = RENAME_CONTIGS.out.renamed_contigs
        .map { g -> [ accno: g[0].id, genome_fna: g[1], genome_gff: [] ] }
        .mix(ch_genomes_pre_renaming.names_ok)

    //
    // Group the runs of each sample, to concatenate samples with several
    //
    ch_short_reads_forcat = ch_samplesheet
        .map { meta, reads ->
            def meta_new = meta - meta.subMap('run')
            [meta_new, reads]
        }
        .groupTuple()
        .branch { _meta, reads ->
            cat: reads.size() >= 2
            skip_cat: true
        }

    if ( skip_qc ) {
        log.warn("--skip_qc is deprecated and will be removed in 2.0, use --skip_fastqc instead")
    }

    //
    // MODULE: Run FastQC on the raw reads
    //
    if ( !( skip_fastqc || skip_qc ) ) {
        FASTQC(ch_samplesheet)
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect{ it -> it[1] })
    }

    //
    // MODULE: Concatenate FastQ files from same sample if required
    //
    CAT_FASTQ (ch_short_reads_forcat.cat.map { meta, reads -> [meta, reads.flatten()] })

    // Unnest the reads of samples that skip CAT_FASTQ, to match its output shape
    ch_short_reads_catskipped = ch_short_reads_forcat.skip_cat.map { meta, reads ->
        def new_reads = meta.single_end ? reads[0] : reads.flatten()
            [meta, new_reads]
    }

    ch_short_reads = channel.empty()
    ch_short_reads = CAT_FASTQ.out.reads.mix(ch_short_reads_catskipped)

    //
    // SUBWORKFLOW: Read QC and trim adapters
    //
    FASTQC_TRIMGALORE (
        ch_short_reads,
        skip_trimming
    )
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIMGALORE.out.trim_zip.collect{ it -> it[1] })

    ch_collect_stats = ch_short_reads
        .collect { meta, _fasta -> meta }
        .map { reads -> [ [ id: 'magmap' ], reads ] }

    if ( skip_trimming ) {
        ch_collect_stats = ch_collect_stats
            .map { meta, samples -> [ meta, samples, [] ] }

    } else {
        ch_collect_stats = ch_collect_stats
            .combine(
                FASTQC_TRIMGALORE.out.trim_log
                    .collect { _meta, report ->
                        if ( report in List ) {
                            report[0]
                        } else {
                            report
                        }
                    }
                    .map { it -> [ it ] }
            )
    }

    //
    // MODULE: Run BBDuk to clean out whatever sequences the user supplied via --sequence_filter
    //
    if ( sequence_filter ) {
        BBMAP_BBDUK(FASTQC_TRIMGALORE.out.reads, sequence_filter)

        ch_clean_reads = BBMAP_BBDUK.out.reads
        ch_bbduk_logs = BBMAP_BBDUK.out.log.collect { it -> it[1] }.map { it -> [ it ] }
        ch_collect_stats = ch_collect_stats
            .combine(ch_bbduk_logs)
        ch_multiqc_files = ch_multiqc_files.mix(BBMAP_BBDUK.out.log.collect{ _meta, log -> log })
    } else {
        ch_clean_reads = FASTQC_TRIMGALORE.out.reads
        ch_bbduk_logs = channel.empty()
        ch_collect_stats = ch_collect_stats
            .map { it -> [ it[0], it[1], it[2], [] ] }
    }

    //
    // SUBWORKFLOW: Use SOURMASH on sample reads and genomes to reduce the number of the latter
    //
    SOURMASH(
        ch_clean_reads,
        ch_indexes,
        index_list,
        ch_genomes_post_renaming,
        ch_remote_genome_sources,
        species_preference,
        ch_gtdb_metadata,
        ch_gtdbtk_metadata,
        ch_checkm_metadata,
        sourmash_ksize,
        skip_sourmash,
        stop_after_selection,
        outdir
    )
    ch_genomes = SOURMASH.out.joint_filtered_genomes

    //
    // MODULE: Join and filter genome metadata
    //
    TIDYVERSE_JOINMETADATA(
        ch_genomes
            .collectFile(
                name: 'selected_genomes.tsv',
                newLine: true
            ) { genome_record -> genome_record.accno },
        ch_gtdb_metadata.collect().ifEmpty([]),
        ch_gtdbtk_metadata.collect().ifEmpty([]),
        ch_checkm_metadata.collect().ifEmpty([])
    )

    //
    // MODULE: Prokka/Bakta - get gff for all genomes that lack it
    //

    // Find genomes without gff file, and split them between Prokka and Bakta according to
    // --annotator and, for 'bakta_supported_only', each genome's GTDB domain classification
    ch_no_gff = ch_genomes
        .filter { g -> ! g.genome_gff }
        .map { g -> [ [ id: g.accno ], g.genome_fna ] }

    if ( annotator == 'prokka' ) {
        ch_no_gff_prokka = ch_no_gff
        ch_no_gff_bakta  = channel.empty()
    } else {
        TIDYVERSE_SELECTANNOTATOR(
            ch_no_gff.collectFile(name: 'no_gff_accessions.txt', newLine: true) { meta, _fna -> meta.id },
            TIDYVERSE_JOINMETADATA.out.genome_metadata,
            annotator
        )

        // Warn once about genomes that bakta_supported_only could not classify by domain
        // and routed to Prokka
        TIDYVERSE_SELECTANNOTATOR.out.unclassified_accessions
            .splitText() { it.trim() }
            .filter { it }
            .collect()
            .subscribe { accnos ->
                if ( accnos ) {
                    log.warn "--annotator ${annotator}: could not determine a GTDB domain for ${accnos.size()} genome(s) lacking a GFF (${accnos.join(', ')}); routed to Prokka instead of Bakta. Provide --gtdb_metadata/--gtdbtk_metadata covering these genomes to use Bakta for them."
                }
            }

        ch_no_gff_keyed = ch_no_gff.map { meta, fna -> [ meta.id, meta, fna ] }

        ch_no_gff_bakta = ch_no_gff_keyed
            .join(
                TIDYVERSE_SELECTANNOTATOR.out.bakta_accessions
                    .splitText() { it.trim() }
                    .filter { it }
                    .map { accno -> [ accno, true ] }
            )
            .map { _accno, meta, fna, _kept -> [ meta, fna ] }

        ch_no_gff_prokka = ch_no_gff_keyed
            .join(
                TIDYVERSE_SELECTANNOTATOR.out.prokka_accessions
                    .splitText() { it.trim() }
                    .filter { it }
                    .map { accno -> [ accno, true ] }
            )
            .map { _accno, meta, fna, _kept -> [ meta, fna ] }
    }

    //
    // Cache manifest: the store entries the run uses (files in the genome and KofamScan stores, one directory per accession in the annotation stores)
    //
    if ( stop_after_selection ) {
        ch_manifest_lines = SOURMASH.out.remote_genome_files
            .map { _meta, fna -> "genomes\t${fna.name}" }
            .mix(ch_no_gff_prokka.map { meta, _fna -> "prokka\t${meta.id}" })
            .mix(ch_no_gff_bakta.map { meta, _fna -> "bakta\t${meta.id}" })
        if ( !skip_kofamscan ) {
            ch_manifest_lines = ch_manifest_lines
                .mix(ch_genomes.filter { g -> g.genome_gff }.map { g -> "kofamscan\t${g.accno}.gffread.kofamscan.tsv.gz" })
                .mix(ch_no_gff_prokka.map { meta, _fna -> "kofamscan\t${meta.id}.prokka.kofamscan.tsv.gz" })
                .mix(ch_no_gff_bakta.map { meta, _fna -> "kofamscan\t${meta.id}.bakta.kofamscan.tsv.gz" })
        }
        ch_manifest_lines
            .unique()
            .ifEmpty('')
            .collectFile(name: 'cache_manifest.tsv', storeDir: "${outdir}/selection", seed: 'store\trelpath', sort: true, newLine: true)
            .subscribe { manifest ->
                log.info "Genome selection is done and the cache entries the run needs are listed in ${manifest}. Sync them, then run the same command without --stop_after_selection and with -resume."
            }
    }

    def ch_multiqc_report = channel.empty()
    if ( !stop_after_selection ) {
        PROKKA(ch_no_gff_prokka, [], [])
        ch_multiqc_files = ch_multiqc_files.mix(PROKKA.out.log.collect{ _meta, log -> log })
        if ( annotator != 'bakta_all' ) {
            PROKKA_VERSION()
        }

        ch_bakta_fna = channel.empty()
        ch_bakta_gff = channel.empty()
        ch_bakta_faa = channel.empty()
        if ( annotator != 'prokka' ) {
            BAKTA(ch_no_gff_bakta)
            ch_bakta_fna = BAKTA.out.fna
            ch_bakta_gff = BAKTA.out.gff
            ch_bakta_faa = BAKTA.out.faa
            ch_multiqc_files = ch_multiqc_files.mix(BAKTA.out.txt.collect{ _meta, txt -> txt })
        }

        PROKKAGFF2TSV(
            ch_genomes.filter { g -> g.genome_gff }.map { g -> [ [ id: g.accno ], g.genome_gff ] }
                .mix(ch_bakta_gff)
        )

        CATPROKKATSVS(
            PROKKA.out.tsv
                .map { t -> t[1] }
                .mix(
                    PROKKAGFF2TSV.out.tsv.map { t -> t[1] }
                )
                .collect()
                .map { t -> [ [ id: 'magmap' ], t ] }
        )

        //
        // MODULE: Record the annotator version behind the annotation of each genome
        //
        ch_annotator_versions_tsv = channel.empty()
        if ( run_annotator_version_scan ) {
            ch_annotated_genomes = PROKKA.out.log
                .map { meta, log_file -> "${meta.id}\tprokka\t${annotationSource(log_file, workflow.start)}" }
                .mix(ch_bakta_gff.map { meta, gff -> "${meta.id}\tbakta\t${annotationSource(gff, workflow.start)}" })
                .mix(ch_genomes.filter { g -> g.genome_gff }.map { g -> "${g.accno}\tprovided GFF\tgenomeinfo" })
                .collectFile(name: 'annotated_genomes.tsv', newLine: true, sort: true)
                .map { f -> [ [ id: 'magmap' ], f ] }

            COLLECT_ANNOTATORVERSIONS(
                ch_annotated_genomes,
                PROKKA.out.log.map { _meta, log_file -> log_file }.collect().ifEmpty([]),
                ch_bakta_gff.map { _meta, gff -> gff }.collect().ifEmpty([])
            )
            ch_annotator_versions_tsv = COLLECT_ANNOTATORVERSIONS.out.tsv.map { _meta, tsv -> tsv }
            ch_multiqc_files = ch_multiqc_files.mix(COLLECT_ANNOTATORVERSIONS.out.multiqc.collect { _meta, tsv -> tsv })
        }

        // Mix genome entries that were not sent to Prokka/Bakta with those that were
        ch_collected_genomes = ch_genomes
            .filter { g -> g.genome_gff }
            .mix(
                PROKKA.out.fna
                    .join(PROKKA.out.gff)
                    .map { meta, fna, gff -> [ accno: meta.id  , genome_fna: fna, genome_gff: gff ] }
            )
            .mix(
                ch_bakta_fna
                    .join(ch_bakta_gff)
                    .map { meta, fna, gff -> [ accno: meta.id  , genome_fna: fna, genome_gff: gff ] }
            )

        if ( genomeset_mode == 'joint' ) {
            //
            // SUBWORKFLOW: Concatenate the genome fasta files and create a BBMap index
            //
            CREATE_BBMAP_INDEX(
                ch_collected_genomes
                    .map { it -> [ it.accno, it.genome_fna ] }
                    .toList()
                    .map { pairs -> [ [ id: 'all' ], pairs.collect { it[0] }, pairs.collect { it[1] } ] },
                true
            )

            //
            // BBMAP ALIGN. Call BBMap with the index once per sample
            //
            BBMAP_ALIGN(ch_clean_reads, CREATE_BBMAP_INDEX.out.index.map { index -> index[1] })
            ch_multiqc_files = ch_multiqc_files.mix(BBMAP_ALIGN.out.log.collect{ _meta, log -> log })
        } else if ( genomeset_mode == 'sample' ) {
            ch_fnas_to_index = SOURMASH.out.sample_filtered_genomes
                .map { g -> [ [ accno: g[1].accno ], [ id: g[0].id, accno: g[1].accno ] ] }
                .combine(ch_collected_genomes.map { g -> [ [ accno: g.accno ], g ] }, by: 0)
                .map { g -> [ [ id: g[1].id ], g[2].accno, g[2].genome_fna ] }
                .groupTuple()

            //
            // SUBWORKFLOW: Concatenate the genome fasta files of each sample; BBMAP_ALIGN builds the index
            //
            CREATE_BBMAP_INDEX(ch_fnas_to_index, false)

            //
            // BBMAP ALIGN. Call BBMap with the index once per sample
            //

            // Make sure the correct index is sent with each sample
            ch_reads_and_indices = ch_clean_reads
                .map { r -> [ [ id: r[0].id ], r[0], r[1] ] }
                .join(CREATE_BBMAP_INDEX.out.index)

            BBMAP_ALIGN(
                ch_reads_and_indices.map { ri -> [ ri[1], ri[2] ] },
                ch_reads_and_indices.map { ri -> ri[3] }
            )
            ch_multiqc_files = ch_multiqc_files.mix(BBMAP_ALIGN.out.log.collect { _meta, log -> log })
        }

        // A resumed run prints the rate of every cached sample again
        BBMAP_ALIGN.out.log.subscribe { meta, logfile ->
            def rate = bbmapMappedPercent(logfile)
            log.info "[BBMap] ${meta.id}: ${rate ? rate + ' mapped' : 'no mapping rate in the log'}"
        }

        //
        // MODULE: Extract the reads without a hit and write nf-core/taxprofiler input files
        //
        if ( save_unaligned ) {
            SAMTOOLS_FASTQ(BBMAP_ALIGN.out.bam, false)

            def unaligned_dir = "${file(outdir).toUriString()}/bbmap/unaligned"

            // samtools writes single-end reads to the "other" file, which is published without that suffix
            SAMTOOLS_FASTQ.out.fastq
                .filter { meta, _reads -> !meta.single_end }
                .map { meta, reads -> [ meta.id, reads.collect { r -> "${unaligned_dir}/${r.name}" } ] }
                .mix(
                    SAMTOOLS_FASTQ.out.other
                        .filter { meta, _reads -> meta.single_end }
                        .map { meta, reads -> [ meta.id, [ "${unaligned_dir}/${reads.name.replaceFirst(/_other\.fastq\.gz$/, '.fastq.gz')}", '' ] ] }
                )
                .map { id, fastqs -> "${id},${id},ILLUMINA,${fastqs[0]},${fastqs[1]}," }
                .collectFile(
                    name: 'taxprofiler_samples.csv',
                    storeDir: "${outdir}/downstream_samplesheets",
                    seed: 'sample,run_accession,instrument_platform,fastq_1,fastq_2,fasta',
                    sort: true,
                    newLine: true
                )

            // Absolute path: -params-file resolves a relative one against the launch directory
            channel.of("input: '${file(outdir).toUriString()}/downstream_samplesheets/taxprofiler_samples.csv'", 'perform_shortread_qc: false')
                .collectFile(name: 'taxprofiler_params.yml', storeDir: "${outdir}/downstream_samplesheets", sort: false, newLine: true)
        }

        //
        // Publish the genome accessions of each BBMap index: one file for the run in 'joint'
        // mode, one per sample in 'sample' mode. Also the input to COLLECT_GENOMESELECTION.
        //
        ch_genome_accnos_files = CREATE_BBMAP_INDEX.out.genome_accnos
            .collectFile(storeDir: "${outdir}/bbmap") { meta, accnos ->
                [ "${meta.id}.genomes.txt", accnos.sort().join('\n') + '\n' ]
            }

        //
        // MODULE: Summarise local vs remote genome selection for the MultiQC report
        //
        COLLECT_GENOMESELECTION(
            ch_genome_accnos_files.collect().map { files -> [ [ id: 'magmap' ], files ] },
            SOURMASH.out.local_accessions
        )
        ch_multiqc_files = ch_multiqc_files.mix(COLLECT_GENOMESELECTION.out.multiqc.collect { _meta, tsv -> tsv })

        //
        // MODULE: Concatenate gff files
        //
        CAT_GFF([id: 'genomes'], ch_collected_genomes.map { genome -> genome.genome_gff }.collect())

        //
        // MODULE: Translate genomes that came with a gff, and concatenate with Prokka/Bakta proteins
        //
        ch_genomes
            .filter { g -> g.genome_gff }
            .multiMap { g ->
                gff:   [ [ id: g.accno ], g.genome_gff ]
                fasta: g.genome_fna
            }
            .set { ch_gffread }
        GFFREAD(ch_gffread.gff, ch_gffread.fasta)
        ch_genome_proteins = PROKKA.out.faa.map { meta, faa -> [ meta + [ source: 'prokka' ], faa ] }
            .mix(ch_bakta_faa.map { meta, faa -> [ meta + [ source: 'bakta' ], faa ] })
            .mix(GFFREAD.out.gffread_fasta.map { meta, faa -> [ meta + [ source: 'gffread' ], faa ] })
        CAT_FAA(
            [ id: 'magmap.proteins.faa' ],
            ch_genome_proteins.map { _meta, faa -> faa }.collect()
        )

        //
        // SUBWORKFLOW: Annotate the proteins of each genome with KofamScan
        //
        ch_kofamscan_tsv = channel.empty()
        ch_kofamscan_best_tsv = channel.empty()
        if ( !skip_kofamscan ) {
            KOFAMSCAN( ch_genome_proteins, kofam_ko_list_url, kofam_profiles_url )
            ch_kofamscan_tsv = KOFAMSCAN.out.tsv.map { _meta, tsv -> tsv }
            ch_kofamscan_best_tsv = KOFAMSCAN.out.best_tsv.map { _meta, tsv -> tsv }
        }

        //
        // MODULE: Create an index file from genome accnos to feature prefixes
        //
        GENOMES2ORFS(ch_collected_genomes.map { genome -> genome.genome_gff }.collect().map { genomes -> [ [ id: 'genomes' ], genomes ] })

        //
        // SUBWORKFLOW: Search the proteins with HMM profiles
        //
        FASTA_HMMSEARCH_RANK_FASTAS(
            ch_hmms,
            CAT_FAA.out.concatenated_files.map { _meta, faa -> faa },
            false
        )

        TIDYVERSE_JOINHMMRANKACCNO(
            FASTA_HMMSEARCH_RANK_FASTAS.out.hmmrank,
            GENOMES2ORFS.out.genomes2orfs.map { _meta, g2orfs -> g2orfs }
        )

        //
        // SUBWORKFLOW: sort bam file and produce statistics
        //
        // No reference: a per-sample fasta would pair with another sample's BAM, and the stats do not use it.
        ch_no_reference = channel.value([ [:], [], [] ])

        BAM_SORT_STATS_SAMTOOLS(BBMAP_ALIGN.out.bam, ch_no_reference)

        ch_stage_counts = BAM_SORT_STATS_SAMTOOLS.out.bam
            .combine(CAT_GFF.out.concatenated_files.map { it -> it[1] })

        ch_collect_stats = ch_collect_stats
            .combine(BAM_SORT_STATS_SAMTOOLS.out.idxstats.collect { it -> it[1]}.map { it -> [ it ] })

        //
        // MODULE: FeatureCounts, one call per sample counting all requested feature types together
        //
        ch_features_joined = ch_features.collect().map { it -> it.join(',') }

        ch_featurecounts = ch_stage_counts
            .combine(ch_features_joined)
            .map { meta, bam, gff, features ->
                [ meta + [feature: features], bam, gff ]
            }

        FEATURECOUNTS(ch_featurecounts)
        ch_multiqc_files = ch_multiqc_files.mix(
            FEATURECOUNTS.out.summary
                .map { meta, summary ->
                    // quoteReplacement() stops '$' or '\' in meta.id being read as a backreference
                    def content = summary.text.replaceAll(/\S+\.sorted\.bam/, java.util.regex.Matcher.quoteReplacement(meta.id))
                    [ "${meta.id}.featureCounts.tsv.summary", content ]
                }
                .collectFile { name, content -> [ name, content ] }
                .collect()
            )

        //
        // MODULE: Record Unassigned_NoFeatures/Unassigned_Ambiguity counts for the overall stats table
        //
        COLLECT_UNASSIGNEDCOUNTS(
            FEATURECOUNTS.out.summary
                .map { _meta, summary -> summary }
                .collect()
                .map { it -> [ [ id: 'magmap' ], it ] }
        )

        // Split the combined FeatureCounts output into per-feature-type files using the
        // CATPROKKATSVS orf-to-ftype mapping.
        DUCKDB_SPLITFEATURECOUNTS(
            FEATURECOUNTS.out.counts,
            CATPROKKATSVS.out.tsv.map { _meta, tsv -> tsv }
        )

        //
        // MODULE: Collect featurecounts output counts in one table
        //
        ch_collect_featurecounts = DUCKDB_SPLITFEATURECOUNTS.out.counts
            .flatMap { meta, files ->
                // A single feature type emits a Path, not a List, and Path is Iterable over its
                // segments; force a List so collect{} does not walk directory components.
                def fileList = files instanceof List ? files : [files]
                fileList.collect { f ->
                    // Anchor on the fixed suffix; sample IDs may contain dots (e.g. "Station1.Rep2").
                    def feature = f.name.replaceFirst(/\.featureCounts\.tsv$/, '').tokenize('.').last()
                    [ meta + [feature: feature], f ]
                }
            }
            .map { meta, file -> [ meta.feature, [meta, file] ] }
            .groupTuple()
            .map { feature, data ->
                def metas = data.collect { it -> it[0] }
                def files = data.collect { it -> it[1] }
                [ metas[0] + [feature: feature], files ]
            }
            .map { meta, data ->
                [ [id: meta.feature ], data ]
            }

        CUSTOM_COLLECTFEATURECOUNTS(ch_collect_featurecounts)

        // CUSTOM_COLLECTFEATURECOUNTS is shared with other pipelines, so the accno join stays a separate local step.
        DUCKDB_JOINFEATURECOUNTSACCNO(
            CUSTOM_COLLECTFEATURECOUNTS.out.counts,
            GENOMES2ORFS.out.genomes2orfs.map { _m, g2orfs -> g2orfs }
        )
        ch_fcs_for_stats      = DUCKDB_JOINFEATURECOUNTSACCNO.out.counts
            .map { _meta, tsv -> tsv }
            .mix(COLLECT_UNASSIGNEDCOUNTS.out.counts.flatMap { _meta, nofeatures, ambiguity -> [ nofeatures, ambiguity ] })
            .collect()
            .map { it -> [ it ] }
        ch_collect_stats      = ch_collect_stats.combine(ch_fcs_for_stats)

        //
        // MODULE: Count the reads of CDSs with a KofamScan hit above the KO threshold, per sample
        //
        CUSTOM_COUNTANNOTATED(
            DUCKDB_JOINFEATURECOUNTSACCNO.out.counts
                .filter { meta, _counts -> meta.id == 'CDS' }
                .combine(ch_kofamscan_tsv)
                .map { _meta, counts, kofamscan -> [ [ id: 'magmap' ], counts, [ 'n_kofamscan' ], [ "above_threshold = 'true'" ], kofamscan ] }
        )
        // Wrapped in a list so that combine() adds the file, or [] without KofamScan, as one element
        ch_annotated_counts = CUSTOM_COUNTANNOTATED.out.tsv.map { _meta, tsv -> [ tsv ] }.ifEmpty([ [] ])

        //
        // Collect statistics from the pipeline
        //
        CUSTOM_COLLECTSTATS(
            ch_collect_stats.combine(ch_annotated_counts)
        )

        //
        // MODULE: Also write the summary tables as Parquet
        //
        if ( save_parquet ) {
            DUCKDB_TABLE2PARQUET(
                TIDYVERSE_JOINMETADATA.out.genome_metadata
                    .mix(COLLECT_GENOMESELECTION.out.full_table.map { _meta, tsv -> tsv })
                    .mix(GENOMES2ORFS.out.genomes2orfs.map { _meta, tsv -> tsv })
                    .mix(CATPROKKATSVS.out.tsv.map { _meta, tsv -> tsv })
                    .mix(DUCKDB_JOINFEATURECOUNTSACCNO.out.counts.map { _meta, tsv -> tsv })
                    .mix(CUSTOM_COLLECTSTATS.out.overall_stats.map { _meta, tsv -> tsv })
                    .mix(TIDYVERSE_JOINHMMRANKACCNO.out.hmmrank.map { _meta, tsv -> tsv })
                    .mix(ch_kofamscan_tsv)
                    .mix(ch_kofamscan_best_tsv)
                    .mix(ch_annotator_versions_tsv)
                    .map { tsv -> [ [ id: tsv.name.replaceAll(/\.tsv(\.gz)?$/, '') ], tsv ] }
            )
        }

        //
        // Collate and save software versions
        //
        def topic_versions = channel.topic("versions")
            .distinct()
            .branch { entry ->
                versions_file: entry instanceof Path
                versions_tuple: true
            }

        def topic_versions_string = topic_versions.versions_tuple
            .map { process, tool, version ->
                [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
            }
            .groupTuple(by:0)
            .map { process, tool_versions ->
                tool_versions.unique().sort()
                "${process}:\n${tool_versions.join('\n')}"
            }

        def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
            .mix(topic_versions_string)
            .collectFile(
                storeDir: "${outdir}/pipeline_info",
                name: 'nf_core_'  +  'magmap_software_'  + 'mqc_'  + 'versions.yml',
                sort: true,
                newLine: true
            )

        //
        // MODULE: MultiQC
        //
        ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
        def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
        def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
        ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        def ch_multiqc_custom_methods_description = multiqc_methods_description
            ? file(multiqc_methods_description, checkIfExists: true)
            : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
        def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
        ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
        MULTIQC(
            ch_multiqc_files.flatten().collect().map { files ->
                [
                    [id: 'magmap'],
                    files,
                    [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)] + (multiqc_config ? [file(multiqc_config, checkIfExists: true)] : []),
                    multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                    [],
                    [],
                ]
            }
        )
        ch_multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }
    }

    emit:
    multiqc_report = ch_multiqc_report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
