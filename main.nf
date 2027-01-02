#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/magmap
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/magmap
    Website: https://nf-co.re/magmap
    Slack  : https://nfcore.slack.com/channels/magmap
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PARAMS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Types for the boolean and numeric params. Defaults stay in nextflow.config. Without a
    type, a value given on the command line stays a String, so `--skip_fastqc false` is truthy.
    `help` takes either a boolean or a string and cannot be typed.
*/

params {
    save_parquet:              Boolean
    skip_qc:                   Boolean
    skip_fastqc:               Boolean
    save_trimmed:              Boolean
    skip_trimming:             Boolean
    bbmap_minid:               Float
    bbmap_save_bam:            Boolean
    bbmap_save_index:          Boolean
    save_unaligned:            Boolean
    save_concatenated_genomes: Boolean
    featurecounts_fraction:    Boolean
    skip_sourmash:             Boolean
    skip_kofamscan:            Boolean
    run_annotator_version_scan: Boolean
    sourmash_ksize:            Integer
    sourmash_save_sourmash:    Boolean
    stop_after_selection:      Boolean
    version:                   Boolean
    plaintext_email:           Boolean
    monochrome_logs:           Boolean
    validate_params:           Boolean
    help_full:                 Boolean
    show_hidden:               Boolean
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { MAGMAP                  } from './workflows/magmap'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_magmap_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_magmap_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_MAGMAP {

    take:
    samplesheet                 // channel: samplesheet read in from --input
    genomeinfo                  // channel: genome information sheet read in from --genomeinfo
    remote_genome_sources       // channel: NCBI-style genome summary files read in via --remote_genome_sources
    indexes                     // channel: user-provided Sourmash indexes
    index_list                  //  string: value of the indexes param, used to skip the remote genome steps when empty
    sequence_filter             //  string: fasta file for BBDuk
    gtdb_metadata               // channel: GTDB metadata files
    gtdbtk_metadata             // channel: GTDB-Tk metadata files
    checkm_metadata             // channel: CheckM/CheckM2 metadata files
    genomeset_mode              //  string: Either 'joint' for mapping samples against all genomes or 'sample' to map to sample-specific sets
    species_preference          //  string: 'all' to select all genomes for a species or 'local', 'completeness' or 'gtdb' to prefer one according to different criteria
    annotator                   //  string: 'prokka', 'bakta_supported_only' or 'bakta_all'; which tool(s) to annotate genomes lacking a GFF with
    skip_sourmash               // boolean: skip Sourmash or not
    stop_after_selection        // boolean: write the cache manifest after genome selection and stop
    skip_kofamscan              // boolean: skip KofamScan or not
    run_annotator_version_scan  // boolean: record the annotator version of each genome
    save_unaligned              // boolean: save reads without a hit and write nf-core/taxprofiler input files
    kofam_ko_list_url           //  string: URL or path of the KOfam ko_list.gz file
    kofam_profiles_url          //  string: URL or path of the KOfam profiles.tar.gz archive
    sourmash_ksize              // integer
    features                    // channel: types of features to call
    hmms                        // channel: HMM profiles to search the proteins with
    skip_fastqc                 // boolean
    skip_qc                     // boolean
    skip_trimming               // boolean
    save_parquet                // boolean: also write summary tables as Parquet
    outdir                      //  string: path to output directory

    main:

    //
    // WORKFLOW: Run pipeline
    //
    MAGMAP (
        samplesheet,
        genomeinfo,
        remote_genome_sources,
        indexes,
        index_list,
        sequence_filter,
        gtdb_metadata,
        gtdbtk_metadata,
        checkm_metadata,
        genomeset_mode,
        species_preference,
        annotator,
        skip_sourmash,
        stop_after_selection,
        skip_kofamscan,
        run_annotator_version_scan,
        save_unaligned,
        kofam_ko_list_url,
        kofam_profiles_url,
        sourmash_ksize,
        features,
        hmms,
        skip_fastqc,
        skip_qc,
        skip_trimming,
        save_parquet,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        outdir
    )
    emit:
    multiqc_report = MAGMAP.out.multiqc_report // channel: /path/to/multiqc_report.html
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
        params.genomeinfo,
        params.remote_genome_sources,
        params.genome_store_dir,
        params.prokka_store_dir,
        params.annotator,
        params.bakta_db,
        params.bakta_store_dir,
        params.indexes,
        params.genomeset_mode,
        params.species_preference,
        params.gtdb_metadata,
        params.gtdbtk_metadata,
        params.checkm_metadata,
        params.features,
        params.hmmdir,
        params.hmmpattern,
        params.hmmfiles
    )

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_MAGMAP (
        PIPELINE_INITIALISATION.out.samplesheet,
        PIPELINE_INITIALISATION.out.genomeinfo,
        PIPELINE_INITIALISATION.out.remote_genome_sources,
        PIPELINE_INITIALISATION.out.indexes,
        params.indexes,
        params.sequence_filter,
        PIPELINE_INITIALISATION.out.gtdb_metadata,
        PIPELINE_INITIALISATION.out.gtdbtk_metadata,
        PIPELINE_INITIALISATION.out.checkm_metadata,
        params.genomeset_mode,
        params.species_preference,
        params.annotator,
        params.skip_sourmash,
        params.stop_after_selection,
        params.skip_kofamscan,
        params.run_annotator_version_scan,
        params.save_unaligned,
        params.kofam_ko_list_url,
        params.kofam_profiles_url,
        params.sourmash_ksize,
        PIPELINE_INITIALISATION.out.features,
        PIPELINE_INITIALISATION.out.hmms,
        params.skip_fastqc,
        params.skip_qc,
        params.skip_trimming,
        params.save_parquet,
        params.outdir
    )

    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NFCORE_MAGMAP.out.multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
