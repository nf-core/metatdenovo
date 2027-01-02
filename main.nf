/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/metatdenovo
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/metatdenovo
    Website: https://nf-co.re/metatdenovo
    Slack  : https://nfcore.slack.com/channels/metatdenovo
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PARAMS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Types for the boolean and numeric params. Defaults stay in nextflow.config. Without a
    type, a value given on the command line stays a String, so `--skip_fastqc false` is truthy.
    `help` takes either a boolean or a string and cannot be typed.
    `prokka_batchsize`, `metaeuk_batchsize` and `transdecoder_batchsize` stay untyped because
    they also accept memory-unit strings such as `'100.MB'`.
*/

params {
    annotate_only_consolidated: Boolean
    skip_orf_source_counts:     Boolean
    save_parquet:               Boolean?
    skip_dbcan:                 Boolean
    skip_eggnog:                Boolean
    skip_eukulele:              Boolean
    skip_fastqc:                Boolean
    skip_kofamscan:             Boolean
    skip_interproscan:          Boolean
    skip_parquet:               Boolean
    skip_protein_consolidation: Boolean
    skip_trimming:              Boolean
    bbnorm:                     Boolean
    featurecounts_fraction:     Boolean
    save_trimmed:               Boolean
    save_bbduk_fastq:           Boolean
    save_bbduk_removed_fastq:   Boolean
    save_bbnorm_fastq:          Boolean
    save_formatspades:          Boolean
    save_bam:                   Boolean
    save_samtools:              Boolean
    save_idxstats:              Boolean
    save_eukulele_alignments:   Boolean
    trim_nextseq:               Integer?
    bbnorm_target:              Integer
    bbnorm_min:                 Integer
    min_contig_length:          Integer
    megahit_k_min:              Integer?
    megahit_k_max:              Integer?
    megahit_k_step:             Integer?
    megahit_min_count:          Integer?
    bbmap_minid:                Float
    trim_bam_header_above:      Integer
    cluster_min_seq_id:         Float
    cluster_coverage:           Float
    prodigal_batchsize:         Integer
    eggnog_batchsize:           Integer
    kofamscan_batchsize:        Integer
    dbcan_batchsize:            Integer
    interproscan_batchsize:     Integer
    diamond_top:                Integer
    diamond_batchsize:          Integer
    eukulele_batchsize:         Integer
    version:                    Boolean
    plaintext_email:            Boolean
    monochrome_logs:            Boolean
    validate_params:            Boolean
    help_full:                  Boolean
    show_hidden:                Boolean
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { METATDENOVO             } from './workflows/metatdenovo'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_metatdenovo_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_metatdenovo_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_METATDENOVO {

    take:
    samplesheet // channel: samplesheet read in from --input
    diamond_dbs // channel: paths to Diamond taxonomy databases, read from --diamond_dbs
    user_orfs   // channel: user-provided ORF calls, read from --user_orfs

    main:

    //
    // WORKFLOW: Run pipeline
    //
    METATDENOVO (
        samplesheet,
        diamond_dbs,
        user_orfs,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )
    emit:
    multiqc_report = METATDENOVO.out.multiqc_report // channel: /path/to/multiqc_report.html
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
        params.diamond_dbs,
        params.user_orfs,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_METATDENOVO (
        PIPELINE_INITIALISATION.out.samplesheet,
        PIPELINE_INITIALISATION.out.diamond_paths,
        PIPELINE_INITIALISATION.out.user_orfs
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
        NFCORE_METATDENOVO.out.multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
