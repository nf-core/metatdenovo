//
// Subworkflow with functionality specific to the nf-core/metatdenovo pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    _monochrome_logs  // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    diamond_dbs       //  string: Path to csv file with Diamond taxonomy dbs
    user_orfs         //  string: Path to csv file with user-provided ORF calls
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/metatdenovo ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/metatdenovo/blob/master/CITATIONS.md
"""
    if (_monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()

    //
    // Create channel from input file provided through input
    //

    channel
        .fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
        .map {
            meta, fastq_1, fastq_2 ->
                if (!fastq_2) {
                    return [ meta.id, meta + [ single_end:true ], [ fastq_1 ] ]
                } else {
                    return [ meta.id, meta + [ single_end:false ], [ fastq_1, fastq_2 ] ]
                }
        }
        .groupTuple()
        .map { samplesheet ->
            validateInputSamplesheet(samplesheet)
        }
        .map {
            meta, fastqs ->
                return [ meta, fastqs.flatten() ]
        }
        .set { ch_samplesheet }

    //
    // Create channel from Diamond dbs file provided through diamond_dbs
    //
    ch_diamond_paths = channel.empty()
    if ( diamond_dbs ) {
        def diamond_rows = samplesheetToList(diamond_dbs, "${projectDir}/assets/schema_diamond_dbs.json")
        // Each name becomes a column in overall_stats, and DuckDB column names ignore case
        def clashing_dbs = diamond_rows.collect { row -> row[0].id }.groupBy { name -> name.toLowerCase() }.values().findAll { names -> names.size() > 1 }
        if ( clashing_dbs ) {
            error "The database names in --diamond_dbs must be unique, also when upper and lower case are treated as the same: ${clashing_dbs.flatten().join(', ')}."
        }
        ch_diamond_paths = channel.fromList(diamond_rows)
    }

    //
    // Create channel from user-provided ORFs file provided through user_orfs
    //
    ch_user_orfs = channel.empty()
    if ( user_orfs ) {
        ch_user_orfs = channel
            .fromList(samplesheetToList(user_orfs, "${projectDir}/assets/schema_user_orfs.json"))
    }

    emit:
    samplesheet   = ch_samplesheet
    diamond_paths = ch_diamond_paths
    user_orfs     = ch_user_orfs
    versions      = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    _monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                _monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(_monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Return true if a plain or gzipped FASTA has no sequence records (including zero-byte stub files).
//
def isEmptyFasta(f) {
    if ( f.size() == 0 ) {
        return true
    }
    def stream = f.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(f.newInputStream()) : f.newInputStream()
    return stream.withReader('UTF-8') { reader ->
        reader.iterator().find { line -> line.startsWith('>') } == null
    }
}

//
// Fail in non-stub runs when a FASTA input contains no sequences; pass through otherwise.
//
def assertNonEmptyFasta(meta, f) {
    if ( ! workflow.stubRun && isEmptyFasta(f) ) {
        error "Input FASTA '${f.name}' for '${meta.id}' contains no sequences."
    }
    return [ meta, f ]
}

//
// Return the trimmed list of requested ORF callers
//
def orfCallers() {
    params.orf_caller ? params.orf_caller.tokenize(',').collect { caller -> caller.trim() } : []
}

//
// Return the list of user-supplied ORF set names
//
def userOrfNames() {
    ( params.user_orfs ? samplesheetToList(params.user_orfs, "${projectDir}/assets/schema_user_orfs.json").collect { meta, _gff, _faa -> meta.id } : [] ) +
        ( params.user_orfs_gff && params.user_orfs_faa ? [ params.user_orfs_name ] : [] )
}

//
// Identity in the name keeps runs at different --cluster_min_seq_id apart. BigDecimal, not
// Math.round, so 0.995 and 1.0 differ: 0.99 -> 99, 1.0 -> 100, 0.995 -> 99_5.
//
def proteinConsolidateName() {
    def cluster_pct = new java.math.BigDecimal(params.cluster_min_seq_id.toString()).multiply(new java.math.BigDecimal("100"))
    return "protein_consolidate_" + cluster_pct.stripTrailingZeros().toPlainString().replace('.', '_')
}

//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    if ( params.kofam_dir ) {
        log.warn("`--kofam_dir` is deprecated, use `--kofam_dbpath` instead. Using `--kofam_dir ${params.kofam_dir}`.")
    }
    if ( params.save_parquet != null ) {
        log.warn("`--save_parquet` is deprecated and has no effect: Parquet is written by default, use `--skip_parquet` to leave it out.")
    }

    if ( ( params.assembler && params.user_assembly ) || ( ! params.assembler && ! params.user_assembly ) ) {
        error "Provide either `--assembler` or `--user_assembly`!"
    }

    if ( params.user_orfs_gff && ! params.user_orfs_faa ) {
        error 'When supplying ORFs via --user_orfs_gff/--user_orfs_faa, both must be specified, --user_orfs_faa file is missing!'
    } else if ( params.user_orfs_faa && ! params.user_orfs_gff ) {
        error 'When supplying ORFs via --user_orfs_gff/--user_orfs_faa, both must be specified, --user_orfs_gff file is missing!'
    }

    // ORF sources are additive, not mutually exclusive
    if ( ! params.orf_caller && ! params.user_orfs && ! ( params.user_orfs_gff && params.user_orfs_faa ) ) {
        error "Provide `--orf_caller`, `--user_orfs`, `--user_orfs_gff`+`--user_orfs_faa`, or a combination of these!"
    }

    // User ORFs refer to contig ids of a fixed assembly, which a fresh --assembler run won't match
    if ( params.assembler && ( params.user_orfs || ( params.user_orfs_gff && params.user_orfs_faa ) ) ) {
        error "You can't input your own ORFs (`--user_orfs`/`--user_orfs_gff`+`--user_orfs_faa`) if you call for assembly with `--assembler`."
    }

    def orf_callers = orfCallers()

    // Fail fast: metaeuk's own error on a non-mmseqs2 directory is easy to mistake for an OOM kill
    if ( 'metaeuk' in orf_callers && params.metaeuk_db ) {
        def metaeuk_db_path = file(params.metaeuk_db)
        if ( metaeuk_db_path.isDirectory() && ! metaeuk_db_path.listFiles().any { f -> f.name.endsWith('.version') } ) {
            error "--metaeuk_db points at a directory (${params.metaeuk_db}) with no '*.version' file inside -- this doesn't look like an mmseqs2-formatted MetaEuk database. See docs/usage.md for the expected layout."
        }
    }

    // EUKulele downloads a database nobody asked for unless it has a name or finds all three files
    if ( ! params.skip_eukulele && ! params.eukulele_db ) {
        def missing_db_files = [ 'reference.pep.fa', 'tax-table.txt', 'prot-map.json' ].findAll { f -> ! file(params.eukulele_dbpath).resolve(f).exists() }
        if ( missing_db_files ) {
            error "EUKulele needs a database: choose one with `--eukulele_db`, or point `--eukulele_dbpath` to the directory of your own (${params.eukulele_dbpath} is missing ${missing_db_files.join(', ')}). Use `--skip_eukulele` to run without EUKulele."
        }
    }

    // Read synchronously so name collisions can `error` before any task runs. User ORF names act as
    // caller names downstream, so must not clash with callers, each other or reserved names.
    def user_orf_names           = userOrfNames()
    def protein_consolidate_name = proteinConsolidateName()

    def reserved_caller_names = orf_callers + ['locus_consolidate', protein_consolidate_name]
    user_orf_names.each { name ->
        if ( name in reserved_caller_names ) {
            error "--user_orfs/--user_orfs_name '${name}' collides with an active --orf_caller value or a name the pipeline reserves for itself. Pick a different name."
        }
    }
    def duplicate_user_orf_names = user_orf_names.countBy { name -> name }.findAll { _name, count -> count > 1 }.keySet()
    if ( duplicate_user_orf_names ) {
        error "Duplicate user-supplied-ORFs name(s): ${duplicate_user_orf_names.join(', ')}. Every name (--user_orfs rows and --user_orfs_name) must be unique."
    }
    // Caller names become filename components that CUSTOM_COLLECTSTATS splits on dots
    def dotted_user_orf_names = user_orf_names.findAll { name -> name.contains('.') }
    if ( dotted_user_orf_names ) {
        error "--user_orfs/--user_orfs_name name(s) ${dotted_user_orf_names.join(', ')} contain a '.', which is not allowed in a caller name. Pick a different name."
    }

    // Error, not warning: the double-counted cluster table looks ordinary. `toss` is allowed, its
    // counts are conservative, not wrong.
    if ( params.bbmap_ambiguous == 'all' && ! params.featurecounts_fraction && ! params.skip_protein_consolidation ) {
        error "`--bbmap_ambiguous all` counts a multi-mapping read at full weight at every site it aligns to, which double-counts it when protein consolidation sums counts across a cluster. Add `--featurecounts_fraction` so each alignment is weighted 1/N, or `--skip_protein_consolidation` if you do not need the consolidated table."
    }
}

//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }

    return [ metas[0], fastqs ]
}

//
// Percentage of read 1 mapped, from a BBMap log; null if the log has no mapped line with a rate.
// A log that cannot be read this way must not stop the run, as this only feeds a log message
//
def bbmapMappedPercent(logfile) {
    def mapped = logfile.readLines().find { line -> line.startsWith('mapped:') }
    return (mapped ?: '').find(/\d+(?:\.\d+)?%/)
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "FastQC (Andrews 2010),",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
