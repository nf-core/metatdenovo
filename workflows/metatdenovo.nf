/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: local
//
include { COLLECT_FEATURECOUNTSSUMMARY       } from '../modules/local/collect/featurecountssummary/'
include { COLLECT_LOCUSCONSOLIDATE           } from '../modules/local/collect/locusconsolidate/'
include { COLLECT_PROTEINCONSOLIDATE         } from '../modules/local/collect/proteinconsolidate/'
include { FORMAT_CLUSTERREPS                 } from '../modules/local/format/clusterreps/'
include { FORMAT_GFF2BED                     } from '../modules/local/format/gff2bed/'
include { FORMAT_LOCUSCONSOLIDATE            } from '../modules/local/format/locusconsolidate/'
include { FORMAT_LOCUSFAA                    } from '../modules/local/format/locusfaa/'
include { FORMATSPADES                       } from '../modules/local/format/spades/'
include { FORMAT_STRIPCDSPREFIX              } from '../modules/local/format/stripcdsprefix/'
include { WRITESPADESYAML                    } from '../modules/local/spades/writeyaml/'


//
// SUBWORKFLOW: Consisting of a mix of local and nf-core/modules
//
include { validateInputSamplesheet       } from '../subworkflows/local/utils_nfcore_metatdenovo_pipeline'
include { bbmapMappedPercent             } from '../subworkflows/local/utils_nfcore_metatdenovo_pipeline'

//
// SUBWORKFLOW: Consisting of local modules
//
include { EGGNOG                  } from '../subworkflows/local/eggnog/'
include { EUKULELE                } from '../subworkflows/local/eukulele/'
include { HMMCLASSIFY             } from '../subworkflows/local/hmmclassify/'
include { PROKKA_SUBSETS          } from '../subworkflows/local/prokka/subsets/'
include { FASTQC_TRIMGALORE       } from '../subworkflows/local/fastqc/trimgalore/'
include { PRODIGAL                } from '../subworkflows/local/prodigal/'
include { KOFAMSCAN               } from '../subworkflows/local/kofamscan/'
include { DBCAN                   } from '../subworkflows/local/dbcan/'
include { DIAMONDTAX              } from '../subworkflows/local/diamondtax/'
include { INTERPROSCAN_ANNOTATION } from '../subworkflows/local/interproscan/'
include { TRANSDECODER            } from '../subworkflows/local/transdecoder/'
include { METAEUK                 } from '../subworkflows/local/metaeuk/'
include { USER_ORFS               } from '../subworkflows/local/user_orfs/'
include { PIPELINE_INITIALISATION } from '../subworkflows/local/utils_nfcore_metatdenovo_pipeline'
include { PIPELINE_COMPLETION     } from '../subworkflows/local/utils_nfcore_metatdenovo_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Installed directly from nf-core/modules
//
include { BBMAP_ALIGN                                } from '../modules/nf-core/bbmap/align/'
include { BBMAP_BBDUK                                } from '../modules/nf-core/bbmap/bbduk/'
include { BBMAP_BBNORM                               } from '../modules/nf-core/bbmap/bbnorm/'
include { BBMAP_INDEX                                } from '../modules/nf-core/bbmap/index/'
include { SEQKIT_GREP                                } from '../modules/nf-core/seqkit/grep/'
include { SEQKIT_STATS                               } from '../modules/nf-core/seqkit/stats/'
include { CAT_FASTQ            	                     } from '../modules/nf-core/cat/fastq/'
include { CUSTOM_COLLECTFEATURECOUNTS                } from '../modules/nf-core/custom/collectfeaturecounts/main'
include { CUSTOM_COLLECTSTATS                        } from '../modules/nf-core/custom/collectstats/main'
include { CUSTOM_COUNTANNOTATED                      } from '../modules/nf-core/custom/countannotated/main'
include { DUCKDB_TABLE2PARQUET                       } from '../modules/nf-core/duckdb/table2parquet/main'
include { FASTQC                                     } from '../modules/nf-core/fastqc/'
include { MEGAHIT                                    } from '../modules/nf-core/megahit/'
include { MULTIQC                                    } from '../modules/nf-core/multiqc/'
include { PIGZ_COMPRESS as PIGZ_ASSEMBLY             } from '../modules/nf-core/pigz/compress/'
include { PIGZ_COMPRESS as PIGZ_PE_READS_FWD         } from '../modules/nf-core/pigz/compress/'
include { PIGZ_COMPRESS as PIGZ_PE_READS_REV         } from '../modules/nf-core/pigz/compress/'
include { PIGZ_COMPRESS as PIGZ_SE_READS             } from '../modules/nf-core/pigz/compress/'
include { PIGZ_COMPRESS as PIGZ_TRANSDECODER_BED     } from '../modules/nf-core/pigz/compress/'
include { PIGZ_COMPRESS as PIGZ_TRANSDECODER_CDS     } from '../modules/nf-core/pigz/compress/'
include { PIGZ_COMPRESS as PIGZ_TRANSDECODER_GFF     } from '../modules/nf-core/pigz/compress/'
include { PIGZ_COMPRESS as PIGZ_TRANSDECODER_PEP     } from '../modules/nf-core/pigz/compress/'
include { PIGZ_UNCOMPRESS as UNPIGZ_GFF              } from '../modules/nf-core/pigz/uncompress/'
include { QUAST                                      } from '../modules/nf-core/quast/'
include { SAMTOOLS_TRIMHEADER                        } from '../modules/nf-core/samtools/trimheader/'
include { SEQTK_MERGEPE                              } from '../modules/nf-core/seqtk/mergepe/'
include { SEQTK_SEQ as SEQTK_SEQ_CONTIG_FILTER       } from '../modules/nf-core/seqtk/seq/'
include { SPADES                                     } from '../modules/nf-core/spades/'
include { SUBREAD_FEATURECOUNTS as FEATURECOUNTS_CDS } from '../modules/nf-core/subread/featurecounts/'

//
// SUBWORKFLOWS: Installed directly from nf-core/modules
//
include { paramsSummaryMap                           } from 'plugin/nf-schema'
include { paramsSummaryMultiqc                       } from '../subworkflows/nf-core/utils_nfcore_pipeline/'
include { softwareVersionsToYAML                     } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { BAM_SORT_STATS_SAMTOOLS                    } from '../subworkflows/nf-core/bam_sort_stats_samtools/'
include { MMSEQS_FASTA_CLUSTER                       } from '../subworkflows/nf-core/mmseqs_fasta_cluster/'
include { UTILS_NEXTFLOW_PIPELINE                    } from '../subworkflows/nf-core/utils_nextflow_pipeline/'
include { UTILS_NFCORE_PIPELINE                      } from '../subworkflows/nf-core/utils_nfcore_pipeline/'
include { methodsDescriptionText                     } from '../subworkflows/local/utils_nfcore_metatdenovo_pipeline'

// EUKulele writes its Diamond index into the reference dir, so the directory mtime is not the download date.
def eukuleleDbOldestMtime(dir) {
    if (dir.isDirectory()) {
        def entries = dir.listFiles()
        return entries ? entries.collect { f -> eukuleleDbOldestMtime(f) }.min() : dir.lastModified()
    }
    dir.lastModified()
}

def eukuleleDbRetrievedDate(dir) {
    def mtime = eukuleleDbOldestMtime(dir)
    mtime > 0 ? new Date(mtime).format('yyyy-MM-dd') : 'unknown'
}

// `metaeuk databases` writes its source's own release file as *.version: several lines for UniProt, gzipped for Pfam.
def metaeukDbVersion(database) {
    def version_file = database instanceof Path && database.isDirectory() ? database.listFiles().find { f -> f.name.endsWith('.version') } : null
    // not readLines() on the file, which throws on binary content
    def lines = version_file ? new String(version_file.bytes, 'UTF-8').readLines()*.trim().findAll() : []
    // the first line of a UniRef release note is only the database name
    def line = [ lines[0], lines.find { l -> l ==~ /Release:.*\d.*/ } ].findAll().join('; ')
    // quoted, since the line goes into the versions YAML as is
    line && !(line =~ /[\x00-\x08\x0E-\x1F\uFFFD]/) ? "'${line.replace("'", "''")}'" : 'unknown'
}

// With one ORF source, its featureCounts tables are also the loci's.
def withLoci(meta, tables, single_source, locus_meta) {
    single_source ? [ [ meta, tables ], [ locus_meta, tables ] ] : [ [ meta, tables ] ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow METATDENOVO {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    ch_diamond_dbs // channel: paths to Diamond taxonomy databases, read from --diamond_dbs
    ch_user_orfs   // channel: [ meta, gff, faa ], user-provided ORF calls read from --user_orfs
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    // Typed in main.nf's params block, so these are already real Booleans/Integers
    def annotate_only_consolidated = params.annotate_only_consolidated
    def skip_dbcan                 = params.skip_dbcan
    def skip_eggnog                = params.skip_eggnog
    def skip_eukulele              = params.skip_eukulele
    def skip_fastqc                = params.skip_fastqc
    def skip_interproscan          = params.skip_interproscan
    def skip_kofamscan             = params.skip_kofamscan
    def skip_parquet               = params.skip_parquet
    def skip_protein_consolidation = params.skip_protein_consolidation
    def skip_trimming              = params.skip_trimming
    def min_contig_length          = params.min_contig_length
    def trim_bam_header_above      = params.trim_bam_header_above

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

    def orf_callers = params.orf_caller ? params.orf_caller.tokenize(',').collect { caller -> caller.trim() } : []
    def valid_orf_callers = ['prodigal', 'prokka', 'transdecoder', 'metaeuk']
    orf_callers.each { caller ->
        if ( ! (caller in valid_orf_callers) ) {
            error "Unknown --orf_caller value '${caller}'. Valid values: ${valid_orf_callers.join(', ')}"
        }
    }

    // Fail fast: metaeuk's own error on a non-mmseqs2 directory is easy to mistake for an OOM kill
    if ( 'metaeuk' in orf_callers && params.metaeuk_db ) {
        def metaeuk_db_path = file(params.metaeuk_db)
        if ( metaeuk_db_path.isDirectory() && ! metaeuk_db_path.listFiles().any { f -> f.name.endsWith('.version') } ) {
            error "--metaeuk_db points at a directory (${params.metaeuk_db}) with no '*.version' file inside -- this doesn't look like an mmseqs2-formatted MetaEuk database. See docs/usage.md for the expected layout."
        }
    }

    // EUKulele downloads a database nobody asked for unless it has a name or finds all three files
    if ( ! skip_eukulele && ! params.eukulele_db ) {
        def missing_db_files = [ 'reference.pep.fa', 'tax-table.txt', 'prot-map.json' ].findAll { f -> ! file(params.eukulele_dbpath).resolve(f).exists() }
        if ( missing_db_files ) {
            error "EUKulele needs a database: choose one with `--eukulele_db`, or point `--eukulele_dbpath` to the directory of your own (${params.eukulele_dbpath} is missing ${missing_db_files.join(', ')}). Use `--skip_eukulele` to run without EUKulele."
        }
    }

    // Read synchronously so name collisions can `error` before any task runs. User ORF names act as
    // caller names downstream, so must not clash with callers, each other or reserved names.
    def user_orf_names = ( params.user_orfs ? file(params.user_orfs).splitCsv(header: true).collect { row -> row.name } : [] ) +
        ( params.user_orfs_gff && params.user_orfs_faa ? [ params.user_orfs_name ] : [] )
    // Identity in the name keeps runs at different --cluster_min_seq_id apart. BigDecimal, not
    // Math.round, so 0.995 and 1.0 differ: 0.99 -> 99, 1.0 -> 100, 0.995 -> 99_5.
    def cluster_pct              = new java.math.BigDecimal(params.cluster_min_seq_id.toString()).multiply(new java.math.BigDecimal("100"))
    def protein_consolidate_name = "protein_consolidate_" + cluster_pct.stripTrailingZeros().toPlainString().replace('.', '_')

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
    if ( params.bbmap_ambiguous == 'all' && ! params.featurecounts_fraction && ! skip_protein_consolidation && ( orf_callers || user_orf_names ) ) {
        error "`--bbmap_ambiguous all` counts a multi-mapping read at full weight at every site it aligns to, which double-counts it when protein consolidation sums counts across a cluster. Add `--featurecounts_fraction` so each alignment is weighted 1/N, or `--skip_protein_consolidation` if you do not need the consolidated table."
    }

    def assembler     = params.assembler
    def assembly_name = params.assembler ?: params.user_assembly_name

    // Display label only, not tied to which callers run
    def orfs_name  = params.orf_caller ?: params.user_orfs_name

    def ch_hmmrs = channel.empty()
    if ( params.hmmdir ) {
        ch_hmmrs = channel
            .fromPath(params.hmmdir + params.hmmpattern, checkIfExists: true)
    } else if ( params.hmmfiles ) {
        ch_hmmrs = channel
            .fromList( params.hmmfiles.tokenize(',') )
            .map { hmmfile -> [ file(hmmfile) ] }
    }

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    def ch_db_versions = channel.empty()

    // DL: I'm not sure which parts are still required after nf-schema. The branch { } certainly is needed.
    def ch_fastq = ch_samplesheet
        .flatMap { meta, fastq_files ->
            if (fastq_files.size() <= 2) {
                return [[ meta.id, [meta], fastq_files ]]
            } else {
                def pairs = fastq_files.collate(2)
                return [[ meta.id, pairs.collect { pair -> meta + [id: "${meta.id}_${pairs.indexOf(pair) + 1}"] }, fastq_files ]]
            }
        }
        .map { row -> validateInputSamplesheet(row) }
        .branch {
            meta, fastqs ->
                single  : ( meta.single_end && fastqs.size() == 1 ) || ( ! meta.single_end && fastqs.size == 2 )
                    return [ meta, fastqs ]
                multiple: true
                    return [ meta, fastqs ]
        }

    //
    // MODULE: Concatenate FastQ files from the same sample if required
    //
    CAT_FASTQ (
        ch_fastq.multiple
    )

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()
    // Only single-row samples: CAT_FASTQ already gzips the rest

    def fwd = ch_fastq.single
        .filter { meta, _f -> ! meta.single_end }
        .map { meta, fastqs -> [ meta, fastqs[0] ] }
        .branch {
            meta, fastqs ->
                zipped  : fastqs.name.endsWith('.gz')
                    return [ meta, fastqs ]
                unzipped: true
                    return [ meta, fastqs ]
        }
    PIGZ_PE_READS_FWD(fwd.unzipped)

    def rev = ch_fastq.single
        .filter { meta, _f -> ! meta.single_end }
        .map { meta, fastqs -> [ meta, fastqs[1] ] }
        .branch {
            meta, fastqs ->
                zipped  : fastqs.name.endsWith('.gz')
                    return [ meta, fastqs ]
                unzipped: true
                    return [ meta, fastqs ]
        }
    PIGZ_PE_READS_REV(rev.unzipped)

    def se = ch_fastq.single
        .filter { meta, _f -> meta.single_end }
        .map { meta, fastqs -> [ meta, fastqs[0] ] }
        .branch {
            meta, fastqs ->
                zipped  : fastqs.name.endsWith('.gz')
                    return [ meta, fastqs ]
                unzipped: true
                    return [ meta, fastqs ]
        }
    PIGZ_SE_READS(se.unzipped)

    ch_fastq = fwd.zipped.concat(PIGZ_PE_READS_FWD.out.archive)
        .join(rev.zipped.concat(PIGZ_PE_READS_REV.out.archive))
        .map { meta, fwd_read, rev_read -> [ meta, [ fwd_read, rev_read ] ] }
        .concat(
            se.zipped
                .concat(PIGZ_SE_READS.out.archive)
                .map { meta, fastq -> [ meta, [ fastq ] ] }
        )
        .concat(CAT_FASTQ.out.reads)

    //
    // SUBWORKFLOW: Read QC and trim adapters
    //
    FASTQC_TRIMGALORE (
        ch_fastq,
        skip_fastqc,
        skip_trimming
    )

    def ch_collect_stats = ch_fastq
        .collect { meta, _fasta -> meta }
        .map { metas -> [ [ id:"${assembly_name}.${orfs_name}" ], metas ] }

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
                    .map { report -> [ report ] }
            )
    }

    //
    // MODULE: Run BBDuk to clean out whatever sequences the user supplied via params.sequence_filter
    //
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIMGALORE.out.fastqc_zip.collect { _meta, zip -> zip })
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIMGALORE.out.trim_log.collect { _meta, log -> log })
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIMGALORE.out.trim_zip.collect { _meta, zip -> zip })

    def ch_clean_reads = channel.empty()
    if ( params.sequence_filter ) {
        BBMAP_BBDUK ( FASTQC_TRIMGALORE.out.reads, channel.fromPath(params.sequence_filter).first() )
        ch_clean_reads  = BBMAP_BBDUK.out.reads
        def ch_bbduk_logs = BBMAP_BBDUK.out.log.collect { _meta, log ->  log }.map { log -> [ log ] }
        ch_collect_stats = ch_collect_stats.combine(ch_bbduk_logs)
        ch_multiqc_files = ch_multiqc_files.mix(BBMAP_BBDUK.out.log.collect{ _meta, log -> log })
    } else {
        ch_clean_reads  = FASTQC_TRIMGALORE.out.reads
        ch_collect_stats = ch_collect_stats
            .map { meta, samples, report -> [ meta, samples, report, [] ] }
    }

    //
    // MODULE: Interleave sequences for assembly
    //
    def ch_interleaved = channel.empty()
    if ( ! params.user_assembly ) {
        SEQTK_MERGEPE(ch_clean_reads)
        ch_interleaved = SEQTK_MERGEPE.out.reads
    }

    //
    // SUBWORKFLOW: Perform digital normalization.
    //
    def ch_pe_reads_to_assembly = channel.empty()
    def ch_se_reads_to_assembly = channel.empty()
    if ( ! params.user_assembly ) {
        if ( params.bbnorm ) {
            BBMAP_BBNORM(
                ch_interleaved
                    .collect { _meta, fastq -> fastq }
                    .map { fastq -> [ [id:'all_samples', single_end:true], fastq ] }
            )
            ch_pe_reads_to_assembly = BBMAP_BBNORM.out.fastq.map { _meta, fasta -> fasta }
            ch_se_reads_to_assembly = channel.empty()
        } else {
            ch_pe_reads_to_assembly = ch_interleaved
                .filter { meta, _fastq -> ! meta.single_end }
                .map { _meta, fastq -> fastq }
            ch_se_reads_to_assembly = ch_interleaved
                .filter { meta, _fastq -> meta.single_end }
                .map { _meta, fastq -> fastq }
        }
    }

    //
    // MODULE: Run Megahit or Spades on all interleaved fastq files
    //
    def ch_assembly_contigs = channel.empty()
    if ( params.user_assembly ) {
        // Downstream assumes a gzipped assembly
        if ( ! params.user_assembly.endsWith('.gz') ) {
            PIGZ_ASSEMBLY(
                channel
                    .fromPath(params.user_assembly)
                    .map { path -> [ [ id:params.user_assembly ], path ] }
            )
            ch_assembly_contigs = PIGZ_ASSEMBLY.out.archive.first()
        } else {
            ch_assembly_contigs = channel
                .value ( [ [ id: assembly_name ], file(params.user_assembly) ] )
        }
    } else if ( assembler == 'spades' ) {
        WRITESPADESYAML (
            ch_pe_reads_to_assembly.toList(),
            ch_se_reads_to_assembly.toList()
        )

        def ch_spades = ch_pe_reads_to_assembly
            .mix(ch_se_reads_to_assembly)
            .collect()
            .map { it -> [ [ id: assembly_name ], it, [], [] ] }
        SPADES (
            ch_spades,
            WRITESPADESYAML.out.yaml,
            []
        )

        def ch_spades_assembly = SPADES.out.transcripts
            .ifEmpty { [] }
            .combine(SPADES.out.contigs.ifEmpty { [] } )

        FORMATSPADES( ch_spades_assembly.first() )
        ch_assembly_contigs = FORMATSPADES.out.assembly
    } else if ( assembler == 'megahit' ) {
        def ch_megahit_reads = ch_se_reads_to_assembly.toList()
            .map { se_reads -> [ [ id: 'megahit_assembly', single_end: true ], se_reads, [] ] }

        MEGAHIT(
            ch_megahit_reads,
            ch_pe_reads_to_assembly.toList()
        )
        ch_assembly_contigs = MEGAHIT.out.contigs
            .map { _meta, contigs -> [ [ id: assembly_name ], contigs ] }
    } else {
        error 'Assembler not specified!'
    }

    // Length threshold is set in modules.config
    if ( min_contig_length > 0 ) {
        SEQTK_SEQ_CONTIG_FILTER ( ch_assembly_contigs )
        ch_assembly_contigs = SEQTK_SEQ_CONTIG_FILTER.out.fastx
    }

    //
    // Call ORFs
    //
    def ch_gff       = channel.empty()
    def ch_protein   = channel.empty()
    def ch_orf_stats = channel.empty()
    // Gathered for a single UNPIGZ_GFF call: an unaliased process can only be invoked once per workflow
    def ch_gff_gz    = channel.empty()

    def ch_parquet_tables = channel.empty()

    //
    // SUBWORKFLOW: Run Prokka on batches of the assembly
    //
    if ( 'prokka' in orf_callers ) {
        PROKKA_SUBSETS(ch_assembly_contigs, params.prokka_batchsize)
        ch_protein       = ch_protein.mix( PROKKA_SUBSETS.out.faa.map { meta, faa -> [ meta + [caller: 'prokka'], faa ] } )
        ch_multiqc_files = ch_multiqc_files.mix(PROKKA_SUBSETS.out.prokka_log)

        ch_gff_gz = ch_gff_gz.mix( PROKKA_SUBSETS.out.gff.map { meta, gff -> [ meta + [caller: 'prokka'], gff ] } )

        ch_parquet_tables = ch_parquet_tables.mix( PROKKA_SUBSETS.out.gfftsv.map { _meta, tsv -> tsv } )
    }

    //
    // SUBWORKFLOW: Run PRODIGAL on batches of the assembly
    //
    if ( 'prodigal' in orf_callers ) {
        PRODIGAL(
            ch_assembly_contigs.map { _meta, contigs -> [ [id: "${assembly_name}.prodigal", caller: 'prodigal'], contigs  ] },
            params.prodigal_batchsize
        )
        ch_protein      = ch_protein.mix(PRODIGAL.out.faa)
        ch_gff_gz       = ch_gff_gz.mix(PRODIGAL.out.gff)
        ch_orf_stats    = ch_orf_stats.mix(PRODIGAL.out.faa)
    }

    //
    // SUBWORKFLOW: run TRANSDECODER. Orf caller alternative for eukaryotes.
    //
    if ( 'transdecoder' in orf_callers ) {
        TRANSDECODER (
            ch_assembly_contigs.map { _meta, contigs -> [ [id: "${assembly_name}.transdecoder", caller: 'transdecoder' ], contigs ] },
            params.transdecoder_batchsize
        )
        ch_gff      = ch_gff.mix(TRANSDECODER.out.gff)
        ch_protein  = ch_protein.mix(TRANSDECODER.out.pep)

        PIGZ_TRANSDECODER_BED(TRANSDECODER.out.bed)
        PIGZ_TRANSDECODER_CDS(TRANSDECODER.out.cds)
        PIGZ_TRANSDECODER_GFF(TRANSDECODER.out.gff)
        PIGZ_TRANSDECODER_PEP(TRANSDECODER.out.pep)

        ch_orf_stats = ch_orf_stats.mix(TRANSDECODER.out.pep)
    }

    //
    // SUBWORKFLOW: run METAEUK. Splice-aware ORF caller alternative for eukaryotes.
    //
    if ( 'metaeuk' in orf_callers ) {
        METAEUK (
            ch_assembly_contigs.map { _meta, contigs -> [ [id: "${assembly_name}.metaeuk", caller: 'metaeuk' ], contigs ] },
            params.metaeuk_db,
            params.metaeuk_db_name,
            params.metaeuk_batchsize
        )
        // database is a file or a directory; only `metaeuk databases` writes a *.version file, into a directory.
        ch_db_versions = ch_db_versions.mix(
            METAEUK.out.database.map { database -> [ 'METAEUK_EASYPREDICT', 'metaeuk_db', metaeukDbVersion(database) ] }
        )
        ch_protein = ch_protein.mix(METAEUK.out.faa)

        ch_gff_gz  = ch_gff_gz.mix(METAEUK.out.gff)

        ch_orf_stats = ch_orf_stats.mix(METAEUK.out.faa)
    }

    // No MultiQC module for these callers, so write custom content: one table per caller
    SEQKIT_STATS ( ch_orf_stats )

    ch_multiqc_files = ch_multiqc_files.mix(
        SEQKIT_STATS.out.stats.collectFile { meta, stats ->
            def lines    = stats.readLines().findAll { line -> line }
            def columns  = lines ? lines[0].split('\t').toList() : []
            def values   = lines.size() > 1 ? lines[1].split('\t').toList() : []
            if ( values ) { assert columns.containsAll(['num_seqs', 'sum_len']) }
            def n_orfs   = values ? values[columns.indexOf('num_seqs')] as long : 0L
            def total_aa = values ? values[columns.indexOf('sum_len')] as long : 0L
            def mean_aa  = n_orfs > 0 ? (total_aa / n_orfs) : 0.0
            [ "${meta.caller}_stats_mqc.csv", "Sample,n_orfs,total_aa,mean_aa_length\n${meta.id},${n_orfs},${total_aa},${String.format(Locale.ROOT, '%.1f', mean_aa)}\n" ]
        }
    )

    // User ORF sets act as further callers from here on. ch_gff must stay uncompressed.
    def ch_user_orfs_single = params.user_orfs_gff && params.user_orfs_faa ?
        channel.value( [ [ id: params.user_orfs_name ], file(params.user_orfs_gff), file(params.user_orfs_faa) ] ) :
        channel.empty()
    def ch_user_orfs_named = ch_user_orfs.mix(ch_user_orfs_single)
        .map { meta, gff, faa -> [ meta + [caller: meta.id, id: "${assembly_name}.${meta.id}"], gff, faa ] }

    USER_ORFS ( ch_user_orfs_named )

    ch_gff_gz = ch_gff_gz.mix( USER_ORFS.out.gff.filter { _meta, gff -> gff =~ /\.gz$/ } )
    ch_gff    = ch_gff.mix( USER_ORFS.out.gff.filter { _meta, gff -> ! (gff =~ /\.gz$/) } )
    ch_protein = ch_protein.mix( USER_ORFS.out.faa )

    UNPIGZ_GFF(ch_gff_gz)
    ch_gff = ch_gff.mix(UNPIGZ_GFF.out.file)

    // Only calls from different callers merge, so one caller gives its own table. Not bedtools merge:
    // overlap alone fuses adjacent genes of one caller.
    FORMAT_GFF2BED ( ch_gff )

    def ch_locus_bed = FORMAT_GFF2BED.out.bed
        .map { _meta, bed -> bed }
        .collectFile(name: "${assembly_name}.combined.bed", sort: true)
        .map { bed -> [ [ id: "${assembly_name}.locus_consolidate", caller: 'locus_consolidate' ], bed ] }

    FORMAT_LOCUSCONSOLIDATE ( ch_locus_bed )

    ch_gff = ch_gff.mix(FORMAT_LOCUSCONSOLIDATE.out.gff)

    // Cluster locus proteins to join one gene called on different contigs. Members must be loci,
    // since the counts table sums per-locus counts. params.user_orfs is null for a gff/faa pair.
    def ch_protein_clusters = channel.empty()
    if ( ! skip_protein_consolidation && ( orf_callers || user_orf_names ) ) {
        // Joined on meta.id to stay 1:1 with several assemblies; sorted for a stable task hash
        FORMAT_LOCUSFAA (
            FORMAT_LOCUSCONSOLIDATE.out.members
                .map { meta, members -> [ meta.id, meta, members ] }
                .join(
                    ch_protein
                        .map { meta, faa -> [ meta.caller, faa ] }
                        .toList()
                        .map { pairs ->
                            def sorted = pairs.sort { a, b -> a[0] <=> b[0] }
                            [ "${assembly_name}.locus_consolidate", sorted.collect { pair -> pair[0] }, sorted.collect { pair -> pair[1] } ]
                        }
                )
                .map { _id, meta, members, callers, faas -> [ meta, members, callers, faas ] }
        )

        MMSEQS_FASTA_CLUSTER (
            FORMAT_LOCUSFAA.out.faa
                .map { _meta, faa -> [ [ id: "${assembly_name}.${protein_consolidate_name}", caller: protein_consolidate_name ], faa ] },
            'linclust'
        )

        // Smallest member as representative, so cluster ids do not depend on MMseqs2 input order
        FORMAT_CLUSTERREPS ( MMSEQS_FASTA_CLUSTER.out.clusters )
        ch_protein_clusters = FORMAT_CLUSTERREPS.out.clusters

        // 'fa', not 'faa': SEQKIT_GREP only declares *.fa.gz/*.fq.gz outputs
        SEQKIT_GREP (
            MMSEQS_FASTA_CLUSTER.out.seqs,
            FORMAT_CLUSTERREPS.out.representatives.map { _meta, representatives -> representatives },
            'fa'
        )

        ch_protein = ch_protein.mix(SEQKIT_GREP.out.filter)
    }

    def total_orf_sources = orf_callers.size() + user_orf_names.size()
    if ( annotate_only_consolidated && ! skip_protein_consolidation && total_orf_sources > 1 ) {
        ch_protein = ch_protein.filter { meta, _protein -> meta.caller == protein_consolidate_name }
    }

    //
    // MODULE: Create a BBMap index
    //
    BBMAP_INDEX(ch_assembly_contigs.map { _meta, contigs -> contigs })

    //
    // MODULE: Call BBMap with the index once per sample
    //
    BBMAP_ALIGN ( ch_clean_reads, BBMAP_INDEX.out.index, [ [], [], false ] )

    // A resumed run prints the rate of every cached sample again
    BBMAP_ALIGN.out.log.subscribe { meta, logfile ->
        log.info "[BBMap] ${meta.id}: ${bbmapMappedPercent(logfile) ?: 'no mapping rate in the log'} mapped"
    }

    //
    // SUBWORKFLOW: classify ORFs with a set of hmm files
    //
    def ch_hmmclassify = ch_hmmrs
        .combine(ch_protein)
        .map { hmm, meta, protein -> [ meta, hmm, protein ] }
    HMMCLASSIFY ( ch_hmmclassify )

    //
    // MODULE: FeatureCounts
    //
    BAM_SORT_STATS_SAMTOOLS (
        BBMAP_ALIGN.out.bam,
        ch_assembly_contigs.map { meta, fasta -> [meta, fasta, []] }
    )

    ch_multiqc_files = ch_multiqc_files.mix(BAM_SORT_STATS_SAMTOOLS.out.stats.map { _meta, stats -> stats })

    // featureCounts crashes when the binary BAM header reaches 2 GiB, about 40M contigs; idxstats is about half that size
    def ch_sorted_bam = BAM_SORT_STATS_SAMTOOLS.out.bam
        .join(BAM_SORT_STATS_SAMTOOLS.out.index)
        .join(BAM_SORT_STATS_SAMTOOLS.out.idxstats)
        .branch { _meta, _bam, _bai, idxstats ->
            trim: idxstats.size() > trim_bam_header_above
            keep: true
        }

    SAMTOOLS_TRIMHEADER ( ch_sorted_bam.trim.map { meta, bam, bai, _idxstats -> [ meta, bam, bai ] } )

    // One source gives one locus per call, with the call's own ID, so counting the loci would repeat the source's counts
    def ch_featurecounts = SAMTOOLS_TRIMHEADER.out.bam
        .mix( ch_sorted_bam.keep.map { meta, bam, _bai, _idxstats -> [ meta, bam ] } )
        .combine( ch_gff.filter { callerMeta, _gff -> total_orf_sources > 1 || callerMeta.caller != 'locus_consolidate' } )   // every sample x every caller
        .map { sampleMeta, bam, callerMeta, gff ->
            // Keep sample meta: FEATURECOUNTS_CDS reads single_end from it
            [ sampleMeta + [ id: "${sampleMeta.id}.${callerMeta.caller}", caller: callerMeta.caller ], bam, gff ]
        }

    ch_collect_stats = ch_collect_stats
        .combine(BAM_SORT_STATS_SAMTOOLS.out.idxstats.collect { _meta, idxstats -> idxstats }.map { idxstats -> [ idxstats ] } )

    FEATURECOUNTS_CDS ( ch_featurecounts)

    // MultiQC names featureCounts rows after the BAM, so the summaries of two sources overwrite each other
    ch_multiqc_files = ch_multiqc_files.mix(
        FEATURECOUNTS_CDS.out.summary
            .filter { meta, _summary -> total_orf_sources == 1 || meta.caller == 'locus_consolidate' }
            .map { _meta, summary -> summary }
    )

    //
    // MODULE: Collect featurecounts output counts in one table
    //
    def locus_meta = [ id: "${assembly_name}.locus_consolidate", caller: 'locus_consolidate' ]

    def ch_collect_feature = FEATURECOUNTS_CDS.out.counts
        .map { meta, fc -> [ meta.caller, fc ] }
        .groupTuple()
        .map { caller, fcs -> [ [ id: "${assembly_name}.${caller}", caller: caller ], fcs ] }
        .flatMap { meta, fcs -> withLoci(meta, fcs, total_orf_sources == 1, locus_meta) }
        .branch { meta, _fcs ->
            locus_consolidate: meta.caller == 'locus_consolidate'
            other: true
        }

    // Joined on meta.id: .combine() would cross assemblies if several ever run together
    COLLECT_LOCUSCONSOLIDATE (
        ch_collect_feature.locus_consolidate
            .map { meta, fcs -> [ meta.id, meta, fcs ] }
            .join( FORMAT_LOCUSCONSOLIDATE.out.provenance.map { meta, provenance -> [ meta.id, provenance ] } )
            .map { _id, meta, fcs, provenance -> [ meta, fcs, provenance ] }
    )

    // Keyed on assembly, as the inputs differ in caller. End-anchored strip: string minus removes the
    // first match, which breaks when the assembly name contains the caller name.
    def ch_protein_consolidate_counts = channel.empty()
    if ( ! skip_protein_consolidation && ( orf_callers || user_orf_names ) ) {
        COLLECT_PROTEINCONSOLIDATE (
            ch_collect_feature.locus_consolidate
                .map { meta, fcs -> [ meta.id.replaceAll(java.util.regex.Pattern.quote(".${meta.caller}") + '$', ''), fcs ] }
                .join( FORMAT_LOCUSCONSOLIDATE.out.provenance.map { meta, provenance -> [ meta.id.replaceAll(java.util.regex.Pattern.quote(".${meta.caller}") + '$', ''), provenance ] } )
                .join( ch_protein_clusters.map { meta, clusters -> [ meta.id.replaceAll(java.util.regex.Pattern.quote(".${meta.caller}") + '$', ''), clusters ] } )
                .map { assembly, fcs, provenance, clusters ->
                    [ [ id: "${assembly}.${protein_consolidate_name}", caller: protein_consolidate_name ], fcs, provenance, clusters ]
                }
        )
        ch_protein_consolidate_counts = COLLECT_PROTEINCONSOLIDATE.out.counts
    }

    //
    // MODULE: Unassigned_* counts from featureCounts summaries
    //
    def ch_collect_summary = FEATURECOUNTS_CDS.out.summary
        .map { meta, summary -> [ meta.caller, summary ] }
        .groupTuple()
        .map { caller, summaries -> [ [ id: "${assembly_name}.${caller}", caller: caller ], summaries ] }
        // locus_consolidate summaries are only used by protein consolidation
        .filter { meta, _summaries ->
            meta.caller != 'locus_consolidate' || ( ! skip_protein_consolidation && ( orf_callers || user_orf_names ) )
        }

    COLLECT_FEATURECOUNTSSUMMARY ( ch_collect_summary )
    ch_versions = ch_versions.mix(COLLECT_FEATURECOUNTSSUMMARY.out.versions)

    // Protein consolidation re-aggregates locus counts, so reuse the locus Unassigned_* counts for it
    def ch_unassigned_per_caller = COLLECT_FEATURECOUNTSSUMMARY.out.unassigned
        .flatMap { meta, unassigned -> withLoci(meta, unassigned, total_orf_sources == 1, locus_meta) }
        .branch { meta, _unassigned ->
            locus_consolidate: meta.caller == 'locus_consolidate'
            other: true
        }
    def ch_unassigned_protein_consolidate = channel.empty()
    if ( ! skip_protein_consolidation && ( orf_callers || user_orf_names ) ) {
        // Pad to the 4 provenance columns: CUSTOM_COLLECTSTATS needs all fcs files in a call to share columns
        ch_unassigned_protein_consolidate = ch_unassigned_per_caller.locus_consolidate
            .flatMap { _meta, unassigned -> (unassigned instanceof List) ? unassigned : [ unassigned ] }
            .collectFile { f ->
                // Empty (-stub) or header-only files would break lines[1..-1]
                def lines = file(f).readLines()
                def widened = lines.size() < 2
                    ? ( lines ? lines[0] + '\tcallers\tn_calls\tn_loci\tloci\n' : '' )
                    : ( [ lines[0] + '\tcallers\tn_calls\tn_loci\tloci' ] +
                        lines[1..-1].collect { line -> line + '\t\t\t\t' } ).join('\n') + '\n'
                [ file(f).name, widened ]
            }
            .collect()
            .map { widened -> [ [ id: "${assembly_name}.${protein_consolidate_name}", caller: protein_consolidate_name ], widened ] }
    }
    ch_unassigned_per_caller = ch_unassigned_per_caller.other.mix(ch_unassigned_protein_consolidate)

    CUSTOM_COLLECTFEATURECOUNTS ( ch_collect_feature.other )

    // Strips TransDecoder's cds. prefix; a no-op for other callers
    FORMAT_STRIPCDSPREFIX ( CUSTOM_COLLECTFEATURECOUNTS.out.counts )

    // Must hold every annotated caller: CUSTOM_COLLECTSTATS left-joins onto it
    def ch_counts_per_caller = FORMAT_STRIPCDSPREFIX.out.counts.mix(ch_protein_consolidate_counts)

    // Annotation tables to count reads for: [ caller, column name, filter, table ]
    def ch_to_count = channel.empty()

    //
    // SUBWORKFLOW: run eggnog_mapper on the ORF-called amino acid sequences
    //
    if ( ! skip_eggnog ) {
        EGGNOG(ch_protein, params.eggnog_db_url, params.eggnog_dmnd_url, params.eggnog_taxa_url, params.eggnog_batchsize)
        ch_to_count       = ch_to_count.mix( EGGNOG.out.to_count )
        ch_parquet_tables = ch_parquet_tables.mix( EGGNOG.out.emappertsv.map { _meta, tsv -> tsv } )
    }

    //
    // SUBWORKFLOW: run kofamscan on the ORF-called amino acid sequences
    //
    if( !skip_kofamscan ) {
        def ch_kofamscan = ch_protein.map { meta, protein -> [ meta, protein ] }
        KOFAMSCAN( ch_kofamscan, params.kofam_ko_list_url, params.kofam_profiles_url, params.kofamscan_batchsize )
        ch_to_count       = ch_to_count.mix( KOFAMSCAN.out.to_count )
        ch_parquet_tables = ch_parquet_tables
            .mix( KOFAMSCAN.out.kofam_table_tsv.map { _meta, tsv -> tsv } )
            .mix( KOFAMSCAN.out.kofam_table_uniq.map { _meta, tsv -> tsv } )
        // KEGG has no release tag: record the source and the date of the local copy.
        ch_db_versions = ch_db_versions.mix(
            KOFAMSCAN.out.ko_list.map { ko_list ->
                [ 'KOFAMSCAN_SCAN', 'kofamscan_db', "source=${params.kofam_ko_list_url}; retrieved=${new Date(ko_list.lastModified()).format('yyyy-MM-dd')}" ]
            }
        )
    }

    //
    // SUBWORKFLOW: run dbCAN CAZyme annotation on the ORF-called amino acid sequences
    //
    if( !skip_dbcan ) {
        DBCAN( ch_protein, params.dbcan_batchsize )
        ch_to_count       = ch_to_count.mix( DBCAN.out.to_count )
        ch_parquet_tables = ch_parquet_tables.mix( DBCAN.out.cazyme_annotation.map { _meta, tsv -> tsv } )
        // dbCAN has no release tag: record the date of the local copy.
        ch_db_versions = ch_db_versions.mix(
            DBCAN.out.database.map { dbcan_db ->
                [ 'RUNDBCAN_CAZYMEANNOTATION', 'dbcan_db', "source=run_dbcan database (built-in default mirror); retrieved=${new Date(dbcan_db.lastModified()).format('yyyy-MM-dd')}" ]
            }
        )
    }

    //
    // SUBWORKFLOW: run InterProScan on the ORF-called amino acid sequences
    //
    if ( ! skip_interproscan ) {
        INTERPROSCAN_ANNOTATION( ch_protein, params.interproscan_db_url, params.interproscan_batchsize )
        ch_to_count       = ch_to_count.mix( INTERPROSCAN_ANNOTATION.out.to_count )
        ch_parquet_tables = ch_parquet_tables.mix( INTERPROSCAN_ANNOTATION.out.annotation.map { _meta, tsv -> tsv } )
    }

    //
    // MODULE: Use QUAST to judge assembly quality, piped into MultiQC via its native report.tsv parser
    //
    QUAST(
        ch_assembly_contigs,
        channel.value([ [:], [] ]),
        channel.value([ [:], [] ])
    )
    ch_multiqc_files = ch_multiqc_files.mix(QUAST.out.results.map { _meta, dir -> dir })

    //
    // SUBWORKFLOW: Eukulele
    //
    if ( ! skip_eukulele ) {
        // No --eukulele_db means a user-provided database directory
        def ch_eukulele_db = channel.empty()
        if ( params.eukulele_db ) {
            // file(), not java.io.File, so s3:// paths work
            def d = file(params.eukulele_dbpath)
            if ( ! d.exists() ) {
                d.mkdirs()
            }
            ch_eukulele_db = channel
                .of ( params.eukulele_db )
                .map { db -> [ db, file(params.eukulele_dbpath) ] }
        } else {
            ch_eukulele_db = channel.fromPath(params.eukulele_dbpath, checkIfExists: true)
                .map { path -> [ [], path ] }
        }
        EUKULELE( ch_protein, ch_eukulele_db, params.eukulele_batchsize )

        ch_to_count       = ch_to_count.mix( EUKULELE.out.to_count )
        ch_parquet_tables = ch_parquet_tables.mix( EUKULELE.out.tax.map { _meta, tsv -> tsv } )

        // Not EUKULELE_SEARCH: its versions.yml would replace a tuple under the same key.
        ch_db_versions = ch_db_versions.mix(
            ch_eukulele_db.map { db, directory ->
                [ 'EUKULELE_DB', 'eukulele_db', "source=${db ?: 'user-provided'}; retrieved=${eukuleleDbRetrievedDate(directory)}" ]
            }
        )
    }

    //
    // SUBWORKFLOW: Diamond taxonomy, every caller x every db
    //
    // Guarded although ch_diamond_dbs is empty without it: splitFasta would still copy every protein set
    if ( params.diamond_dbs ) {
        DIAMONDTAX( ch_protein, ch_diamond_dbs, params.diamond_batchsize )

        ch_to_count       = ch_to_count.mix( DIAMONDTAX.out.to_count )
        ch_parquet_tables = ch_parquet_tables
            .mix( DIAMONDTAX.out.taxonomy.map { _meta, tsv -> tsv } )
            .mix( DIAMONDTAX.out.taxonomy_taxdump.map { _meta, tsv -> tsv } )
    }

    //
    // MODULE: Count the reads of annotated ORFs, one column per annotation table
    //
    CUSTOM_COUNTANNOTATED (
        ch_counts_per_caller
            .map { meta, counts -> [ meta.caller, meta, counts ] }
            .join(
                // Sorted by column name: the order is part of the task hash and that of the output columns
                ch_to_count
                    .map { caller, column, filter, table -> [ caller, [ column, filter, table ] ] }
                    .groupTuple()
                    .map { caller, tables -> [ caller, tables.sort { t -> t[0] } ] }
            )
            .map { _caller, meta, counts, tables ->
                [ meta, counts, tables.collect { t -> t[0] }, tables.collect { t -> t[1] }, tables.collect { t -> t[2] } ]
            }
    )

    //
    // MODULE: Collect statistics from mapping analysis
    //

    // Left join, so callers without annotation tables still get stats
    def ch_fcs_mergetab_per_caller = ch_counts_per_caller
        .map { meta, fcs -> [ meta.caller, meta, fcs ] }
        .join(
            CUSTOM_COUNTANNOTATED.out.tsv.map { meta, mergetab -> [ meta.caller, mergetab ] },
            remainder: true
        )
        // Drop right-only entries: a null meta would crash CUSTOM_COLLECTSTATS
        .filter { _caller, meta, _fcs, _mergetab -> meta != null }
        // Optional output: callers without Unassigned_* rows emit nothing
        .join(
            ch_unassigned_per_caller.map { meta, unassigned -> [ meta.caller, unassigned ] },
            remainder: true
        )
        .filter { _caller, meta, _fcs, _mergetab, _unassigned -> meta != null }
        .map { _caller, meta, fcs, mergetab, unassigned ->
            // A single-file glob match collapses to a bare Path rather than a List.
            def unassignedFiles = unassigned == null ? [] : (unassigned instanceof List ? unassigned : [ unassigned ])
            [ meta, fcs, mergetab ?: [], unassignedFiles ]
        }

    ch_collect_stats = ch_collect_stats
        .combine( ch_fcs_mergetab_per_caller )
        .map { _origMeta, samples, trimlogs, bblogs, idxstats, callerMeta, fcs, mergetab, unassigned ->
            // Each fcs file becomes a column, named from its filename between the first two dots
            [ callerMeta, samples, trimlogs, bblogs, idxstats, [ fcs ] + unassigned, mergetab ]
        }

    CUSTOM_COLLECTSTATS(ch_collect_stats)

    //
    // MODULE: Write summary_tables/ as Parquet, keyed on filename since metas collide
    //
    if ( ! skip_parquet ) {
        DUCKDB_TABLE2PARQUET(
            ch_parquet_tables
                .mix( ch_counts_per_caller.map { _meta, tsv -> tsv } )
                .mix( COLLECT_LOCUSCONSOLIDATE.out.counts.map { _meta, tsv -> tsv } )
                .mix( HMMCLASSIFY.out.hmmrank.map { _meta, tsv -> tsv } )
                .mix( CUSTOM_COLLECTSTATS.out.overall_stats.map { _meta, tsv -> tsv } )
                // EUKulele's table is renamed when it is published
                .map { tsv -> [ [ id: tsv.name.replaceAll(/\.tsv(\.gz)?$/, '').replaceAll(/\.taxonomy_classification$/, '.eukulele.taxonomy') ], tsv ] }
        )
    }

    //
    // Collate and save software versions
    //
    // Must come after the last mix into ch_versions or ch_db_versions.
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .mix(ch_db_versions)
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
            name: 'nf_core_'  +  'metatdenovo_software_'  + 'mqc_'  + 'versions.yml',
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
                [id: 'metatdenovo'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
