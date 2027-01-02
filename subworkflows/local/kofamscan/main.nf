//
// Run KOFAMSCAN on protein fasta from orf_caller output
//

include { KOFAMSCAN_DOWNLOAD }         from '../../../modules/local/kofamscan/download/main'
include { KOFAMSCAN as KOFAMSCAN_SCAN } from '../../../modules/nf-core/kofamscan/main'
include { KOFAMSCAN_FORMAT }           from '../../../modules/local/kofamscan/format/main'
include { KOFAMSCAN_UNIQUE }           from '../../../modules/local/kofamscan/unique/main'
include { isEmptyFasta } from '../utils_nfcore_metatdenovo_pipeline'

workflow KOFAMSCAN {

    take:
    kofamscan       // Channel: val(meta), path(fasta)
    ko_list_url     // string: URL to download the KOfam ko_list file from
    profiles_url    // string: URL to download the KOfam HMM profiles archive from
    batchsize       // integer: residues per KofamScan batch (splitFasta size counts sequence characters only)

    main:

    KOFAMSCAN_DOWNLOAD( file(ko_list_url), file(profiles_url) )

    // splitFasta cannot read a zero-byte gzip, which stub runs produce.
    // Once a splitFasta has read a gzip file it reads every later file as gzip, so plain files get their own.
    ch_kofamscan_split = kofamscan
        .map { meta, faa ->
            if ( ! workflow.stubRun && isEmptyFasta(faa) ) {
                error "Input FASTA '${faa.name}' for '${meta.id}' contains no sequences."
            }
            [ meta, faa ]
        }
        .branch { _meta, faa ->
            empty: isEmptyFasta(faa)
            gz:    faa.name.endsWith('.gz')
            plain: true
        }

    ch_kofamscan_batches = ch_kofamscan_split.gz
            .splitFasta(size: batchsize, file: 'kofamscan.faa', elem: 1)
            .mix( ch_kofamscan_split.plain.splitFasta(size: batchsize, file: 'kofamscan.faa', elem: 1) )
            .map { meta, faa -> [ meta, faa, faa.baseName.tokenize('.').last() as Integer ] }
            .mix( ch_kofamscan_split.empty.map { meta, faa -> [ meta, faa, 1 ] } )
            .map { meta, faa, n -> [ meta + [ id: String.format('%s.%05d', meta.id, n), batch: n, parent: meta ], faa ] }

    KOFAMSCAN_SCAN(
        ch_kofamscan_batches,
        KOFAMSCAN_DOWNLOAD.out.koprofiles,
        KOFAMSCAN_DOWNLOAD.out.ko_list
    )

    // Sorted by batch number: input order is part of the downstream task hashes and the merged row order
    ch_kofamscan_results = KOFAMSCAN_SCAN.out.tsv
        .join(ch_kofamscan_batches)
        .map { meta, tsv, faa -> [ meta.parent, [ meta.batch, tsv, faa ] ] }
        .groupTuple()
        .map { meta, batches ->
            def sorted = batches.sort { b -> b[0] }
            [ meta, sorted.collect { b -> b[1] }, sorted.collect { b -> b[2] } ]
        }

    KOFAMSCAN_FORMAT( ch_kofamscan_results )

    KOFAMSCAN_UNIQUE( KOFAMSCAN_FORMAT.out.kofamtsv )

    emit:
    kofam_table_out   = ch_kofamscan_results.map { meta, tsv, _faa -> [ meta, tsv ] }
    kofam_table_tsv   = KOFAMSCAN_FORMAT.out.kofamtsv
    kofam_table_uniq  = KOFAMSCAN_UNIQUE.out.kofamuniq
    to_count          = KOFAMSCAN_UNIQUE.out.kofamuniq.map { meta, tsv -> [ meta.caller, 'n_kofamscan', '', tsv ] } // channel: [ val(caller), val(column name), val(filter), path(table) ], for CUSTOM_COUNTANNOTATED
    ko_list           = KOFAMSCAN_DOWNLOAD.out.ko_list // path: the KO list file, for version provenance
}
