//
// Run InterProScan on called ORFs, first downloading the required database
//

include { INTERPROSCAN_DATABASE } from '../../../modules/local/interproscan/database/main'
include { INTERPROSCAN          } from '../../../modules/nf-core/interproscan/main'
include { INTERPROSCAN_FORMAT   } from '../../../modules/local/interproscan/format/main'
include { isEmptyFasta } from '../utils_nfcore_metatdenovo_pipeline'

workflow INTERPROSCAN_ANNOTATION {
    take:
    faa            // channel: [ val(meta), path(faa) ]
    db_url         // string: URL of the InterProScan data release tarball
    batchsize      // integer: residues per batch INTERPROSCAN is run on

    main:

    INTERPROSCAN_DATABASE( file(db_url) )

    // splitFasta cannot read a zero-byte gzip, which stub runs produce.
    // Once a splitFasta has read a gzip file it reads every later file as gzip, so plain files get their own.
    ch_interproscan_split = faa
        .map { meta, f ->
            if ( ! workflow.stubRun && isEmptyFasta(f) ) {
                error "Input FASTA '${f.name}' for '${meta.id}' contains no sequences."
            }
            [ meta, f ]
        }
        .branch { _meta, f ->
            empty: isEmptyFasta(f)
            gz:    f.name.endsWith('.gz')
            plain: true
        }

    INTERPROSCAN(
        ch_interproscan_split.gz
            .splitFasta(size: batchsize, file: 'interproscan.faa', elem: 1)
            .mix( ch_interproscan_split.plain.splitFasta(size: batchsize, file: 'interproscan.faa', elem: 1) )
            .map { meta, f -> [ meta, f, f.baseName.tokenize('.').last() as Integer ] }
            .mix( ch_interproscan_split.empty.map { meta, f -> [ meta, f, 1 ] } )
            .map { meta, f, n -> [ meta + [ id: String.format('%s.%05d', meta.id, n), batch: n, parent: meta ], f ] },
        INTERPROSCAN_DATABASE.out.db
    )

    // Sorted by batch number: input order is part of the downstream task hashes and the merged row order
    ch_interproscan_tsv = INTERPROSCAN.out.tsv
        .map { meta, tsv -> [ meta.parent, [ meta.batch, tsv ] ] }
        .groupTuple()
        .map { meta, batches -> [ meta, batches.sort { b -> b[0] }.collect { b -> b[1] } ] }

    INTERPROSCAN_FORMAT(ch_interproscan_tsv)

    emit:
    annotation = INTERPROSCAN_FORMAT.out.tsv
    to_count   = INTERPROSCAN_FORMAT.out.tsv.map { meta, tsv -> [ meta.caller, 'n_interproscan', '', tsv ] } // channel: [ val(caller), val(column name), val(filter), path(table) ], for CUSTOM_COUNTANNOTATED
}
