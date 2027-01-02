//
// Run dbCAN CAZyme annotation on called ORFs, first optionally downloading the required database
//

include { RUNDBCAN_DATABASE         } from '../../../modules/nf-core/rundbcan/database/main'
include { RUNDBCAN_CAZYMEANNOTATION } from '../../../modules/nf-core/rundbcan/cazymeannotation/main'
include { DBCAN_FORMAT              } from '../../../modules/local/dbcan/format/main'
include { isEmptyFasta } from '../utils_nfcore_metatdenovo_pipeline'

workflow DBCAN {
    take:
    faa            // channel: [ val(meta), path(faa) ]
    batchsize      // integer: residues per batch RUNDBCAN_CAZYMEANNOTATION is run on

    main:

    RUNDBCAN_DATABASE()

    // splitFasta cannot read a zero-byte gzip, which stub runs produce.
    // Once a splitFasta has read a gzip file it reads every later file as gzip, so plain files get their own.
    ch_dbcan_split = faa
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

    RUNDBCAN_CAZYMEANNOTATION(
        ch_dbcan_split.gz
            .splitFasta(size: batchsize, file: 'dbcan.faa', elem: 1)
            .mix( ch_dbcan_split.plain.splitFasta(size: batchsize, file: 'dbcan.faa', elem: 1) )
            .map { meta, f -> [ meta, f, f.baseName.tokenize('.').last() as Integer ] }
            .mix( ch_dbcan_split.empty.map { meta, f -> [ meta, f, 1 ] } )
            .map { meta, f, n -> [ meta + [ id: String.format('%s.%05d', meta.id, n), batch: n, parent: meta ], f ] },
        RUNDBCAN_DATABASE.out.dbcan_db
    )

    // Sorted by batch number: input order is part of the downstream task hashes and the merged row order
    ch_dbcan_overview = RUNDBCAN_CAZYMEANNOTATION.out.cazyme_annotation
        .map { meta, tsv -> [ meta.parent, [ meta.batch, tsv ] ] }
        .groupTuple()
        .map { meta, batches -> [ meta, batches.sort { b -> b[0] }.collect { b -> b[1] } ] }

    DBCAN_FORMAT(ch_dbcan_overview)

    emit:
    cazyme_annotation = DBCAN_FORMAT.out.dbcantsv
    to_count          = DBCAN_FORMAT.out.dbcantsv.map { meta, tsv -> [ meta.caller, 'n_dbcan', '', tsv ] } // channel: [ val(caller), val(column name), val(filter), path(table) ], for CUSTOM_COUNTANNOTATED
    database          = RUNDBCAN_DATABASE.out.dbcan_db // path: the database directory, for version provenance
}
