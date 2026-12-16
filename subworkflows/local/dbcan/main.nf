//
// Run dbCAN CAZyme annotation on called ORFs, first optionally downloading the required database
//

include { RUNDBCAN_DATABASE         } from '../../../modules/nf-core/rundbcan/database/main'
include { RUNDBCAN_CAZYMEANNOTATION } from '../../../modules/nf-core/rundbcan/cazymeannotation/main'
include { DBCAN_FORMAT              } from '../../../modules/local/dbcan/format/main'
include { DBCAN_SUM                 } from '../../../modules/local/dbcan/sum/main'

workflow DBCAN {
    take:
    faa            // channel: [ val(meta), path(faa) ]
    feature_counts // channel: [ val(meta), path(fcs) ] -- meta.caller must match faa's
    batchsize      // integer: residues per batch RUNDBCAN_CAZYMEANNOTATION is run on

    main:

    RUNDBCAN_DATABASE()

    // splitFasta cannot read a zero-byte gzip, which stub runs produce.
    // Once a splitFasta has read a gzip file it reads every later file as gzip, so plain files get their own.
    ch_dbcan_split = faa
        .branch { _meta, f ->
            empty: f.size() == 0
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

    ch_dbcan_sum_input = DBCAN_FORMAT.out.dbcantsv
        .map { meta, tsv -> [ meta.caller, meta, tsv ] }
        .join( feature_counts.map { meta, fcs -> [ meta.caller, fcs ] } )
        .map { _caller, meta, tsv, fcs -> [ meta, tsv, fcs ] }

    DBCAN_SUM(ch_dbcan_sum_input)

    emit:
    cazyme_annotation = DBCAN_FORMAT.out.dbcantsv
    sumtable          = DBCAN_SUM.out.dbcan_summary
    database          = RUNDBCAN_DATABASE.out.dbcan_db // path: the database directory, for version provenance
}
