//
// Run eggnog-mapper on called ORFs, first optionally downloading the required databases
//

include { EGGNOG_DOWNLOAD } from '../../../modules/local/eggnog/download/main'
include { EGGNOGMAPPER    } from '../../../modules/nf-core/eggnogmapper/main'
include { EGGNOG_FORMAT   } from '../../../modules/local/eggnog/format/main'
include { EGGNOG_SUM      } from '../../../modules/local/eggnog/sum/main'

workflow EGGNOG {
    take:
    faa            // channel: [ val(meta), path(faa) ]
    feature_counts // channel: [ val(meta), path(fcs) ] -- meta.caller must match faa's
    db_url         // string: URL of eggnog.db.gz
    dmnd_url       // string: URL of eggnog_proteins.dmnd.gz
    taxa_url       // string: URL of eggnog.taxa.tar.gz
    batchsize      // integer: residues per batch EGGNOGMAPPER is run on

    main:

    // Only the default eggnog5.embl.de URLs carry the release (emapperdb-5.0.2); other URLs give 'unknown'.
    def eggnog_version_matcher = (db_url =~ /emapperdb-([0-9.]+)/)
    def eggnog_version = eggnog_version_matcher.find() ? eggnog_version_matcher.group(1) : 'unknown'

    EGGNOG_DOWNLOAD( file(db_url), file(dmnd_url), file(taxa_url), eggnog_version )

    ch_search_mode_db = EGGNOG_DOWNLOAD.out.dmnd.map { dmnd -> [ 'diamond', dmnd ] }

    // EGGNOGMAPPER wants one data dir; stageAs builds it, leaving EGGNOG_DOWNLOAD's storeDir layout alone.
    ch_eggnog_data_dir = EGGNOG_DOWNLOAD.out.eggnog_db
        .combine(EGGNOG_DOWNLOAD.out.taxa_db)
        .combine(EGGNOG_DOWNLOAD.out.pkl)
        // .combine() demotes to a one-item queue channel, which would cap EGGNOGMAPPER at one task.
        .first()

    // splitFasta cannot read a zero-byte gzip, which stub runs produce.
    // Once a splitFasta has read a gzip file it reads every later file as gzip, so plain files get their own.
    ch_eggnog_split = faa
        .branch { _meta, f ->
            empty: f.size() == 0
            gz:    f.name.endsWith('.gz')
            plain: true
        }

    EGGNOGMAPPER(
        ch_eggnog_split.gz
            .splitFasta(size: batchsize, file: 'eggnog.faa', elem: 1)
            .mix( ch_eggnog_split.plain.splitFasta(size: batchsize, file: 'eggnog.faa', elem: 1) )
            .map { meta, f -> [ meta, f, f.baseName.tokenize('.').last() as Integer ] }
            .mix( ch_eggnog_split.empty.map { meta, f -> [ meta, f, 1 ] } )
            .map { meta, f, n -> [ meta + [ id: String.format('%s.%05d', meta.id, n), batch: n, parent: meta ], f ] },
        ch_search_mode_db,
        ch_eggnog_data_dir
    )

    // Sorted by batch number: input order is part of the downstream task hashes and the merged row order
    ch_eggnog_annotations = EGGNOGMAPPER.out.annotations
        .map { meta, tsv -> [ meta.parent, [ meta.batch, tsv ] ] }
        .groupTuple()
        .map { meta, batches -> [ meta, batches.sort { b -> b[0] }.collect { b -> b[1] } ] }

    EGGNOG_FORMAT(ch_eggnog_annotations)

    ch_eggnog_sum_input = EGGNOG_FORMAT.out.emappertsv
        .map { meta, tsv -> [ meta.caller, meta, tsv ] }
        .join( feature_counts.map { meta, fcs -> [ meta.caller, fcs ] } )
        .map { _caller, meta, tsv, fcs -> [ meta, tsv, fcs ] }

    EGGNOG_SUM(ch_eggnog_sum_input)

    emit:
    emappertsv = EGGNOG_FORMAT.out.emappertsv
    sumtable   = EGGNOG_SUM.out.eggnog_summary
}
