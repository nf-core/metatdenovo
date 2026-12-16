//
// Assign taxonomy to proteins with EUKulele, in batches of proteins
//

include { EUKULELE_SETUP                       } from '../../../modules/local/eukulele/setup'
include { EUKULELE_SEARCH                      } from '../../../modules/local/eukulele/search'
include { FORMAT_EUKULELE_TAX                  } from '../../../modules/local/eukulele/format_tax'
include { SUMTAXONOMY as SUM_EUKULELE_TAXONOMY } from '../../../modules/local/sumtaxonomy'

workflow EUKULELE {

    take:
    proteins       // channel: [ val(meta), path(faa) ]; meta.caller names the ORF source
    database       // channel: [ val(name), path(directory) ], one item; an empty name means a user-provided database
    feature_counts // channel: [ val(meta), path(fcs) ]; meta.caller must match the proteins'
    batchsize      // integer: residues per batch EUKULELE_SEARCH is run on

    main:

    EUKULELE_SETUP(database)

    // splitFasta cannot read a zero-byte gzip, which stub runs produce.
    // Once a splitFasta has read a gzip file it reads every later file as gzip, so plain files get their own.
    ch_proteins_split = proteins
        .branch { _meta, faa ->
            empty: faa.size() == 0
            gz:    faa.name.endsWith('.gz')
            plain: true
        }

    // With `file: true`, splits of the same file in the same size, such as DIAMONDTAX's, share their batch files
    // and can truncate them while a task reads them. A name of its own gives this split its own files.
    ch_batches = ch_proteins_split.gz
        .splitFasta(size: batchsize, file: 'eukulele', elem: 1)
        .mix( ch_proteins_split.plain.splitFasta(size: batchsize, file: 'eukulele', elem: 1) )
        .map { meta, faa -> [ meta, faa, faa.name.tokenize('.').last() as Integer ] }
        .mix( ch_proteins_split.empty.map { meta, faa -> [ meta, faa, 1 ] } )

    EUKULELE_SEARCH(
        ch_batches
            .combine(database)
            // EUKulele builds what the database lacks inside its directory, so no batch may start before the setup is done
            .combine(EUKULELE_SETUP.out.header)
            .map { meta, faa, n, dbname, directory, _header ->
                def parent = [ id: "${meta.id}.${dbname ?: 'userdb'}", caller: meta.caller, db: dbname ?: '' ]
                [ parent + [ id: String.format('%s.%05d', parent.id, n), batch: n, parent: parent ], faa, parent.db, directory ]
            }
    )

    // Sorted by batch number: input order is part of the downstream task hashes and the merged row order
    FORMAT_EUKULELE_TAX(
        EUKULELE_SEARCH.out.taxonomy_estimation
            .map { meta, taxonomy, _dbname -> [ meta.parent, [ meta.batch, taxonomy ] ] }
            .groupTuple()
            .map { meta, batches -> [ meta, batches.sort { b -> b[0] }.collect { b -> b[1] } ] },
        EUKULELE_SETUP.out.header.first()
    )

    ch_sum_taxonomy = FORMAT_EUKULELE_TAX.out.tax
        .map { meta, taxonomy -> [ meta.caller, meta, taxonomy ] }
        .join( feature_counts.map { meta, fcs -> [ meta.caller, fcs ] } )
        .map { _caller, meta, taxonomy, fcs -> [ meta, meta.db, taxonomy, fcs ] }

    SUM_EUKULELE_TAXONOMY(ch_sum_taxonomy, 'eukulele')

    emit:
    taxonomy_summary    = SUM_EUKULELE_TAXONOMY.out.taxonomy_summary // channel: [ val(meta), path(tsv.gz) ]
    taxonomy_estimation = EUKULELE_SEARCH.out.taxonomy_estimation    // channel: [ val(meta), path(out.gz), val(dbname) ], one per batch
    diamond             = EUKULELE_SEARCH.out.diamond                // channel: [ val(meta), path(out.gz) ], one per batch
    tax                 = FORMAT_EUKULELE_TAX.out.tax                // channel: [ val(meta), path(tsv.gz) ]
}
