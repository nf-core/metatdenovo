//
// Assign taxonomy to proteins with Diamond, against every database, in batches of proteins
//

include { DIAMOND_BLASTP as DIAMOND_TAXONOMY         } from '../../../modules/nf-core/diamond/blastp/main'
include { TAXONKIT_LINEAGE                           } from '../../../modules/nf-core/taxonkit/lineage/main'
include { PIGZ_COMPRESS as PIGZ_DIAMOND_LINEAGE      } from '../../../modules/nf-core/pigz/compress/main'
include { FORMAT_DIAMOND_TAX_RANKLIST                } from '../../../modules/local/format/diamond/tax/ranklist/main'
include { FORMAT_DIAMOND_TAX_TAXDUMP                 } from '../../../modules/local/format/diamond/tax/taxdump/main'
include { isEmptyFasta } from '../utils_nfcore_metatdenovo_pipeline'

workflow DIAMONDTAX {

    take:
    proteins    // channel: [ val(meta), path(faa) ]; meta.caller names the ORF source
    dbs         // channel: [ val(meta), path(dmnd), path(names), path(nodes), val(ranks), val(parse_with_taxdump) ]
    batchsize   // integer: residues per Diamond batch (splitFasta size counts sequence characters only)

    main:

    // splitFasta cannot read a zero-byte gzip, which stub runs produce.
    // Once a splitFasta has read a gzip file it reads every later file as gzip, so plain files get their own.
    def ch_proteins_split = proteins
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

    def ch_batches = ch_proteins_split.gz
        .splitFasta(size: batchsize, file: 'diamond.faa', elem: 1)
        .mix( ch_proteins_split.plain.splitFasta(size: batchsize, file: 'diamond.faa', elem: 1) )
        .map { meta, faa -> [ meta, faa, faa.baseName.tokenize('.').last() as Integer ] }
        .mix( ch_proteins_split.empty.map { meta, faa -> [ meta, faa, 1 ] } )
        .map { meta, faa, n -> [ meta + [ id: String.format('%s.%05d', meta.id, n), batch: n, parent: meta ], faa ] }

    // E-values depend on the database size, not the number of queries
    def ch_diamond_input = ch_batches.combine( dbs.map { db -> [ db[0], db[1] ] } )

    DIAMOND_TAXONOMY(
        ch_diamond_input.map { pm, protein, _dm, _db -> [ pm, protein ] },
        ch_diamond_input.map { _pm, _protein, dm, db -> [ dm, db ] },
        102,
        []
    )

    // Sorted by batch number, so the lineage file lists proteins in input order
    def ch_diamond_tsv = DIAMOND_TAXONOMY.out.tsv
        .map { meta, tsv -> [ meta.parent + [ db: meta.db ], [ meta.batch, tsv ] ] }
        .groupTuple()
        .map { meta, batches -> [ meta, batches.sort { b -> b[0] }.collect { b -> b[1] } ] }

    // Not .join(): callers share db names, and join mishandles duplicate keys
    def ch_taxonkit_lineage = ch_diamond_tsv
        .map { meta, tsvs -> [ [ id: "${meta.id}.${meta.db}.lineage", db: meta.db, caller: meta.caller ], tsvs ] }
        .combine(dbs)
        .filter { meta, _tsvs, dbMeta, _dmnd, _names, _nodes, _ranks, _parse -> meta.db == dbMeta.id }

    TAXONKIT_LINEAGE(
        ch_taxonkit_lineage.map { it -> [ it[0], [], it[1] ] },
        ch_taxonkit_lineage.map { it -> it[4] },
        ch_taxonkit_lineage.map { it -> it[5] }
    )

    PIGZ_DIAMOND_LINEAGE(
        TAXONKIT_LINEAGE.out.tsv
    )

    FORMAT_DIAMOND_TAX_RANKLIST(
        PIGZ_DIAMOND_LINEAGE.out.archive
            .combine(dbs)
            .filter { archiveMeta, _archiveFile, dbMeta, _dmnd, _names, _nodes, _ranks, _parse -> archiveMeta.db == dbMeta.id }
            .map { archiveMeta, archiveFile, _dbMeta, _dmnd, _names, _nodes, ranks, _parse -> [ [ id: archiveMeta.id - ".lineage" + ".diamond", db: archiveMeta.db, caller: archiveMeta.caller ], archiveFile, ranks ] }
    )

    FORMAT_DIAMOND_TAX_TAXDUMP(
        PIGZ_DIAMOND_LINEAGE.out.archive
            .combine(dbs.filter { it -> it[5] })
            .filter { archiveMeta, _archiveFile, dbMeta, _dmnd, _names, _nodes, _ranks, _parse -> archiveMeta.db == dbMeta.id }
            .map { archiveMeta, archiveFile, _dbMeta, _dmnd, names, nodes, ranks, _parse -> [ [ id: archiveMeta.id - ".lineage" + ".diamond", db: archiveMeta.db, caller: archiveMeta.caller ], archiveFile, names, nodes, ranks ] }
    )

    emit:
    tsv               = ch_diamond_tsv                            // channel: [ val(meta), [ path(tsv) ] ], one file per batch
    lineage           = PIGZ_DIAMOND_LINEAGE.out.archive          // channel: [ val(meta), path(tsv.gz) ]
    taxonomy          = FORMAT_DIAMOND_TAX_RANKLIST.out.taxonomy  // channel: [ val(meta), path(tsv.gz) ]
    taxonomy_taxdump  = FORMAT_DIAMOND_TAX_TAXDUMP.out.taxonomy   // channel: [ val(meta), path(tsv.gz) ]
    // Diamond writes rows with taxid 0 for proteins without a taxon: for a few, or for every protein without a hit if the database is larger than its block size
    to_count          = FORMAT_DIAMOND_TAX_RANKLIST.out.taxonomy.map { meta, tsv -> [ meta.caller, "diamondtax_${meta.db}", "taxid <> '0'", tsv ] } // channel: [ val(caller), val(column name), val(filter), path(table) ], for CUSTOM_COUNTANNOTATED
}
