include { HMMER_HMMSEARCH                                } from '../../../modules/nf-core/hmmer/hmmsearch/main'
include { HMMER_FORMATTSV                                } from '../../../modules/nf-core/hmmer/formattsv/main'
include { DUCKDB_TABLE2PARQUET as HMMTBLOUT_TABLE2PARQUET } from '../../../modules/nf-core/duckdb/table2parquet/main'
include { HMMER_HMMRANK                                  } from '../../../modules/nf-core/hmmer/hmmrank/main'
include { SEQTK_HMMHITFAAS                               } from '../../../modules/local/seqtk/hmmhitfaas/main'

workflow HMMCLASSIFY {

    take:
    ch_hmmclassify // channel: [ val(meta), [ hmm, aa_fasta ] ]

    main:

    HMMER_HMMSEARCH (
        ch_hmmclassify
            .map { meta, hmm, seqdb -> [ [ id: "${meta.id}.${hmm.baseName}", caller: meta.caller, profile: hmm.baseName ], hmm, seqdb, false, true, false ] }
    )

    // Grouped by caller, so each table holds only its own caller's summaries.
    HMMER_FORMATTSV (
        HMMER_HMMSEARCH.out.target_summary
            .map { meta, summary -> [ meta.caller, [ meta.profile, summary ] ] }
            // The list of profiles is part of the task hash, so its order must not depend on which search finishes first
            .groupTuple(sort: { a, b -> a[0] <=> b[0] })
            .join(
                ch_hmmclassify
                    .map { meta, _hmm, _seqdb -> [ meta.caller, meta ] }
                    .distinct()
            )
            .map { _caller, searches, callerMeta -> [ callerMeta, searches.collect { s -> s[0] }, searches.collect { s -> s[1] } ] },
        'tblout'
    )

    HMMTBLOUT_TABLE2PARQUET ( HMMER_FORMATTSV.out.tsv )

    HMMER_HMMRANK (
        HMMTBLOUT_TABLE2PARQUET.out.parquet.map { meta, parquet -> [ meta, parquet, [] ] }
    )

    SEQTK_HMMHITFAAS(
        HMMER_HMMRANK.out.hmmrank
            .join(ch_hmmclassify)
            .map { meta, hmmrank, _hmms, faa -> [ meta, hmmrank, faa ] }
    )

    emit:
    hmmrank  = HMMER_HMMRANK.out.hmmrank
    faas     = SEQTK_HMMHITFAAS.out.faas
}
