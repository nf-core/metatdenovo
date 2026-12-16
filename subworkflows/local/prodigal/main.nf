//
// Run prodigal as orf caller on contigs split by size, concatenate output and generate nice format for gff
//

include { PRODIGAL as PRODIGAL_MODULE      } from '../../../modules/nf-core/prodigal/main'
include { FIND_CONCATENATE as PRODIGAL_CAT } from '../../../modules/nf-core/find/concatenate/main'
include { FORMAT_PRODIGAL_GFF              } from '../../../modules/local/format/prodigal/main'

workflow PRODIGAL {
    take:
    fastafile // channel: [ val(meta), path(fasta) ]
    batchsize // integer: base pairs per Prodigal batch (splitFasta size counts sequence characters only)

    main:

    // Batches are named <name>.<n>.<extension>, or <name>.<n> if the assembly's name has no extension.
    PRODIGAL_MODULE (
        fastafile
            .splitFasta(size: batchsize, file: 'prodigal.fna', elem: 1)
            .map { meta, f ->
                def n = f.name.find(/(?<=\.)\d+(?=(\.[^.]*)?$)/) as Integer
                [ meta + [ id: String.format('%s.%05d', meta.id, n), parent: meta ], f ]
            },
        'gff'
    )

    // PRODIGAL_CAT concatenates in file name order; sorting here too keeps its task hash stable on resume.
    ch_batch_files = PRODIGAL_MODULE.out.gene_annotations
        .mix(
            PRODIGAL_MODULE.out.amino_acid_fasta,
            PRODIGAL_MODULE.out.nucleotide_fasta,
            PRODIGAL_MODULE.out.all_gene_annotations
        )
        .map { meta, f -> [ meta.parent + [ suffix: f.name - meta.id ], f ] }
        .groupTuple(sort: { f -> f.name })

    PRODIGAL_CAT ( ch_batch_files )

    ch_concatenated = PRODIGAL_CAT.out.file_out
        .branch { meta, f ->
            def parent = meta.findAll { k, _v -> k != 'suffix' }
            faa: meta.suffix == '.faa.gz'
                return [ parent, f ]
            gff: meta.suffix == '.gff.gz'
                return [ parent, f ]
        }

    FORMAT_PRODIGAL_GFF ( ch_concatenated.gff )

    emit:
    faa     = ch_concatenated.faa                // channel: [ val(meta), path(faa) ]
    gff     = FORMAT_PRODIGAL_GFF.out.format_gff // channel: [ val(meta), path(gff) ]
}
