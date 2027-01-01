process SEQTK_HMMHITFAAS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/seqtk:1.4--h577a1d6_3':
        'biocontainers/seqtk:1.4--h577a1d6_3' }"

    input:
    tuple val(meta), path(hmmrank), path(faa)

    output:
    tuple val(meta), path("hits/*.faa.gz"), emit: faas, optional: true
    tuple val("${task.process}"), val('seqtk'), eval('seqtk 2>&1 | grep Version | sed "s/^.*Version: //; s/ .*\$//"'), emit: versions_seqtk, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir hits/

    # Profile and ORF id, without the quotes the table puts around values with e.g. a "#"
    gunzip -c $hmmrank | awk -F'\\t' -v OFS='\\t' '
        function unquote(v) { if (v ~ /^".*"\$/) { v = substr(v, 2, length(v) - 2); gsub(/""/, "\\"", v) } return v }
        NR > 1 { print unquote(\$1), unquote(\$2) }' > hits.tsv

    for profile in \$(cut -f 1 hits.tsv | sort -u); do
        seqtk subseq $faa <(awk -F'\\t' -v p="\$profile" '\$1 "" == p { print \$2 }' hits.tsv) | gzip -c > hits/${prefix}.\${profile}.faa.gz
    done
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir hits/
    gzip -c /dev/null > hits/${prefix}.faa.gz
    """
}
