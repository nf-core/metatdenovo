process KOFAMSCAN_UNIQUE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(kofamtsv)

    output:
    tuple val(meta), path("${prefix}.kofamscan-uniq.tsv.gz"), emit: kofamuniq
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"

    // KofamScan writes all hits of an ORF together, so only one ORF is in memory at a time.
    // Appending "" makes awk compare ORF names as text (1.1 would equal 1.10 as numbers).
    """
    gzip -dc ${kofamtsv} \\
        | awk 'BEGIN { FS = OFS = "\\t" }
            NR == 1 { print; next }
            \$3 == "" { \$3 = "NA" }
            NR == 2 || \$1 "" != orf {
                if (NR > 2) print best
                orf    = \$1 ""
                best   = \$0
                score  = \$4 + 0
                evalue = \$5 + 0
                next
            }
            \$4 + 0 > score || (\$4 + 0 == score && \$5 + 0 < evalue) {
                best   = \$0
                score  = \$4 + 0
                evalue = \$5 + 0
            }
            END { if (NR > 1) print best }' \\
        | gzip -c > ${prefix}.kofamscan-uniq.tsv.gz
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    gzip -c /dev/null > ${prefix}.kofamscan-uniq.tsv.gz
    """
}
