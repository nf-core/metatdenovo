process KOFAMSCAN_FORMAT {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(kofamscan_tsv), path(batch_faa) // same batch order

    output:
    tuple val(meta), path("*.kofamscan.tsv.gz"), emit: kofamtsv
    tuple val("${task.process}"), val('coreutils'), eval('sort --version | sed "1!d; s/.* //"'), emit: versions_coreutils, topic: versions
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('grep'), eval('grep --version | sed "1!d; s/.* //"'), emit: versions_grep, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version 2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions
    tuple val("${task.process}"), val('sed'), eval('sed --version | sed "1!d; s/.* //"'), emit: versions_sed, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    # KofamScan computes E-values from the number of proteins in its batch, so rescale them to the whole set
    total=\$(cat ${batch_faa} | grep -c '^>' || true)
    faas=(${batch_faa})

    {
        echo "orf	ko	thrshld	score	evalue	ko_definition"

        i=0
        for tsv in ${kofamscan_tsv}; do
            n=\$(grep -c '^>' "\${faas[\$i]}" || true)
            i=\$((i + 1))

            # zgrep exits with 1 if KofamScan found no hits
            { zgrep -h -v '^#' "\$tsv" || [ \$? -eq 1 ]; } \\
                | cut -f 2-7 \\
                | awk -v total="\$total" -v n="\$n" 'BEGIN { FS = OFS = "\\t" } { \$5 = sprintf("%.2g", \$5 * total / n); print }' \\
                | sed 's/\\t"/\\t/' \\
                | sed 's/"\$//'
        done
    } | gzip -c > ${prefix}.kofamscan.tsv.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    echo "orf	ko	thrshld	score	evalue	ko_definition" | gzip -c > ${prefix}.kofamscan.tsv.gz
    """
}
