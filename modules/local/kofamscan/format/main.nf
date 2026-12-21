process KOFAMSCAN_FORMAT {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(kofamscan_tsv)

    output:
    tuple val(meta), path("*.kofamscan.tsv.gz"), emit: kofamtsv
    tuple val("${task.process}"), val('coreutils'), eval('sort --version | sed "1!d; s/.* //"'), emit: versions_coreutils, topic: versions
    tuple val("${task.process}"), val('grep'), eval('grep --version | sed "1!d; s/.* //"'), emit: versions_grep, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version 2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions
    tuple val("${task.process}"), val('sed'), eval('sed --version | sed "1!d; s/.* //"'), emit: versions_sed, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    echo "orf	ko	thrshld	score	evalue	ko_definition" | gzip -c > ${prefix}.kofamscan.tsv.gz

    # zgrep exits with 1 if KofamScan found no hits
    { zgrep -h -v '^#' ${kofamscan_tsv} || [ \$? -eq 1 ]; } | cut -f 2-7 | sed 's/\\t"/\\t/' | sed 's/"\$//' | gzip -c >> ${prefix}.kofamscan.tsv.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    echo "orf	ko	thrshld	score	evalue	ko_definition" | gzip -c > ${prefix}.kofamscan.tsv.gz
    """
}
