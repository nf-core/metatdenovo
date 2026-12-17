process FORMATSPADES {
    tag "$meta.id"
    label 'process_low'

    conda "conda-forge::gzip=1.11"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("rnaspades.format_header.transcript.fa.gz") , emit: assembly
    tuple val("${task.process}"), val('gzip'), eval('gzip --version 2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions
    tuple val("${task.process}"), val('sed'), eval('sed --version | sed "1!d; s/.* //"'), emit: versions_sed, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:

    """
    cp $assembly rnaspades.fa.gz
    gunzip -c rnaspades.fa.gz  | sed 's/>NODE_\\([0-9]*\\).*/>NODE_\\1/g' | gzip -c > rnaspades.format_header.transcript.fa.gz
    """

    stub:

    """
    gzip -c /dev/null > rnaspades.format_header.transcript.fa.gz
    """
}
