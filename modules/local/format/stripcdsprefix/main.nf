process FORMAT_STRIPCDSPREFIX {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(counts)

    output:
    tuple val(meta), path("${prefix}.counts.tsv.gz"), emit: counts
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions
    tuple val("${task.process}"), val('sed'), eval('sed --version | sed "1!d; s/.* //"'), emit: versions_sed, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    # TransDecoder prefixes gff ORF IDs with "cds.", but not fasta ones; orf is the first column.
    # Output name equals the staged input symlink: write elsewhere and rename.
    gzip -dc ${counts} | sed 's/^cds\\.//' | gzip -c > stripped.counts.tsv.gz
    mv -f stripped.counts.tsv.gz ${prefix}.counts.tsv.gz
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > stub.counts.tsv.gz
    mv -f stub.counts.tsv.gz ${prefix}.counts.tsv.gz
    """
}
