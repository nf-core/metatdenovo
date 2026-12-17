process FORMAT_GFF2BED {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(gff)

    output:
    tuple val(meta), path("${prefix}.bed"), emit: bed
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    cat_input = gff =~ /\.gz$/ ? "gunzip -c ${gff}" : "cat ${gff}"

    // BED is 0-based half-open, GFF 1-based inclusive: start shifts by one.
    // "(^|;)ID=" skips MetaEuk's Target_ID=/TCS_ID=; no match must fail, since empty ids merge
    // unrelated loci (same guard as FORMAT_METAEUK_GFF). Strip "cds." like FORMAT_STRIPCDSPREFIX.
    """
    $cat_input \\
        | awk -v caller="${meta.caller}" 'BEGIN{FS="\\t"; OFS="\\t"}
            \$3=="CDS" {
                match(\$9, /(^|;)ID=[^;]+/)
                if (RSTART == 0) {
                    printf "ERROR: CDS record has no ID= attribute: %s\\n", \$0 > "/dev/stderr"
                    exit 1
                }
                id = substr(\$9, RSTART, RLENGTH)
                sub(/^;?ID=/, "", id)
                sub(/^cds\\./, "", id)
                print \$1, \$4-1, \$5, caller":"id, 0, \$7
            }' \\
        > ${prefix}.bed
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bed
    """
}
