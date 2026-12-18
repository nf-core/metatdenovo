process FORMAT_METAEUK_GFF {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(gff)

    output:
    tuple val(meta), path("${prefix}_format.gff.gz"), emit: format_gff
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    cat_input = gff =~ /\.gz$/ ? "gunzip -c ${gff}" : "cat ${gff}"

    // A CDS without TCS_ID= must fail: an empty id merges unrelated loci (same guard as FORMAT_GFF2BED).
    """
    $cat_input \\
        | awk 'BEGIN{FS=OFS="\\t"}
            \$3=="CDS" {
                match(\$9, /TCS_ID=[^;]+/)
                if (RSTART == 0) {
                    printf "ERROR: CDS record has no TCS_ID= attribute: %s\\n", \$0 > "/dev/stderr"
                    exit 1
                }
                id = substr(\$9, RSTART+7, RLENGTH-7)
                sub(/_CDS_[0-9]+\$/, "", id)
                print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,"ID="id";"\$9
            }' \\
        | gzip -c > ${prefix}_format.gff.gz
    """

    stub:
    prefix   = task.ext.prefix ?: "${meta.id}"

    """
    gzip -c /dev/null > ${prefix}_format.gff.gz
    """
}
