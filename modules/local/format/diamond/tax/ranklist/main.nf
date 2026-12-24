process FORMAT_DIAMOND_TAX_RANKLIST {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(taxfile), val(ranks)

    output:
    tuple val(meta), path("*.taxonomy.tsv.gz"), emit: taxonomy
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def rank_list = ranks ?: ''
    // Each row is handled on its own, so memory use does not depend on the number of ORFs.
    // A lineage with more levels than ranks keeps the rest in the last rank column, and one with fewer leaves NA.
    """
    export LC_ALL=C

    gzip -dcf ${taxfile} \\
        | awk 'BEGIN {
                FS = "\\t"
                m = split("${rank_list}", rr, ";")
                for (i = 1; i <= m; i++) if (rr[i] != "") rk[++n] = rr[i]
                printf "orf\\ttaxid\\tevalue\\ttaxonomy"
                for (i = 1; i <= n; i++) printf "\\t%s", rk[i]
                printf "\\n"
            }
            \$0 != "" {
                for (i = 1; i <= 4; i++) {
                    f = (i <= NF ? \$i : "")
                    sub(/^ +/, "", f); sub(/ +\$/, "", f)
                    v[i] = (f == "" ? "NA" : f)
                }
                printf "%s\\t%s\\t%s\\t%s", v[1], v[2], v[3], v[4]
                rest = v[4]
                left = (rest != "NA")
                for (j = 1; j <= n; j++) {
                    if (!left) piece = "NA"
                    else if (j == n || (p = index(rest, ";")) == 0) { piece = rest; left = 0 }
                    else { piece = substr(rest, 1, p - 1); rest = substr(rest, p + 1) }
                    printf "\\t%s", piece
                }
                printf "\\n"
            }' \\
        | gzip -c > ${prefix}.taxonomy.tsv.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.taxonomy.tsv.gz
    """
}
