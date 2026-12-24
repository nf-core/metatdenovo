process PROKKAGFF2TSV {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(gff)

    output:
    tuple val(meta), path("*.prokka-annotations.tsv.gz"), emit: tsv
    tuple val("${task.process}"), val('coreutils'), eval('sort --version | sed "1!d; s/.* //"'), emit: versions_coreutils, topic: versions
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // The attribute keys differ between features, and the table has a column for each, so the GFF is
    // read twice: once for the keys and once for the rows. Memory use does not depend on its size.
    // Spaces around the whole attribute column are dropped, so only the last attribute loses trailing spaces.
    """
    export LC_ALL=C

    gzip -dcf ${gff} \\
        | awk 'BEGIN { FS = "\\t" }
            index(\$0, "\\t") {
                n = split(\$9, kv, ";")
                for (i = 1; i <= n; i++) {
                    p = index(kv[i], "=")
                    if (p > 1) { k = tolower(substr(kv[i], 1, p - 1)); if (k != "id" && !(k in seen)) { seen[k] = 1; print k } }
                }
            }' \\
        | sort -u > keys.txt

    gzip -dcf ${gff} \\
        | awk -v keysfile=keys.txt 'BEGIN {
                FS = OFS = "\\t"
                while ((getline k < keysfile) > 0) key[++nk] = k
                printf "orf\\tcontig\\tgene_caller\\tfeature\\tstart\\tend\\tstrand"
                for (j = 1; j <= nk; j++) printf "\\t%s", key[j]
                printf "\\n"
            }
            index(\$0, "\\t") {
                delete v
                attr = \$9
                sub(/^ +/, "", attr); sub(/ +\$/, "", attr)
                n = split(attr, kv, ";")
                for (i = 1; i <= n; i++) {
                    p = index(kv[i], "=")
                    if (p > 1) v[tolower(substr(kv[i], 1, p - 1))] = substr(kv[i], p + 1)
                }
                printf "%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s", ("id" in v ? v["id"] : "NA"), \$1, \$2, \$3, \$4, \$5, \$7
                for (j = 1; j <= nk; j++) printf "\\t%s", (key[j] in v ? v[key[j]] : "NA")
                printf "\\n"
            }' \\
        | gzip -c > ${prefix}.prokka-annotations.tsv.gz

    rm keys.txt
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.prokka-annotations.tsv.gz
    """
}
