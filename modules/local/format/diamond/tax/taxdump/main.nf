process FORMAT_DIAMOND_TAX_TAXDUMP {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(taxfile), path(names), path(nodes), val(ranks)

    output:
    tuple val(meta), path("${prefix}.taxonomy-taxdump.tsv.gz"), emit: taxonomy
    tuple val("${task.process}"), val('coreutils'), eval('sort --version | sed "1!d; s/.* //"'), emit: versions_coreutils, topic: versions
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def rank_list = ranks ?: 'domain;superkingdom;kingdom;phylum;class;order;family;genus;species'
    // The taxon names are looked up once for each distinct lineage, which the table is then joined to row by row,
    // so memory use grows with the number of distinct lineages and not with the number of ORFs.
    // A lineage can hold several names of one rank: they are sorted and joined with "/".
    // The rank columns come in the order they first appear in the lineages sorted as text.
    """
    export LC_ALL=C

    { grep 'scientific name' ${names} || true; } | sed 's/\\t|\\t/\\t/g' | sed 's/\\t|\$/\\t/' | cut -f 1,2 > taxon_names.tsv
    sed 's/\\t|\\t/\\t/g' ${nodes} | sed 's/\\t|\$/\\t/' | cut -f 1,3 > taxon_ranks.tsv

    gzip -dcf ${taxfile} \\
        | awk -v ranks='${rank_list}' -v nodesfile=taxon_ranks.tsv -v namesfile=taxon_names.tsv 'BEGIN {
                FS = "\\t"
                m = split(ranks, rr, ";")
                for (i = 1; i <= m; i++) if (rr[i] != "") want[rr[i]] = 1
                while ((getline line < nodesfile) > 0) { split(line, a, "\\t"); if (a[2] in want) rank[a[1]] = a[2] }
                while ((getline line < namesfile) > 0) {
                    split(line, a, "\\t")
                    if (!(a[1] in rank)) continue
                    key = a[2] SUBSEP rank[a[1]]
                    if (key in pair) continue
                    pair[key] = 1
                    if (a[2] in nr) nr[a[2]] = nr[a[2]] SUBSEP rank[a[1]]
                    else nr[a[2]] = rank[a[1]]
                }
                delete rank; delete pair
            }
            {
                tax = \$4
                sub(/^ +/, "", tax); sub(/ +\$/, "", tax)
                if (tax == "" || tax == "NA" || (tax in done)) next
                done[tax] = 1
                n = split(tax, pc, ";")
                delete cnt; delete seen
                for (i = 1; i <= n; i++) {
                    nm = pc[i] ""
                    if ((nm in seen) || !(nm in nr)) continue
                    seen[nm] = 1
                    k = split(nr[nm], rl, SUBSEP)
                    for (r = 1; r <= k; r++) { c = ++cnt[rl[r]]; lst[rl[r], c] = nm }
                }
                for (rk in cnt) {
                    c = cnt[rk]
                    for (i = 2; i <= c; i++) {
                        x = lst[rk, i]
                        for (j = i - 1; j >= 1 && lst[rk, j] > x; j--) lst[rk, j + 1] = lst[rk, j]
                        lst[rk, j + 1] = x
                    }
                    s = lst[rk, 1]
                    for (i = 2; i <= c; i++) s = s "/" lst[rk, i]
                    printf "%s\\t%s\\t%s\\n", tax, rk, s
                }
            }' \\
        | sort -t \$'\\t' -k1,1 -k2,2 > lineage_ranks.tsv

    gzip -dcf ${taxfile} \\
        | awk -v trfile=lineage_ranks.tsv 'BEGIN {
                FS = "\\t"
                while ((getline line < trfile) > 0) {
                    split(line, a, "\\t")
                    if (!(a[2] in col)) { col[a[2]] = ++nc; name[nc] = a[2] }
                    cell[a[1], a[2]] = a[3]
                }
                printf "orf\\ttaxid\\tevalue\\ttaxonomy"
                for (j = 1; j <= nc; j++) printf "\\t%s", name[j]
                printf "\\n"
            }
            \$0 != "" {
                for (i = 1; i <= 4; i++) {
                    f = (i <= NF ? \$i : "")
                    sub(/^ +/, "", f); sub(/ +\$/, "", f)
                    v[i] = (f == "" ? "NA" : f)
                }
                printf "%s\\t%s\\t%s\\t%s", v[1], v[2], v[3], v[4]
                for (j = 1; j <= nc; j++) printf "\\t%s", ((v[4], name[j]) in cell ? cell[v[4], name[j]] : "NA")
                printf "\\n"
            }' \\
        | gzip -c > ${prefix}.taxonomy-taxdump.tsv.gz

    rm taxon_names.tsv taxon_ranks.tsv lineage_ranks.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    gzip -c /dev/null > ${prefix}.taxonomy-taxdump.tsv.gz
    """
}
