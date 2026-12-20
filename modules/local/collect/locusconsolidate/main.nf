process COLLECT_LOCUSCONSOLIDATE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(inputfiles), path(provenance)

    output:
    tuple val(meta), path("${prefix}.counts.tsv.gz"), emit: counts
    tuple val("${task.process}"), val('coreutils'), eval('sort --version | sed "1!d; s/.* //"'), emit: versions_coreutils, topic: versions
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"

    def tables = [inputfiles].flatten().sort { f -> f.name }
    // All tables list the same loci in the same order, so they are read side by side, one locus at a
    // time, instead of being joined. GNU sort spills to disk above its -S limit.
    def sort = "sort -S 2G -T . --parallel=${task.cpus} -t \$'\\t'"
    """
    export LC_ALL=C
    # One open file per sample
    ulimit -S -n "\$(ulimit -H -n)" || true

    n=0
    for table in ${tables.join(' ')}; do
        tail -n +3 \$table | cut -f 1 | md5sum >> orders.txt &
        n=\$((n + 1))
        [ \$((n % ${task.cpus})) -ne 0 ] || wait
    done
    wait
    n_orders=\$(sort -u orders.txt | wc -l)
    if [ "\$(wc -l < orders.txt)" -ne ${tables.size()} ] || [ "\$n_orders" -ne 1 ]; then
        echo "ERROR: the featureCounts tables must list the same loci in the same order, but there are \$n_orders different lists" >&2
        exit 1
    fi
    rm orders.txt

    for table in ${tables.join(' ')}; do
        sed -n '2{p;q}' \$table | cut -f 7 | sed 's/[.]sorted[.]bam\$//'
    done > samples.txt

    # TransDecoder prefixes gff ORF IDs with "cds.", but not fasta ones.
    tail -n +3 ${tables[0]} \\
        | awk 'BEGIN { FS = OFS = "\\t" } { sub(/^cds[.]/, "", \$1); print \$1, NR }' \\
        | ${sort} -k1,1 > loci.tsv

    # Provenance in the order of the featureCounts tables
    gzip -dc ${provenance} \\
        | tail -n +2 \\
        | ${sort} -k1,1 \\
        | join -t \$'\\t' -a 2 -e NA -o 2.2,1.2,1.3 - loci.tsv \\
        | ${sort} -k1,1n > attributes.tsv
    rm loci.tsv

    # One row per locus with counts, ending in pairs of sample number and count.
    # tpm needs the sum of count/length per sample; the compensated sum keeps all decimals right.
    paste attributes.tsv \\
        <(tail -n +3 ${tables[0]} | cut -f 1-6) \\
        ${tables.collect { f -> "<(tail -n +3 ${f} | cut -f 7)" }.join(' ')} \\
        | awk 'BEGIN { FS = OFS = "\\t" }
            {
                # Bash does not notice when a command in <( ) fails; paste then fills its column with nothing
                if (\$1 != NR || \$9 == "" || NF != ${tables.size() + 9}) {
                    print "ERROR: the tables do not match in row " NR > "/dev/stderr"
                    exit 1
                }
                pairs = ""
                for (i = 10; i <= NF; i++) {
                    if (\$i == "") {
                        print "ERROR: no count for sample " (i - 9) " in row " NR > "/dev/stderr"
                        exit 1
                    }
                    if (\$i > 0) {
                        pairs = pairs OFS (i - 9) OFS \$i
                        y = \$i / \$9 - lost[i]
                        t = total[i] + y
                        lost[i] = (t - total[i]) - y
                        total[i] = t
                    }
                }
                sub(/^cds[.]/, "", \$4)
                if (pairs != "") print \$4, \$5, \$6, \$7, \$8, \$9, \$2, \$3 pairs
            }
            END { for (i in total) printf "%d\\t%.17g\\n", i - 9, total[i] > "totals.tsv" }' \\
        | gzip -1 > wide.tsv.gz

    touch totals.tsv
    gzip -dc wide.tsv.gz \\
        | awk 'BEGIN {
                FS = OFS = "\\t"
                while ((getline line < "samples.txt") > 0) sample[++n] = line
                while ((getline line < "totals.tsv") > 0) { split(line, a, FS); total[a[1]] = a[2] }
                print "orf", "chr", "start", "end", "strand", "length", "sample", "count", "tpm", "callers", "n_calls"
            }
            {
                locus = \$1 OFS \$2 OFS \$3 OFS \$4 OFS \$5 OFS \$6
                for (i = 9; i < NF; i += 2) {
                    tpm = sprintf("%.6f", \$(i + 1) / \$6 / total[\$i] * 1e6)
                    print locus, sample[\$i], sprintf("%.15g", \$(i + 1)), sprintf("%.15g", tpm), \$7, \$8
                }
            }' \\
        | gzip -c > ${prefix}.counts.tsv.gz

    rm attributes.tsv samples.txt totals.tsv wide.tsv.gz
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.counts.tsv.gz
    """
}
