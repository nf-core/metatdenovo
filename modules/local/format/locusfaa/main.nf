process FORMAT_LOCUSFAA {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(members), val(callers), path(faas)

    output:
    tuple val(meta), path("${prefix}.locus.faa.gz"), emit: faa
    tuple val("${task.process}"), val('coreutils'), eval('sort --version | sed "1!d; s/.* //"'), emit: versions_coreutils, topic: versions
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"

    // One protein per line, as "<caller>:<ORF id>", the members-table key, and the sequence.
    // Only the first header token is the id.
    def proteins = [callers, faas].transpose().collect { caller, faa ->
        def cat_input = faa.name.endsWith('.gz') ? "gunzip -c ${faa}" : "cat ${faa}"
        """${cat_input} | awk -v caller='${caller}' '
            { sub(/\\r\$/, "") }
            /^>/ { if (NR > 1) printf "\\n"; split(substr(\$0, 2), a, " "); printf "%s:%s\\t", caller, a[1]; next }
            { printf "%s", \$0 }
            END { if (NR > 0) printf "\\n" }'"""
    }.join('\n        ')

    // Longest sequence per locus, ties broken on smallest "<caller>:<ORF id>", in members-table order.
    // Awk compares ids that look like numbers as numbers (1.1 equals 1.10); appending "" compares text.
    // Sorting and joining on disk keeps the proteins out of memory; GNU sort spills above its -S limit.
    def sort = "sort -s -S 2G -T . --parallel=${task.cpus} -t \$'\\t'"
    """
    export LC_ALL=C

    gunzip -c ${members} \\
        | awk 'BEGIN { FS = OFS = "\\t" } NR > 1 { if (\$1 "" != id) { id = \$1; n++ } print \$2 ":" \$3, n, id }' \\
        | ${sort} -k1,1 > members.sorted

    {
        ${proteins}
    } \\
        | ${sort} -k1,1 \\
        | join -a 1 -t \$'\\t' members.sorted - \\
        | awk 'BEGIN { FS = OFS = "\\t" } { print \$2, (NF > 3 ? length(\$4) : -1), \$1, \$3, \$4 }' \\
        | ${sort} -k1,1n -k2,2nr -k3,3 \\
        | awk 'BEGIN { FS = "\\t" }
            \$1 == last { next }
            { last = \$1; n_loci++ }
            \$2 < 0 { if (n_missing++ < 5) missing = missing " " \$4; next }
            { print ">" \$4 "\\n" \$5 }
            END {
                # A locus without a protein would silently lose its counts downstream, so fail.
                if (n_missing) {
                    printf "ERROR: %d of %d loci had no matching protein sequence, e.g.%s\\n", \\
                        n_missing, n_loci, missing > "/dev/stderr"
                    exit 1
                }
            }' \\
        | gzip -c > ${prefix}.locus.faa.gz

    rm members.sorted
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    gzip -c /dev/null > ${prefix}.locus.faa.gz
    """
}
