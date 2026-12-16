process FORMAT_LOCUSCONSOLIDATE {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b6843a97cf10e0b2e12dc395d927d6c474bea34be86b606e9c7061e82733c16/data'
        : 'community.wave.seqera.io/library/coreutils_gawk_grep_gzip_sed:782448f0bf1f7c14'}"

    input:
    tuple val(meta), path(bed)

    output:
    tuple val(meta), path("${prefix}.gff.gz")           , emit: gff
    tuple val(meta), path("${prefix}.provenance.tsv.gz"), emit: provenance
    tuple val(meta), path("${prefix}.members.tsv.gz")   , emit: members
    tuple val("${task.process}"), val('coreutils'), eval('sort --version | sed "1!d; s/.* //"'), emit: versions_coreutils, topic: versions
    tuple val("${task.process}"), val('gawk'), eval('awk --version | sed "1!d; s/GNU Awk //; s/,.*//"'), emit: versions_gawk, topic: versions
    tuple val("${task.process}"), val('gzip'), eval('gzip --version  2>&1 | grep "^gzip" | sed "s/^gzip \\([0-9.]\\+\\).*/\\1/"'), emit: versions_gzip, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"

    // Groups overlapping CDS calls (BED name "<caller>:<ID>") into loci. Calls join a locus only if
    // they overlap on the same strand and come from a caller not yet in it: same-caller genes overlap
    // routinely and must stay separate. Single-contributor loci keep the ORF ID.
    // The sweep is greedy, so the input is sorted on a total order to make ties deterministic.
    // Awk compares fields that look like numbers as numbers (1.1 equals 1.10); appending "" compares text.
    // Only one contig is in memory at a time; GNU sort spills to disk above its -S limit.
    def sort = "sort -S 2G -T . --parallel=${task.cpus}"
    """
    export LC_ALL=C

    ${sort} -k1,1 -k2,2n -k3,3n -k6,6 -k4,4 ${bed} \\
        | awk 'BEGIN { FS = OFS = "\\t"; SEP = SUBSEP }

        function flush(key,   i, n, parts, distinct, cnt, id, sep, n_found) {
            if (!(key in g_end)) return
            n = split(g_members[key], parts, SEP)
            cnt = 0
            for (i = 1; i <= n; i++) if (!(parts[i] in distinct)) { distinct[parts[i]]; cnt++ }
            # Reuse the locus a member ORF (an earlier exon) is already in, so a gene has one locus.
            id = ""
            n_found = 0
            for (i = 1; i <= n; i++) {
                if (parts[i] in orf_locus && orf_locus[parts[i]] != id) {
                    id = orf_locus[parts[i]]
                    n_found++
                }
            }
            if (n_found > 1) {
                printf "ERROR: group at %s:%d-%d(%s) holds ORFs from %d different loci, which cannot be merged here\\n", \\
                    g_chrom[key], g_start[key] + 1, g_end[key], g_strand[key], n_found > "/dev/stderr"
                exit 1
            }
            if (id == "") {
                if (cnt == 1) id = substr(parts[1], index(parts[1], ":") + 1)
                else          id = "locus_" g_chrom[key] "_" (g_start[key] + 1) "_" g_end[key] "_" g_strand[key]
            }
            print g_chrom[key], "locus_consolidate", "CDS", g_start[key] + 1, g_end[key], ".", g_strand[key], ".", "ID=" id > "loci.gff"
            for (i = 1; i <= n; i++) {
                orf_locus[parts[i]] = id
                sep = index(parts[i], ":")
                print id, substr(parts[i], 1, sep - 1), substr(parts[i], sep + 1)
            }
        }

        # Groups never span contigs, so all state can go when a contig ends.
        function flush_contig(   key) {
            for (key in g_end) flush(key)
            delete g_chrom
            delete g_start
            delete g_end
            delete g_strand
            delete g_callers
            delete g_members
            delete orf_locus
        }

        {
            name   = \$4
            strand = \$6
            key    = \$1 SEP strand
            caller = substr(name, 1, index(name, ":") - 1)

            if (\$1 "" != contig) {
                flush_contig()
                contig = \$1
            }

            if ((key in g_end) && \$2 <= g_end[key] && index(g_callers[key], SEP caller SEP) == 0) {
                if (\$3 > g_end[key]) g_end[key] = \$3
                g_callers[key] = g_callers[key] caller SEP
                g_members[key] = g_members[key] SEP name
            } else {
                flush(key)
                g_chrom[key]   = \$1
                g_strand[key]  = strand
                g_start[key]   = \$2
                g_end[key]     = \$3
                g_callers[key] = SEP caller SEP
                g_members[key] = name
            }
        }

        END { flush_contig() }' \\
        | ${sort} -t \$'\\t' -k1,1 -k2,2 -k3,3 -u \\
        | awk 'BEGIN { print "ID\\tcaller\\torf" } { print }' \\
        | gzip -c > ${prefix}.members.tsv.gz

    touch loci.gff
    ${sort} -k1,1 -k4,4n -k5,5n -k7,7 loci.gff | gzip -c > ${prefix}.gff.gz
    rm loci.gff

    # n_calls: distinct contributing ORFs, not exon segments.
    gunzip -c ${prefix}.members.tsv.gz \\
        | awk 'BEGIN { FS = OFS = "\\t"; print "ID", "callers", "n_calls" }
            NR == 1 { next }
            \$1 "" != id {
                if (NR > 2) print id, callers, n
                id = \$1
                callers = caller = \$2
                n = 1
                next
            }
            { n++ }
            \$2 "" != caller { caller = \$2; callers = callers "," caller }
            END { if (NR > 1) print id, callers, n }' \\
        | gzip -c > ${prefix}.provenance.tsv.gz
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    gzip -c /dev/null > ${prefix}.gff.gz
    gzip -c /dev/null > ${prefix}.provenance.tsv.gz
    gzip -c /dev/null > ${prefix}.members.tsv.gz
    """
}
