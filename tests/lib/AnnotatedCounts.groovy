class AnnotatedCounts {

    private static List<Map> rows(String file) {
        def lines  = new java.util.zip.GZIPInputStream(new FileInputStream(file)).readLines('UTF-8')
        def header = lines[0].split('\t', -1) as List
        return lines.drop(1).collect { l -> [ header, l.split('\t', -1) as List ].transpose().collectEntries { k, v -> [ k, v ] } }
    }

    // A column of an overall_stats table, per sample
    static Map column(String overallStats, String name) {
        def table = rows(overallStats)
        assert table && table[0].containsKey(name)
        return table.collectEntries { r -> [ r.sample, r[name] ] }
    }

    // Counts per sample of the ORFs with at least one row in the annotation table that passes the filter
    static Map expected(String counts, String annotation, Closure keep = { r -> true }) {
        def orfs = rows(annotation).findAll(keep).collect { r -> r.orf } as Set
        return rows(counts).groupBy { r -> r.sample }.collectEntries { sample, rs ->
            [ sample, rs.findAll { r -> r.orf in orfs }.sum(0) { r -> r.count as long }.toString() ]
        }
    }
}
