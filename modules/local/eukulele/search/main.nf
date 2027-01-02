process EUKULELE_SEARCH {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/eukulele:2.1.2--pyhdfd78af_0' :
        'biocontainers/eukulele:2.1.2--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(fasta), val(dbname), path(eukdb)

    output:
    tuple val(meta), path("${prefix}/taxonomy_estimation/*.out.gz"), val("${dbname}"), emit: taxonomy_estimation
    tuple val(meta), path("${prefix}/*_full/diamond/*")                              , emit: diamond
    path("versions.yml"), emit: versions, topic: versions

    script:
    def args     = task.ext.args ?: ''
    prefix       = task.ext.prefix ?: "${meta.id}"
    def gunzip   = fasta =~ /\.gz$/ ? "gunzip -c ${fasta} > ./contigs/proteins.faa" : "mv ${fasta} contigs/proteins.faa"
    def database = dbname ? "--database ${dbname}" : ''

    // Without --no_busco every run exits 1.
    // EUKulele's taxonomy_counts tables are not output: it shuffles the ranks, so most of them are wrong.
    // EUKulele writes its errors only to ${prefix}/log/*.err, hence the tail on failure.
    // EUKulele does not pass --CPUs on to DIAMOND and takes every core of the host, so sitecustomize.py, which
    // Python imports at startup, sets the core count it sees: https://github.com/AlexanderLabWHOI/EUKulele/pull/79
    // EUKulele calls plt.show(), which on a desktop (conda) opens windows and waits, hence MPLBACKEND.
    // On import, EUKulele reads the `free` column of `free -m` and retries forever if it is missing, as in a non-English locale.
    """
    export LC_ALL=C
    mkdir contigs
    $gunzip
    mkdir pycustom
    echo 'import os; os.cpu_count = lambda: ${task.cpus}' > pycustom/sitecustomize.py
    export PYTHONPATH=\$PWD/pycustom
    export MPLBACKEND=Agg
    EUKulele \\
        $args \\
        $database \\
        --protein_extension .faa \\
        --reference_dir $eukdb \\
        -o ${prefix} \\
        --CPUs ${task.cpus} \\
        --no_busco \\
        -s \\
        contigs || { rc=\$?; tail -n 20 ${prefix}/log/*.err >&2 || true; exit \$rc; }

    gzip ${prefix}/*_full/diamond/*.out
    gzip ${prefix}/taxonomy_estimation/*.out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eukulele: \$(EUKulele --version 2>&1 | grep "current EUKulele version" | sed "s/The current EUKulele version is //")
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}/taxonomy_estimation ${prefix}/mets_full/diamond
    gzip -c /dev/null > ${prefix}/taxonomy_estimation/empty.out.gz
    gzip -c /dev/null > ${prefix}/mets_full/diamond/empty.out.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eukulele: 2.1.2
    END_VERSIONS
    """
}
