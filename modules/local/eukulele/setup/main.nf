process EUKULELE_SETUP {
    tag "${dbname ?: 'userdb'}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/eukulele:2.1.2--pyhdfd78af_0' :
        'biocontainers/eukulele:2.1.2--pyhdfd78af_0' }"

    input:
    tuple val(dbname), path(eukdb)

    output:
    val true           , emit: ready
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def database = dbname ? "--database ${dbname}" : ''

    // EUKulele downloads and indexes inside ${eukdb}, and only what is missing. It exits 0 when the indexing fails, hence the ls.
    // On import, EUKulele reads the `free` column of `free -m` and retries forever if it is missing, as in a non-English locale.
    """
    export LC_ALL=C
    mkdir contigs
    printf '>none\\nM\\n' > contigs/none.faa
    EUKulele \\
        setup \\
        -m mets \\
        $database \\
        --protein_extension .faa \\
        --reference_dir $eukdb \\
        -o setup \\
        --CPUs ${task.cpus} \\
        --no_busco \\
        -s \\
        contigs || { rc=\$?; tail -n 20 setup/log/*.err >&2 || true; exit \$rc; }

    if [ -z "\$(ls $eukdb/diamond/*.dmnd ${dbname ? "${eukdb}/${dbname}/diamond/*.dmnd" : ''} 2>/dev/null)" ]; then
        tail -n 20 setup/log/*err* >&2 || true
        echo "EUKulele did not build a Diamond database in $eukdb" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eukulele: \$(EUKulele --version 2>&1 | grep "current EUKulele version" | sed "s/The current EUKulele version is //")
    END_VERSIONS
    """

    stub:
    """
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eukulele: 2.1.2
    END_VERSIONS
    """
}
