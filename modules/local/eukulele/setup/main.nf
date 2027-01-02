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
    path "tax-table.header.txt", emit: header
    path "versions.yml"        , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def database = dbname ? "--database ${dbname}" : ''

    // EUKulele downloads and indexes inside ${eukdb}, and only what is missing. It exits 0 when the indexing fails, hence the ls.
    // After a download, EUKulele builds the index with every core of the host whatever --CPUs says, so sitecustomize.py,
    // which Python imports at startup, sets the core count it sees.
    // On import, EUKulele reads the `free` column of `free -m` and retries forever if it is missing, as in a non-English locale.
    """
    export LC_ALL=C
    mkdir contigs
    printf '>none\\nM\\n' > contigs/none.faa
    mkdir pycustom
    echo 'import os; os.cpu_count = lambda: ${task.cpus}' > pycustom/sitecustomize.py
    export PYTHONPATH=\$PWD/pycustom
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

    # EUKulele uses ${eukdb} itself only if it holds all three files
    db=$eukdb
    if [ ! -e \$db/reference.pep.fa ] || [ ! -e \$db/prot-map.json ] || [ ! -e \$db/tax-table.txt ]; then
        db=$eukdb/${dbname ?: ''}
    fi
    head -n 1 \$db/tax-table.txt > tax-table.header.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eukulele: \$(EUKulele --version 2>&1 | grep "current EUKulele version" | sed "s/The current EUKulele version is //")
    END_VERSIONS
    """

    stub:
    """
    printf 'Source_ID\\tDomain\\n' > tax-table.header.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        eukulele: 2.1.2
    END_VERSIONS
    """
}
