process INTERPROSCAN_DATABASE {
    tag "InterProScan data"
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    // storeDir can point at an s3:// path; Nextflow's AWS Batch executor stages that copy by
    // shelling out to `aws` inside the task's own container, which the plain wget image lacks.
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/bc/bceb5c307eb199ae3eca0eecfd71a0a4a918ce90e6fd96ecc749603426337823/data'
        : 'community.wave.seqera.io/library/wget_awscli_gzip_tar:1fad694ee6322b7d'}"

    input:
    path database_targz

    output:
    path "interproscan_db", emit: db

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # Only data/ is needed. The release archive wraps it in interproscan-<version>/, the test archive does not.
    tar -zxf ${database_targz}
    if [ -d data ]; then
        mv data interproscan_db
    else
        mv interproscan-*/data interproscan_db
        rm -rf interproscan-*
    fi
    """

    stub:
    """
    mkdir interproscan_db
    """
}
