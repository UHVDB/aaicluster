process PHOLD_INSTALL {
    label 'process_gpu'
    conda "${moduleDir}/environment.yml"
    container null
    tag "Phold v1.2.2"

    output:
    path("phold_db/")   , emit: db
    path(".installed")  , emit: installed

    script:
    """
    # download phold database
    phold install \\
        -d phold_db \\
        -t ${task.cpus}

    # install pytorch with cuda support
    micromamba install -c conda-forge pytorch=*=cuda* -y
    pip install tiktoken

    touch ".installed"
    """
}
