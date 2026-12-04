#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
 * CHECK_IPR_DATA runs once, before any chunking, and stops the run with a
 * clear message if the data bound with --interpro_data was released for a
 * different InterProScan version than the one in the container. Without
 * it, the mismatch only surfaces inside InterProScan, part-way through.
 */
process CHECK_IPR_DATA {
    label 'cpu'

    output:
    val true

    script:
    """
    bash ${projectDir}/bin/check_interpro_data.sh
    """
}


process INTERPROSCAN {
    tag { "${dataset_name}_${chunk_file.simpleName}" }

    label 'cpu'

    input:
    tuple val(dataset_name), path(chunk_file)

    output:
    tuple val(dataset_name), path("*.tsv"), path("*.xml")

    script:
    """
    # module purge
    # module load adoptopenjdk/11.0.12+7
    # module load interproscan/5.66-98.0

    export TMPDIR=\$(mktemp -d)


    /opt/interproscan/interproscan.sh \
        -i ${chunk_file} \
        -f TSV,XML \
        --cpu ${task.cpus} \
        --tempdir \$TMPDIR
    """
}
