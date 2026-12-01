process PHYLO_MATRICES {
    tag "${encoding}"

    publishDir "${params.outdir}/matrices", mode: 'copy'

    input:
    tuple val(encoding), path(architectures_csv)
    path matrix_script

    output:
    tuple val(encoding), path("${encoding}.csv"), path("${encoding}.phylip"), emit: matrices

    script:
    """
    python ${matrix_script} --input ${architectures_csv} --encoding ${encoding} --feature-level domain --min-presence ${params.min_presence} --output-prefix ${encoding}
    """
}
