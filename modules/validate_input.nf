
process VALIDATE_INPUT {

    tag "${meta.id}"

    publishDir "${params.outdir}/validation",
        mode: 'copy',
        pattern: '*.validation.json'

    input:
    tuple val(meta), path(faa), path(gff)
    path validator_script

    output:
        tuple val(meta), path(faa), path(gff),
        path("${meta.id}.validation.json"),
        emit: validated

    tuple val(meta), path("${meta.id}.validation.json"),
      emit: report

    script:
    """
    python3 ${validator_script} \
        --sample "${meta.id}" \
        --fasta "${faa}" \
        --gff "${gff}" \
        --output "${meta.id}.validation.json"
    """
}
