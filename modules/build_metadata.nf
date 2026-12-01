
process BUILD_METADATA {

    tag "${meta.id}"

    publishDir "${params.outdir}/metadata",
        mode: 'copy',
        pattern: '*.csv'

    input:
    tuple val(meta), path(faa), path(gff), path(validation_report)
    path metadata_script

    output:
    tuple val(meta), path("${meta.id}.metadata.csv"),
        emit: csv

    script:
    """
    python3 ${metadata_script} \
        --proteome-id "${meta.id}" \
        --faa "${faa}" \
        --gff "${gff}" \
        --out "${meta.id}.metadata.csv" \
        --offline-only
    """
}
