
process BUILD_ARCHITECTURES {

    tag "${meta.id}"

    publishDir "${params.outdir}/architectures",
        mode: 'copy',
        pattern: '*.architectures.csv'

    input:
    tuple val(meta), path(pfam), path(metadata_csv)
    path builder_script
    path adapter_script

    output:
    tuple val(meta), path("${meta.id}.architectures.csv"),
        emit: csv

    script:
    """
    python3 ${adapter_script} \
        --sample "${meta.id}" \
        --pfam "${pfam}" \
        --metadata "${metadata_csv}" \
        --out "${meta.id}.architectures.csv"
    """
}
