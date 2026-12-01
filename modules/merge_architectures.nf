
process MERGE_ARCHITECTURES {

    publishDir "${params.outdir}/architectures",
        mode: 'copy',
        pattern: 'all_architectures.csv'

    input:
    path architecture_files
    path merge_script

    output:
    path 'all_architectures.csv', emit: csv

    script:
    """
    python3 ${merge_script} \
        --output all_architectures.csv \
        ${architecture_files.join(' ')}
    """
}
