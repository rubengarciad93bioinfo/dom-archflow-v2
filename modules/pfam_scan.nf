process PFAM_SCAN {

    tag "${meta.id}"
    cpus { params.pfam_cpus ?: 1 }
    maxForks 1

    container 'dom-archflow/pfam:0.1'

    containerOptions {
        "-v ${params.pfam_db_dir}:/db:ro"
    }

    publishDir "${params.outdir ?: 'results'}/pfam",
        mode: 'copy',
        pattern: '*.out'

    input:
    tuple val(meta), path(faa)

    output:
    tuple val(meta), path("pfam_${meta.id}.out"), emit: pfam

    script:
    """
    export PATH=/opt/conda/bin:\$PATH

    /opt/conda/bin/pfam_scan.pl \\
        -fasta ${faa} \\
        -dir /db \\
        -cpu ${task.cpus} \\
        -outfile pfam_${meta.id}.out
    """
}
