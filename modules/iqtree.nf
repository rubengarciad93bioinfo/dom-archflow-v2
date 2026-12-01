process IQTREE_RUN {

    tag "${encoding}"

    cpus params.iqtree_cpus

    publishDir "${params.outdir}/trees", mode: 'copy'

    input:
    tuple val(encoding), path(phylip)

    output:
    tuple val(encoding),
          path("${encoding}.treefile"),
          path("${encoding}.iqtree"),
          path("${encoding}.log"),
          emit: trees

    script:
    """
    iqtree2 \
        -s ${phylip} \
        -st BIN \
        -m MFP \
        -bb 1000 \
        -bnni \
        -nm 5000 \
        -T ${task.cpus} \
        -seed 12345 \
        -pre ${encoding}
    """
}
