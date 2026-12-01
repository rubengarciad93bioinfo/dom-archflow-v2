nextflow.enable.dsl = 2

include { PFAM_SCAN } from '../modules/pfam_scan.nf'

workflow {

    if (!params.pfam_db_dir) {
        error "Missing --pfam_db_dir"
    }

    ch_input = Channel.of(
        tuple(
            [id: 'smoke'],
            file("${launchDir}/tests/data/pfam_smoke.faa",
                 checkIfExists: true)
        )
    )

    PFAM_SCAN(ch_input)

    PFAM_SCAN.out.pfam.view { meta, pfam ->
        "PFAM OK: ${meta.id} | ${pfam.fileName}"
    }
}
