
nextflow.enable.dsl = 2

include { VALIDATE_INPUT } from './modules/validate_input.nf'
include { BUILD_METADATA } from './modules/build_metadata.nf'
include { BUILD_ARCHITECTURES } from './modules/build_architectures.nf'
include { MERGE_ARCHITECTURES } from './modules/merge_architectures.nf'
include { PHYLO_MATRICES } from './modules/phylo_matrices.nf'
include { IQTREE_RUN } from './modules/iqtree.nf'
include { PFAM_SCAN } from './modules/pfam_scan.nf'

params.input = null
params.outdir = 'results'

if (!params.input) {
    error "Missing required parameter: --input <samplesheet.csv>"
}

workflow {

    def samplesheet = file(params.input, checkIfExists: true)
    def input_dir = samplesheet.parent

    ch_samples = Channel.fromPath(samplesheet)
        .splitCsv(header: true)
        .toList()
        .flatMap { rows ->

            if (rows.isEmpty()) {
                error "Samplesheet is empty"
            }

            def seen = [] as Set

            rows.collect { row ->

                def id = row.id?.trim()
                def proteins = row.proteins?.trim()
                def gff = row.gff?.trim()

                if (!id || !proteins || !gff) {
                    error "Invalid samplesheet row: ${row}"
                }

                if (!(id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
                    error "Invalid sample ID: ${id}"
                }

                if (!seen.add(id)) {
                    error "Duplicate sample ID: ${id}"
                }

                def faa_path = input_dir.resolve(proteins).normalize()
                def gff_path = input_dir.resolve(gff).normalize()

                def faa = file(faa_path, checkIfExists: true)
                def annotation = file(gff_path, checkIfExists: true)

                tuple([id: id], faa, annotation)
            }
        }

    // Validate FASTA and GFF content before downstream analysis.
    ch_validator_script = Channel.value(
        file("${projectDir}/bin/validate_inputs.py", checkIfExists: true)
    )

   // 1. Validate FASTA and GFF.
    VALIDATE_INPUT(ch_samples, ch_validator_script)

    // 2. Stage metadata extraction script.
    ch_metadata_script = Channel.value(
        file("${projectDir}/bin/build_metadata.py", checkIfExists: true)
    )

    // 3. Extract metadata only from validated inputs.
    BUILD_METADATA(
        VALIDATE_INPUT.out.validated,
        ch_metadata_script
    )

    // Diagnostic output.
    VALIDATE_INPUT.out.report.view { meta, report ->
        "VALIDATED: ${meta.id} | ${report.fileName}"
    }

    BUILD_METADATA.out.csv.view { meta, csv ->
        "METADATA: ${meta.id} | ${csv.fileName}"
    }
     // Select how Pfam annotations are obtained.
    def ch_pfam

    if (params.pfam_mode == 'precomputed') {

        if (!params.pfam_dir) {
            error "Missing --pfam_dir for precomputed mode"
        }

        ch_pfam = VALIDATE_INPUT.out.validated.map {
            meta, faa, gff, report ->

            def pfam = file(
                "${params.pfam_dir}/pfam_${meta.id}.out",
                checkIfExists: true
            )

            tuple(meta.id, pfam)
        }

    } else if (params.pfam_mode == 'run') {

        if (!params.pfam_db_dir) {
            error "Missing --pfam_db_dir for run mode"
        }

        file(params.pfam_db_dir, checkIfExists: true)

        ch_pfam_input = VALIDATE_INPUT.out.validated.map {
            meta, faa, gff, report ->
            tuple(meta, faa)
        }

        PFAM_SCAN(ch_pfam_input)

        ch_pfam = PFAM_SCAN.out.pfam.map { meta, pfam ->
            tuple(meta.id, pfam)
        }

    } else {
        error "Invalid --pfam_mode: ${params.pfam_mode}. Use precomputed or run"
    }

    // Metadata CSVs, keyed by organism identifier.
    ch_metadata = BUILD_METADATA.out.csv.map { meta, csv ->
        tuple(meta.id, csv)
    }

    // Match Pfam annotations and metadata for each organism.
    ch_arch_input = ch_pfam.join(ch_metadata)
        .map { id, pfam, metadata ->
            tuple([id: id], pfam, metadata)
        }

    // Stage both Python scripts in the process work directory.
    ch_builder_script = Channel.value(
        file("${projectDir}/bin/build_architectures.py", checkIfExists: true)
    )

    ch_adapter_script = Channel.value(
        file("${projectDir}/bin/architectures_from_metadata.py", checkIfExists: true)
    )

    BUILD_ARCHITECTURES(
        ch_arch_input,
        ch_builder_script,
        ch_adapter_script
    )

    BUILD_ARCHITECTURES.out.csv.view { meta, csv ->
        "ARCHITECTURES: ${meta.id} | ${csv.fileName}"
    }
    // Collect the individual architecture CSVs.
    ch_architecture_files = BUILD_ARCHITECTURES.out.csv
        .map { meta, csv -> csv }
        .collect()

    // Stage the merge script.
    ch_merge_script = Channel.value(
        file("${projectDir}/bin/merge_architectures.py", checkIfExists: true)
    )

    // Merge into one validated dataset.
    MERGE_ARCHITECTURES(
        ch_architecture_files,
        ch_merge_script
    )

    MERGE_ARCHITECTURES.out.csv.view { csv ->
        "MERGED ARCHITECTURES: ${csv.fileName}"
    }
    // Generate the three phylogenetic encodings.
    ch_matrix_input = MERGE_ARCHITECTURES.out.csv
        .combine(Channel.of('domain', 'domain_plus_pair', 'minimal'))
        .map { csv, encoding -> tuple(encoding, csv) }

    ch_matrix_script = Channel.value(
        file("${projectDir}/bin/build_domain_architecture_matrices.py",
            checkIfExists: true)
    )

    PHYLO_MATRICES(ch_matrix_input, ch_matrix_script)

    PHYLO_MATRICES.out.matrices.view { encoding, csv, phylip ->
        "MATRIX: ${encoding} | ${csv.fileName} | ${phylip.fileName}"
    }
    // Prepare the PHYLIP files for phylogenetic inference.
    ch_iqtree_input = PHYLO_MATRICES.out.matrices
        .map { encoding, csv, phylip ->
            tuple(encoding, phylip)
        }

    // Infer one tree per matrix.
    IQTREE_RUN(ch_iqtree_input)

    // Display completed analyses.
    IQTREE_RUN.out.trees.view { encoding, tree, report, runlog ->
        "TREE: ${encoding} | ${tree.fileName}"
    }
}
