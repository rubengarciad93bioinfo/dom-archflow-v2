# dom-archflow-v2

**A containerized Nextflow DSL2 workflow for protein-domain architecture analysis and exploratory phylogenomics.**

`dom-archflow-v2` takes protein FASTA and gene annotation GFF files, combines them with either existing PfamScan annotations or PfamScan executed within the workflow, builds alternative binary character matrices, and infers phylogenetic trees with IQ-TREE 2.

The project is an engineering-oriented reimplementation of research workflows developed for [*Domain-combination based pan-genomic tree of life*](https://doi.org/10.1038/s41598-026-67922-y). It is a **demonstration workflow**, not a reproduction of the full published data set or an independently validated phylogenetic benchmark.

## Workflow overview

```text
Samplesheet (protein FASTA + gene GFF)
                  |
           VALIDATE_INPUT
                  |
       +----------+----------+
       |                     |
 BUILD_METADATA     Pfam annotations
       |             /              \
       |      precomputed      PFAM_SCAN
       |             \              /
       |              +-------------+
       |                     |
       +----------+----------+
                  |
         BUILD_ARCHITECTURES
                  |
         MERGE_ARCHITECTURES
                  |
           PHYLO_MATRICES
          /       |        \
      domain   minimal   domain_plus_pair
          \       |        /
            IQTREE_RUN (x3)
                  |
           3 tree files
```

Three alternative binary encodings are generated:

- **`domain`**: presence/absence of individual Pfam domains.
- **`domain_plus_pair`**: presence/absence of domains and ordered adjacent domain pairs.
- **`minimal`**: a compact representation in which monodomain proteins contribute a single-domain character and multidomain proteins contribute ordered adjacent domain-pair characters.

The `minimal` representation follows the domain-combination rationale of the associated research. Species-level matrices and inferred trees in this repository should be treated as exploratory outputs.

## Requirements

- [Nextflow](https://www.nextflow.io/) (tested with **25.10.0**) and a compatible Java installation.
- [Docker](https://www.docker.com/).
- Adequate disk space and memory for the chosen input data.
- For **live PfamScan only**: a local, prepared Pfam-A database (`Pfam-A.hmm`, `Pfam-A.hmm.dat` and HMMER indices). The database is **not** bundled with this repository. See [Prepare the Pfam database](#prepare-the-pfam-database).

The Dockerfiles were tested on an Apple Silicon Mac with Linux ARM64 containers. Other architectures have not yet been independently tested.

## Build the containers

Run these commands from the repository root:

```bash
docker build -f containers/core.Dockerfile -t dom-archflow/core:0.1 .
docker build -f containers/pfam.Dockerfile -t dom-archflow/pfam:0.1 .
```

The `full_docker` Nextflow profile uses the core image for Python and IQ-TREE processes and the Pfam image for `PFAM_SCAN`.

## Prepare the Pfam database

**Only required for `--pfam_mode run`.** The seven-organism example with `--pfam_mode precomputed` works without downloading Pfam.

The bundled example was generated with a local library containing **24,736 Pfam families**, consistent with **Pfam 37.4**. Its original release label was not retained; therefore **the release identity has not been verified byte-for-byte**. Pfam 37.4 is a sensible, fixed release for new runs, but results are not guaranteed to match the bundled annotations exactly.

To prepare a separate Pfam 37.4 database, run the following from any directory **after building `dom-archflow/pfam:0.1`**:

```bash
export PFAM_DB="$HOME/PfamScan_37.4"
export PFAM_URL="https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam37.4"
mkdir -p "$PFAM_DB"

# Download the profile library and family metadata.
for name in Pfam-A.hmm Pfam-A.hmm.dat active_site.dat; do
  curl -fL --retry 3 "$PFAM_URL/$name.gz" -o "$PFAM_DB/$name.gz" || exit 1
  gzip -dc "$PFAM_DB/$name.gz" > "$PFAM_DB/$name" || exit 1
done

# Generate the HMMER indexes in the same Pfam Docker environment.
docker run --rm \
  -v "$PFAM_DB:/db" \
  --entrypoint /opt/conda/bin/hmmpress \
  dom-archflow/pfam:0.1 \
  /db/Pfam-A.hmm

# Verify the files required by PfamScan.
ls -lh "$PFAM_DB"/Pfam-A.hmm \
       "$PFAM_DB"/Pfam-A.hmm.dat \
       "$PFAM_DB"/Pfam-A.hmm.h3{f,i,m,p}
```

This downloads several gigabytes, requires additional temporary disk space, and may take substantial time. **Use a fresh directory**: these commands should not overwrite a Pfam installation you already have. `active_site.dat` is included for completeness; the example does not request active-site prediction. The exact commands above describe a documented setup procedure, **not a separately tested installation on a new machine**.

Run the workflow using the prepared directory:

```bash
nextflow run . \
  -profile full_docker \
  --input data/example/samplesheet.csv \
  --pfam_mode run \
  --pfam_db_dir "$PFAM_DB" \
  --pfam_cpus 3 \
  -resume
```

For reproducibility, record the exact release and checksum of `Pfam-A.hmm`. The historical local library used for the verified annotation comparisons has SHA-256:

```text
f5dd6d0174ae942d02d065e4a962fc691e29c9906c634c68c4c11abbc28f0e95
```

Do **not** assume that a fresh Pfam 37.4 download will have this hash until you compare it. See the [Pfam FTP documentation](https://pfam-docs.readthedocs.io/en/latest/ftp-site.html) and the [archived release directory](https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam37.4/).

## Run the bundled seven-organism example

The example includes protein FASTA, GFF and precomputed PfamScan outputs for seven organisms. It **does not require installing a Pfam database**:

```bash
nextflow run . \
  -profile full_docker \
  --input data/example/samplesheet.csv \
  --pfam_mode precomputed \
  --pfam_dir "$PWD/data/example/pfam" \
  -resume
```

This path has been successfully executed end-to-end, generating all three character matrices and all three IQ-TREE tree files.

### Expected outputs

The default output directory is `results/`. Key outputs include:

- Per-organism input validation reports and metadata files.
- Per-organism and merged protein-domain architecture tables.
- `domain`, `domain_plus_pair` and `minimal` binary character matrices (CSV and PHYLIP).
- `results/trees/domain.treefile`
- `results/trees/domain_plus_pair.treefile`
- `results/trees/minimal.treefile`

The precise set of auxiliary files depends on the pipeline modules and IQ-TREE.

## Run PfamScan inside the workflow

Specify `--pfam_mode run` and provide an absolute path to a prepared Pfam database:

```bash
nextflow run . \
  -profile full_docker \
  --input data/example/samplesheet.csv \
  --pfam_mode run \
  --pfam_db_dir "$HOME/PfamScan" \
  --pfam_cpus 3 \
  -resume
```

**Note:** This command will rescan all seven proteomes and can be computationally expensive. The complete four-organism route was validated with the earlier local PfamScan image; the replacement buildable PfamScan image has been validated separately through its Nextflow smoke test. The seven-organism live-scan command above has **not** been independently run with the replacement image.

To verify PfamScan on just two proteins:

```bash
nextflow run tests/smoke_pfam.nf \
  -profile full_docker \
  --pfam_db_dir "$HOME/PfamScan" \
  --pfam_cpus 1 \
  --outdir "$PWD/results" \
  -resume
```

This smoke test has been verified with `dom-archflow/pfam:0.1`; the produced Pfam hit records matched the previously validated reference output.

## Input samplesheet

The samplesheet is a CSV with columns:

```csv
id,proteins,gff
Mjannaschii,proteins/Mjannaschii.faa,gff/Mjannaschii.gff
```

The `proteins` and `gff` values can be relative to the samplesheet directory. `id` identifies each organism and determines the corresponding `pfam_<id>.out` filename when using precomputed Pfam annotations.

## Repository layout

```text
bin/              Python validation, annotation processing and matrix construction
containers/       Dockerfiles for analysis and PfamScan
modules/          Nextflow DSL2 processes
data/example/      Seven-organism example data and samplesheet
main.nf           Pipeline entry point
nextflow.config   Parameters and Docker profiles
tests/            Python tests and Nextflow PfamScan smoke test
```

## Data provenance and redistribution

The bundled seven-organism example was copied from the author's earlier `dom-archflow` research repository. The example contains source protein sequences, GFF annotations and derived PfamScan outputs.

The genome assembly accessions, input-file provenance and Pfam reference details are recorded in [data/example/PROVENANCE.md](data/example/PROVENANCE.md). The GFF headers identify seven NCBI assemblies; original download dates and some annotation-release details have not been recovered.

NCBI places no restrictions of its own on use or distribution of public molecular data, but third-party intellectual-property claims may exist for particular records. Downloadable Pfam data are available under CC0 1.0. See the [NCBI data usage policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) and [InterPro/Pfam license](https://interpro-documentation.readthedocs.io/en/latest/license.html). These data and their terms should be considered independently of any license applied to this repository's original source code.

Pfam model files are **not included**. Using a different release can change domain calls, binary matrices and trees.

## Reproducibility and limitations

- The precomputed-data path was tested on seven organisms with three completed IQ-TREE analyses under Docker.
- The full live-PfamScan path was tested on four organisms with the previous PfamScan image; hit records for those organisms were identical to corresponding precomputed annotations after removing comment and blank lines.
- The buildable `dom-archflow/pfam:0.1` image passed the two-protein smoke test, including exact comparison of Pfam hit records.
- The example is a **functional integration test**, not a claim about statistical robustness or biological correctness of the resulting phylogenies. Trees generated from a small and heterogeneous taxon sample should not be used as a validated reconstruction of the Tree of Life.
- Container tags and dependency constraints aid repeatability, but exact long-term reproducibility would also benefit from pinned image digests, explicit Pfam release metadata and independent execution on additional machines.

## Research background

*Domain-combination based pan-genomic tree of life*. *Scientific Reports* (2026). [DOI: 10.1038/s41598-026-67922-y](https://doi.org/10.1038/s41598-026-67922-y).

## Software license

A software license should be added before public release, after confirming ownership and permissions for any research code or third-party contributions. The license selected for original workflow code does not automatically relicense third-party example sequences or upstream tools.
