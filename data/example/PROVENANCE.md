# Example data provenance

This seven-organism example was copied from files in the author's earlier `dom-archflow` research project. The table below lists the **NCBI assembly accession recorded in each bundled GFF header**, not an inferred proteome version.

| Dataset ID | Organism / reference | Assembly accession |
|---|---|---|
| Mjannaschii | *Methanocaldococcus jannaschii* | `GCF_000091665.1` |
| Synechocystis | *Synechocystis* | `GCF_000009725.1` |
| Bsubtilis | *Bacillus subtilis* subsp. *subtilis* str. 168 | `GCF_000009045.1` |
| Ecoli | *Escherichia coli* K-12 MG1655 | `GCF_000005845.2` |
| Planctopirus | *Planctopirus limnophila* | `GCF_000092105.1` |
| Lokiarchaeota | *Candidatus Lokiarchaeum* sp. GC14_75 (MAG) | `GCA_000986845.1` |
| Scerevisiae | *Saccharomyces cerevisiae* S288C | `GCF_000146045.2` |

## Included example files

- `proteins/`: protein FASTA sequences. The headers contain protein accessions and descriptions.
- `gff/`: GFF annotations with NCBI assembly metadata in their headers.
- `pfam/`: precomputed PfamScan outputs derived from the sequences.
- `samplesheet.csv`: organism identifiers and paths relative to this directory.

The **original download dates and precise annotation releases** for the input FASTA/GFF files have not been independently recovered. These assembly accessions identify the source assemblies but alone do not uniquely prove the exact protein-annotation snapshot.

## Pfam reference used for the precomputed annotations

The original local Pfam-A library contained **24,736 HMM models**, consistent with the number reported for Pfam **37.4** (released in July 2025). The release identity is **probable, not conclusively verified**.

SHA-256 of the original `Pfam-A.hmm`:

`f5dd6d0174ae942d02d065e4a962fc691e29c9906c634c68c4c11abbc28f0e95`

Its original filesystem modification date was September 22, 2025, but modification time does **not** establish release identity. The model library itself is not redistributed.

Documented archived release: https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam37.4/

## Reuse and attribution

The example contains NCBI-formatted molecular data. [NCBI's molecular-data policy](https://www.ncbi.nlm.nih.gov/home/about/policies/) states it imposes no usage or distribution restrictions, while cautioning that third-party rights may apply to individual contributions. [Pfam data distributed by InterPro](https://interpro-documentation.readthedocs.io/en/latest/license.html) are CC0 1.0. This documentation does not make a new claim of ownership over upstream data or software.

Citation for the related analysis: *Domain-combination based pan-genomic tree of life*, *Scientific Reports* (2026), https://doi.org/10.1038/s41598-026-67922-y.
