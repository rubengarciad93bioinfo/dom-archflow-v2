
#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path

from build_architectures import analizar_dominios_un_archivo


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--pfam", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--out", required=True)

    args = parser.parse_args()

    with open(args.metadata, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    if len(rows) != 1:
        raise ValueError(
            f"Expected one metadata row for {args.sample}, found {len(rows)}"
        )

    metadata = rows[0]

    if metadata["proteome_id"] != args.sample:
        raise ValueError(
            f"Metadata ID mismatch: {metadata['proteome_id']} "
            f"!= {args.sample}"
        )

    output = Path(args.out)

    # Reuse the original scientific implementation.
    analizar_dominios_un_archivo(
        pfam_file=Path(args.pfam),
        output_file=output,
        proteome_id=args.sample,
        version="v1",
        umbral_solapamiento=30,
        tax_id=metadata["tax_id"],
        taxonomy=metadata["taxonomy"],
        completeness=metadata["completeness"],
    )

    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(
            f"No architecture CSV was generated for {args.sample}"
        )

    with output.open(encoding="utf-8") as handle:
        n_rows = sum(1 for _ in handle) - 1

    if n_rows <= 0:
        raise RuntimeError(
            f"No protein architectures generated for {args.sample}"
        )

    print(f"PASS: {args.sample} | {n_rows} protein architectures")


if __name__ == "__main__":
    main()
