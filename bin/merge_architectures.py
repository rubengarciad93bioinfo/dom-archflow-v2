
#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path


COLUMNS = [
    "seqId",
    "proteome_id",
    "tax_id",
    "taxonomy",
    "doms",
    "names",
    "clans",
    "types",
    "completeness",
    "version",
]


def merge_architectures(inputs, output):
    seen_proteomes = set()
    seen_proteins = set()
    total_architectures = 0

    with open(output, "w", newline="", encoding="utf-8") as dst:
        writer = csv.DictWriter(dst, fieldnames=COLUMNS)
        writer.writeheader()

        for path in sorted(map(Path, inputs)):
            suffix = ".architectures.csv"

            if not path.name.endswith(suffix):
                raise ValueError(f"Unexpected filename: {path.name}")

            proteome_id = path.name.removesuffix(suffix)

            if proteome_id in seen_proteomes:
                raise ValueError(f"Duplicate proteome: {proteome_id}")

            seen_proteomes.add(proteome_id)
            count = 0

            with path.open(newline="", encoding="utf-8") as src:
                reader = csv.DictReader(src)

                if reader.fieldnames != COLUMNS:
                    raise ValueError(
                        f"Unexpected CSV columns in {path}"
                    )

                for row in reader:
                    if None in row or any(
                        value is None for value in row.values()
                    ):
                        raise ValueError(
                            f"Malformed CSV row in {path}"
                        )

                    if row["proteome_id"] != proteome_id:
                        raise ValueError(
                            f"Proteome mismatch in {path}: "
                            f"{row['proteome_id']}"
                        )

                    if not row["seqId"] or not row["doms"]:
                        raise ValueError(
                            f"Missing protein ID or domains in {path}"
                        )

                    key = (proteome_id, row["seqId"])

                    if key in seen_proteins:
                        raise ValueError(
                            f"Duplicate protein: {key}"
                        )

                    seen_proteins.add(key)
                    writer.writerow(row)
                    count += 1

            if count == 0:
                raise ValueError(f"No architectures in {path}")

            total_architectures += count
            print(f"{proteome_id}: {count} architectures")

    print(
        f"PASS: {len(seen_proteomes)} proteomes, "
        f"{total_architectures} protein architectures"
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    parser.add_argument("inputs", nargs="+")
    args = parser.parse_args()

    merge_architectures(args.inputs, args.output)


if __name__ == "__main__":
    main()
