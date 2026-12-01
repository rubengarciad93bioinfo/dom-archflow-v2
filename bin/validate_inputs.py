
#!/usr/bin/env python3

import argparse
import json
import re
import sys
from pathlib import Path

# Standard and ambiguous amino-acid codes, plus stop (*).
AA_PATTERN = re.compile(r"[ACDEFGHIKLMNPQRSTVWYBXZJUO*]+", re.I)


def validate_fasta(path):
    seen = set()
    current_id = None
    current_length = 0
    total_aa = 0

    with open(path, encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_id is not None and current_length == 0:
                    raise ValueError(f"Empty sequence: {current_id}")

                header = line[1:].strip()
                if not header:
                    raise ValueError(f"Empty FASTA header at line {line_number}")

                seq_id = header.split()[0]

                if seq_id in seen:
                    raise ValueError(f"Duplicate FASTA ID: {seq_id}")

                seen.add(seq_id)
                current_id = seq_id
                current_length = 0

            else:
                if current_id is None:
                    raise ValueError(
                        f"Sequence before FASTA header at line {line_number}"
                    )

                if not AA_PATTERN.fullmatch(line):
                    raise ValueError(
                        f"Invalid protein sequence at line {line_number}"
                    )

                residues = len(line.replace("*", ""))
                current_length += residues
                total_aa += residues

    if not seen:
        raise ValueError("FASTA contains no protein sequences")

    if current_length == 0:
        raise ValueError(f"Empty sequence: {current_id}")

    return len(seen), total_aa


def validate_gff(path):
    features = 0

    with open(path, encoding="utf-8") as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.rstrip("\r\n")

            if line == "##FASTA":
                break

            if not line or line.startswith("#"):
                continue

            fields = line.split("\t")

            if len(fields) != 9:
                raise ValueError(
                    f"GFF line {line_number}: expected 9 columns, "
                    f"found {len(fields)}"
                )

            seqid, source, feature_type, start, end, score, strand, phase, attrs = fields

            try:
                start = int(start)
                end = int(end)
            except ValueError:
                raise ValueError(
                    f"GFF line {line_number}: invalid coordinates"
                )

            if start < 1 or end < start:
                raise ValueError(
                    f"GFF line {line_number}: inconsistent coordinates"
                )

            if not seqid or not feature_type or feature_type == ".":
                raise ValueError(
                    f"GFF line {line_number}: missing required field"
                )

            if strand not in {"+", "-", ".", "?"}:
                raise ValueError(
                    f"GFF line {line_number}: invalid strand"
                )

            if phase not in {"0", "1", "2", "."}:
                raise ValueError(
                    f"GFF line {line_number}: invalid phase"
                )

            features += 1

    if features == 0:
        raise ValueError("GFF contains no annotation features")

    return features


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--gff", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    try:
        protein_count, total_aa = validate_fasta(args.fasta)
        gff_features = validate_gff(args.gff)

        report = {
            "sample": args.sample,
            "status": "PASS",
            "proteins": protein_count,
            "total_amino_acids": total_aa,
            "gff_features": gff_features,
        }

        Path(args.output).write_text(
            json.dumps(report, indent=2) + "\n",
            encoding="utf-8",
        )

        print(
            f"PASS: {args.sample} | "
            f"{protein_count} proteins | "
            f"{total_aa} aa | "
            f"{gff_features} GFF features"
        )

    except (OSError, ValueError) as exc:
        print(f"FAIL: {args.sample} | {exc}", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
