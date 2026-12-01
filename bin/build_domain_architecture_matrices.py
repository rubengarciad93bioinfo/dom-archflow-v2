#!/usr/bin/env python3
"""
Build binary domain-architecture matrices and PHYLIP files.

This script consolidates the original raw_to_matrix.py and bidom_content.py
logic into a documented command-line tool.

Input architecture table
------------------------
CSV with header (dom-archflow-v2):
seqId, proteome_id, tax_id, taxonomy, doms, names, clans, types, completeness, version

The original nine-column headerless publication format is also accepted.

Encodings
---------
minimal:
    Main encoding used for the paper.
    Single-domain proteins contribute uni-domain characters.
    Multidomain proteins contribute ordered adjacent domain-pair characters only.

domain:
    Domain-content matrix: presence/absence of individual domains, regardless
    of whether they occur in single-domain or multidomain proteins.

domain_plus_pair:
    Domain-content plus ordered adjacent pair-content matrix.

pair:
    Ordered adjacent pair-content matrix only.

full_architecture:
    Presence/absence of full domain architectures.

All feature columns are binarized and features present in fewer than --min-presence
proteomes are removed before export.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Iterable, List, Sequence

import numpy as np
import pandas as pd


ARCH_COLUMNS = [
    "seq_id", "proteome_id", "tax_id", "taxonomy",
    "arch_dom", "arch_dom_name", "arch_clan", "arch_type", "completeness"
]


def clean_token(token: str) -> str:
    """Remove Pfam/clan version suffixes and normalize feature identifiers."""
    token = re.sub(r"\.[0-9]+$", "", str(token).strip())
    return token.upper()


def split_architecture(architecture: str) -> List[str]:
    if pd.isna(architecture):
        return []
    return [clean_token(x) for x in str(architecture).split("-") if str(x).strip()]


def ordered_adjacent_pairs(tokens: Sequence[str]) -> List[str]:
    return [f"{tokens[i]}-{tokens[i + 1]}" for i in range(len(tokens) - 1)]


def add_features(feature_map: dict, proteome_id: str, features: Iterable[str]) -> None:
    if proteome_id not in feature_map:
        feature_map[proteome_id] = set()
    feature_map[proteome_id].update(x for x in features if x)


def load_architecture_table(path: Path, feature_level: str) -> pd.DataFrame:
    """Accept the v2 headered CSV or the original publication's headerless CSV."""
    with path.open(encoding="utf-8") as handle:
        first_line = handle.readline().strip()

    if first_line.startswith("seqId,proteome_id,"):
        df = pd.read_csv(path, dtype=str, keep_default_na=False)
        renames = {
            "seqId": "seq_id",
            "doms": "arch_dom",
            "names": "arch_dom_name",
            "clans": "arch_clan",
            "types": "arch_type",
        }
        df = df.rename(columns=renames)
        missing = set(ARCH_COLUMNS) - set(df.columns)
        if missing:
            raise ValueError(f"Missing architecture columns: {sorted(missing)}")
        df = df[ARCH_COLUMNS]
    else:
        df = pd.read_csv(path, names=ARCH_COLUMNS, header=None,
                         dtype=str, keep_default_na=False)
        if len(df.columns) != len(ARCH_COLUMNS):
            raise ValueError("Expected nine columns in headerless architecture CSV")

    if df.empty or df["proteome_id"].eq("").any():
        raise ValueError("Architecture input is empty or has missing proteome IDs")
    if df["seq_id"].eq("").any():
        raise ValueError("Architecture input has empty protein IDs")

    if feature_level == "domain":
        df["architecture"] = df["arch_dom"]
    elif feature_level == "clan":
        df["architecture"] = df["arch_clan"]
    else:
        raise ValueError("--feature-level must be 'domain' or 'clan'")

    if df["architecture"].eq("").any():
        raise ValueError("Architecture input has empty features")
    return df


def build_feature_sets(df: pd.DataFrame, encoding: str) -> dict:
    # Preserve every proteome even if this encoding has no surviving features.
    feature_map = {str(pid): set() for pid in df["proteome_id"].unique()}

    for row in df.itertuples(index=False):
        proteome_id = str(row.proteome_id)
        tokens = split_architecture(row.architecture)
        if not tokens:
            continue

        if encoding == "minimal":
            if len(tokens) == 1:
                features = [tokens[0]]
            else:
                features = ordered_adjacent_pairs(tokens)

        elif encoding == "domain":
            features = tokens

        elif encoding == "pair":
            features = ordered_adjacent_pairs(tokens) if len(tokens) > 1 else []

        elif encoding == "domain_plus_pair":
            features = tokens + (ordered_adjacent_pairs(tokens) if len(tokens) > 1 else [])

        elif encoding == "full_architecture":
            features = ["-".join(tokens)]

        else:
            raise ValueError(f"Unsupported encoding: {encoding}")

        add_features(feature_map, proteome_id, features)

    return feature_map


def feature_sets_to_matrix(feature_map: dict) -> pd.DataFrame:
    proteomes = sorted(feature_map)
    features = sorted(set().union(*feature_map.values())) if feature_map else []
    matrix = pd.DataFrame(0, index=proteomes, columns=features, dtype=np.uint8)

    for proteome_id, feats in feature_map.items():
        matrix.loc[proteome_id, list(feats)] = 1

    return matrix


def attach_metadata(matrix: pd.DataFrame, df: pd.DataFrame) -> pd.DataFrame:
    metadata = (
        df.drop_duplicates("proteome_id")
          .set_index("proteome_id")[["tax_id", "taxonomy", "completeness"]]
          .reindex(matrix.index)
    )
    out = pd.concat([metadata, matrix], axis=1)
    out.index.name = "proteome_id"
    return out


def filter_metadata_ids(matrix_with_metadata: pd.DataFrame, metadata_ids: Path | None) -> pd.DataFrame:
    if metadata_ids is None:
        return matrix_with_metadata

    ids_df = pd.read_csv(metadata_ids)
    if "proteome_id" in ids_df.columns:
        keep = set(ids_df["proteome_id"].astype(str))
    elif "Unnamed: 0" in ids_df.columns:
        keep = set(ids_df["Unnamed: 0"].astype(str))
    else:
        keep = set(ids_df.iloc[:, 0].astype(str))

    return matrix_with_metadata.loc[matrix_with_metadata.index.astype(str).isin(keep)]


def filter_min_presence(matrix_with_metadata: pd.DataFrame, min_presence: int) -> pd.DataFrame:
    metadata_cols = ["tax_id", "taxonomy", "completeness"]
    feature_cols = [c for c in matrix_with_metadata.columns if c not in metadata_cols]
    keep_features = matrix_with_metadata[feature_cols].sum(axis=0) >= min_presence
    return matrix_with_metadata[metadata_cols + list(keep_features[keep_features].index)]


def write_phylip(matrix_with_metadata: pd.DataFrame, output_phylip: Path) -> None:
    metadata_cols = ["tax_id", "taxonomy", "completeness"]
    feature_cols = [c for c in matrix_with_metadata.columns if c not in metadata_cols]
    if len(matrix_with_metadata) < 2:
        raise ValueError("At least two taxa are needed for a matrix")
    if not feature_cols:
        raise ValueError("Matrix contains zero characters after filtering")
    if any(not str(pid).strip() or any(ch.isspace() for ch in str(pid))
           for pid in matrix_with_metadata.index):
        raise ValueError("Proteome IDs cannot be empty or contain whitespace")

    output_phylip.parent.mkdir(parents=True, exist_ok=True)
    with output_phylip.open("w") as handle:
        handle.write(f"{len(matrix_with_metadata)} {len(feature_cols)}\n")
        for proteome_id, row in matrix_with_metadata.iterrows():
            sequence = "".join(row[feature_cols].astype(str).tolist())
            handle.write(f"{proteome_id}\t{sequence}\n")


def build_matrix(
    input_csv: Path,
    output_prefix: Path,
    encoding: str,
    feature_level: str = "domain",
    min_presence: int = 2,
    metadata_ids: Path | None = None,
) -> None:
    df = load_architecture_table(input_csv, feature_level)
    feature_map = build_feature_sets(df, encoding)
    matrix = feature_sets_to_matrix(feature_map)
    matrix_with_metadata = attach_metadata(matrix, df)
    matrix_with_metadata = filter_metadata_ids(matrix_with_metadata, metadata_ids)
    if min_presence < 1:
        raise ValueError("--min-presence must be at least 1")
    matrix_with_metadata = filter_min_presence(matrix_with_metadata, min_presence)

    # Fail BEFORE publishing unusable PHYLIP/matrix files.
    n_features = len(matrix_with_metadata.columns) - 3
    if n_features == 0:
        raise ValueError(f"{encoding}: no characters remain at min-presence={min_presence}")
    print(f"{encoding}: {len(matrix_with_metadata)} taxa x {n_features} characters")

    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    matrix_with_metadata.to_csv(output_prefix.with_suffix(".csv"))
    write_phylip(matrix_with_metadata, output_prefix.with_suffix(".phylip"))


def main() -> None:
    parser = argparse.ArgumentParser(description="Build binary domain-architecture matrices.")
    parser.add_argument("--input", required=True, type=Path, help="Combined architecture CSV without header.")
    parser.add_argument(
        "--encoding",
        required=True,
        choices=["minimal", "domain", "pair", "domain_plus_pair", "full_architecture"],
        help="Matrix encoding to build.",
    )
    parser.add_argument(
        "--feature-level",
        default="domain",
        choices=["domain", "clan"],
        help="Use Pfam domains or Pfam clans as architecture units.",
    )
    parser.add_argument("--output-prefix", required=True, type=Path, help="Output prefix for .csv and .phylip files.")
    parser.add_argument("--min-presence", default=2, type=int, help="Minimum number of proteomes in which a feature must occur.")
    parser.add_argument(
        "--metadata-ids",
        default=None,
        type=Path,
        help="Optional CSV containing the final proteome IDs to retain. Uses column proteome_id, Unnamed: 0, or first column.",
    )
    args = parser.parse_args()

    build_matrix(
        input_csv=args.input,
        output_prefix=args.output_prefix,
        encoding=args.encoding,
        feature_level=args.feature_level,
        min_presence=args.min_presence,
        metadata_ids=args.metadata_ids,
    )


if __name__ == "__main__":
    main()
