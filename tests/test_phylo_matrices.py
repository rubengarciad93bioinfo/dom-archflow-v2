import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "build_domain_architecture_matrices",
    ROOT / "bin" / "build_domain_architecture_matrices.py",
)
MATRICES = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MATRICES)


class TestPhylogeneticMatrices(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.source = self.root / "all_architectures.csv"
        rows = [
            ("s1a", "S1", "PF00001"),
            ("s1b", "S1", "PF00002-PF00003"),
            ("s2a", "S2", "PF00001"),
            ("s2b", "S2", "PF00002-PF00003"),
            ("s3a", "S3", "PF00004"),
            ("s3b", "S3", "PF00003-PF00002"),
            ("s4a", "S4", "PF00004"),
            ("s4b", "S4", "PF00002-PF00003"),
        ]
        with self.source.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["seqId", "proteome_id", "tax_id", "taxonomy", "doms", "names", "clans", "types", "completeness", "version"])
            for seq_id, org, doms in rows:
                writer.writerow([seq_id, org, "123", org, doms, "names", doms, "Domain", "NA", "v1"])

    def build(self, encoding, min_presence=2):
        prefix = self.root / encoding
        MATRICES.build_matrix(self.source, prefix, encoding, min_presence=min_presence)
        with prefix.with_suffix(".csv").open(newline="") as handle:
            table = list(csv.DictReader(handle))
        return table, prefix.with_suffix(".phylip")

    def test_minimal_mono_and_ordered_adjacent_pairs(self):
        table, phylip = self.build("minimal")
        self.assertEqual(len(table), 4)
        self.assertIn("PF00001", table[0])
        self.assertIn("PF00004", table[0])
        self.assertIn("PF00002-PF00003", table[0])
        self.assertNotIn("PF00002", table[0])  # Only occurs within multidomain proteins
        self.assertNotIn("PF00003-PF00002", table[0])  # Unique to one taxon; filtered
        self.assertEqual(table[0]["PF00002-PF00003"], "1")
        self.assertEqual(table[2]["PF00002-PF00003"], "0")
        self.assertEqual(phylip.read_text().splitlines()[0], "4 3")

    def test_domain_content_includes_domains_from_multidomain_proteins(self):
        table, _ = self.build("domain")
        self.assertIn("PF00002", table[0])
        self.assertIn("PF00003", table[0])
        self.assertEqual(len(table), 4)

    def test_domain_plus_pair_contains_both_feature_types(self):
        table, _ = self.build("domain_plus_pair")
        self.assertIn("PF00002", table[0])
        self.assertIn("PF00002-PF00003", table[0])

    def test_zero_character_matrix_fails(self):
        with self.assertRaisesRegex(ValueError, "no characters remain"):
            self.build("minimal", min_presence=100)


if __name__ == "__main__":
    unittest.main()
