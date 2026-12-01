
import sys
import tempfile
import unittest
from pathlib import Path

# Import the validator from the pipeline's bin directory.
PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "bin"))

from validate_inputs import validate_fasta, validate_gff


class TestInputValidation(unittest.TestCase):

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp_dir.cleanup)
        self.root = Path(self.temp_dir.name)

    def create_file(self, name, content):
        path = self.root / name
        path.write_text(content, encoding="utf-8")
        return path

    # ---------- FASTA ----------

    def test_valid_fasta(self):
        fasta = self.create_file(
            "valid.faa",
            ">protein_1 description\nMKTAA\n"
            ">protein_2\nW*\n"
        )

        proteins, amino_acids = validate_fasta(fasta)

        self.assertEqual(proteins, 2)
        self.assertEqual(amino_acids, 6)

    def test_empty_fasta(self):
        fasta = self.create_file("empty.faa", "")

        with self.assertRaisesRegex(ValueError, "no protein sequences"):
            validate_fasta(fasta)

    def test_duplicate_protein_ids(self):
        fasta = self.create_file(
            "duplicates.faa",
            ">protein_1\nMKT\n"
            ">protein_1\nAAA\n"
        )

        with self.assertRaisesRegex(ValueError, "Duplicate FASTA ID"):
            validate_fasta(fasta)

    def test_invalid_amino_acids(self):
        fasta = self.create_file(
            "invalid.faa",
            ">protein_1\nMKT123\n"
        )

        with self.assertRaisesRegex(ValueError, "Invalid protein sequence"):
            validate_fasta(fasta)

    # ---------- GFF ----------

    def test_valid_gff(self):
        gff = self.create_file(
            "valid.gff",
            "##gff-version 3\n"
            "chr1\tRefSeq\tCDS\t1\t9\t.\t+\t0\tID=cds1\n"
        )

        self.assertEqual(validate_gff(gff), 1)

    def test_missing_gff_column(self):
        gff = self.create_file(
            "invalid.gff",
            "chr1\tRefSeq\tCDS\t1\t9\t.\t+\t0\n"
        )

        with self.assertRaisesRegex(ValueError, "expected 9 columns"):
            validate_gff(gff)

    def test_invalid_gff_coordinates(self):
        gff = self.create_file(
            "invalid_coordinates.gff",
            "chr1\tRefSeq\tCDS\t10\t3\t.\t+\t0\tID=cds1\n"
        )

        with self.assertRaisesRegex(ValueError, "inconsistent coordinates"):
            validate_gff(gff)

    def test_gff_without_features(self):
        gff = self.create_file(
            "empty.gff",
            "##gff-version 3\n"
        )

        with self.assertRaisesRegex(ValueError, "no annotation features"):
            validate_gff(gff)


if __name__ == "__main__":
    unittest.main()
