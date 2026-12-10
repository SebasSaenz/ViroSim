"""Run an offline end-to-end simulation with synthetic FASTA references."""
import csv
import gzip
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FIXTURES = Path(__file__).resolve().parent / "fixtures"


class ViroSimSmokeTest(unittest.TestCase):
    def test_compressed_abundance_run(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "simulation"
            subprocess.run(
                [
                    sys.executable, str(ROOT / "virosim.py"),
                    "--iss", os.environ.get("ISS_EXECUTABLE", "iss"),
                    "--accessions", str(FIXTURES / "accessions.txt"),
                    "--local-fasta", str(FIXTURES / "references.fasta"),
                    "--abundance-table", str(FIXTURES / "abundance.csv"),
                    "--outdir", str(output),
                    "--", "--model", "novaseq", "--n_reads", "40",
                    "--cpus", "1", "--seed", "42", "--compress",
                ],
                check=True,
                timeout=60,
            )
            with (output / "read_proportions.csv").open(newline="") as report:
                rows = list(csv.DictReader(report))
            self.assertEqual(
                [(row["accession"], int(row["reads"]), float(row["read_fraction"])) for row in rows],
                [("SYN_000001.1", 10, 0.25), ("SYN_000002.1", 30, 0.75)],
            )
            for mate in (1, 2):
                with gzip.open(output / f"reads_R{mate}.fastq.gz", "rt") as reads:
                    self.assertEqual(sum(1 for _ in reads), 20 * 4)


if __name__ == "__main__":
    unittest.main()
