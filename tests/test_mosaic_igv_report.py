"""Read-backed regression for the standalone transmitted-parental-mosaic report."""

import csv
import importlib.util
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

from test_igv_report_sv import decode, make_fixture


SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/mosaic_igv_report.py"


@unittest.skipUnless(importlib.util.find_spec("pysam") and importlib.util.find_spec("igv_reports"),
                     "requires the IGV reports environment")
class MosaicIgvReportTests(unittest.TestCase):
    def test_exact_pass_alleles_and_embedded_trio_reads(self):
        import pysam
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            fixture = make_fixture(root)
            # VCF sample order differs from both pedigree role order and BAM creation order.
            path = root / "family.vcf"
            header = [
                "##fileformat=VCFv4.2",
                "##contig=<ID=chr1,length=12000>",
                '##FILTER=<ID=REVIEW,Description="Requires review">',
                '##INFO=<ID=CLASS,Number=1,Type=String,Description="Mosaic classification">',
                '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Fragment counts">',
                '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Usable fragments">',
                '##FORMAT=<ID=AF,Number=1,Type=Float,Description="Observed VAF">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdad\tmom\tkid",
            ]
            calls = [
                # Independent ALT alleles at the same locus must each have a selectable row.
                ("C", "PASS", "maternal_mosaic", "20,0:20:0", "16,4:20:0.2"),
                ("G", "PASS", "paternal_mosaic", "17,3:20:0.15", "20,0:20:0"),
                ("T", "REVIEW", "paternal_mosaic", "17,3:20:0.15", "20,0:20:0"),
                ("T", "PASS", "child_mosaic", "20,0:20:0", "20,0:20:0"),
                ("T", ".", "maternal_mosaic", "20,0:20:0", "16,4:20:0.2"),
            ]
            rows = ["\t".join(["chr1", "2001", ".", "A", alt, ".", tier, "CLASS=" + cls,
                               "AD:DP:AF", dad, mom, "10,10:20:0.5"])
                    for alt, tier, cls, dad, mom in calls]
            path.write_text("\n".join(header + rows) + "\n")
            indexed_vcf = pysam.tabix_index(str(path), preset="vcf")

            bams = dict(zip(fixture["samples"], fixture["bams"]))
            # CRAM input must become a self-contained alignment track, just like the BAMs.
            maternal_cram = root / "mom.cram"
            with pysam.AlignmentFile(bams["mom"], "rb") as source:
                with pysam.AlignmentFile(str(maternal_cram), "wc", template=source,
                                         reference_filename=fixture["reference"]) as target:
                    for read in source:
                        target.write(read)
            pysam.index(str(maternal_cram))
            index_dir = root / "separate indexes"
            index_dir.mkdir()
            indexes = []
            for source in (Path(bams["kid"] + ".bai"), Path(bams["dad"] + ".bai"),
                           Path(str(maternal_cram) + ".crai")):
                indexes.append(str(source.rename(index_dir / source.name)))
            report = root / "report.html"
            variant_list = root / "variants.tsv"
            completed = subprocess.run(
                [sys.executable, str(SCRIPT), "--vcf", indexed_vcf, "--reference", fixture["reference"],
                 "--family", "FAM1", "--samples", "kid", "dad", "mom", "--bams", bams["kid"],
                 bams["dad"], str(maternal_cram), "--indexes", *indexes, "--output", str(report),
                 "--variants-tsv", str(variant_list)],
                capture_output=True, text=True, timeout=60,
            )
            self.assertEqual(completed.returncode, 0, completed.stderr)
            with variant_list.open() as infile:
                records = list(csv.DictReader(infile, delimiter="\t"))
            self.assertEqual([(r["chrom"], r["pos"], r["ref"], r["alt"], r["transmitting_parent"],
                               r["transmitting_parent_sample"]) for r in records],
                             [("chr1", "2001", "A", "C", "mother", "mom"),
                              ("chr1", "2001", "A", "G", "father", "dad")])
            for r in records:
                parent = r["transmitting_parent"]
                self.assertEqual(r["child_sample"], "kid")
                self.assertEqual((int(r["child_alt"]), int(r["child_dp"]), float(r["child_vaf"])), (10, 20, 0.5))
                self.assertEqual(int(r[parent + "_alt"]), 4 if parent == "mother" else 3)
            document = report.read_text()
            self.assertIsNone(re.search(r'<(?:script|link)\b[^>]+(?:src|href)=["\']https?://', document))
            decoder = json.JSONDecoder()
            table = decoder.raw_decode(document.split("const tableJson = ", 1)[1])[0]
            sessions = decoder.raw_decode(document.split("const sessionDictionary = ", 1)[1])[0]
            self.assertEqual(len(table["rows"]), 2)
            self.assertEqual(len(sessions), 2)
            for values in table["rows"]:
                row = dict(zip(table["headers"], values))
                self.assertEqual((row["Chrom"], int(row["Pos"]), row["REF"]), ("chr1", 2001, "A"))
                self.assertIn(row["ALT"], {"C", "G"})
                maternal = row["ALT"] == "C"
                self.assertEqual(row["Transmitting parent"], "Mother" if maternal else "Father")
                support = [v for k, v in row.items() if k.startswith(("Child ", "Father ", "Mother "))]
                self.assertEqual(support, ["10/20 (50.0%)", "0/20 (0.0%)" if maternal else "3/20 (15.0%)",
                                           "4/20 (20.0%)" if maternal else "0/20 (0.0%)"])
                session = json.loads(decode(sessions[str(row["unique_id"])]))
                self.assertIn(b"ACGT", decode(session["reference"]["fastaURL"]))
                alignments = [t for t in session["tracks"] if t["type"] == "alignment"]
                self.assertEqual([t["name"] for t in alignments], ["Child kid", "Father dad", "Mother mom"])
                for track, sample in zip(alignments, ("kid", "dad", "mom")):
                    bam = decode(track["url"])
                    self.assertTrue(bam.startswith(b"BAM\x01"))
                    self.assertIn(f"{sample}_0_".encode(), bam)
            self.assertEqual({row[table["headers"].index("ALT")] for row in table["rows"]}, {"C", "G"})


if __name__ == "__main__":
    unittest.main()
