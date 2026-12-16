import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/summarize_dnm_clusters.py"
CLASSES = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")


class DnmClusterSummaryTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)

    def summarize(self, variants, *, origins=(), distance=None, genotypes=None, annotations=None):
        variants_path = self.work / "family.with.dots.vcf.gz"
        with gzip.open(variants_path, "wt") as vcf:
            vcf.write("##fileformat=VCFv4.2\n")
            vcf.write('##INFO=<ID=denovo,Number=.,Type=String,Description="Matched sample IDs">\n')
            vcf.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n')
            vcf.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild_1.2\n")
            for i, (chrom, pos, ref, alt) in enumerate(variants):
                gt = "0/1" if genotypes is None else genotypes[i]
                info = "." if annotations is None else annotations[i]
                vcf.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\tGT:DP\t{gt}:30\n")

        origin_path = self.work / "origins.tab"
        with origin_path.open("w") as origin_file:
            origin_file.write("VariantID\tParentalOrigin\n")
            for (chrom, pos, ref, alt), origin in origins:
                origin_file.write(f"{chrom}:{pos}:{ref}:{alt}\t{origin}\n")

        clusters = self.work / "clusters.tsv"
        summary = self.work / "summary.tsv"
        command = [
            sys.executable, str(SCRIPT), "--variants", str(variants_path),
            "--trio", "family_1.2", "--origin", str(origin_path),
            "--clusters", str(clusters), "--summary", str(summary),
        ]
        if distance is not None:
            command.extend(["--distance-bp", str(distance)])
        subprocess.run(command, check=True, capture_output=True, text=True)
        with clusters.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            self.assertIn("cluster_id", reader.fieldnames)
            members = list(reader)
        with summary.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        for record in [*members, *rows]:
            self.assertEqual(record["trio"], "family_1.2")
            self.assertEqual(record["child_id"], "child_1.2")
        return members, rows

    def test_slivar_denovo_tag_retains_a_child_likelihood_rescue(self):
        variants = [("chr1", 1, "A", "C"), ("chr1", 2, "C", "A"), ("chr1", 3, "T", "G")]
        members, rows = self.summarize(
            variants, genotypes=["0/0"] * 3, annotations=["denovo=child_1.2", ".", "denovo=other_child"],
        )
        self.assertEqual(members, [])
        self.assertEqual(rows[0]["n_snvs"], "1")
        self.assertEqual(rows[0]["T>G"], "1")

    def test_child_genotype_selects_alt_and_origin_uses_full_allele(self):
        variants = [("chr1", 7, "G", "A,C"), ("chr1", 8, "A", "G"),
                    ("chr1", 9, "G", "A"), ("chr1", 10, "T", "C")]
        origins = [(("chr1", 7, "G", "A"), "maternal"), (("chr1", 7, "G", "C"), "paternal")]
        members, counts = self.summarize(variants, origins=origins, genotypes=["0|2", "1/1", "0/0", "./."])
        self.assertEqual([(r["pos"], r["alt"], r["variant_origin"]) for r in members],
                         [("7", "C", "paternal"), ("8", "G", "undetermined")])
        self.assertEqual(counts[0]["C>G"], "1")
        self.assertEqual(counts[0]["T>C"], "1")
        self.assertEqual(counts[0]["n_snvs"], "2")

    def test_six_substitutions_include_both_strands(self):
        # Each class occurs once as a singleton and once on its reverse complement in a cluster.
        directions = [
            ("C", "A", "G", "T"), ("C", "G", "G", "C"), ("C", "T", "G", "A"),
            ("T", "A", "A", "T"), ("T", "C", "A", "G"), ("T", "G", "A", "C"),
        ]
        alleles = []
        for idx, (ref, alt, comp_ref, comp_alt) in enumerate(directions):
            alleles.extend([("chr1", idx + 1, comp_ref, comp_alt),
                            ("chr2", (idx + 1) * 50000, ref, alt)])
        members, rows = self.summarize(alleles[::-1])
        self.assertEqual(len(members), 6)
        self.assertEqual([r["group"] for r in rows], ["all", "clustered", "unclustered"])
        for row, count in zip(rows, [2, 1, 1]):
            self.assertEqual([int(row[key]) for key in CLASSES], [count] * 6)
            self.assertEqual(int(row["n_snvs"]), 6 * count)
            self.assertEqual((int(row["n_ts"]), int(row["n_tv"])), (2 * count, 4 * count))
            self.assertEqual(float(row["ts_tv"]), 0.5)

    def test_distance_boundary_indel_bridge_and_origin(self):
        variants = [
            ("chr1", 10, "A", "G"), ("chr1", 46425, "T", "TC"),
            ("chr1", 92840, "G", "T"), ("chr1", 139256, "T", "C"),
            ("chr2", 10, "G", "C"), ("chr2", 11, "G", "T"),
            ("chr3", 10, "C", "CA"), ("chr3", 11, "AT", "A"),
            ("chr4", 10, "A", "C"), ("chr4", 11, "A", "T"),
        ]
        origins = [(variants[0], "maternal"), (variants[2], "paternal"),
                   (variants[4], "paternal"), (variants[6], "maternal")]
        members, rows = self.summarize(variants[::-1] + variants[:1], origins=origins)
        self.assertEqual(len(members), 9)
        by_chrom = {chrom: [m for m in members if m["chrom"] == chrom]
                    for chrom in ["chr1", "chr2", "chr3", "chr4"]}
        for chrom, expected in zip(by_chrom, ["mixed", "paternal", "maternal", "undetermined"]):
            self.assertEqual({m["cluster_origin"] for m in by_chrom[chrom]}, {expected})
            self.assertEqual(len({m["cluster_id"] for m in by_chrom[chrom]}), 1)
        self.assertEqual([int(m["pos"]) for m in by_chrom["chr1"]], [10, 46425, 92840])
        self.assertEqual(by_chrom["chr1"][1]["variant_origin"], "undetermined")
        self.assertEqual([int(r["n_snvs"]) for r in rows], [7, 6, 1])
        for row in rows:
            self.assertEqual(row["distance_bp"], "46415")
            expected_groups = 0 if row["group"] == "unclustered" else 4
            self.assertEqual(int(row["n_clusters"]), expected_groups)
            for name in ("maternal", "paternal", "mixed", "undetermined"):
                self.assertEqual(int(row[f"n_{name}_clusters"]), expected_groups // 4)

    def test_zero_and_invalid_distance(self):
        variants = [("chr1", 3, "C", "T"), ("chr1", 4, "A", "G")]
        members, rows = self.summarize(variants, distance=0)
        self.assertFalse(members)
        self.assertEqual([int(row["n_snvs"]) for row in rows], [2, 0, 2])
        self.assertTrue(all(row["ts_tv"] == "NA" for row in rows))
        self.assertTrue(all(row["distance_bp"] == "0" for row in rows))
        for value in [-1, "1.5"]:
            with self.subTest(value=value), self.assertRaises(subprocess.CalledProcessError):
                self.summarize(variants, distance=value)

    def test_empty_trio(self):
        members, rows = self.summarize([])
        self.assertEqual(members, [])
        self.assertEqual(len(rows), 3)
        for row in rows:
            for key in (*CLASSES, "n_ts", "n_tv", "n_snvs", "n_clusters"):
                self.assertEqual(row[key], "0")
            self.assertEqual(row["ts_tv"], "NA")


if __name__ == "__main__":
    unittest.main()
