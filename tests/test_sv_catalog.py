"""Exercise normalization, reference checks and SURVIVOR membership recovery."""

import argparse
import csv
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import sv_catalog as sv


class CatalogTests(unittest.TestCase):
    samples = ["dad", "mom", "kid"]

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.fasta = self.folder / "ref.fa"
        # Anchors 156 and 441 are C. Both deletion ends are A. Positions
        # 1001-1300 contain a repeat with a unique left anchor at 1000.
        seq = list("A" * 1300)
        for pos in (156, 441, 1000):
            seq[pos - 1] = "C"
        self.sequence = "".join(seq)
        self.fasta.write_text(">chr22\n" + self.sequence + "\n")
        pysam.faidx(str(self.fasta))
        genome = pysam.FastaFile(str(self.fasta))
        self.addCleanup(genome.close)
        self.ref = sv.Reference(genome)
        self.args = argparse.Namespace(
            reference=str(self.fasta),
            samples=self.samples,
            manta=[self.write_vcf(s, [s]) for s in self.samples],
            smoove=self.write_vcf("smoove", self.samples[::-1]),
            rufus=self.write_vcf("rufus", self.samples),
            sites=str(self.folder / "sites.vcf.gz"),
            output=str(self.folder / "alleles.tsv"),
            survivor="SURVIVOR",
            max_distance=100,
        )

    def write_vcf(self, name, samples, *rows):
        path = self.folder / (name + ".vcf")
        with path.open("w") as out:
            out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
            out.write("\t".join(samples) + "\n")
            for row in rows:
                out.write(row + "\tGT" + "\t0/1" * len(samples) + "\n")
        return str(path)

    @staticmethod
    def deletion(start, size, name, filt="PASS"):
        return f"chr22\t{start}\t{name}\tN\t<DEL>\t.\t{filt}\tSVTYPE=DEL;END={start + size};SVLEN=-{size}"

    def test_chr22_competing_deletions_and_all_caller_provenance(self):
        # Subtract 20,360,000 from the GIAB coordinates to keep the fixture tiny.
        self.write_vcf("kid", ["kid"], self.deletion(441, 135, "m1"), self.deletion(441, 297, "m2"))
        self.write_vcf("mom", ["mom"], self.deletion(441, 135, "m3"))
        self.write_vcf(
            "smoove",
            self.samples[::-1],
            self.deletion(156, 831, "s1"),
            self.deletion(441, 135, "s2", "LowQual"),
        )
        self.write_vcf("rufus", self.samples, "chr22\t441\tr1\tC" + "A" * 135 + "\tC\t.\tPASS\t.")
        alleles = sv.collect(self.args, self.ref)
        self.assertEqual(
            {(a.pos, a.end, a.length) for a in alleles},
            {(156, 987, -831), (441, 576, -135), (441, 738, -297)},
        )
        self.assertEqual(len({a.uid for a in alleles}), 3)
        shared = next(a for a in alleles if a.length == -135)
        self.assertEqual(shared.callers, set(sv.CALLERS))
        self.assertEqual(len(shared.sources), 4)
        self.assertTrue(any("LowQual" in source for source in shared.sources))
        self.assertEqual(shared.alt, "C")
        self.assertIn("NUM_MERGED_SVS=4", shared.vcf_line())

    def test_survivor_omits_one_id_and_averages_length(self):
        self.write_vcf("kid", ["kid"], self.deletion(441, 135, "m1"), self.deletion(441, 167, "m2"))
        self.write_vcf("smoove", self.samples, self.deletion(156, 831, "s1"))

        def merge(cmd, cwd, check):
            self.assertEqual(cmd[1:], ["merge", "inputs", "100", "1", "1", "1", "0", "0", "groups.vcf"])
            records = [
                line.split("\t")
                for line in (cwd / "manta.vcf").read_text().splitlines()
                if not line.startswith("#")
            ]
            self.assertEqual(len(records), 2)
            (cwd / "groups.vcf").write_text(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta.vcf\tsmoove.vcf\trufus.vcf\n"
                "chr22\t441\tgroup\tN\t<DEL>\t.\t.\tSVTYPE=DEL;SVLEN=-151\tID:CO\t"
                f"{records[0][2]}:chr22_441-chr22_576,chr22_441-chr22_608\t.:.\t.:.\n"
            )

        with (
            patch.object(sv.shutil, "which", return_value="/tools/SURVIVOR"),
            patch.object(sv.subprocess, "run", side_effect=merge),
        ):
            sv.build(self.args)
        with Path(self.args.output).open() as inp:
            rows = {row["svlen"]: row for row in csv.DictReader(inp, delimiter="\t")}
        self.assertEqual(set(rows), {"-135", "-167", "-831"})
        self.assertEqual(rows["-135"]["cluster_id"], rows["-167"]["cluster_id"])
        self.assertNotEqual(rows["-135"]["cluster_id"], rows["-831"]["cluster_id"])
        with pysam.TabixFile(self.args.sites) as tab:
            lines = list(tab.fetch("chr22"))
            self.assertEqual(len(lines), 3)
            self.assertFalse(any("SVLEN=-151" in line for line in lines))
            self.assertTrue(all(len(line.split("\t")) == 8 for line in lines))

    def test_opposite_inversion_junctions_do_not_share_coordinate_recovery(self):
        self.write_vcf(
            "kid",
            ["kid"],
            *(
                f"chr22\t441\t{tag}\tC\t<INV>\t.\tPASS\tSVTYPE=INV;END=576;SVLEN=135;{tag}"
                for tag in ("INV3", "INV5")
            ),
        )

        def merge(cmd, cwd, check):
            rows = [
                line.split("\t")
                for line in (cwd / "manta.vcf").read_text().splitlines()
                if not line.startswith("#")
            ]
            self.assertEqual(len(rows), 2)
            self.assertEqual(
                {tag for row in rows for tag in row[7].split(";") if tag.startswith("INV")}, {"INV3", "INV5"}
            )
            (cwd / "groups.vcf").write_text(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta.vcf\tsmoove.vcf\trufus.vcf\n"
                + "".join(
                    f"chr22\t441\tg{i}\tN\t<INV>\t.\t.\tSVTYPE=INV;SVLEN=135\tID:CO\t"
                    f"{row[2]}:chr22_441-chr22_576\t.:.\t.:.\n"
                    for i, row in enumerate(rows)
                )
            )

        with (
            patch.object(sv.shutil, "which", return_value="/tools/SURVIVOR"),
            patch.object(sv.subprocess, "run", side_effect=merge),
        ):
            sv.build(self.args)
        with Path(self.args.output).open() as inp:
            rows = list(csv.DictReader(inp, delimiter="\t"))
        self.assertEqual(len({row["cluster_id"] for row in rows}), 2)
        self.assertEqual({row["orientation"] for row in rows}, {"++", "--"})

    def test_short_span_with_disagreeing_length_remains_in_review(self):
        short = self.deletion(441, 29, "short")
        self.write_vcf(
            "rufus", self.samples, short, short.replace("short", "conflict").replace("-29", "-135")
        )
        sv.build(self.args)
        with Path(self.args.output).open() as inp:
            rows = list(csv.DictReader(inp, delimiter="\t"))
        self.assertEqual([(r["status"], r["reason"]) for r in rows], [("REVIEW", "conflicting_length")])
        with self.assertRaisesRegex(ValueError, "conflicting_length"):
            sv.normalize(self.ref, "chr22", 441, "C", "CA", {"SVLEN": "135"})

    def test_conflicting_sequence_and_interval_metadata(self):
        seq = "A" * 60
        source = f"chr22\t441\tins\tC\t<INS>\t.\tPASS\tSVTYPE=INS;SVINSSEQ={seq};SEQ="
        self.write_vcf(
            "rufus",
            self.samples,
            source + seq,
            source + "T" * 60,
            self.deletion(441, 135, "del") + ";CIPOS=-20,10;CIEND=0,0",
            self.deletion(441, 135, "bad1") + ";CIPOS=40,-10",
            self.deletion(441, 135, "bad2") + ";CIEND=5,0",
        )
        sites = sv.collect(self.args, self.ref)
        self.assertCountEqual(
            [a.reason for a in sites],
            ["", "", "unresolved_insertion", "invalid_confidence_interval", "invalid_confidence_interval"],
        )
        with self.assertRaisesRegex(ValueError, "unresolved_insertion"):
            sv.normalize(self.ref, "chr22", 441, "C", "C" + seq, {"SEQ": "T" * 60})

    def test_duplicate_source_info_is_never_overwritten(self):
        self.write_vcf("rufus", self.samples, self.deletion(441, 135, "dup") + ";END=620")
        (site,) = sv.collect(self.args, self.ref)
        self.assertEqual(site.reason, "duplicate_info")

    def test_simple_repeat_normalization_and_sequence_identity(self):
        a = sv.normalize(self.ref, "chr22", 1050, "A", "<DEL>", {"END": "1100"})
        b = sv.normalize(self.ref, "chr22", 1000, "C" + "A" * 50, "C", {})
        self.assertEqual(a.pos, 1000)
        self.assertEqual(a.uid, b.uid)
        ins = "G" * 49 + "A"
        c = sv.normalize(self.ref, "chr22", 1001, "A", "A" + ins, {})
        d = sv.normalize(self.ref, "chr22", 1000, "C", "<INS>", {"SVINSSEQ": "A" + "G" * 49})
        self.assertEqual(c.uid, d.uid)
        self.assertEqual(c.alt, "CA" + "G" * 49)
        e = sv.normalize(self.ref, "chr22", 1000, "C", "C" + "T" * 50, {})
        self.assertNotEqual(e.uid, d.uid)
        self.assertIsNone(sv.normalize(self.ref, "chr22", 1000, "C", "C" + "T" * 49, {}))
        imprecise = sv.normalize(self.ref, "chr22", 1050, "A", "<DEL>", {"END": "1100", "IMPRECISE": True})
        self.assertEqual(imprecise.pos, 1050)

    def test_unresolved_and_conflicting_records_do_not_enter_graph(self):
        self.write_vcf(
            "rufus",
            self.samples,
            "chr22\t441\tSNV\tC\tA\t.\tPASS\t.",
            "chr22\t441\ta\tC\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=80",
            "chr22\t441\tb\tC\tC[chr1:99[\t.\tPASS\tSVTYPE=BND",
            "chr22\t441\tc\tT\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=610",
            "chr22\t441\td\tC\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=601;SVLEN=-100",
            "chr22\t441\te\tC\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=9999",
            "chrX\t441\tf\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=601",
        )
        with patch.object(sv.subprocess, "run") as merge:
            sv.build(self.args)
            merge.assert_not_called()
        with Path(self.args.output).open() as inp:
            rows = list(csv.DictReader(inp, delimiter="\t"))
        self.assertEqual(len(rows), 6)
        self.assertEqual(
            {r["reason"] for r in rows},
            {
                "missing_insertion_sequence",
                "complex_or_breakend",
                "reference_mismatch",
                "conflicting_length",
                "invalid_interval",
                "outside_autosomes",
            },
        )
        self.assertTrue(all(r["status"] == "REVIEW" for r in rows))
        with pysam.TabixFile(self.args.sites) as tab:
            self.assertEqual(list(tab.contigs), [])

    def test_unresolved_inserted_sequence_cannot_become_a_clean_deletion(self):
        for extra in (
            {"SVINSLEN": "30"},
            {"SVINSLEN": "2", "SVINSSEQ": "T"},
            {"LEFT_SVINSSEQ": "ACT"},
            {"RIGHT_SVINSSEQ": "TTC"},
        ):
            with self.subTest(extra=extra), self.assertRaisesRegex(ValueError, "insertion"):
                sv.normalize(self.ref, "chr22", 441, "C", "<DEL>", {"END": "576", **extra})
        pure = sv.normalize(self.ref, "chr22", 441, "C", "<DEL>", {"END": "576"})
        changed = sv.normalize(
            self.ref, "chr22", 441, "C", "<DEL>", {"END": "576", "SVINSLEN": "3", "SVINSSEQ": "ACC"}
        )
        self.assertNotEqual(pure.uid, changed.uid)
        self.assertIn("SVINSSEQ=ACC", changed.vcf_line())

    def test_conflicts_and_replacements_are_not_silently_size_filtered(self):
        with self.assertRaisesRegex(ValueError, "conflicting_length"):
            sv.normalize(self.ref, "chr22", 441, "C", "<DEL>", {"END": "461", "SVLEN": "-250"})
        for size in (60, 75, 77):
            with self.assertRaisesRegex(ValueError, "complex_sequence_replacement"):
                sv.normalize(self.ref, "chr22", 441, "C" + "A" * 74, "T" * size, {})
        with patch.object(self.ref, "base", side_effect=lambda chrom, pos: "N" if pos == 99 else "A"):
            site = sv.normalize(self.ref, "chr22", 100, "A", "<DEL>", {"END": "200"})
        self.assertEqual((site.pos, site.ref), (100, "A"))

    def test_inversion_identity_uses_supported_junctions_only(self):
        def inversion(strands, **flags):
            return sv.normalize(self.ref, "chr22", 441, "C", "<INV>",
                                {"END": "576", "STRANDS": strands, **flags})

        plus = inversion("++:5,--:0")
        minus = inversion("++:0,--:4")
        both = inversion("++:5,--:4")
        self.assertEqual((plus.orientation, minus.orientation, both.orientation), ("++", "--", None))
        self.assertEqual(len({plus.uid, minus.uid, both.uid}), 3)
        self.assertEqual(plus.uid, inversion("++:5", INV3=True).uid)
        self.assertEqual(minus.uid, inversion("--").uid)
        self.assertEqual(plus.uid, inversion("--:0,++:5", INV3=True).uid)
        with self.assertRaisesRegex(ValueError, "conflicting_orientation"):
            inversion("++:5,--:0", INV5=True)
        for invalid in ("++:0", "++:0,--:0", "++:garbage", "--:-1", "++:", "++:1,++:0", "+-:4"):
            with self.subTest(strands=invalid), self.assertRaises(ValueError):
                inversion(invalid)

    def test_smoove_orientation_survives_coordinate_only_clustering(self):
        def inversion(tags):
            site = sv.normalize(self.ref, "chr22", 441, "C", "<INV>", {"END": "576", **tags})
            site.callers.add("smoove")
            return site

        a = inversion({"STRANDS": "++:8"})
        b = inversion({"STRANDS": "--:2"})
        self.assertNotEqual(a.uid, b.uid)
        self.assertEqual(a.uid, inversion({"INV3": True}).uid)
        self.assertEqual(b.uid, inversion({"INV5": True}).uid)
        self.assertIsNone(inversion({"STRANDS": "++:8,--:2"}).orientation)
        with self.assertRaisesRegex(ValueError, "conflicting_orientation"):
            inversion({"STRANDS": "++:1", "INV5": True})

        def merge(cmd, cwd, check):
            projection = (cwd / "smoove.vcf").read_text()
            self.assertIn("STRANDS=++", projection)
            self.assertIn("STRANDS=--", projection)
            (cwd / "groups.vcf").write_text(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta.vcf\tsmoove.vcf\trufus.vcf\n"
                f"chr22\t441\ti\tN\t<INV>\t.\t.\tSVTYPE=INV\tID:CO\t.:.\t{a.uid}:chr22_441-chr22_576\t.:.\n"
            )

        with (
            patch.object(sv.shutil, "which", return_value="/bin/SURVIVOR"),
            patch.object(sv.subprocess, "run", side_effect=merge),
        ):
            groups = sv.cluster([a, b], sv.header(self.ref), self.folder, 100, "SURVIVOR")
        self.assertNotEqual(groups[a.uid], groups[b.uid])

    def test_rejects_substituted_parent_and_output_alias(self):
        self.write_vcf("mom", ["sib"])
        with self.assertRaisesRegex(ValueError, "expected samples"):
            sv.build(self.args)
        self.args.output = self.args.rufus
        with self.assertRaisesRegex(ValueError, "distinct"):
            sv.build(self.args)


if __name__ == "__main__":
    unittest.main()
