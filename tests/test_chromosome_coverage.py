"""Regression checks for chromosome coverage reports and pedigree gating."""

import csv
import io
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from types import SimpleNamespace
from xml.etree import ElementTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import chromosome_coverage as qc


def profile(x=30, y=0, auto=30):
    def chrom(name, depth):
        return qc.Coverage("chr" + name, 1000, 100 if depth else 0, 900 if depth else 0, depth)
    data = {c: chrom(c, auto) for c in qc.AUTOSOMES}
    data.update(X=chrom("X", x), Y=chrom("Y", y))
    return data


class ChromosomeCoverageTests(unittest.TestCase):
    father = ("F", "dad", "father", "1")
    mother = ("F", "mom", "mother", "2")

    def test_known_patterns_and_parent_role_fallback(self):
        xy = profile(15, 6)
        self.assertEqual(qc.check_member(self.father, xy)["status"], "MATCH")
        missing = qc.check_member(("F", "mom", "mother", "0"), profile())
        self.assertEqual((missing["status"], missing["expectation_source"]), ("MATCH", "parent_role"))
        self.assertEqual(qc.check_member(self.mother, xy)["status"], "PARENT_MISMATCH")
        self.assertEqual(qc.check_member(self.father, profile())["status"], "PARENT_MISMATCH")
        conflict = qc.check_member(("F", "dad", "father", "2"), profile())
        self.assertEqual(conflict["status"], "PARENT_PED_CONFLICT")
        self.assertEqual(qc.check_member(("F", "kid", "child", "0"), xy)["status"], "NO_EXPECTATION")

    def test_missing_and_zero_contigs_are_distinct(self):
        data = profile()
        del data["Y"]
        observed = qc.check_member(self.father, data)
        self.assertEqual((observed["status"], observed["y_to_autosomes"]), ("REVIEW", "NA"))
        table = list(qc.chromosome_rows({"zero": profile(), "absent": data}))
        y = {r[0]: r for r in table if r[1] == "Y"}
        self.assertEqual((y["zero"][7], y["zero"][8], y["zero"][9]), ("0", "30", "0"))
        self.assertEqual((y["absent"][7], y["absent"][8], y["absent"][9]), ("NA", "30", "NA"))
        del data["2"]
        self.assertEqual(qc.check_member(self.father, data)["autosomal_median_depth"], "NA")

    def test_weak_evidence_or_disagreeing_axes_go_to_review(self):
        focused_autosomes = profile(30, 0)
        for chrom in qc.AUTOSOMES:
            focused_autosomes[chrom] = qc.Coverage(chrom, 10000, 100, 50, 30)
        focused_x = profile()
        focused_x["X"] = qc.Coverage("X", 10000, 100, 50, 30)
        focused_y = profile(15, 8)
        focused_y["Y"] = qc.Coverage("Y", 10000, 100, 50, 8)
        for data in (profile(1, 0, 1), profile(15, 0), profile(30, 8),
                     focused_autosomes, focused_x, focused_y, profile(0, 0, 0)):
            with self.subTest(data=data["Y"]):
                self.assertEqual(qc.check_member(self.father, data)["status"], "REVIEW")

    def test_report_gate_and_rerun(self):
        with tempfile.TemporaryDirectory() as work:
            base = Path(work)
            ped = base / "cohort.ped"
            ped.write_text("F kid dad mom 2 0\nF mom 0 0 2 0\nF dad 0 0 1 0\n"
                           "F2 other dad mom 0 0\nF2 mom 0 0 2 0\nF2 dad 0 0 1 0\n")
            male_path = base / "xy"
            female_path = base / "xx"
            for path, data in ((male_path, profile(15, 10)), (female_path, profile())):
                with path.open("w") as f:
                    f.write("#rname\tstartpos\tendpos\tnumreads\tcovbases\tmeandepth\n")
                    for chrom, row in data.items():
                        name = chrom if path == male_path else row.reference
                        f.write(f"{name}\t1\t{row.length}\t{row.reads}\t{row.bases}\t{row.depth}\n")
                    f.write("chrM\t1\t50\t2\t50\t2\nchr1_alt\t1\t100\t0\t0\t0\n")
            args = SimpleNamespace(samples=["dad", "mom", "kid", "other", "<extra>"],
                                   coverage=[male_path, female_path, male_path, male_path, male_path],
                                   ped=[ped], chromosomes=base / "depth.tsv", sex_checks=base / "sex.tsv",
                                   plot=base / "plot.html", heatmap=base / "heatmap.svg", output=base / "ok")
            qc.report(args)
            with args.sex_checks.open() as f:
                checks = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(checks), 7)
            self.assertEqual([r["status"] for r in checks if r["sample"] == "kid"], ["CHILD_MISMATCH"])
            self.assertEqual([r["status"] for r in checks if r["sample"] == "<extra>"], ["NO_EXPECTATION"])
            self.assertEqual(len(args.chromosomes.read_text().splitlines()), 126)
            self.assertIn("&lt;extra&gt;", args.plot.read_text())
            self.assertIn('href="depth.tsv"', args.plot.read_text())
            self.assertIn('href="heatmap.svg"', args.plot.read_text())
            self.assertTrue(ElementTree.parse(args.heatmap).getroot().tag.endswith("svg"))
            self.assertIn("Whole-chromosome depth", args.heatmap.read_text())
            with redirect_stderr(io.StringIO()) as warnings:
                qc.gate(args)
            self.assertIn("F/kid", warnings.getvalue())
            self.assertIn("CHILD_MISMATCH", args.output.read_text())
            args.coverage[0] = female_path
            qc.report(args)
            with redirect_stderr(io.StringIO()), self.assertRaisesRegex(ValueError, "F/dad"):
                qc.gate(args)
            self.assertFalse(args.output.exists())
            self.assertTrue(args.sex_checks.exists())
            self.assertTrue(args.plot.exists())

    @unittest.skipUnless(shutil.which("samtools"), "samtools is required")
    def test_bedcov_windows_filters_and_explicit_indexes(self):
        for mt_length in (50, 16569):
            with self.subTest(mt_length=mt_length):
                self.check_bedcov(mt_length)

    def check_bedcov(self, mt_length):
        helper = Path(qc.__file__).with_name("chromosome_bedcov.sh")
        with tempfile.TemporaryDirectory() as work:
            base = Path(work)
            ref = base / "ref.fa"
            ref.write_text(">chr1\n" + "A" * 64000 + "\n>chr2\nAAAA\n>chr3\nAAAAA\n>chrM\n"
                           + mt_length * "A" + "\n")
            subprocess.run(["samtools", "faidx", ref], check=True)
            header = ("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:64000\n"
                      f"@SQ\tSN:chr2\tLN:4\n@SQ\tSN:chr3\tLN:5\n@SQ\tSN:chrM\tLN:{mt_length}\n")
            sam = [header]
            for read, flag, mq in (("kept", 0, 20), ("low", 0, 19), ("sec", 256, 60),
                                    ("dup", 1024, 60), ("supp", 2048, 60), ("qc", 512, 60)):
                sam.append(f"{read}\t{flag}\tchr1\t501\t{mq}\t3M2D2M2N1M\t*\t0\t0\tAAAAAA\tIIIIII\n")
            # Per-base depths [1, 1, 4, 4] tie at a nonzero mode; [0, 2, 2, 2, 0]
            # includes both uncovered ends of an odd-length window.
            sam.append("base\t0\tchr2\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\n")
            for i in range(3):
                sam.append(f"end{i}\t0\tchr2\t3\t60\t2M\t*\t0\t0\tAA\tII\n")
            for i in range(2):
                sam.append(f"mid{i}\t0\tchr3\t2\t60\t3M\t*\t0\t0\tAAA\tIII\n")
            bam = base / "reads.bam"
            subprocess.run(["samtools", "view", "-b", "-o", bam, "-"], input="".join(sam),
                           text=True, check=True)
            cram = base / "reads.cram"
            subprocess.run(["samtools", "view", "-C", "-T", ref, "-o", cram, bam], check=True)
            for source in (bam, cram):
                with self.subTest(source=source.suffix):
                    index = base / ("custom" + source.suffix + ".index")
                    subprocess.run(["samtools", "index", source, index], check=True)
                    out = base / "coverage.tsv"
                    subprocess.run(["bash", helper, source, index, ref, str(ref) + ".fai", out],
                                   check=True)
                    values = qc.read_coverage(out)
                    chrom = values["1"]
                    self.assertEqual((chrom.length, chrom.windows, chrom.measured_length),
                                     (64000, 32, 32000))
                    self.assertEqual((chrom.bases, chrom.depth, chrom.breadth),
                                     (6, 6 / 32000, 6 / 32000))
                    self.assertEqual((values["MT"].windows, values["MT"].measured_length,
                                      values["MT"].depth), (1, min(1000, mt_length), 0))
                    with out.open() as handle:
                        mt_rows = [r for r in csv.DictReader(handle, delimiter="\t") if r["reference_contig"] == "chrM"]
                    start = max(0, (mt_length - 1000) // 2)
                    self.assertEqual([(int(r["start0"]), int(r["end0"])) for r in mt_rows],
                                     [(start, start + min(1000, mt_length))])
                    self.assertEqual(chrom.window_depths[0], qc.WindowDepth(500, 1500, 0.006, 0, 0))
                    self.assertEqual(values["2"].window_depths, (qc.WindowDepth(0, 4, 2.5, 2.5, 1),))
                    self.assertEqual(values["3"].window_depths, (qc.WindowDepth(0, 5, 1.2, 2, 2),))
                    self.assertEqual(values["MT"].window_depths[0].median_depth, 0)
                    self.assertEqual(values["MT"].window_depths[0].mode_depth, 0)
                    self.assertIsNone(chrom.reads)
                    row = next(qc.chromosome_rows({"sample": values}))
                    self.assertEqual((row[4], row[10], row[11]), ("NA", "bedcov_windows", 32000))
                    # A different assembly must not reuse the same contig coordinates.
                    broken_fai = base / "wrong.fai"
                    broken_fai.write_text(f"chr1\t64001\nchrM\t{mt_length}\n")
                    result = subprocess.run(["bash", helper, source, index, ref, broken_fai, out],
                                            text=True, stderr=subprocess.PIPE)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("Alignment/reference", result.stderr)

    def test_window_report_places_absolute_depths_at_genomic_positions(self):
        with tempfile.TemporaryDirectory() as work:
            base = Path(work)
            exact, legacy = base / "exact.tsv", base / "legacy.tsv"
            qc.write_tsv(exact, qc.WINDOW_DEPTH_FIELDS, [
                ("chr1", 0, 4, 100, 2, 2, 0.5, 0),
                ("chr1", 90, 94, 100, 8, 4, 2, 2),
                ("chr2", 0, 4, 50, 4, 4, 1, 1),
            ])
            qc.write_tsv(legacy, qc.WINDOW_FIELDS, [("chr1", 0, 4, 100, 2, 2)])
            args = SimpleNamespace(plot=base / "report.html", heatmap=base / "depth.svg",
                                   chromosomes=base / "chrom.tsv", sex_checks=base / "sex.tsv")
            qc.write_plot(args, {"current": qc.read_coverage(exact), "legacy": qc.read_coverage(legacy)}, [])
            report = args.plot.read_text()
            for control in ("depth-sample", "depth-statistic", "depth-min", "depth-count"):
                self.assertIn(f'id="{control}"', report)
            for metric in ("median", "mean"):
                self.assertIn(f'data-default="{metric}"', report)
            dots = ElementTree.parse(args.heatmap).findall('.//{*}circle[@class="window"]')
            self.assertEqual(len(dots), 4)
            first, last, other_chromosome, old = dots
            self.assertEqual([(float(d.get("data-median")), int(d.get("data-mode"))) for d in dots[:3]],
                             [(0.5, 0), (2, 2), (1, 1)])
            self.assertEqual(float(old.get("data-mean")), 0.5)
            self.assertIsNone(old.get("data-median"))
            self.assertEqual(first.get("cy"), last.get("cy"))
            self.assertLess(float(first.get("cx")), float(last.get("cx")))
            self.assertEqual(first.get("cx"), other_chromosome.get("cx"))
            self.assertLess(float(first.get("cy")), float(other_chromosome.get("cy")))

    def test_invalid_bedcov_windows_fail(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "windows.tsv"
            for rows in (["chr1\t0\t100\t90\t1\t1"], ["chr1\t0\t10\t100\t1\t2"],
                         ["chr1\t0\t10\t100\t4\t2", "chr1\t5\t15\t100\t5\t5"],
                         ["1\t0\t10\t100\t0\t0", "chr1\t10\t20\t100\t0\t0"]):
                path.write_text("\t".join(qc.WINDOW_FIELDS) + "\n" + "\n".join(rows) + "\n")
                with self.subTest(rows=rows), self.assertRaises(ValueError):
                    qc.read_coverage(path)

    def test_ambiguous_aliases_and_invalid_measurements_fail(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "coverage"
            header = "#rname\tstartpos\tendpos\tnumreads\tcovbases\tmeandepth\n"
            for body in ("X\t1\t100\t3\t30\t1\nchrX\t1\t100\t3\t30\t1\n",
                         "chr1\t2\t100\t5\t90\t2\n", "chrY\t1\t100\t0\t0\tnan\n"):
                path.write_text(header + body)
                with self.subTest(body=body), self.assertRaises(ValueError):
                    qc.read_coverage(path)


if __name__ == "__main__":
    unittest.main()
