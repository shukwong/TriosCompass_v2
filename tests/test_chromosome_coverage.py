"""Regression checks for chromosome coverage reports and pedigree gating."""

import csv
import io
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr
from html.parser import HTMLParser
from pathlib import Path
from types import SimpleNamespace
from xml.etree import ElementTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import chromosome_coverage as qc
from window_depth_plot import mosdepth_table


def read_depth_table(html, table_id="depth-table"):
    class TableParser(HTMLParser):
        def __init__(self):
            super().__init__()
            self.table = None
            self.builder = None

        def handle_starttag(self, tag, attrs):
            if tag == "table" and dict(attrs).get("id") == table_id:
                self.builder = ElementTree.TreeBuilder()
            if self.builder is not None:
                self.builder.start(tag, dict(attrs))

        def handle_endtag(self, tag):
            if self.builder is not None:
                self.builder.end(tag)
                if tag == "table":
                    self.table = self.builder.close()
                    self.builder = None

        def handle_data(self, data):
            if self.builder is not None:
                self.builder.data(data)

    parser = TableParser()
    parser.feed(html)
    return parser.table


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
                                   plot=base / "plot.html", output=base / "ok")
            qc.report(args)
            with args.sex_checks.open() as f:
                checks = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(checks), 7)
            self.assertEqual([r["status"] for r in checks if r["sample"] == "kid"], ["CHILD_MISMATCH"])
            self.assertEqual([r["status"] for r in checks if r["sample"] == "<extra>"], ["NO_EXPECTATION"])
            self.assertEqual(len(args.chromosomes.read_text().splitlines()), 126)
            report = args.plot.read_text()
            self.assertIn("&lt;extra&gt;", report)
            self.assertIn('href="depth.tsv"', report)
            self.assertIn('href="sex.tsv"', report)
            self.assertNotRegex(report, r'href="[^"]*\.svg"')
            svg = ElementTree.fromstring(report[report.index("<svg "):report.index("</svg>") + len("</svg>")])
            self.assertEqual(svg.tag, "{http://www.w3.org/2000/svg}svg")
            self.assertIn("Whole-chromosome depth relative to", svg.find("{http://www.w3.org/2000/svg}title").text)
            with redirect_stderr(io.StringIO()) as warnings:
                qc.gate(args)
            self.assertIn("F/kid", warnings.getvalue())
            self.assertIn("CHILD_MISMATCH", args.output.read_text())
            # A truncated file may retain a complete first family and lose the second.
            lines = args.sex_checks.read_text().splitlines(keepends=True)
            for corrupted, reason in ((lines[:2], "Missing pedigree checks"),
                                      (lines[:4], "Missing pedigree checks"),
                                      (lines + [lines[1]], "duplicate pedigree check")):
                args.sex_checks.write_text("".join(corrupted))
                with self.assertRaisesRegex(ValueError, reason):
                    qc.gate(args)
                self.assertFalse(args.output.exists())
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
            ref.write_text(">chr1\n" + "A" * 64000 + "\n>chr2\nAAAA\n>chr3\nAAAAA\n"
                           + ">chr4\nacgtnRYA\n>chr5\nNRyS\n>chrM\n" + mt_length * "A" + "\n")
            subprocess.run(["samtools", "faidx", ref], check=True)
            header = ("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:64000\n"
                      "@SQ\tSN:chr2\tLN:4\n@SQ\tSN:chr3\tLN:5\n"
                      f"@SQ\tSN:chr4\tLN:8\n@SQ\tSN:chr5\tLN:4\n@SQ\tSN:chrM\tLN:{mt_length}\n")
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
            # chr4: four lowercase ACGT bases at 2× and one uncovered A; three
            # intervening ambiguous positions have reads and must still be excluded.
            for i in range(2):
                sam.append(f"mixed{i}\t0\tchr4\t1\t60\t7M\t*\t0\t0\tACGTAAA\tIIIIIII\n")
            sam.append("ambiguous\t0\tchr5\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\n")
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
                    command = ["bash", helper, source, index, ref, str(ref) + ".fai", out]
                    subprocess.run([*command, "bedcov_windows_acgt"], check=True)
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
                    self.check_masked_contigs(values, "bedcov_windows_acgt")
                    self.assertIsNone(chrom.reads)
                    row = next(qc.chromosome_rows({"sample": values}))
                    self.assertEqual((row[4], row[10], row[11]), ("NA", "bedcov_windows_acgt", 32000))
                    subprocess.run([*command, "whole_acgt"], check=True)
                    whole = qc.read_coverage(out)
                    self.check_masked_contigs(whole, "whole_chromosome_acgt")
                    self.assertEqual((whole["1"].eligible_bases, whole["1"].bases), (64000, 6))
                    self.assertEqual(whole["1"].depth, 6 / 64000)
                    # A different assembly must not reuse the same contig coordinates.
                    broken_fai = base / "wrong.fai"
                    broken_fai.write_text(f"chr1\t64001\nchrM\t{mt_length}\n")
                    result = subprocess.run(["bash", helper, source, index, ref, broken_fai, out,
                                             "bedcov_windows_acgt"], text=True, stderr=subprocess.PIPE)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("Alignment/reference", result.stderr)

    def check_masked_contigs(self, values, measurement):
        rows = {r[1]: dict(zip(qc.CHROM_FIELDS, r)) for r in qc.chromosome_rows({"sample": values})}
        mixed, ambiguous = values["4"], values["5"]
        self.assertEqual((mixed.measurement, mixed.length, mixed.eligible_bases, mixed.bases),
                         (measurement, 8, 5, 4))
        self.assertEqual((mixed.depth, mixed.median_depth, mixed.mode_depth, mixed.uncovered_percent),
                         (1.6, 2, 2, 20))
        self.assertEqual([int(rows["4"][key]) for key in ("eligible_bases", "uncovered_bases", "uncovered_percent")],
                         [5, 1, 20])
        self.assertEqual((ambiguous.measurement, ambiguous.length, ambiguous.eligible_bases, ambiguous.bases),
                         (measurement, 4, 0, 0))
        self.assertEqual((ambiguous.depth, ambiguous.breadth, ambiguous.median_depth, ambiguous.mode_depth,
                          ambiguous.uncovered_percent), (None, None, None, None, None))
        self.assertEqual((int(rows["5"]["eligible_bases"]), int(rows["5"]["uncovered_bases"]),
                          rows["5"]["uncovered_percent"]), (0, 0, "NA"))
        full = profile()
        full["5"] = ambiguous
        self.assertEqual(qc.check_member(self.mother, full)["status"], "REVIEW")

    def test_report_pools_sampled_bases_into_chromosome_by_sample_matrix(self):
        with tempfile.TemporaryDirectory() as work:
            base = Path(work)
            exact, legacy = base / "exact.tsv", base / "legacy.tsv"
            # chr1 pooled depths: 0,0,1,2,2,2,3,3,3,3. Neither window has mode 3.
            qc.write_tsv(exact, qc.ACGT_FIELDS, [
                ("chr1", 0, 6, 100, "bedcov_windows_acgt", 4, "0:2,1:1,3:1"),
                ("chr1", 90, 97, 100, "bedcov_windows_acgt", 6, "2:3,3:3"),
                ("chrX", 0, 4, 50, "bedcov_windows_acgt", 4, "0:4"),
                ("chrY", 0, 10, 10, "bedcov_windows_acgt", 0, ""),
            ])
            qc.write_tsv(legacy, qc.WINDOW_FIELDS, [("chr1", 0, 4, 100, 2, 2)])
            data = {"new <sample>": qc.read_coverage(exact), "legacy": qc.read_coverage(legacy)}
            args = SimpleNamespace(plot=base / "report.html",
                                   chromosomes=base / "chrom.tsv", sex_checks=base / "sex.tsv")
            qc.write_plot(args, data, [])
            report = args.plot.read_text()
            for control in ("depth-statistic", "depth-min"):
                self.assertIn(f'id="{control}"', report)
            table = read_depth_table(report)
            self.assertIsNotNone(table)
            self.assertEqual([h.text for h in table.findall("./thead/tr/th")],
                             ["Chromosome", "new <sample>", "legacy"])
            rows = table.findall("./tbody/tr")
            self.assertEqual([r.find("th").text for r in rows], list(qc.NUCLEAR))
            cells = {r.find("th").text: r.findall("td") for r in rows}
            self.assertTrue(all(len(row) == len(data) for row in cells.values()))
            chr1, legacy_chr1 = cells["1"]
            self.assertEqual((float(chr1.get("data-median")), int(chr1.get("data-mode"))), (2, 3))
            self.assertEqual(float(chr1.get("data-uncovered-percent")), 20)
            self.assertRegex(chr1.find("small").text, r"20(?:\.0+)?% uncovered")
            self.assertNotIn("hidden", chr1.find("small").attrib)
            self.assertIsNone(legacy_chr1.get("data-median"))
            self.assertIsNone(legacy_chr1.get("data-mode"))
            self.assertIn("NA", "".join(legacy_chr1.itertext()))
            chr_x, _ = cells["X"]
            self.assertEqual((float(chr_x.get("data-median")), int(chr_x.get("data-mode"))), (0, 0))
            self.assertEqual(float(chr_x.get("data-uncovered-percent")), 100)
            for missing in cells["Y"]:
                self.assertIsNone(missing.get("data-uncovered-percent"))
                self.assertIsNone(missing.get("data-median"))
                self.assertIn("NA", "".join(missing.itertext()))

            qc.write_plot(args, {"legacy": data["legacy"]}, [])
            legacy_cell = read_depth_table(args.plot.read_text()).find("./tbody/tr/td")
            self.assertEqual(float(legacy_cell.get("data-mean")), 0.5)
            self.assertIsNone(legacy_cell.get("data-median"))
            self.assertEqual(float(legacy_cell.get("data-uncovered-percent")), 50)

    def test_mosdepth_report_uses_positive_only_mode_and_retains_zero_median(self):
        with tempfile.TemporaryDirectory() as work:
            root = Path(work)
            raw = root / "read-depth.tsv"
            qc.write_tsv(raw, qc.ACGT_FIELDS, [
                ("chrY", 0, 5, 5, "whole_chromosome_acgt", 5, "0:3,2:2"),
                ("chr1", 0, 8, 8, "whole_chromosome_acgt", 6, "0:6"),
            ])
            data = {"sample": qc.read_coverage(raw)}
            fields = ("sample", "chromosome", "eligible_acgt_bases", "acgt_mean_x", "acgt_median_x",
                      "acgt_positive_mode_x", "acgt_uncovered_bases", "acgt_pct_uncovered")
            records = [("sample", "chrY", 5, 0.4, 0, 1, 3, 60),
                       ("sample", "chr1", 6, 0, 0, "NA", 6, 100)]
            tsv = root / "mosdepth.tsv"
            qc.write_tsv(tsv, fields, records)
            rows = qc.read_mosdepth_table(tsv, data)
            args = SimpleNamespace(plot=root / "coverage.html", chromosomes=root / "chromosomes.tsv",
                                   sex_checks=root / "sex.tsv", mosdepth_table=tsv)
            qc.write_plot(args, data, [], rows)
            table = read_depth_table(args.plot.read_text(), "mosdepth-table")
            cells = {r.find("th").text: r.findall("td") for r in table.findall("./tbody/tr")}
            median_table = read_depth_table(args.plot.read_text(), "mosdepth-median-table")
            medians = {r.find("th").text: r.find("td") for r in median_table.findall("./tbody/tr")}
            self.assertEqual(medians["Y"].get("data-depth"), "0")
            self.assertEqual([td.get("data-depth") for td in cells["Y"][:2]], ["0.4", "1"])
            self.assertEqual(cells["Y"][2].get("data-percent"), "60")
            self.assertEqual(cells["1"][1].text, "NA")
            self.assertEqual(cells["1"][2].get("data-percent"), "100")
            mode = table.find("./thead/tr/th[@aria-describedby='mosdepth-mode-note']")
            self.assertEqual(mode.text, "Mode")
            self.assertIn('href="mosdepth.tsv"', args.plot.read_text())

            qc.write_tsv(tsv, fields, [records[0]])
            with self.assertRaisesRegex(ValueError, "missing mosdepth"):
                qc.read_mosdepth_table(tsv, data)
            qc.write_tsv(tsv, fields, [("sample", "chrY", 5, 0.4, 0, 0, 3, 60), records[1]])
            with self.assertRaisesRegex(ValueError, "positive-depth mode"):
                qc.read_mosdepth_table(tsv, data)

    def test_mosdepth_median_bars_share_nuclear_scale_and_scale_mt_separately(self):
        samples = ("a", "b")
        medians = {"1": ("60", "40"), "X": ("NA", "120"), "Y": ("0", "0"), "MT": ("8000", "32000")}
        rows = {(sample, chrom): {"acgt_median_x": value, "acgt_mean_x": "50000",
                                  "acgt_positive_mode_x": "30", "acgt_pct_uncovered": "1"}
                for chrom, values in medians.items() for sample, value in zip(samples, values)}
        report = mosdepth_table(rows, samples, medians)
        median_table = read_depth_table(report, "mosdepth-median-table")
        widths = {"1": (50, 100 / 3), "X": (None, 100), "Y": (0, 0), "MT": (25, 100)}
        median_rows = median_table.findall("./tbody/tr")
        self.assertEqual([r.find("th").text for r in median_rows], list(medians))
        for row in median_rows:
            chrom = row.find("th").text
            cells = row.findall("td")
            self.assertEqual(len(cells), len(samples))
            for cell, label, expected in zip(cells, medians[chrom], widths[chrom]):
                with self.subTest(chrom=chrom, label=label):
                    if expected is None:
                        self.assertEqual(cell.text, "NA")
                        self.assertEqual(list(cell), [])
                        continue
                    number, below = list(cell)
                    self.assertEqual((number.tag, number.text, cell.get("data-depth")), ("span", label, label))
                    self.assertIn("median-depth", number.get("class", "").split())
                    bar = re.search(r"--bar-width:\s*([0-9.]+)%", number.get("style", ""))
                    self.assertIsNotNone(bar)
                    self.assertAlmostEqual(float(bar.group(1)), expected, delta=0.0001)
                    self.assertNotIn("hidden", number.attrib)
                    self.assertEqual((below.tag, below.text), ("span", "Below cutoff"))
                    self.assertIn("below-cutoff", below.get("class", "").split())
                    self.assertIn("hidden", below.attrib)

        others = read_depth_table(report, "mosdepth-table")
        self.assertGreater(len(others.findall(".//td[@data-depth]")), 0)
        self.assertTrue(all("median-depth" not in e.get("class", "").split() and
                            "--bar-width" not in e.get("style", "") for e in others.iter()))
        zero_group = read_depth_table(mosdepth_table(rows, samples, ("Y",)), "mosdepth-median-table")
        for cell in zero_group.findall("./tbody/tr/td"):
            self.assertRegex(cell.find("span").get("style", ""), r"--bar-width:\s*0(?:\.0+)?%")

    def test_histogramless_window_stats_require_a_single_window_for_exact_pooling(self):
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "windows.tsv"
            qc.write_tsv(path, qc.WINDOW_DEPTH_FIELDS, [
                ("chr1", 0, 4, 100, 2, 2, 0.5, 0), ("chr1", 90, 94, 100, 8, 4, 2, 2),
                ("chr2", 0, 4, 50, 4, 4, 1, 1),
            ])
            data = qc.read_coverage(path)
            self.assertEqual((data["1"].median_depth, data["1"].mode_depth), (None, None))
            self.assertEqual((data["2"].median_depth, data["2"].mode_depth), (1, 1))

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
