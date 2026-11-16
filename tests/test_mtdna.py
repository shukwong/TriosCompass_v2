"""Independent scientific and CLI regression checks for imported mtDNA evidence."""

import copy
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPTS = Path(__file__).resolve().parents[1] / "workflow/scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
SPEC = importlib.util.spec_from_file_location("trioscompass_mtdna_under_test", SCRIPTS / "mtdna.py")
MTDNA = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MTDNA)
import mtdna_evidence

ROLES = ("father", "mother", "child")


def measurement(alt=0, depth=3000, ref=None, **updates):
    ref = depth - alt if ref is None else ref
    result = dict(depth=depth, ref_count=ref, alt_count=alt,
                  ref_forward=ref // 2, ref_reverse=ref - ref // 2,
                  alt_forward=alt // 2, alt_reverse=alt - alt // 2,
                  filter="PASS", numt_status="PASS", recurrence_status="PASS")
    result.update(updates)
    return result


class ClassificationTests(unittest.TestCase):
    def setUp(self):
        self.cfg = MTDNA.settings({})
        self.model = dict(error_rate=.0005, overdispersion=0, n_controls=20, model_status="PASS")
        self.qc = {role: dict(mtcn=200, qc_reasons=[]) for role in ROLES}
        self.evidence = dict(zip(ROLES, [measurement(), measurement(), measurement(90)]))

    def classify(self, key=("chrM", 100, "A", "G")):
        return MTDNA.classify(key, self.evidence, self.qc, self.model, self.cfg)

    def test_child_only_endpoint_and_exact_sensitivity_boundaries(self):
        for alt, candidate, sensitivity05, sensitivity10 in [
                (89, False, False, False), (90, True, False, False),
                (149, True, False, False), (150, True, True, False),
                (299, True, True, False), (300, True, True, True)]:
            with self.subTest(alt=alt):
                self.evidence["child"] = measurement(alt)
                result = self.classify()
                self.assertEqual(result["pattern"], "child_only")
                self.assertEqual(result["child_only_candidate"], candidate)
                self.assertEqual(result["sensitivity_05"], sensitivity05)
                self.assertEqual(result["sensitivity_10"], sensitivity10)

    def test_sensitivity_tiers_do_not_depend_on_primary_endpoint_threshold(self):
        self.cfg = MTDNA.settings({"denovo_vaf": .1})
        self.evidence["child"] = measurement(180)
        result = self.classify()
        self.assertFalse(result["child_only_candidate"])
        self.assertTrue(result["sensitivity_05"])
        self.assertFalse(result["sensitivity_10"])
        self.assertIn("child_below_endpoint_vaf", result["reasons"])
        self.evidence["child"]["numt_status"] = "UNKNOWN"
        self.assertFalse(self.classify()["sensitivity_05"])

    def test_near_homoplasmic_maternal_losses_keep_transmission_window(self):
        self.evidence["child"] = measurement()
        for alt, informative in [(2850, True), (2910, True), (2940, False)]:
            with self.subTest(maternal_alt=alt):
                self.evidence["mother"] = measurement(alt)
                result = self.classify()
                self.assertEqual(result["pattern"], "mother_only")
                self.assertEqual(result["maternal_informative"], informative)
                self.assertNotIn("homoplasmic_mismatch", result["reasons"])
        self.evidence["mother"] = measurement(3000)
        result = self.classify()
        self.assertEqual(result["pattern"], "homoplasmic_mismatch")
        self.assertFalse(result["maternal_informative"])

    def test_maternal_absence_bound_is_strict_and_depth_dependent(self):
        self.evidence["mother"] = measurement(0, 1000)
        exact_bound = mtdna_evidence.binomial_upper_bound(0, 1000)
        self.cfg = MTDNA.settings({"maternal_max_vaf": exact_bound})
        result = self.classify()
        self.assertEqual(result["pattern"], "child_only")
        self.assertFalse(result["child_only_candidate"])
        self.assertIn("maternal_bound_not_below_limit", result["reasons"])
        self.evidence["mother"] = measurement(0, 1001)
        self.assertTrue(self.classify()["child_only_candidate"])
        self.cfg = MTDNA.settings({})
        self.evidence["mother"] = measurement(0, 900)
        self.assertFalse(self.classify()["child_only_candidate"])

    def test_missing_and_zero_depth_member_never_establish_absence(self):
        for role in ROLES:
            for value in (None, measurement(0, 0)):
                with self.subTest(role=role, missing=value is None):
                    original = self.evidence[role]
                    self.evidence[role] = value
                    result = self.classify()
                    self.assertEqual(result["pattern"], "unresolved")
                    self.assertFalse(result["child_only_candidate"])
                    self.assertIsNone(result["members"][role]["vaf"])
                    self.assertIn(role + "_evidence_unresolved", result["reasons"])
                    self.evidence[role] = original

    def test_unknown_or_insufficient_background_is_unresolved(self):
        for model in (None, dict(self.model, model_status="UNKNOWN"),
                      dict(self.model, model_status="FAIL"), dict(self.model, n_controls=19)):
            with self.subTest(model=model):
                self.model = model
                result = self.classify()
                self.assertEqual(result["pattern"], "unresolved")
                self.assertFalse(result["background_usable"])
                self.assertFalse(result["child_only_candidate"])
                self.assertIn("background_model_unavailable", result["reasons"])

    def test_unknown_or_failed_qc_cannot_produce_endpoint(self):
        for role in ROLES:
            for reason in ("mtcn_unknown", "mtcn_out_of_range", "contamination_mt_unknown",
                           "contamination_nuclear_high", "contamination_status_unknown", "identity_status_fail"):
                with self.subTest(role=role, reason=reason):
                    self.qc[role]["qc_reasons"] = [reason]
                    result = self.classify()
                    self.assertFalse(result["child_only_candidate"])
                    self.assertIn(role + "_" + reason, result["reasons"])
                    self.qc[role]["qc_reasons"] = []

    def test_allele_review_gates_and_both_strands_are_required(self):
        for updates, reason in [
                ({"numt_status": "UNKNOWN"}, "child_numt_status_unknown"),
                ({"numt_status": "FAIL"}, "child_numt_status_fail"),
                ({"recurrence_status": "UNKNOWN"}, "child_recurrence_status_unknown"),
                ({"recurrence_status": "FAIL"}, "child_recurrence_status_fail"),
                ({"filter": "."}, "child_caller_filter_not_pass"),
                ({"filter": "strand_bias"}, "child_caller_filter_not_pass"),
                ({"alt_forward": 90, "alt_reverse": 0}, "child_single_strand")]:
            with self.subTest(updates=updates):
                self.evidence["child"] = measurement(90, **updates)
                result = self.classify()
                self.assertFalse(result["child_only_candidate"])
                self.assertIn(reason, result["reasons"])

    def test_father_sharing_is_suspect_and_not_paternal_transmission(self):
        self.evidence["father"] = measurement(90)
        result = self.classify()
        self.assertEqual(result["pattern"], "father_child_shared_suspect")
        self.assertIn("father_child_shared_suspect", result["reasons"])
        self.assertFalse(result["child_only_candidate"])
        self.assertFalse(result["maternal_informative"])

    def test_family_patterns_and_maternal_transmission_window(self):
        cases = [((0, 90, 90), "maternal_transmitted", True),
                 ((0, 90, 0), "mother_only", True),
                 ((90, 0, 0), "father_only", False),
                 ((90, 90, 90), "shared_all", False),
                 ((90, 90, 0), "parents_only", False),
                 ((0, 0, 0), "background_only", False)]
        for counts, pattern, informative in cases:
            with self.subTest(counts=counts):
                self.evidence = dict(zip(ROLES, map(measurement, counts)))
                result = self.classify()
                self.assertEqual(result["pattern"], pattern)
                self.assertEqual(result["maternal_informative"], informative)
                self.assertFalse(result["child_only_candidate"])
        for alt, informative in [(89, False), (90, True), (2910, True), (2911, False)]:
            with self.subTest(maternal_alt=alt):
                self.evidence = dict(zip(ROLES, [measurement(), measurement(alt), measurement(90)]))
                self.assertEqual(self.classify()["maternal_informative"], informative)

    def test_homoplasmic_mismatch_and_reference_support(self):
        self.evidence["child"] = measurement(3000)
        result = self.classify()
        self.assertEqual(result["pattern"], "homoplasmic_mismatch")
        self.assertFalse(result["child_only_candidate"])
        self.assertIn("homoplasmic_mismatch", result["reasons"])
        # Unenumerated alleles can occupy DP; lack of the selected ALT does not
        # demonstrate a homoplasmic reference sequence.
        self.evidence["mother"] = measurement(0, ref=1000)
        result = self.classify()
        self.assertEqual(result["pattern"], "child_only")
        self.assertIn("child_homoplasmic", result["reasons"])
        self.assertFalse(result["child_only_candidate"])

    def test_masks_homopolymers_and_reference_span(self):
        for pos in (301, 302, 310, 316, 3107, 16182):
            with self.subTest(mask=pos):
                result = self.classify(("chrM", pos, "A", "G"))
                self.assertIn("masked_position", result["reasons"])
                self.assertFalse(result["child_only_candidate"])
        for pos in (300, 317, 16180, 16193):
            with self.subTest(homopolymer=pos):
                result = self.classify(("chrM", pos, "A", "G"))
                self.assertIn("homopolymer_region", result["reasons"])
                self.assertFalse(result["child_only_candidate"])
        for pos in (299, 318, 16179, 16194):
            with self.subTest(outside=pos):
                self.assertTrue(self.classify(("chrM", pos, "A", "G"))["child_only_candidate"])
        result = self.classify(("chrM", 299, "AAA", "A"))
        self.assertIn("masked_position", result["reasons"])
        self.assertEqual(result["variant_class"], "INDEL")

    def test_non_snv_and_ambiguous_alleles_are_review_only(self):
        for ref, alt, kind in [("A", "AG", "INDEL"), ("AC", "GT", "MNV"), ("N", "G", "SNV")]:
            with self.subTest(ref=ref, alt=alt):
                result = self.classify(("chrM", 100, ref, alt))
                self.assertEqual(result["variant_class"], kind)
                self.assertFalse(result["child_only_candidate"])
                self.assertIn("ambiguous_allele" if ref == "N" else "non_snv_separate_review", result["reasons"])

    def test_multiallelic_denominator_is_total_filtered_depth(self):
        self.evidence["child"] = measurement(29, depth=1000, ref=700)
        result = self.classify()
        self.assertAlmostEqual(result["members"]["child"]["vaf"], .029)
        self.assertFalse(result["child_only_candidate"])
        self.evidence["child"] = measurement(30, depth=1000, ref=700)
        self.assertTrue(self.classify()["child_only_candidate"])

    def test_reportable_mtcn_and_vaf_boundaries_are_distinct(self):
        for mtcn, alt, expected in [(99, 30, False), (100, 29, False), (100, 30, True)]:
            with self.subTest(mtcn=mtcn, alt=alt):
                self.qc["child"]["mtcn"] = mtcn
                self.evidence["child"] = measurement(alt)
                result = self.classify()
                self.assertEqual(result["reportable"]["child"], expected)
                self.assertFalse(result["child_only_candidate"])

    def test_minimum_depth_and_discovery_threshold(self):
        for depth, alt, state in [(99, 10, "unresolved"), (100, 10, "present"),
                                  (3000, 14, "unresolved"), (3000, 15, "present")]:
            with self.subTest(depth=depth, alt=alt):
                result = MTDNA.evaluate_counts(measurement(alt, depth), self.model, self.cfg)
                self.assertEqual(result["state"], state)


class InputAndCliTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="mtdna-core-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.ped = self.root / "family.ped"
        # Deliberately scramble rows. Biological role must come from PED links.
        self.ped.write_text("F C D M 1 1\nF M 0 0 2 1\nF D 0 0 1 1\n")
        self.counts = self.root / "counts.tsv"
        self.qc = self.root / "sample_qc.tsv"
        self.background = self.root / "background.tsv"
        self.prefix = self.root / "results" / "F"
        self.sample_map = dict(father="D", mother="M", child="C")
        self.cfg = MTDNA.settings({})
        self.write_qc()
        self.write_background()
        self.write_counts()

    def write_table(self, path, fields, rows):
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    def write_counts(self, variants=None):
        if variants is None:
            variants = [(100, "A", "G", {"father": measurement(), "mother": measurement(), "child": measurement(90)})]
        rows = []
        for pos, ref, alt, members in variants:
            for role, counts in members.items():
                row = dict(sample=self.sample_map[role], chrom="chrM", pos=pos, ref=ref, alt=alt)
                row.update({name: counts[name] for name in (*MTDNA.COUNT_FIELDS, "filter", "numt_status", "recurrence_status")})
                rows.append(row)
        self.write_table(self.counts, mtdna_evidence.COLUMNS, rows)
        return rows

    def write_qc(self, updates=None):
        rows = []
        for sample in self.sample_map.values():
            row = dict(sample=sample, mt_mean_depth=3000, autosomal_median_depth=30,
                       contamination_mt=0, contamination_nuclear=0,
                       contamination_status="PASS", identity_status="PASS")
            row.update((updates or {}).get(sample, {}))
            rows.append(row)
        self.write_table(self.qc, list(rows[0]), rows)
        return rows

    def write_background(self, positions=(100,), **updates):
        rows = []
        for pos in positions:
            row = dict(family="F", chrom="chrM", pos=pos, ref="A", alt="G", error_rate=.0005,
                       overdispersion=0, n_controls=20, model_status="PASS")
            row.update(updates)
            rows.append(row)
        self.write_table(self.background, list(rows[0]), rows)

    def run_cli(self, background=True, check=True, extra=()):
        args = [sys.executable, str(SCRIPTS / "mtdna.py"), "analyze", "--ped", str(self.ped),
                "--family", "F", "--counts", str(self.counts), "--sample-qc", str(self.qc),
                "--output-prefix", str(self.prefix)]
        if background:
            args.extend(["--background", str(self.background)])
        result = subprocess.run(args + list(extra), capture_output=True, text=True)
        if check:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def output_table(self, suffix):
        with Path(str(self.prefix) + suffix).open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def summary(self):
        return json.loads(Path(str(self.prefix) + ".summary.json").read_text())

    def test_end_to_end_tables_vcf_json_and_source_provenance(self):
        self.write_counts([(100, "A", "G", {"father": measurement(), "mother": measurement(),
                                             "child": measurement(30, 1000, ref=700)})])
        self.run_cli()
        summary = self.summary()
        self.assertEqual(summary["samples"], {"father": "D", "mother": "M", "child": "C"})
        self.assertEqual(summary["child_only_candidates"], 1)
        self.assertEqual(summary["pattern_counts"], {"child_only": 1})
        self.assertEqual(summary["sample_qc"][0]["mtcn"], 200)
        self.assertIsNone(summary["callable_site_alleles"])
        self.assertTrue(any("germline" in limit for limit in summary["limitations"]))
        self.assertIn("not error corrected", summary["maternal_interval_method"])
        for key, path in [("ped", self.ped), ("counts", self.counts), ("sample_qc", self.qc), ("background", self.background)]:
            self.assertEqual(summary["provenance"][key]["sha256"], hashlib.sha256(path.read_bytes()).hexdigest())
            self.assertEqual(summary["provenance"][key]["path"], str(path.resolve()))
        table = self.output_table(".variants.tsv")
        self.assertEqual(len(table), 1)
        self.assertEqual(table[0]["child_vaf"], "0.03")
        self.assertEqual(table[0]["child_only_candidate"], "1")
        self.assertEqual(table[0]["mother_sample"], "M")
        self.assertEqual(table[0]["reasons"], "PASS")
        vcf = Path(str(self.prefix) + ".vcf")
        lines = vcf.read_text().splitlines()
        header = next(line for line in lines if line.startswith("#CHROM")).split("\t")
        self.assertEqual(header[-3:], ["D", "M", "C"])
        record = next(line for line in lines if not line.startswith("#")).split("\t")
        self.assertEqual(record[6], "PASS")
        self.assertIn("CHILD_ONLY_CANDIDATE", record[7].split(";"))
        self.assertNotIn("GT", record[8].split(":"))
        imported, stats = mtdna_evidence.read_vcf(vcf)
        self.assertEqual(stats["omitted_sample_records"], 0)
        child = next(row for row in imported if row["sample"] == "C")
        self.assertEqual(child["depth"], 1000)
        self.assertEqual(child["ref_forward"] + child["ref_reverse"], 700)
        self.assertEqual(child["alt_forward"] + child["alt_reverse"], 30)

    def test_cli_missing_mother_remains_missing_in_vcf_and_tsv(self):
        self.write_counts([(100, "A", "G", {"father": measurement(), "child": measurement(90)})])
        self.run_cli()
        table = self.output_table(".variants.tsv")[0]
        self.assertEqual(table["pattern"], "unresolved")
        self.assertEqual(table["mother_depth"], "NA")
        self.assertEqual(table["mother_vaf"], "NA")
        self.assertEqual(self.summary()["child_only_candidates"], 0)
        vcf = Path(str(self.prefix) + ".vcf")
        imported, stats = mtdna_evidence.read_vcf(vcf)
        self.assertEqual(stats["omitted_sample_records"], 1)
        self.assertEqual({row["sample"] for row in imported}, {"D", "C"})
        self.assertIn("\tREVIEW\t", vcf.read_text())

    def test_cli_without_background_or_with_unknown_sample_qc_has_no_endpoint(self):
        self.run_cli(background=False)
        self.assertEqual(self.summary()["child_only_candidates"], 0)
        self.assertEqual(self.output_table(".variants.tsv")[0]["pattern"], "unresolved")
        self.write_qc({"C": dict(contamination_mt="NA", contamination_status="UNKNOWN")})
        self.run_cli()
        self.assertEqual(self.summary()["child_only_candidates"], 0)
        child = next(qc for qc in self.summary()["sample_qc"] if qc["sample"] == "C")
        self.assertFalse(child["qc_pass"])
        self.assertIsNone(child["contamination_mt"])

    def test_output_retains_raw_allele_review_fields(self):
        members = {"father": measurement(), "mother": measurement(),
                   "child": measurement(90, filter="orientation;strand_bias", numt_status="FAIL", recurrence_status="UNKNOWN")}
        self.write_counts([(100, "A", "G", members)])
        self.run_cli()
        row = self.output_table(".variants.tsv")[0]
        self.assertEqual(row["child_filter"], "orientation;strand_bias")
        self.assertEqual(row["child_numt_status"], "FAIL")
        self.assertEqual(row["child_recurrence_status"], "UNKNOWN")
        self.assertEqual(row["child_only_candidate"], "0")

    def test_empty_evidence_yields_valid_empty_outputs_and_aggregation(self):
        self.write_counts([])
        self.run_cli()
        summary = self.summary()
        self.assertEqual(summary["allele_count"], 0)
        self.assertEqual(summary["child_only_candidates"], 0)
        self.assertEqual(summary["pattern_counts"], {})
        self.assertEqual(self.output_table(".variants.tsv"), [])
        self.assertEqual(len(self.output_table(".qc.tsv")), 3)
        rows, stats = mtdna_evidence.read_vcf(Path(str(self.prefix) + ".vcf"))
        self.assertEqual(rows, [])
        aggregate_prefix = self.root / "cohort"
        result = subprocess.run([sys.executable, str(SCRIPTS / "mtdna.py"), "aggregate", "--summaries",
                                 str(self.prefix) + ".summary.json", "--output-prefix", str(aggregate_prefix)],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        multiqc = json.loads(Path(str(aggregate_prefix) + "_mqc.json").read_text())
        self.assertEqual(multiqc["plot_type"], "table")
        self.assertEqual(set(multiqc["data"]), {"F:D", "F:M", "F:C"})
        with Path(str(aggregate_prefix) + ".cohort.tsv").open() as stream:
            cohort = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(cohort), 3)
        self.assertTrue(all(row["child_only_candidates"] == "0" for row in cohort))

    def test_aggregation_rejects_duplicate_families(self):
        self.write_counts([])
        self.run_cli()
        source = str(self.prefix) + ".summary.json"
        result = subprocess.run([sys.executable, str(SCRIPTS / "mtdna.py"), "aggregate", "--summaries",
                                 source, source, "--output-prefix", str(self.root / "duplicate")],
                                capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("duplicate family", result.stderr)
        self.assertFalse((self.root / "duplicate.cohort.tsv").exists())

    def test_qc_numeric_and_threshold_boundaries(self):
        for mtcn, contamination, passing in [(49.9, 0, False), (50, .02, True),
                                            (500, .02, True), (500.1, 0, False),
                                            (200, .020001, False)]:
            with self.subTest(mtcn=mtcn, contamination=contamination):
                self.write_qc({"C": dict(mt_mean_depth=15 * mtcn, contamination_mt=contamination)})
                qcs = MTDNA.read_qc(self.qc, self.sample_map.values(), self.cfg)
                self.assertEqual(qcs["C"]["qc_pass"], passing)
        for bad in ("nan", "inf", "-1"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.write_qc({"C": dict(mt_mean_depth=bad)})
                MTDNA.read_qc(self.qc, self.sample_map.values(), self.cfg)
        self.write_qc({"C": dict(autosomal_median_depth=0)})
        qc = MTDNA.read_qc(self.qc, self.sample_map.values(), self.cfg)["C"]
        self.assertIsNone(qc["mtcn"])
        self.assertFalse(qc["qc_pass"])
        self.write_qc({"C": dict(contamination_mt=2)})
        with self.assertRaises(ValueError): MTDNA.read_qc(self.qc, self.sample_map.values(), self.cfg)

    def test_bad_counts_and_coordinates_fail_before_any_output(self):
        original_rows = self.write_counts()
        cases = [("depth", "NaN"), ("depth", "-1"), ("depth", "2.5"),
                 ("depth", "1"), ("alt_forward", "-2"), ("pos", "0"),
                 ("pos", "16570"), ("chrom", "chr1"), ("ref", "a"),
                 ("alt", "<DEL>"), ("numt_status", "clean")]
        for field, value in cases:
            with self.subTest(field=field, value=value):
                rows = copy.deepcopy(original_rows)
                rows[0][field] = value
                self.write_table(self.counts, mtdna_evidence.COLUMNS, rows)
                with self.assertRaises(ValueError): MTDNA.read_counts(self.counts, self.sample_map.values())
        self.write_table(self.counts, mtdna_evidence.COLUMNS, [*original_rows, original_rows[0]])
        result = self.run_cli(check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Duplicate sample/allele", result.stderr)
        self.assertFalse(Path(str(self.prefix) + ".summary.json").exists())

    def test_mixed_contigs_and_duplicate_headers_are_rejected(self):
        rows = self.write_counts()
        rows[0]["chrom"] = "MT"
        self.write_table(self.counts, mtdna_evidence.COLUMNS, rows)
        with self.assertRaisesRegex(ValueError, "mix chrM and MT"):
            MTDNA.read_counts(self.counts, self.sample_map.values())
        self.counts.write_text("sample\tsample\nD\tD\n")
        with self.assertRaisesRegex(ValueError, "missing or duplicate columns"):
            MTDNA.read_counts(self.counts, self.sample_map.values())

    def test_direct_multiallelic_tsv_requires_consistent_shared_counts(self):
        variants = [(100, "A", "G", {"child": measurement(30, depth=1000, ref=700)}),
                    (100, "A", "T", {"child": measurement(200, depth=1000, ref=700)})]
        original_rows = self.write_counts(variants)
        counts = MTDNA.read_counts(self.counts, self.sample_map.values())
        self.assertEqual(len(counts), 2)
        self.assertTrue(all(row["depth"] == 1000 for row in counts.values()))
        for field, value in [("depth", 1001), ("ref_forward", 349), ("ref_reverse", 349),
                             ("alt_forward", 171), ("alt_reverse", 171)]:
            with self.subTest(field=field, value=value):
                rows = copy.deepcopy(original_rows)
                rows[1][field] = value
                self.write_table(self.counts, mtdna_evidence.COLUMNS, rows)
                with self.assertRaises(ValueError):
                    MTDNA.read_counts(self.counts, self.sample_map.values())

    def test_invalid_background_and_thresholds_fail(self):
        for updates in [dict(error_rate=0), dict(error_rate=1), dict(error_rate="nan"),
                        dict(overdispersion=1), dict(n_controls=-1), dict(model_status="clean")]:
            with self.subTest(updates=updates):
                self.write_background(**updates)
                with self.assertRaises(ValueError): MTDNA.read_background(self.background, "F")
        for cfg in [dict(typo=1), dict(min_depth=True), dict(min_controls=2.5),
                    dict(denovo_vaf=.001), dict(min_mtcn=600), dict(max_contamination=1),
                    dict(presence_alpha=.1), dict(transmission_min_vaf=.98), dict(min_mtcn=float("nan"))]:
            with self.subTest(cfg=cfg), self.assertRaises(ValueError): MTDNA.settings(cfg)

    def test_pedigree_roles_and_pathological_families(self):
        self.assertEqual(MTDNA.read_pedigree(self.ped, "F"), self.sample_map)
        for text in ["F C D D 1 1\nF M 0 0 2 1\nF D 0 0 1 1\n",
                     "F C D M 1 1\nF M 0 0 2 1\n",
                     "F C D M 1 1\nF C 0 0 2 1\nF D 0 0 1 1\n",
                     "F C D M 1 1\nF M 0 0 2 1\nF D 0 0 1 1\nF S D M 1 1\n"]:
            with self.subTest(text=text):
                self.ped.write_text(text)
                with self.assertRaises(ValueError): MTDNA.read_pedigree(self.ped, "F")


if __name__ == "__main__":
    unittest.main()
