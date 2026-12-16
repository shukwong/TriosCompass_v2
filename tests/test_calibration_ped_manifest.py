"""Single-table archive routing and PED-derived review identities."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))
from calibration_manifest import family_inputs, read_ped_manifest


class PedManifestTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.config = self.root / "baseline.yaml"
        self.config.write_text("ref: {sequence: ref.fa, build: GRCh38}\ncall_dnm: {interval: regions.bed, AB: 0.3}\n")
        self.manifest = self.root / "trios.tsv"
        self.sheet = self.root / "original sheet.tsv"
        self.sheet.write_text("chr\tpos\tref\talt\tIGV_result\tRemark\tSource\nchr1\t7\tA\tC\tTRUE\tFALSE\tHC\n")
        self.ped = self.root / "unrelated filename.ped"
        self.ped.write_text("# family sample father mother sex phenotype\n"
                            "A father 0 0 1 1\nA mother 0 0 2 1\nA childA father mother 2 1\n")

    def write_manifest(self, entries):
        columns = "ped\treview_tsv\tconfig\tworkdir\toutput_dir\n"
        self.manifest.write_text(columns + "".join("\t".join(map(str, row)) + "\n" for row in entries))

    def test_two_column_manifest_finds_default_config_and_local_ped(self):
        analysis = self.root / "trio analysis"
        ped_dir = analysis / "ped"
        ped_dir.mkdir(parents=True)
        ped = ped_dir / self.ped.name
        self.ped.rename(ped)
        self.manifest.write_text(f"analysis_dir\treview_tsv\n{analysis.name}\t{self.sheet.name}\n")
        tracked = []
        configs, by_run = read_ped_manifest(self.manifest, tracked)
        archive = str(analysis / "output")
        cfg = configs[archive]
        defaults = Path(__file__).resolve().parents[1] / "config/config.yaml"
        self.assertEqual(cfg["config_path"], str(defaults))
        self.assertEqual(cfg["workdir"], str(analysis))
        self.assertEqual(family_inputs(cfg, "A")["ped"], ped)
        self.assertEqual(cfg["ref"]["sequence"], str(analysis / "ref/Homo_sapiens_assembly38.fasta"))
        self.assertEqual(cfg["call_dnm"]["interval"], str(analysis / "ref/hg38.wgs_interval.bed"))
        self.assertEqual(set(tracked), {str(defaults), str(ped), str(self.sheet)})
        self.assertEqual(by_run[archive][0]["child_id"], "childA")

        shared = self.root / "shared resources"
        shared.mkdir()
        overridden, _ = read_ped_manifest(self.manifest, ref_dir=shared)
        config = overridden[archive]
        self.assertEqual(config["ref"]["sequence"], str(shared / "Homo_sapiens_assembly38.fasta"))
        self.assertEqual(config["call_dnm"]["interval"], str(shared / "hg38.wgs_interval.bed"))
        self.assertEqual(config["output_dir"], archive)
        self.assertEqual(family_inputs(config, "A")["ped"], ped)

    def test_comments_exclude_trios_and_review_rows(self):
        ped_dir = self.root / "ped"
        ped_dir.mkdir()
        self.ped.rename(ped_dir / self.ped.name)
        self.manifest.write_text("# reviewed trios\n"
                                 "review_tsv\tanalysis_dir\n"
                                 "#missing-review.tsv\tmissing-analysis\n"
                                 f"{self.sheet.name}\t.\n")
        self.sheet.write_text("chr\tpos\tref\talt\tIGV_result\tRemark\n"
                              "#chr1\t7\tA\tC\tTRUE / FALSE\tdisputed\n"
                              'chr1\t8\tG\tA\tTRUE\t"evidence #2\n'
                              '# confirmed on review"\n')

        configs, by_run = read_ped_manifest(self.manifest)
        archive = str(self.root / "output")
        self.assertEqual(set(configs), {archive})
        self.assertEqual([(r["pos_1based"], r["label"], r["Remark"], r["source_row"])
                          for r in by_run[archive]], [("8", "TP", "evidence #2\n# confirmed on review", f"{self.sheet}:4")])

    def test_estimated_true_and_true_share_tp_label_and_keep_review_values(self):
        self.write_manifest([(self.ped.name, self.sheet.name, self.config.name, "", "archive")])
        self.sheet.write_text("chr\tpos\tref\talt\tIGV_result\tRemark\n"
                              "chr1\t7\tA\tC\tTRUE\tconfirmed\n"
                              "chr1\t8\tG\tA\tEstimated_TRUE\testimated\n")
        _, by_run = read_ped_manifest(self.manifest)
        reviews = by_run[str(self.root / "archive")]
        self.assertEqual([(r["label"], r["IGV_result"]) for r in reviews],
                         [("TP", "TRUE"), ("TP", "Estimated_TRUE")])

    def test_annotated_single_verdicts(self):
        self.write_manifest([(self.ped.name, self.sheet.name, self.config.name, "", "archive")])
        cases = [
            ("reviewed: tRuE", "TP"), ("reviewed: FALSE", "FP"),
            ("TRUE (false till 20261110)", "TP"), ("[formerly TRUE] False", "FP"),
            ("Estimated_TRUE (note [was FALSE])", "TP"), ("(TRUE) [FALSE]", "unreviewed"),
        ]
        self.sheet.write_text("chr\tpos\tref\talt\tIGV_result\n" +
                              "".join(f"chr1\t{i}\tA\tC\t{verdict}\n" for i, (verdict, _) in enumerate(cases, 1)))
        _, by_run = read_ped_manifest(self.manifest)
        rows = by_run[str(self.root / "archive")]
        self.assertEqual([(r["IGV_result"], r["label"]) for r in rows], cases)

    def test_mixed_verdicts_fail_with_original_cell_and_location(self):
        self.write_manifest([(self.ped.name, self.sheet.name, self.config.name, "", "archive")])
        for verdict in ("TRUE or FALSE", "TRUE [previous review] FALSE", "Estimated_TRUE / FALSE (recheck)"):
            with self.subTest(verdict=verdict):
                self.sheet.write_text("chr\tpos\tref\talt\tIGV_result\nchr1\t1\tA\tC\tTRUE\n"
                                      f"chr1\t7\tA\tC\t{verdict}\n")
                with self.assertRaises(ValueError) as raised:
                    read_ped_manifest(self.manifest)
                self.assertIn(f"{self.sheet}:3", str(raised.exception))
                self.assertIn("IGV_result", str(raised.exception))
                self.assertIn(verdict, str(raised.exception))

    def test_malformed_verdict_brackets_identify_the_review_row(self):
        self.write_manifest([(self.ped.name, self.sheet.name, self.config.name, "", "archive")])
        for verdict in ("TRUE (formerly false", "TRUE [formerly false)", "TRUE ] FALSE"):
            with self.subTest(verdict=verdict):
                self.sheet.write_text(f"chr\tpos\tref\talt\tIGV_result\nchr1\t7\tA\tC\t{verdict}\n")
                with self.assertRaisesRegex(ValueError, "bracket") as raised:
                    read_ped_manifest(self.manifest)
                self.assertIn(f"{self.sheet}:2", str(raised.exception))
                self.assertIn(verdict, str(raised.exception))

    def test_igv_result_requires_a_verdict_token(self):
        self.write_manifest([(self.ped.name, self.sheet.name, self.config.name, "", "archive")])
        for verdict in ("untrue", "falsehood"):
            with self.subTest(verdict=verdict):
                self.sheet.write_text(f"chr\tpos\tref\talt\tIGV_result\nchr1\t7\tA\tC\t{verdict}\n")
                with self.assertRaisesRegex(ValueError, "IGV_result"):
                    read_ped_manifest(self.manifest)

    def test_igv_result_is_required_and_remark_is_optional(self):
        self.write_manifest([(self.ped.name, self.sheet.name, self.config.name, "", "archive")])
        self.sheet.write_text("chr\tpos\tref\talt\tRemark\nchr1\t7\tA\tC\tTRUE\n")
        with self.assertRaisesRegex(ValueError, "missing columns IGV_result"):
            read_ped_manifest(self.manifest)
        self.sheet.write_text("chr\tpos\tref\talt\tIGV_result\nchr1\t7\tA\tC\tFALSE\n")
        _, by_run = read_ped_manifest(self.manifest)
        row = by_run[str(self.root / "archive")][0]
        self.assertEqual(row["label"], "FP")
        self.assertEqual(row.get("Remark", ""), "")

    def test_legacy_directory_is_used_only_when_ped_is_absent(self):
        legacy = self.root / "peds"
        legacy.mkdir()
        (legacy / "old.ped").write_text(self.ped.read_text())
        self.manifest.write_text(f"review_tsv\tanalysis_dir\n{self.sheet.name}\t.\n")
        archive = str(self.root / "output")
        configs, _ = read_ped_manifest(self.manifest)
        self.assertEqual(family_inputs(configs[archive], "A")["ped"], legacy / "old.ped")

        current = self.root / "ped"
        current.mkdir()
        with self.assertRaisesRegex(ValueError, r"one .*ped file in .*[/]ped, found 0"):
            read_ped_manifest(self.manifest)
        self.ped.rename(current / "current.ped")
        configs, _ = read_ped_manifest(self.manifest)
        self.assertEqual(family_inputs(configs[archive], "A")["ped"], current / "current.ped")

    def test_discovery_requires_one_ped_and_accepts_an_explicit_choice(self):
        peds = self.root / "peds"
        peds.mkdir()
        self.manifest.write_text(f"analysis_dir\treview_tsv\n.\t{self.sheet.name}\n")
        for count in (0, 2):
            with self.subTest(count=count):
                for i in range(count):
                    (peds / f"family{i}.ped").write_text(self.ped.read_text())
                with self.assertRaisesRegex(ValueError, f"one .*ped file in .*peds, found {count}"):
                    read_ped_manifest(self.manifest)
        self.manifest.write_text(f"analysis_dir\treview_tsv\tped\n.\t{self.sheet.name}\tpeds/family1.ped\n")
        configs, _ = read_ped_manifest(self.manifest)
        self.assertEqual(family_inputs(configs[str(self.root / "output")], "A")["ped"], peds / "family1.ped")

    def test_can_mix_analysis_directory_and_legacy_rows_with_path_overrides(self):
        self.manifest.write_text(
            "analysis_dir\treview_tsv\tped\tconfig\tworkdir\toutput_dir\n"
            f"analysis\t{self.sheet.name}\t{self.ped.name}\t{self.config.name}\treferences\tarchive-1\n"
            f"\t{self.sheet.name}\t{self.ped.name}\t{self.config.name}\t\tarchive-2\n")
        configs, _ = read_ped_manifest(self.manifest)
        first, second = (configs[str(self.root / arc)] for arc in ("archive-1", "archive-2"))
        self.assertEqual(first["workdir"], str(self.root / "references"))
        self.assertEqual(first["ref"]["sequence"], str(self.root / "references/ref.fa"))
        self.assertEqual(second["workdir"], str(self.root))
        self.assertEqual(second["ref"]["sequence"], str(self.root / "ref.fa"))

    def test_groups_trios_by_archive_and_keeps_ped_and_sample_ids(self):
        other_ped = self.root / "other.ped"
        other_ped.write_text("B childB d m 1 1\nB m 0 0 2 1\nB d 0 0 1 1\n")
        self.write_manifest([
            (self.ped.name, self.sheet.name, self.config.name, "work", "archive1"),
            (other_ped, self.sheet.name, self.config.name, "work", self.root / "archive1"),
            (self.ped, self.sheet, self.config, "work", "archive2"),
        ])
        tracked = []
        configs, by_run = read_ped_manifest(self.manifest, input_files=tracked)
        first, second = (str(self.root / name) for name in ("archive1", "archive2"))
        self.assertEqual(set(configs), {first, second})
        self.assertEqual([(r["run_id"], r["family_id"], r["child_id"], r["label"]) for r in by_run[first]],
                         [(first, "A", "childA", "TP"), (first, "B", "childB", "TP")])
        self.assertEqual([r["run_id"] for r in by_run[second]], [second])
        self.assertEqual(family_inputs(configs[first], "A")["ped"], self.ped)
        self.assertEqual(family_inputs(configs[first], "B")["ped"], other_ped)
        self.assertEqual(configs[first]["ref"]["sequence"], str(self.root / "work/ref.fa"))
        self.assertEqual(set(tracked), {str(p) for p in (self.ped, other_ped, self.config, self.sheet)})

    def test_requires_one_proband_with_both_parents_present(self):
        self.write_manifest([(self.ped.name, self.sheet, self.config, "", "archive")])
        first = self.ped.read_text()
        for contents, message in [(first + "A sibling father mother 1 1\n", "exactly one trio"),
                                  ("A childA absent mother 1 1\nA mother 0 0 2 1\n", "incomplete"),
                                  ("A founder 0 0 1 1\n", "exactly one trio")]:
            with self.subTest(message=message):
                self.ped.write_text(contents)
                with self.assertRaisesRegex(ValueError, message):
                    read_ped_manifest(self.manifest)

    def test_conflicting_baselines_and_peds_for_same_archive_fail(self):
        alternate = self.root / "alternate.yaml"
        alternate.write_text(self.config.read_text().replace("0.3", "0.4"))
        other_ped = self.root / "other.ped"
        other_ped.write_text(self.ped.read_text().replace("childA", "otherchild"))
        original = (self.ped, self.sheet, self.config, "", "archive")
        for new_ped, config, message in [(self.ped, alternate, "conflicting calibration settings"),
                                         (other_ped, self.config, "different PED files")]:
            with self.subTest(message=message):
                self.write_manifest([original, (new_ped, self.sheet, config, "", "archive")])
                with self.assertRaisesRegex(ValueError, message):
                    read_ped_manifest(self.manifest)
