"""Validate learned thresholds through the public CLI and production filter replay."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from test_calibration_manifest import CLI, TOOLS, call_external_tp, make_run, read_tsv


@unittest.skipUnless(TOOLS, "requires bcftools, slivar, pysam, and PyYAML")
class AutomaticSearchTests(unittest.TestCase):
    def test_child_strand_search_replays_heldout_decisions(self):
        import pysam

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "ref.fa").write_text(">chr1\n" + "A" * 60 + "\n")
            pysam.faidx(str(root / "ref.fa"))
            manifest = ["run_id\tconfig"]
            reviews = ["run_id\tfamily_id\tchild_id\tchrom\tpos_1based\tref\talt\tlabel"]
            for family in ("training", "validation"):
                folder = root / family
                calls = [(5, 16, 16), (12, 16, 16), (17, 16, 16)]
                cfg = make_run(folder, family, 0.25, calls, calls)
                (folder / "config.yaml").write_text(json.dumps(cfg))
                (folder / "callable.bed").write_text("chr1\t0\t60\n")
                manifest.append(f"{family}\t{family}/config.yaml")
                child = family + "_child"
                for pos, label in ((5, "TP"), (12, "FP"), (17, "FP")):
                    reviews.append(f"{family}\t{family}\t{child}\tchr1\t{pos}\tA\tG\t{label}")
                gvcf = folder / "calls" / "gatkhc_pb" / f"{child}.gatk.g.vcf.gz"
                gvcf.parent.mkdir()
                header = pysam.VariantHeader()
                header.contigs.add("chr1", length=60)
                header.formats.add("SB", 4, "Integer", "Strand counts")
                header.add_sample(child)
                with pysam.VariantFile(str(gvcf), "wz", header=header) as out:
                    for pos, counts in ((5, (8, 8, 8, 8)), (12, (8, 8, 0, 16))):
                        rec = out.new_record(contig="chr1", start=pos - 1, stop=pos, alleles=("A", "G", "<NON_REF>"))
                        rec.samples[child]["SB"] = counts
                        out.write(rec)
                pysam.tabix_index(str(gvcf), preset="vcf")
            (root / "runs.tsv").write_text("\n".join(manifest) + "\n")
            (root / "reviews.tsv").write_text("\n".join(reviews) + "\n")
            outdir = root / "output"
            result = subprocess.run([sys.executable, str(CLI), "--run-manifest", str(root / "runs.tsv"),
                                     "--reviews", str(root / "reviews.tsv"), "--auto-search", "--child-strand-bias",
                                     "--heldout-family", "validation", "--min-labels-per-class", "1",
                                     "--outdir", str(outdir)], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr[-4000:])
            evidence = {r["pos_1based"]: r for r in read_tsv(outdir / "reviewed_evidence.tsv")}
            self.assertEqual(evidence["12"]["hc_child_SB"], "8,8,0,16")
            self.assertEqual(evidence["17"]["hc_child_SB"], ".")
            selection = json.loads((outdir / "selection.json").read_text())
            self.assertEqual(selection["status"], "validated_improvement")
            heldout = {r["profile"]: r for r in read_tsv(outdir / "profile_summary.tsv")
                       if r["split"] == "heldout" and r["variant_type"] == "all"}
            self.assertEqual(heldout["baseline"]["FP_retained"], "2")
            best = heldout[selection["recommended_profile"]]
            self.assertEqual((best["TP_retained"], best["FP_retained"]), ("1", "0"))

    def test_only_tuning_trios_determine_candidates_and_winner(self):
        import yaml

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Each run has its own baseline. Two trios provide six tuning labels per class.
            (root / "ref.fa").write_text(">chr1\n" + "A" * 60 + "\n")
            (root / "ref.fa.fai").write_text("chr1\t60\t6\t60\t61\n")
            manifest_lines = ["run_id\tconfig"]
            tuning = []
            for family, ab in (("A", 0.20), ("B", 0.25)):
                folder = root / family
                calls = [(pos, 16, 16) for pos in range(5, 8)] + [(pos, 22, 10) for pos in range(12, 15)]
                config = make_run(folder, family, ab, calls, calls)
                (folder / "config.yaml").write_text(json.dumps(config))
                (folder / "callable.bed").write_text("chr1\t0\t60\n")
                manifest_lines.append(f"run_{family}\t{family}/config.yaml")
                tuning.extend((family, pos, "TP" if pos < 12 else "FP") for pos, _, _ in calls)

            # Neither archived caller reports this confirmed, synthetic TP in the held-out trio.
            external = call_external_tp(root, root / "ref.fa", "C")
            hit = subprocess.check_output(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\n", str(external)],
                                          text=True).strip()
            self.assertEqual(hit, "chr1\t3\tA\tG")
            outcomes = []
            for perturbed in (False, True):
                archive = "perturbed" if perturbed else "original"
                # The second run changes only C's labels and AD. Depth, GQ and PL are constant.
                balance = (17, 15) if perturbed else (16, 16)
                weak = (23, 9) if perturbed else (22, 10)
                calls = [(pos, *balance) for pos in range(5, 10)] + [(pos, *weak) for pos in range(12, 17)]
                # Build in a fresh directory so both validation inputs remain independently inspectable.
                folder = root / f"C-{archive}"
                config = make_run(folder, "C", 0.26, calls, calls)
                (folder / "config.yaml").write_text(json.dumps(config))
                (folder / "callable.bed").write_text("chr1\t0\t60\n")
                manifest = root / f"{archive}.tsv"
                manifest.write_text("\n".join([*manifest_lines, f"run_C\t{folder.name}/config.yaml"]) + "\n")
                approved = range(12, 17) if perturbed else range(5, 10)
                reviews = tuning + [("C", pos, "TP" if pos in approved else "FP") for pos, _, _ in calls]
                reviews.append(("C", 3, "TP"))
                header = "run_id\tfamily_id\tchild_id\tchrom\tpos_1based\tref\talt\n"
                for label in ("TP", "FP"):
                    body = "".join(f"run_{fam}\t{fam}\t{fam}_child\tchr1\t{pos}\tA\tG\n"
                                   for fam, pos, truth in reviews if truth == label)
                    (folder / f"{label}.tsv").write_text(header + body)
                out = root / f"results-{archive}"
                cmd = [sys.executable, str(CLI), "--run-manifest", str(manifest), "--tp", str(folder / "TP.tsv"),
                       "--fp", str(folder / "FP.tsv"), "--auto-search", "--heldout-family", "C",
                       "--min-tp-retention", "0.80", "--full-pool", "--outdir", str(out)]
                result = subprocess.run(cmd, text=True, capture_output=True)
                self.assertEqual(result.returncode, 0, result.stderr[-6000:])
                search = json.loads((out / "search.json").read_text())
                selection = json.loads((out / "selection.json").read_text())
                chosen = selection["tuning_choice"]
                self.assertEqual(set(search["tuning_families"]), {"A", "B"})
                self.assertIn(chosen, search["candidate_profiles"])
                candidate = selection["profiles"][chosen]
                self.assertGreaterEqual(candidate["AB"], 10 / 32)
                self.assertLess(candidate["AB"], 0.5)
                outcomes.append((search["candidate_profiles"], chosen))
                summary = {(row["split"], row["profile"]): row for row in read_tsv(out / "profile_summary.tsv")
                           if row["variant_type"] == "all"}
                self.assertEqual({name for split, name in summary if split == "heldout"}, {"baseline", chosen})
                for split, name, counts in (("tuning", "baseline", (6, 6, 6, 6)),
                                            ("tuning", chosen, (6, 6, 6, 0)),
                                            ("heldout", "baseline", (6, 5, 5, 5))):
                    row = summary[split, name]
                    self.assertEqual(tuple(int(row[k]) for k in ("TP", "TP_retained", "FP", "FP_retained")), counts)
                validation = summary["heldout", chosen]
                self.assertEqual((int(validation["TP"]), int(validation["TP_retained"])), (6, 0 if perturbed else 5))
                audit = read_tsv(out / "baseline_audit.tsv")
                self.assertEqual(len(audit), 9)
                self.assertTrue(all(r["mismatched_keys"] == "0" and r["scope"] == "full_pool" for r in audit))
                ext = next(r for r in read_tsv(out / "reviewed_evidence.tsv")
                           if r["run_id"] == "run_C" and r["pos_1based"] == "3")
                self.assertEqual([ext[k] for k in ("label", "dv_present", "hc_present", "baseline_consensus")],
                                 ["TP", "0", "0", "0"])
                if perturbed:
                    self.assertEqual(selection["status"], "heldout_tp_retention_below_floor")
                    self.assertIsNone(selection["recommended_profile"])
                    self.assertFalse((out / "recommended.yaml").exists())
                else:
                    self.assertEqual((int(validation["FP"]), int(validation["FP_retained"])), (5, 0))
                    self.assertEqual(selection["recommended_profile"], chosen)
                    self.assertEqual(yaml.safe_load((out / "recommended.yaml").read_text())["call_dnm"], candidate)
            self.assertEqual(outcomes[0], outcomes[1])

    def test_ped_manifest_runs_automatic_search_using_original_trio_sheets(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            submit = root / "submission"
            shared = submit / "shared resources"
            shared.mkdir(parents=True)
            (shared / "callable.bed").write_text("chr1\t0\t60\n")
            (shared / "ref.fa").write_text(">chr1\n" + "A" * 60 + "\n")
            (shared / "ref.fa.fai").write_text("chr1\t60\t6\t60\t61\n")
            matrix = ["ped\treview_tsv\tconfig\tworkdir\toutput_dir"]
            family_cutoffs = {"A": 0.20, "B": 0.25, "C": 0.25, "D": 0.25}
            for family, ab in family_cutoffs.items():
                folder = root / family
                calls = [(5, 16, 16), (12, 22, 10)]
                cfg = make_run(folder, family, ab, calls, calls)
                del cfg["ped_dir"], cfg["output_dir"]
                # The YAML retains its original relative FASTA and absolute BED paths.
                cfg["call_dnm"]["interval"] = str(root / "retired" / family / "callable.bed")
                cfg_path = root / f"baseline-{family}.yaml"
                cfg_path.write_text(json.dumps(cfg))
                # Use an explicit PED whose directory and filename do not match the archive layout.
                ped = root / f"pedigree for {family}.ped"
                (folder / "ped" / f"{family}.ped").rename(ped)
                review = folder / "reviews.tsv"
                review.write_text("chr\tpos\tref\talt\tIGV_result\tRemark\tSource\n"
                                  "chr1\t5\tA\tG\tTRUE\tReviewed in trio\tDV\nchr1\t12\tA\tG\tFALSE\tInherited\tHC\n")
                matrix.append(f"{ped.name}\t{family}/reviews.tsv\t{cfg_path.name}\t{family}\t{folder}/calls")
            manifest = root / "trios.tsv"
            manifest.write_text("\n".join(matrix) + "\n")
            out = root / "results"
            result = subprocess.run([sys.executable, str(CLI), "--trio-reviews", str(manifest),
                                     "--auto-search", "--heldout-family", "B", "C", "--heldout-family", "D",
                                     "--min-labels-per-class", "1",
                                     "--ref-dir", shared.name, "--outdir", str(out)],
                                    cwd=submit, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr[-6000:])
            selection = json.loads((out / "selection.json").read_text())
            self.assertEqual(selection["status"], "validated_improvement")
            self.assertEqual(selection["tuning_families"], ["A"])
            self.assertEqual(selection["heldout_families"], ["B", "C", "D"])
            heldout_rows = [r for r in read_tsv(out / "profile_summary.tsv")
                            if r["split"] == "heldout" and r["variant_type"] == "all"]
            self.assertEqual({r["profile"]: (r["TP"], r["TP_retained"], r["FP"], r["FP_retained"])
                              for r in heldout_rows},
                             {"baseline": ("3", "3", "3", "3"), selection["tuning_choice"]: ("3", "3", "3", "0")})
            audit = read_tsv(out / "baseline_audit.tsv")
            self.assertEqual(len(audit), 3 * len(family_cutoffs))
            self.assertTrue(all(row["mismatched_keys"] == "0" for row in audit))
            evidence = read_tsv(out / "reviewed_evidence.tsv")
            self.assertEqual({(r["family_id"], r["child_id"], r["label"]) for r in evidence},
                             {(f, f + "_child", label) for f in family_cutoffs for label in ("TP", "FP")})
            metadata = json.loads((out / "run.json").read_text())
            self.assertEqual({run["reference"] for run in metadata["runs"].values()}, {str(shared / "ref.fa")})
            self.assertEqual({run["interval"] for run in metadata["runs"].values()}, {str(shared / "callable.bed")})
            self.assertEqual({ped for run in metadata["runs"].values() for ped in run["ped_files"].values()},
                             {str(root / f"pedigree for {f}.ped") for f in family_cutoffs})

    def test_fp_caps_select_distinct_profiles_then_evaluate_unseen_families(self):
        import yaml

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "ref.fa").write_text(">chr1\n" + "A" * 60 + "\n")
            (root / "ref.fa.fai").write_text("chr1\t60\t6\t60\t61\n")
            # Only child allele balance varies. Two FPs share the strongest eight TPs'
            # exact metrics, so a strict 20% FP cap is infeasible at the 80% TP floor.
            alt_depths = [16] * 8 + [12, 10] + [16] * 2 + [12] + [9] * 7
            calls = [(pos, 32 - alt, alt) for pos, alt in enumerate(alt_depths, 1)]
            families = ("tune", "held1", "held2")
            manifest = root / "runs.tsv"
            manifest.write_text("run_id\tconfig\n" + "".join(f"{fam}\t{fam}/config.yaml\n" for fam in families))
            for family in families:
                folder = root / family
                cfg = make_run(folder, family, 0.25, calls, calls)
                (folder / "config.yaml").write_text(json.dumps(cfg))
                (folder / "callable.bed").write_text("chr1\t0\t60\n")

            sheet = root / "reviews.tsv"
            command = [sys.executable, str(CLI), "--run-manifest", str(manifest), "--reviews", str(sheet),
                       "--auto-search", "--heldout-family", "held1", "held2"]
            target_choices = []
            for perturb_labels in (False, True):
                reviews = ["run_id\tfamily_id\tchild_id\tchrom\tpos_1based\tref\talt\tlabel"]
                for family in families:
                    for pos, _, _ in calls:
                        is_tp = pos <= 10
                        if perturb_labels and family == "held2" and pos in (1, 20):
                            is_tp = not is_tp
                        label = "TP" if is_tp else "FP"
                        reviews.append(f"{family}\t{family}\t{family}_child\tchr1\t{pos}\tA\tG\t{label}")
                sheet.write_text("\n".join(reviews) + "\n")
                out = root / ("perturbed" if perturb_labels else "original")
                result = subprocess.run([
                    *command, "--min-tp-retention", "0.80",
                    "--max-fp-retention", "0.40", "0.30", "--max-fp-retention", "0.20",
                    "--full-pool", "--outdir", str(out),
                ], text=True, capture_output=True)
                self.assertEqual(result.returncode, 0, result.stderr[-6000:])
                targets = {float(r["fp_target"]): r for r in read_tsv(out / "fp_target_summary.tsv")}
                self.assertEqual(set(targets), {0.40, 0.30, 0.20})
                self.assertNotEqual(targets[0.40]["profile"], targets[0.30]["profile"])
                self.assertEqual(targets[0.20]["status"], "no_tuning_profile_meets_target")
                self.assertEqual(targets[0.4]["status"], "heldout_targets_met")
                self.assertEqual(targets[0.3]["status"], "heldout_tp_retention_below_floor" if perturb_labels
                                 else "heldout_targets_met")
                self.assertIn("baseline: kept 20/20 reviewed TPs (100.0%); kept 20/20 reviewed FPs (100.0%)",
                              result.stdout)
                selection = json.loads((out / "selection.json").read_text())
                self.assertEqual(selection["tuning_choice"], targets[0.3]["profile"])
                self.assertEqual((out / "recommended.yaml").exists(), not perturb_labels)
                choices = {}
                for cap, tuning_counts, heldout_counts in (
                    (0.4, (10, 3), (19, 7) if perturb_labels else (20, 6)),
                    (0.3, (8, 2), (15, 5) if perturb_labels else (16, 4)),
                ):
                    row = targets[cap]
                    self.assertEqual((int(row["tuning_TP_retained"]), int(row["tuning_FP_retained"])), tuning_counts)
                    self.assertEqual((int(row["heldout_TP"]), int(row["heldout_FP"])), (20, 20))
                    self.assertEqual((int(row["baseline_heldout_TP_retained"]), int(row["baseline_heldout_FP_retained"])),
                                     (20, 20))
                    self.assertEqual((int(row["heldout_TP_retained"]), int(row["heldout_FP_retained"])),
                                     heldout_counts)
                    self.assertAlmostEqual(float(row["heldout_TP_fraction"]), heldout_counts[0] / 20)
                    self.assertAlmostEqual(float(row["heldout_FP_fraction"]), heldout_counts[1] / 20)
                    tp, fp = heldout_counts
                    self.assertIn(f"FP < {cap:.0%}, {row['profile']}: kept {tp}/20 reviewed TPs ({tp / 20:.1%}); "
                                  f"kept {fp}/20 reviewed FPs ({fp / 20:.1%})", result.stdout)
                    config = yaml.safe_load((out / row["config_file"]).read_text())
                    self.assertEqual(config["call_dnm"], selection["profiles"][row["profile"]])
                    choices[cap] = (row["profile"], config)
                target_choices.append(choices)
            self.assertEqual(target_choices[0], target_choices[1])

            # No profile can keep 95% of tuning TPs under a strict 30% FP ceiling in this fixture.
            # Use the last review sheet so the held-out result differs from the tuning result.
            out = root / "ceiling-only"
            result = subprocess.run([*command, "--fp-ceiling-only", "--max-fp-retention", "0.30",
                                     "--min-tp-retention", "0.95", "--outdir", str(out)],
                                    text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr[-6000:])
            target, = read_tsv(out / "fp_target_summary.tsv")
            self.assertEqual((target["tuning_TP_retained"], target["tuning_FP_retained"]), ("8", "2"))
            self.assertEqual((target["heldout_TP_retained"], target["heldout_FP_retained"]), ("15", "5"))
            self.assertEqual(target["status"], "heldout_fp_target_met_below_tp_floor")
            target_config = yaml.safe_load((out / target["config_file"]).read_text())
            selection = json.loads((out / "selection.json").read_text())
            self.assertEqual(target_config["call_dnm"], selection["profiles"][target["profile"]])
            self.assertEqual(selection["status"], "validated_improvement")
            self.assertNotEqual(selection["recommended_profile"], target["profile"])
            self.assertEqual(yaml.safe_load((out / "recommended.yaml").read_text())["call_dnm"],
                             selection["profiles"][selection["recommended_profile"]])

    def test_requires_independent_families_and_one_search_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "ref.fa").write_text(">chr1\n" + "A" * 60 + "\n")
            (root / "ref.fa.fai").write_text("chr1\t60\t6\t60\t61\n")
            family_run = root / "A"
            config = make_run(family_run, "A", 0.25, [(5, 16, 16)], [(5, 16, 16)])
            (family_run / "config.yaml").write_text(json.dumps(config))
            (family_run / "callable.bed").write_text("chr1\t0\t60\n")
            (root / "runs.tsv").write_text("run_id\tconfig\nrun_A\tA/config.yaml\n")
            (root / "TP.tsv").write_text("family_id\tchild_id\tchrom\tpos_1based\tref\talt\n"
                                         "A\tA_child\tchr1\t5\tA\tG\n")
            cmd = [sys.executable, str(CLI), "--run-manifest", "runs.tsv", "--tp", "TP.tsv",
                   "--outdir", "results", "--auto-search"]
            for extra, message in (([], "--heldout-family"), (["--heldout-family", "A"], "tuning"),
                                   (["--profiles", "profiles.yaml"], "not allowed")):
                with self.subTest(extra=extra):
                    result = subprocess.run([*cmd, *extra], cwd=root, text=True, capture_output=True)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(message, result.stderr)
                    self.assertFalse((root / "results/recommended.yaml").exists())
