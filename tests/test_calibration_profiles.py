import csv
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from calibration_evidence import extract_family
from calibration_profiles import compare_profiles, replay_family, resolve_profiles, _cutoff_changes, _records


CALLER = dict(min_00_gq=20, min_01_gq=20, min_PL=20, min_dp=20, max_dp=100)
BASE = dict(AB=0.25, max_err=0.02, dv=CALLER, hc=CALLER, interval="callable.bed")


class ProfileTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def test_partial_overrides_validate_and_do_not_mutate(self):
        profiles = resolve_profiles(BASE, {"new": {"dv": {"min_dp": 15}}})
        self.assertEqual(profiles["new"]["hc"]["min_dp"], 20)
        self.assertEqual(profiles["baseline"]["dv"]["min_dp"], 20)
        for invalid in ({"dv": {"min_gq": 3}}, {"interval": "other"}, {"AB": float("nan")}, {"hc": {"max_dp": 8}}):
            with self.assertRaises(ValueError):
                resolve_profiles(BASE, {"new": invalid})
        with self.assertRaises(ValueError):
            resolve_profiles(BASE, {"baseline": {}})

    def test_incomplete_original_run_settings_name_missing_cutoffs(self):
        with self.assertRaisesRegex(ValueError, "complete call_dnm settings.*AB, dv, hc, max_err"):
            resolve_profiles({"interval": "callable.bed"}, {})

    def test_child_strand_profile_overrides(self):
        hc = {"child_strand_bias": {"min_alt_per_strand": 2, "max_sor": 6}}
        profiles = resolve_profiles(BASE, {"gated": {"hc": hc}, "annotate": {"hc": {"child_strand_bias": {}}}})
        self.assertEqual(_cutoff_changes(profiles["gated"], profiles["baseline"]), 2)
        self.assertEqual(_cutoff_changes(profiles["annotate"], profiles["baseline"]), 0)
        for change in ({"dv": hc}, {"hc": {"child_strand_bias": None}},
                       {"hc": {"child_strand_bias": {"min_alt_per_strand": 0.5}}}):
            with self.assertRaises(ValueError):
                resolve_profiles(BASE, {"invalid": change})

    def compare(self, holdout=True, mismatch=False, min_class=1):
        profiles = resolve_profiles(BASE, {"more": {"AB": 0.30}, "other": {"AB": 0.32}})
        rows, replays, archives = [], {}, {}
        pool = {"baseline": [1, 2, 3], "more": [1, 3], "other": [1, 2, 3]}
        for family in ("A", "B"):
            replays[family] = {}
            for name, positions in pool.items():
                if family == "B" and name == "other":
                    positions = [1]
                path = self.root / f"{family}-{name}.vcf"
                path.write_text("".join(f"chr1\t{p}\t.\tA\tG\t.\tPASS\t.\n" for p in positions))
                replays[family][name] = dict.fromkeys(("dv", "hc", "consensus"), path)
            archives[family] = replays[family]["baseline"].copy()
            for pos, label in enumerate(["TP", "FP", "uncertain", "conflict"], 1):
                rows.append(dict(family_id=family, child_id=family+"C", chrom="chr1", pos_1based=pos,
                                 ref="A", alt="G", label=label))
        if mismatch:
            archives["A"]["hc"] = replays["A"]["more"]["hc"]
        out = self.root / "compare"
        result = compare_profiles(rows, profiles, replays, archives, output_dir=out,
                                  heldout_families=["B"] if holdout else [], full_pool=True,
                                  min_labels_per_class=min_class)
        return out, result

    def test_selection_is_family_heldout_and_excludes_uncertain(self):
        out, result = self.compare()
        self.assertEqual(result["recommended_profile"], "more")
        self.assertTrue((out / "recommended.yaml").is_file())
        with (out / "profile_summary.tsv").open() as stream:
            stats = list(csv.DictReader(stream, delimiter="\t"))
        self.assertFalse(any(r["profile"] == "other" and r["split"] == "heldout" for r in stats))
        row = next(r for r in stats if r["profile"] == "more" and r["split"] == "heldout" and r["variant_type"] == "all")
        self.assertEqual([row[k] for k in ("TP", "FP", "TP_retained", "FP_retained", "excluded_reviews")], ["1", "1", "1", "0", "2"])
        for setup in (dict(holdout=False), dict(min_class=5)):
            out, result = self.compare(**setup)
            self.assertIsNone(result["recommended_profile"])
            self.assertFalse((out / "recommended.yaml").exists())

    def test_baseline_disagreement_prevents_recommendation(self):
        with self.assertRaisesRegex(ValueError, "differs"):
            self.compare(mismatch=True)
        with (self.root / "compare/baseline_disagreements.tsv").open() as stream:
            diff = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual([(r["family_id"], r["stage"], r["pos_1based"]) for r in diff], [("A", "hc", "2")])

    def test_manifest_keeps_run_decisions_and_holds_out_all_family_replicates(self):
        profiles = resolve_profiles(BASE, {"more": {"AB": 0.35}})
        rows, replays, archives, baselines = [], {}, {}, {}
        for i, (run, family) in enumerate((("a", "F"), ("b", "F"), ("c", "H"), ("d", "H"))):
            unit = (run, family)
            baselines[unit] = dict(profiles["baseline"], AB=0.25 + i * 0.01)
            replays[unit] = {}
            # Technical replicate b misses the reviewed TP at baseline.
            for name, positions in (("baseline", [2] if run == "b" else [1, 2]), ("more", [1])):
                vcf = self.root / f"{run}-{name}.vcf"
                vcf.write_text("".join(f"chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\n" for pos in positions))
                replays[unit][name] = dict.fromkeys(("dv", "hc", "consensus"), vcf)
            archives[unit] = replays[unit]["baseline"].copy()
            for pos, label in enumerate(("TP", "FP"), 1):
                rows.append(dict(run_id=run, family_id=family, child_id=family+"C", chrom="chr1",
                                 pos_1based=pos, ref="A", alt="G", label=label))
        out = self.root / "pooled"
        kwargs = dict(output_dir=out, heldout_families=["H"], baselines=baselines)
        report = compare_profiles(rows, profiles, replays, archives, min_labels_per_class=2, **kwargs)
        self.assertEqual(report["status"], "insufficient_labels_for_validation")
        self.assertEqual(report["baselines_by_run"], {run: value for (run, family), value in baselines.items()})
        with (out / "profile_summary.tsv").open() as stream:
            summary = list(csv.DictReader(stream, delimiter="\t"))
        base = next(r for r in summary if (r["split"], r["profile"], r["variant_type"]) == ("tuning", "baseline", "all"))
        self.assertEqual([base[k] for k in ("TP", "TP_retained", "unique_TP", "FP", "unique_FP")], ["2", "1", "1", "2", "1"])
        with (out / "decisions.tsv").open() as stream:
            decisions = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual({r["run_id"] for r in decisions if r["split"] == "heldout"}, {"c", "d"})
        self.assertEqual([(r["run_id"], r["pos_1based"]) for r in decisions if r["change"] == "gained"], [("b", "1")])
        for filename in ("baseline_audit.tsv", "reviewed_evidence.tsv", "workload.tsv"):
            with (out / filename).open() as stream:
                self.assertEqual({r["run_id"] for r in csv.DictReader(stream, delimiter="\t")}, set("abcd"))
        report = compare_profiles(rows, profiles, replays, archives, min_labels_per_class=1, **kwargs)
        self.assertEqual(report["recommended_profile"], "more")
        rows[2]["label"] = "FP"  # run b conflicts with run a for the same biological allele
        with self.assertRaisesRegex(ValueError, "Conflicting TP and FP"):
            compare_profiles(rows, profiles, replays, archives, min_labels_per_class=1, **kwargs)

    @unittest.skipUnless(shutil.which("slivar") and shutil.which("bcftools"), "integration requires slivar and bcftools")
    def test_production_replay_boundaries_pl_rescue_male_x_and_callable_bed(self):
        p = self.root
        (p / "family.ped").write_text("F\tC\tD\tM\t1\t2\nF\tD\t0\t0\t1\t1\nF\tM\t0\t0\t2\t1\n")
        (p / "callable.bed").write_text("chr1\t0\t5\nchrX\t0\t1\nX\t0\t1\n")
        (p / "review.bed").write_text("chr1\t0\t7\nchrX\t0\t1\nX\t0\t1\n")
        header = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=100>", "##contig=<ID=chrX,length=100>",
                  "##contig=<ID=X,length=100>", '##FILTER=<ID=Low,Description="Diagnostic input filter">']
        for name, size, typ in (("GT", "1", "String"), ("GQ", "1", "Integer"), ("AD", "R", "Integer"), ("PL", "G", "Integer")):
            header.append(f'##FORMAT=<ID={name},Number={size},Type={typ},Description="{name}">')
        header.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tD\tM\tC")
        parent = "0/0:20,0:40:0,50,60"
        kid = "0/1:10,10:4:40,0,60"  # PL rescues low GQ.
        variants = [
            ("chr1", 1, parent, parent, kid),
            ("chr1", 2, parent, parent, "0/1:15,5:60:30,0,60"),
            ("chr1", 3, "0/0:49,1:40:0,50,60", parent, kid),
            ("chr1", 4, parent, parent, "0/1:50,50:60:30,0,60"),
            ("chr1", 5, parent, parent, "0/1:10,10:19:19,0,19"),
            ("chr1", 6, parent, parent, kid),
            # Both X naming conventions need the male genotype and half-depth gates.
            ("chrX", 1, "0/0:10,0:40:0,50,60", parent, "1/1:0,10:4:40,40,0"),
            ("X", 1, "0/0:10,0:40:0,50,60", parent, "1/1:0,10:4:40,40,0")]
        records = [f"{chrom}\t{pos}\t.\tA\tG\t50\tLow\t.\tGT:AD:GQ:PL\t{d}\t{m}\t{c}"
                   for chrom, pos, d, m, c in variants]
        source = p / "original.vcf.gz"
        with (p / "input.vcf").open("w") as stream:
            stream.write("\n".join(header + records) + "\n")
        subprocess.run(["bcftools", "view", "-Oz", "-o", str(source), str(p / "input.vcf")], check=True)
        subprocess.run(["bcftools", "index", "-t", str(source)], check=True)
        result = replay_family(BASE, dv_vcf=source, hc_vcf=source, ped=p/"family.ped", interval=p/"callable.bed",
                               workdir=p/"replay", regions=p/"review.bed")
        self.assertEqual([(k[0], k[1]) for k, _ in _records(result["consensus"])],
                         [("chr1", 1), ("chrX", 1), ("X", 1)])
        for pos, reason in ((2, "child_allele_balance"), (3, "father_alternate_fraction"),
                            (4, "child_depth"), (5, "child_genotype_quality")):
            self.assertIn(reason, result["dv_reasons"][("chr1", pos, "A", "G")])

        # Only the child has strand counts and only chr1:1 has recoverable evidence.
        # Its matching SOR equals the configured limit (VCF Float round trip).
        ref = p / "ref.fa"
        ref.write_text("".join(f">{chrom}\n{'A' * 100}\n" for chrom in ("chr1", "chrX", "X")))
        Path(str(ref) + ".fai").write_text("chr1\t100\t6\t100\t101\nchrX\t100\t113\t100\t101\n"
                                           "X\t100\t217\t100\t101\n")
        gvcf = p / "C.g.vcf.gz"
        child_header = header[:-1] + ['##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Strand counts">',
                                     header[-1].replace("D\tM\tC", "C")]
        (p / "C.g.vcf").write_text("\n".join(child_header) +
                                   "\nchr1\t1\t.\tA\tG,<NON_REF>\t50\tPASS\t.\tGT:SB\t0/1:5,5,5,5\n")
        subprocess.run(["bcftools", "view", "-Oz", "-o", gvcf, p / "C.g.vcf"], check=True)
        subprocess.run(["bcftools", "index", "-t", gvcf], check=True)
        reviews = [dict(family_id="F", child_id="C", chrom=chrom, pos_1based=1, ref="A", alt="G", label="TP")
                   for chrom in ("chr1", "chrX")]
        evidence = extract_family(reviews, p / "family.ped", ref, source, source, source, p / "evidence",
                                  child_gvcf=gvcf)
        self.assertEqual(evidence[0]["hc_child_SB"], "5,5,5,5")
        self.assertEqual(evidence[0]["hc_child_FS"], 0)
        self.assertEqual(evidence[0]["hc_child_ALT_STRAND_MIN"], 5)
        self.assertEqual(evidence[1]["hc_child_SOR"], ".")
        profile = resolve_profiles(BASE, {"strand": {"hc": {"child_strand_bias": {
            "max_sor": evidence[0]["hc_child_SOR"], "min_alt_per_strand": 5}}}})["strand"]
        gated = replay_family(profile, dv_vcf=source, hc_vcf=source, ped=p/"family.ped", interval=p/"callable.bed",
                              workdir=p/"gated", regions=p/"review.bed", child_gvcf=gvcf, child="C", reference=ref)
        self.assertEqual([(k[0], k[1]) for k, _ in _records(gated["consensus"])], [("chr1", 1)])
        self.assertIn("child_strand_bias", gated["hc_reasons"][("chrX", 1, "A", "G")])
        self.assertEqual(len(list(_records(gated["dv"]))), 3)

        # A review list supplied by another caller can have no sites in either
        # pre-slivar input. The empty consensus still carries the merged samples.
        (p / "external.bed").write_text("chr1\t20\t21\n")
        result = replay_family(BASE, dv_vcf=source, hc_vcf=source, ped=p/"family.ped", interval=p/"callable.bed",
                               workdir=p/"external", regions=p/"external.bed")
        self.assertEqual(list(_records(result["consensus"])), [])
        samples = subprocess.check_output(["bcftools", "query", "-l", str(result["consensus"])], text=True)
        self.assertEqual(samples.splitlines(), ["D", "M", "C", "2:D", "2:M", "2:C"])



if __name__ == "__main__":
    unittest.main()
