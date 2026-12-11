"""Exercise pooled calibration through its public CLI and real VCF filtering tools."""
import csv
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


CLI = Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "calibrate_small_variants.py"
TOOLS = (shutil.which("bcftools") and shutil.which("slivar") and
         importlib.util.find_spec("pysam") and importlib.util.find_spec("yaml"))


def write_vcf(path, family, calls):
    path.parent.mkdir(parents=True, exist_ok=True)
    header = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=60>"]
    for name, count, kind in (("GT", 1, "String"), ("AD", "R", "Integer"), ("GQ", 1, "Integer"),
                              ("DP", 1, "Integer"), ("PL", "G", "Integer")):
        header.append(f'##FORMAT=<ID={name},Number={count},Type={kind},Description="{name}">')
    header.append(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{family}_dad\t{family}_mom\t{family}_child")
    parent = "0/0:30,0:99:30:0,80,90"
    lines = list(header)
    for pos, ad_ref, ad_alt in calls:
        child = f"0/1:{ad_ref},{ad_alt}:99:{ad_ref + ad_alt}:80,0,90"
        lines.append(f"chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:AD:GQ:DP:PL\t{parent}\t{parent}\t{child}")
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(path), "-"], input="\n".join(lines) + "\n",
                   text=True, check=True, capture_output=True)
    subprocess.run(["bcftools", "index", "-t", str(path)], check=True, capture_output=True)


def make_run(root, family, ab, inputs, expected):
    ped = root / "ped" / f"{family}.ped"
    ped.parent.mkdir(parents=True)
    ped.write_text(f"{family}\t{family}_child\t{family}_dad\t{family}_mom\t1\t2\n"
                   f"{family}\t{family}_dad\t0\t0\t1\t1\n"
                   f"{family}\t{family}_mom\t0\t0\t2\t1\n")
    for template in ("glnexus/{f}.dv_combined.vcf.gz", "gatk_cgp/{f}.cgp_norm.vcf.gz",
                     "gatk_genotype_gvcf_pb/{f}.genotype_gvcf.g.vcf.gz"):
        write_vcf(root / "calls" / template.format(f=family), family, inputs)
    for template in ("slivar/DV_{f}.dnm.vcf.gz", "slivar/GATK_{f}.dnm.vcf.gz", "GATK_DV/D_and_G.{f}.dnm.vcf.gz"):
        write_vcf(root / "calls" / template.format(f=family), family, expected)
    caller = dict(min_00_gq=20, min_01_gq=20, min_dp=10, max_dp=100, min_PL=20)
    return dict(ped_dir="ped", output_dir="calls", ref=dict(sequence="../ref.fa", build="toy"),
                call_dnm=dict(interval="callable.bed", AB=ab, max_err=0.02, dv=caller, hc=caller))


def call_external_tp(root, reference, family):
    """Call a trio SNP from synthetic reads independently of the archived DV/HC records."""
    import pysam

    samples = [f"{family}_dad", f"{family}_mom", f"{family}_child"]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 60}],
              "RG": [{"ID": sample, "SM": sample} for sample in samples]}
    bam = root / "third_caller_reads.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for sample in samples:
            for i in range(40):
                read = pysam.AlignedSegment(out.header)
                read.query_name = f"{sample}_{i}"
                base = "G" if sample == samples[-1] and i % 2 else "A"
                read.query_sequence = "AA" + base + "A" * 37
                read.query_qualities = pysam.qualitystring_to_array("I" * 40)
                read.reference_id = 0
                read.reference_start = 0
                read.mapping_quality = 60
                read.cigarstring = "40M"
                read.set_tag("RG", sample)
                out.write(read)
    pysam.index(str(bam))
    likelihoods = root / "third_caller_pileup.bcf"
    vcf = root / "third_caller.vcf.gz"
    subprocess.run(["bcftools", "mpileup", "-B", "-f", str(reference), "-a", "FORMAT/AD,FORMAT/DP",
                    "-Ob", "-o", str(likelihoods), str(bam)], check=True, capture_output=True)
    subprocess.run(["bcftools", "call", "-m", "-v", "-Oz", "-o", str(vcf), str(likelihoods)],
                   check=True, capture_output=True)
    return vcf


def read_tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


NATIVE_HEADER = "chr\tpos\tref\talt\tIGV_result\tRemark\tSource\n"


class TrioReviewInputTests(unittest.TestCase):
    def test_invalid_igv_result_reports_original_file_and_line(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sheet = root / "trio.tsv"
            sheet.write_text(NATIVE_HEADER + "chr1\t3\tA\tG\tmaybe\tTRUE\tHC\n")
            mapping = root / "trios.tsv"
            mapping.write_text("run_id\tfamily_id\tchild_id\treview_tsv\neast\tA\tA_child\ttrio.tsv\n")
            result = subprocess.run([sys.executable, str(CLI), "--run-manifest", str(root / "runs.tsv"),
                                     "--trio-reviews", str(mapping), "--outdir", str(root / "out")],
                                    text=True, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(f"{sheet}:2", result.stderr)
            self.assertIn("IGV_result", result.stderr)
            self.assertIn("maybe", result.stderr)


@unittest.skipUnless(TOOLS, "requires bcftools, slivar, pysam, and PyYAML")
class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        (self.root / "ref.fa").write_text(">chr1\n" + "A" * 60 + "\n")
        (self.root / "ref.fa.fai").write_text("chr1\t60\t6\t60\t61\n")
        self.alpha = self.root / "run A"
        self.beta = self.root / "run B"
        accepted = [(3, 12, 12), (8, 16, 8)]
        cfg_a = make_run(self.alpha, "A", 0.25, accepted, accepted)
        # Site 20 passes A's AB threshold and fails B's original threshold.
        cfg_b = make_run(self.beta, "B", 0.30, [(20, 16, 6)], [])
        (self.alpha / "callable.bed").write_text("chr1\t0\t60\n")
        (self.beta / "callable.bed").write_text("chr1\t0\t35\n")
        (self.alpha / "config.yaml").write_text(json.dumps(cfg_a))
        self.cfg_b = self.root / "config B.yaml"
        self.cfg_b.write_text(json.dumps(cfg_b))
        self.manifest = self.root / "runs.tsv"
        self.manifest.write_text("run_id\tconfig\tworkdir\neast\trun A/config.yaml\t\nwest\tconfig B.yaml\trun B\n")
        self.profiles = self.root / "profiles.yaml"
        self.profiles.write_text("strict:\n  AB: 0.38\n")
        # This external caller is the only source for B's synthetic reviewed TP.
        # The identical allele exists in A, which makes a cross-run misjoin detectable.
        external = call_external_tp(self.beta, self.root / "ref.fa", "B")
        fmt = "%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%AD]\n"
        call = subprocess.check_output(["bcftools", "query", "-f", fmt, str(external)], text=True).strip().split("\t")
        self.assertEqual(call[:4], ["chr1", "3", "A", "G"])
        self.assertEqual(set(call[4:]), {"B_dad=0/0:40,0", "B_mom=0/0:40,0", "B_child=0/1:20,20"})
        external_key = "\t".join(call[:4])
        self.header = "run_id\tfamily_id\tchild_id\tchrom\tpos_1based\tref\talt\n"
        self.tp = self.beta / "reviewed_TP.tsv"
        self.tp.write_text(self.header + "\tA\tA_child\tchr1\t3\tA\tG\n" + f"west\tB\tB_child\t{external_key}\n")
        self.fp = self.alpha / "reviewed_FP.tsv"
        self.fp.write_text(self.header + "east\tA\tA_child\tchr1\t8\tA\tG\n")
        self.out = self.root / "results"

    def run_cli(self, *extra):
        cmd = [sys.executable, str(CLI), "--run-manifest", str(self.manifest), "--tp", str(self.tp),
               "--fp", str(self.fp), "--profiles", str(self.profiles), "--outdir", str(self.out), *extra]
        return subprocess.run(cmd, cwd=self.root.parent, text=True, capture_output=True)

    def test_pooled_external_only_tp_with_run_specific_baselines(self):
        completed = self.run_cli("--full-pool")
        self.assertEqual(completed.returncode, 0, completed.stderr)
        evidence = read_tsv(self.out / "reviewed_evidence.tsv")
        self.assertEqual(len(evidence), 3)
        by_run = {(r["run_id"], r["family_id"], r["pos_1based"]): r for r in evidence}
        known = by_run["east", "A", "3"]
        self.assertEqual((known["dv_child_AD"], known["hc_child_AD"], known["baseline_consensus"]), ("12,12", "12,12", "1"))
        missing = by_run["west", "B", "3"]
        self.assertEqual([missing[k] for k in ("label", "dv_present", "hc_present", "hc_raw_present", "baseline_consensus")],
                         ["TP", "0", "0", "0", "0"])
        for caller in ("dv", "hc"):
            self.assertEqual(missing[f"baseline_{caller}_reason"], "allele_absent")
            for sample in ("child", "father", "mother"):
                for field in ("GT", "AD", "GQ", "DP", "PL", "AF"):
                    self.assertEqual(missing[f"{caller}_{sample}_{field}"], ".")
        summary = {r["profile"]: r for r in read_tsv(self.out / "profile_summary.tsv") if r["variant_type"] == "all"}
        metrics = ("TP", "TP_retained", "FP", "FP_retained")
        self.assertEqual([summary["baseline"][k] for k in metrics], ["2", "1", "1", "1"])
        self.assertEqual([summary["strict"][k] for k in metrics], ["2", "1", "1", "0"])
        audit = read_tsv(self.out / "baseline_audit.tsv")
        self.assertEqual({(r["run_id"], r["stage"]) for r in audit},
                         {(run, stage) for run in ("east", "west") for stage in ("dv", "hc", "consensus")})
        for row in audit:
            count = "2" if row["run_id"] == "east" else "0"
            self.assertEqual((row["archived_count"], row["replay_count"], row["mismatched_keys"]), (count, count, "0"))
            self.assertEqual(row["archived_sha256"], row["replay_sha256"])
        self.assertFalse((self.out / "recommended.yaml").exists())

    def test_native_trio_sheets_match_canonical_reviews_across_archives(self):
        legacy = self.run_cli()
        self.assertEqual(legacy.returncode, 0, legacy.stderr)
        mapping = self.root / "trios.tsv"
        first = self.alpha / "review.tsv"
        second = self.beta / "review.tsv"
        first.write_text(NATIVE_HEADER + "chr1\t3\tA\tG\t true \tFALSE\tDV\n"
                         "chr1\t8\tA\tG\tfalse\tTRUE\tHC\n")
        second.write_text(NATIVE_HEADER + "chr1\t3\tA\tG\tTRUE\tConfirmed in external caller\texternal\n"
                          "chr1\t20\tA\tG\t\tTRUE\tHC\n")
        mapping.write_text("run_id\tfamily_id\tchild_id\treview_tsv\n"
                           f"east\tA\tA_child\t{first}\nwest\tB\tB_child\trun B/review.tsv\n")
        native = self.root / "native"
        cmd = [sys.executable, str(CLI), "--run-manifest", str(self.manifest), "--trio-reviews", str(mapping),
               "--profiles", str(self.profiles), "--outdir", str(native)]
        result = subprocess.run(cmd, cwd=self.root.parent, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        counts = ("profile", "split", "variant_type", "TP", "TP_retained", "FP", "FP_retained")
        def scores(folder):
            return [tuple(row[k] for k in counts) for row in read_tsv(folder / "profile_summary.tsv")]
        self.assertEqual(scores(native), scores(self.out))
        evidence = {(row["run_id"], row["pos_1based"]): row for row in read_tsv(native / "reviewed_evidence.tsv")}
        self.assertEqual(evidence["west", "20"]["label"], "unreviewed")
        self.assertEqual(evidence["east", "3"]["dv_present"], "1")
        missed = evidence["west", "3"]
        self.assertEqual((missed["label"], missed["dv_present"]), ("TP", "0"))
        source, = json.loads(missed["review_provenance"])
        self.assertEqual((source["Remark"], source["IGV_result"], source["Source"], source["source_row"]),
                         ("Confirmed in external caller", "TRUE", "external", f"{second}:2"))

    def test_missing_run_id_for_ambiguous_family(self):
        # A has calls in both independent runs. The external TP sheet includes an
        # unqualified A row and must fail before reading any observations for it.
        shutil.copyfile(self.alpha / "ped/A.ped", self.beta / "ped/A.ped")
        shutil.copytree(self.alpha / "calls", self.beta / "calls", dirs_exist_ok=True)
        completed = self.run_cli()
        self.assertNotEqual(completed.returncode, 0)
        self.assertRegex(completed.stderr.lower(), r"ambiguous|multiple runs|more than one run")
        self.assertFalse((self.out / "recommended.yaml").exists())

    def test_incompatible_assembly_and_unresolved_candidate_cutoffs(self):
        self.profiles.write_text("partial:\n  dv:\n    min_dp: 15\n")
        candidate = self.run_cli()
        self.assertNotEqual(candidate.returncode, 0)
        self.assertRegex(candidate.stderr.lower(), r"profile|threshold|cutoff")
        self.profiles.write_text("strict:\n  AB: 0.38\n")
        other = json.loads(self.cfg_b.read_text())
        other["ref"]["build"] = "another-build"
        self.cfg_b.write_text(json.dumps(other))
        assembly = self.run_cli()
        self.assertNotEqual(assembly.returncode, 0)
        self.assertRegex(assembly.stderr.lower(), r"assembly|build")
        self.assertFalse((self.out / "recommended.yaml").exists())
