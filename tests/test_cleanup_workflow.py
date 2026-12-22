"""Run the real cleanup hook with a tiny local DAG and synthetic files only."""
import gzip
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


HOOK = Path(__file__).resolve().parents[1] / "workflow/rules/cleanup.smk"
PLAIN = "output/deepvariant_pb/C.deepvariant.g.vcf"
VCF = (b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
       b"chr1\t42\t.\tA\tC\t.\tPASS\t.\n")


@unittest.skipUnless(importlib.util.find_spec("snakemake"), "Snakemake is required")
class CleanupWorkflowTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.plain = self.root / PLAIN
        self.summary = self.root / "output/dnm_vcf_summary/DNM_summary.txt"
        self.summary.parent.mkdir(parents=True)
        self.summary.write_text("TrioID\tDNM_Cnt\nF\t1\n")
        self.final = self.root / "output/dnm_vcf/F.dnm.vcf.gz"
        self.final.parent.mkdir()
        self.final.write_bytes(gzip.compress(VCF))
        Path(str(self.final) + ".tbi").write_bytes(b"index")
        (self.root / "source.vcf").write_bytes(VCF)
        (self.root / "source.gz").write_bytes(gzip.compress(VCF))
        (self.root / "Snakefile").write_text(f"""
configfile: "config.yaml"
output_dir = "output"
include: {str(HOOK)!r}

rule all:
    default_target: True
    input: "output/dnm_vcf_summary/DNM_summary.txt", "{PLAIN}.gz", "output/report"

rule deepvariant_pb:
    output: gvcf="{PLAIN}", gz="{PLAIN}.gz", tbi="{PLAIN}.gz.tbi"
    shell: "cp source.vcf {{output.gvcf:q}} && cp source.gz {{output.gz:q}} && echo index > {{output.tbi:q}}"

rule report:
    input: "{PLAIN}.gz"
    output: "output/report"
    shell: "test ! -f fail && echo ok > {{output:q}}"
""")

    def workflow(self, *args, config="keep_intermediates: false", success=True):
        (self.root / "config.yaml").write_text(config + "\n")
        env = dict(os.environ, TMPDIR=str(self.root), XDG_CACHE_HOME=str(self.root / "cache"))
        env.pop("SNAKEMAKE_PROFILE", None)
        result = subprocess.run([sys.executable, "-m", "snakemake", "--cores", "1", *args],
                                cwd=self.root, env=env, text=True, capture_output=True, timeout=60)
        log = result.stdout + result.stderr
        self.assertEqual(result.returncode == 0, success, log)
        return log

    def test_default_full_run_only_removes_its_own_copy(self):
        other = self.plain.with_name("other.deepvariant.g.vcf")
        other.parent.mkdir()
        other.write_bytes(VCF)
        Path(str(other) + ".gz").write_bytes(gzip.compress(VCF))
        Path(str(other) + ".gz.tbi").write_bytes(b"index")
        log = self.workflow()
        self.assertFalse(self.plain.exists(), log)
        self.assertEqual(other.read_bytes(), VCF)
        self.assertEqual(gzip.decompress(Path(str(self.plain) + ".gz").read_bytes()), VCF)
        self.assertTrue(Path(str(self.plain) + ".gz.tbi").is_file())
        self.assertEqual(gzip.decompress(self.final.read_bytes()), VCF)
        self.assertTrue(self.summary.is_file())

        rerun = self.workflow("all")
        self.assertIn("Nothing to be done", rerun)
        self.assertFalse(self.plain.exists())

    def test_automatic_rufus_cleanup_only_uses_current_log(self):
        rufus = self.root / "output/rufus"
        published = rufus / "F.rufus.vcf"
        log = self.root / "output/logs/rufus/F.log"
        log.parent.mkdir(parents=True)
        for attempt in ("older", "current"):
            work = rufus / "work/F" / ("attempt-" + attempt)
            work.mkdir(parents=True)
            raw = work / "child.bam.generator.V2.overlap.hashcount.fastq.bam.FINAL.vcf.gz"
            raw.write_bytes(gzip.compress(VCF))
            (work / "run.json").write_text(json.dumps(dict(
                family="F", status="complete", work_dir=str(work), output=str(published),
                raw_final_vcf=str(raw), finished_utc="2026-01-01T00:00:00+00:00",
                counts={"total_records": 1})))
            (work / "child.bam.generator.Jhash").write_bytes(b"database")
        (rufus / "rufus_summary.tsv").write_text("Family\tTotalRecords\nF\t1\n")
        log.write_text(f"RUFUS work directory: {work}\n")
        snake = self.root / "Snakefile"
        snake.write_text(snake.read_text().replace(
            'input: "output/dnm_vcf_summary', 'input: "output/rufus/F.rufus.vcf", "output/dnm_vcf_summary'
        ) + """
rule run_rufus:
    output: "output/rufus/F.rufus.vcf"
    shell: "cp source.vcf {output:q}"
""")
        result = self.workflow("all")
        self.assertFalse((work / "child.bam.generator.Jhash").exists(), result)
        self.assertTrue((work.parent / "attempt-older/child.bam.generator.Jhash").exists())
        self.assertEqual(published.read_bytes(), VCF)
        self.assertEqual(gzip.decompress(raw.read_bytes()), VCF)
        self.assertTrue((work / "run.json").exists())

    def test_other_locks_block_automatic_deletion(self):
        lock = self.root / ".snakemake/locks/123.input.lock"
        lock.parent.mkdir(parents=True)
        lock.write_text("separate-study-file\n")
        log = self.workflow("all")
        self.assertIn("Deletion blocked", log)
        self.assertTrue(lock.is_file())
        self.assertEqual(self.plain.read_bytes(), VCF)

    def test_bad_copy_preserves_successful_results(self):
        (self.root / "source.gz").write_bytes(gzip.compress(b"different"))
        result = self.workflow("all")
        self.assertIn("Automatic cleanup stopped", result)
        self.assertTrue((self.root / "output/report").is_file())
        self.assertEqual(self.plain.read_bytes(), VCF)

    def test_explicit_all_after_partial_target(self):
        self.workflow("deepvariant_pb")
        self.assertEqual(self.plain.read_bytes(), VCF)
        self.assertFalse((self.root / "output/report").exists())
        log = self.workflow("all")
        self.assertFalse(self.plain.exists(), log)

    def test_keep_and_nonexecuting_modes(self):
        self.workflow("all", config="keep_intermediates: true")
        self.assertEqual(self.plain.read_bytes(), VCF)
        for args in (("all",), ("--dry-run", "--forceall", "all"),
                     ("--touch", "--forceall", "all"), ("--notemp", "--forceall", "all"),
                     ("--forceall", "all", PLAIN)):
            with self.subTest(args=args):
                self.workflow(*args)
                self.assertEqual(self.plain.read_bytes(), VCF)

    def test_failed_full_run_keeps_finished_caller(self):
        (self.root / "fail").touch()
        log = self.workflow("all", success=False)
        self.assertIn("report", log)
        self.assertEqual(self.plain.read_bytes(), VCF)

    def test_quoted_boolean_rejected_before_execution(self):
        log = self.workflow("all", config='keep_intermediates: "false"', success=False)
        self.assertIn("keep_intermediates", log)
        self.assertFalse(self.plain.exists())


if __name__ == "__main__":
    unittest.main()
