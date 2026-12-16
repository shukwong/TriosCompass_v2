"""Exercise Snakemake 7 index recovery with two synthetic contigs and no scheduler."""

from base64 import urlsafe_b64encode
import gzip
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


RULES = Path(__file__).resolve().parents[1] / "workflow" / "rules"
TARGET = "output/gatkhc_pb/kid.gatk.g.vcf.gz"
FIRST_ROW = "chr1\t3\t6\t3\t4\n"
FULL_INDEX = FIRST_ROW + "chr2\t3\t16\t3\t4\n"


@unittest.skipUnless(importlib.util.find_spec("snakemake"), "Snakemake is required")
class ScatterIndexRecoveryTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="scatter-index-")
        self.addCleanup(temporary.cleanup)
        self.work = Path(temporary.name)
        (self.work / "ref.fa").write_text(">chr1\nAAA\n>chr2\nAAA\n")
        self.index = self.work / "ref.fa.fai"
        self.index.write_text(FIRST_ROW)
        # A previous discovery can leave a complete-looking copy, too.
        self.checkpoint = self.work / "output/small_variant_intervals/reference.fai"
        self.checkpoint.parent.mkdir(parents=True)
        self.checkpoint.write_text(FIRST_ROW)
        (self.work / "full.fai").write_text(FULL_INDEX)

        # Use the production index, interval and gather rules. Each mock caller
        # emits its BED so the gather reveals missing, duplicate or reordered jobs.
        (self.work / "Snakefile").write_text(f"""
config.update(fastq_input=dict(enable=False), small_variants=dict(scatter_by_chromosome=True))
TC_CONTAINER_ONLY = True
tc_container = lambda name, *args: config.get("samtools_image") if name == "samtools" else None
caller_backend = lambda name: "cpu" if name == "gatk_hc" else "parabricks"
calling_contigs = []
chromosome_coverage_gate = []
output_dir = "output"
genome = "ref.fa"
genome_fai = "ref.fa.fai"
genome_dict = "ref.dict"
include: "{RULES}/ref.smk"
include: "{RULES}/small_variant_scatter.smk"

rule gatkhc_cpu_chrom:
    input: bed=scatter_bed, fai=genome_fai
    output: "output/gatkhc_cpu_chrom/{{chrom}}/{{subj}}.g.vcf.gz"
    shell: '''
        echo {{wildcards.chrom}} >> calls
        if [[ {{wildcards.chrom:q}} == chr2 && -e fail-chr2 ]]; then
            gzip -c /dev/null > {{output:q}}
            exit 1
        fi
        gzip -c {{input.bed:q}} > {{output:q}}
    '''
""")
        programs = {
            "samtools": 'test "$1" = faidx && echo faidx >> calls && cp full.fai "$2.fai"',
            "bcftools": 'test "$1" = concat && echo gather >> calls && cat "${@:5}" > "$4"',
            "tabix": 'echo tabix >> calls && touch "${!#}.tbi"',
        }
        for name, body in programs.items():
            path = self.work / name
            path.write_text("#!/bin/bash\nset -eu\n" + body + "\n")
            path.chmod(0o700)

    def incomplete_marker(self, path):
        return self.work / ".snakemake/incomplete" / urlsafe_b64encode(path.encode()).decode()

    def mark_incomplete(self):
        # Model a killed faidx job using Snakemake 7's retained output marker.
        marker = self.incomplete_marker(self.index.name)
        marker.parent.mkdir(parents=True)
        marker.write_text('{"external_jobid": null}')

    def run_workflow(self, *args, target=TARGET, workers=False, expected_exit=0):
        calls = self.work / "calls"
        calls.write_text("")
        env = dict(os.environ, XDG_CACHE_HOME=str(self.work / "cache"), TMPDIR=str(self.work))
        env["PATH"] = os.pathsep.join([str(self.work), str(Path(sys.executable).parent), env["PATH"]])
        command = [sys.executable, "-m", "snakemake", target, "--cores", "1", "--scheduler", "greedy",
                   "--rerun-incomplete", "--keep-incomplete", "--latency-wait", "1"]
        if workers:
            command.extend(["--cluster-sync", "/bin/bash", "--jobs", "1"])
        result = subprocess.run([*command, *args], cwd=self.work, env=env, capture_output=True,
                                text=True, timeout=180)
        self.assertEqual(result.returncode, expected_exit, result.stdout + result.stderr)
        return calls.read_text().splitlines()

    def check_recovery(self, *args, workers=False):
        calls = self.run_workflow(*args, workers=workers)
        self.assertEqual(self.index.read_text(), FULL_INDEX)
        self.assertCountEqual(calls, ["faidx", "chr1", "chr2", "gather", "tabix"])
        with gzip.open(self.work / TARGET, "rt") as gathered:
            self.assertEqual(gathered.read(), "chr1\t0\t3\nchr2\t0\t3\n")

    def test_incomplete_index_does_not_drop_a_chromosome_locally(self):
        self.mark_incomplete()
        self.check_recovery()

    def test_incomplete_index_is_rebuilt_before_dispatch_to_workers(self):
        self.mark_incomplete()
        self.check_recovery(workers=True)

    def test_empty_incomplete_index_is_not_parsed(self):
        self.index.write_text("")
        self.mark_incomplete()
        self.check_recovery()

    def test_old_checkpoint_cannot_replace_a_missing_index(self):
        self.index.unlink()
        self.check_recovery()

    def test_forced_rule_rebuilds_index_before_dispatch_to_workers(self):
        self.check_recovery("--forcerun", "genome_faidx", workers=True)

    def test_forced_file_rebuilds_index_before_local_gather(self):
        self.check_recovery("--forcerun", self.index.name)

    def test_symlink_older_than_reference_rebuilds_before_local_gather(self):
        # Snakemake 7 checks an output link's own mtime. stat() follows the link
        # and sees a newer target, even when faidx is about to replace the link.
        published = self.work / "published.fai"
        self.index.rename(published)
        self.index.symlink_to(published.name)
        os.utime(self.index, (100, 100), follow_symlinks=False)
        os.utime(self.work / "ref.fa", (200, 200))
        os.utime(published, (300, 300))
        self.check_recovery()

    def test_changed_index_container_rebuilds_before_dispatch_to_workers(self):
        # Record real provenance without running a container. Changing just the
        # declared image then schedules faidx despite the current index mtime.
        self.index.unlink()
        calls = self.run_workflow("--config", "samtools_image=docker://samtools:a", target="genome_faidx")
        self.assertEqual(calls, ["faidx"])
        self.assertEqual(self.index.read_text(), FULL_INDEX)
        self.index.write_text(FIRST_ROW)
        self.check_recovery("--config", "samtools_image=docker://samtools:b", workers=True)

    def test_ordinary_resume_reuses_recovered_index_and_gather(self):
        self.mark_incomplete()
        self.check_recovery()
        self.assertEqual(self.run_workflow(), [])

    def use_prebuilt_index(self):
        self.index.write_text(FULL_INDEX)
        self.checkpoint.unlink()

    def test_resume_reruns_failed_chromosome_before_gather(self):
        self.use_prebuilt_index()
        # Fail after writing readable gzip data. Only Snakemake's incomplete
        # marker distinguishes this shard from a successful, empty call.
        failure = self.work / "fail-chr2"
        failure.touch()
        self.assertCountEqual(self.run_workflow("--keep-going", expected_exit=1), ["chr1", "chr2"])
        shard = "output/gatkhc_cpu_chrom/chr2/kid.g.vcf.gz"
        marker = self.incomplete_marker(shard)
        self.assertTrue(marker.is_file())
        with gzip.open(self.work / shard, "rt") as partial:
            self.assertEqual(partial.read(), "")
        self.assertFalse((self.work / TARGET).exists())

        failure.unlink()
        self.assertEqual(self.run_workflow(), ["chr2", "gather", "tabix"])
        self.assertFalse(marker.exists())
        with gzip.open(self.work / TARGET, "rt") as gathered:
            self.assertEqual(gathered.read(), "chr1\t0\t3\nchr2\t0\t3\n")
        self.assertEqual(self.run_workflow(), [])

    def test_until_chromosome_caller_runs_both_shards_without_gather(self):
        self.use_prebuilt_index()
        calls = self.run_workflow("--until", "gatkhc_cpu_chrom")
        self.assertCountEqual(calls, ["chr1", "chr2"])
        self.assertFalse((self.work / TARGET).exists())

    def test_omit_from_chromosome_caller_stops_after_intervals(self):
        self.use_prebuilt_index()
        self.assertEqual(self.run_workflow("--omit-from", "gatkhc_cpu_chrom"), [])
        beds = [bed.stem for bed in self.checkpoint.parent.glob("*.bed")]
        self.assertCountEqual(beds, ["chr1", "chr2"])
        self.assertFalse((self.work / TARGET).exists())

    def test_until_caller_with_missing_index_builds_both_shards(self):
        self.index.unlink()
        calls = self.run_workflow("--until", "gatkhc_cpu_chrom")
        self.assertCountEqual(calls, ["faidx", "chr1", "chr2"])
        self.assertFalse((self.work / TARGET).exists())

    def test_omit_caller_with_incomplete_index_uses_all_reference_headers(self):
        self.mark_incomplete()
        self.assertEqual(self.run_workflow("--omit-from", "gatkhc_cpu_chrom"), ["faidx"])
        beds = [bed.stem for bed in self.checkpoint.parent.glob("*.bed")]
        self.assertCountEqual(beds, ["chr1", "chr2"])
        self.assertFalse((self.work / TARGET).exists())

    def test_failed_overwrite_is_retried_even_if_rebuilt_index_has_same_checksum(self):
        self.use_prebuilt_index()
        self.run_workflow()
        shard = "output/gatkhc_cpu_chrom/chr2/kid.g.vcf.gz"
        # A failed overwrite can leave both a new incomplete marker and the
        # old successful job's input checksums. Rebuilding the identical FAI
        # alone does not invalidate those checksums.
        failure = self.work / "fail-chr2"
        failure.touch()
        self.assertEqual(self.run_workflow("--forcerun", shard, expected_exit=1), ["chr2"])
        self.assertTrue(self.incomplete_marker(shard).exists())
        failure.unlink()

        calls = self.run_workflow("--forcerun", "genome_faidx")
        # Forcing the index can also invalidate the successful sibling.
        self.assertEqual(calls[0], "faidx")
        self.assertEqual(calls.count("chr2"), 1)
        self.assertEqual(calls[-2:], ["gather", "tabix"])
        self.assertFalse(self.incomplete_marker(shard).exists())
        with gzip.open(self.work / TARGET, "rt") as gathered:
            self.assertEqual(gathered.read(), "chr1\t0\t3\nchr2\t0\t3\n")
