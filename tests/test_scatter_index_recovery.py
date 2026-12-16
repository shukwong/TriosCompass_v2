"""Exercise Snakemake 7 index recovery with two synthetic contigs and no scheduler."""

from base64 import urlsafe_b64encode
import gzip
import importlib.util
import os
from pathlib import Path
import shutil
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
calling_contigs = config.get("calling_contigs", [])
chromosome_coverage_gate = []
output_dir = "output"
genome = "ref.fa"
genome_fai = "ref.fa.fai"
genome_dict = "ref.dict"
include: "{RULES}/ref.smk"
include: "{RULES}/small_variant_scatter.smk"

rule gatkhc_cpu_chrom:
    input: bed=scatter_bed, fai=genome_fai, ref=genome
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

    def check_checkpoint_omitted(self, boundary):
        self.use_prebuilt_index()
        for prebuilt in (True, False):
            with self.subTest(prebuilt=prebuilt):
                if not prebuilt:
                    self.index.unlink()
                calls = self.run_workflow("--omit-from", boundary)
                self.assertEqual(calls, [] if prebuilt else ["faidx"])
                self.assertEqual(self.index.read_text(), FULL_INDEX)
                self.assertFalse(self.checkpoint.exists())
                self.assertFalse(list(self.checkpoint.parent.glob("*.bed")))
                self.assertFalse((self.work / TARGET).exists())

    def test_omit_from_checkpoint_rule_stops_after_reference_index(self):
        self.check_checkpoint_omitted("small_variant_scatter_index")

    def test_omit_from_checkpoint_file_stops_after_reference_index(self):
        self.check_checkpoint_omitted(str(self.checkpoint.relative_to(self.work)))

    def prepare_detached_gather(self):
        self.use_prebuilt_index()
        for chrom in ("chr1", "chr2"):
            row = f"{chrom}\t0\t3\n"
            (self.checkpoint.parent / f"{chrom}.bed").write_text(row)
            shard = self.work / "output/gatkhc_cpu_chrom" / chrom / "kid.g.vcf.gz"
            shard.parent.mkdir(parents=True)
            with gzip.open(shard, "wt") as out:
                out.write(row)
        (self.work / "ref.fa").unlink()

    def test_gather_existing_shards_without_source_fasta(self):
        self.prepare_detached_gather()
        self.assertEqual(self.run_workflow(), ["gather", "tabix"])
        with gzip.open(self.work / TARGET, "rt") as gathered:
            self.assertEqual(gathered.read(), "chr1\t0\t3\nchr2\t0\t3\n")

    def test_gather_without_source_fasta_rejects_incomplete_index(self):
        self.prepare_detached_gather()
        self.mark_incomplete()
        self.assertEqual(self.run_workflow(expected_exit=1), [])
        self.assertFalse((self.work / TARGET).exists())

    def test_gather_without_source_fasta_rejects_incomplete_shard(self):
        self.prepare_detached_gather()
        marker = self.incomplete_marker("output/gatkhc_cpu_chrom/chr2/kid.g.vcf.gz")
        marker.parent.mkdir(parents=True)
        marker.write_text('{"external_jobid": null}')
        self.assertEqual(self.run_workflow(expected_exit=1), [])
        self.assertTrue(marker.exists())
        self.assertFalse((self.work / TARGET).exists())

    def test_gather_without_source_fasta_rejects_forced_index_rebuild(self):
        self.prepare_detached_gather()
        self.assertEqual(self.run_workflow("--forcerun", "genome_faidx", expected_exit=1), [])
        self.assertFalse((self.work / TARGET).exists())

    @unittest.skipUnless(shutil.which("samtools"), "samtools is required")
    def test_incomplete_index_recovery_skips_empty_fasta_record(self):
        # Use real faidx so the early plan must agree with its rebuilt index.
        (self.work / "samtools").unlink()
        (self.work / "ref.fa").write_text(">chr1\nAAA\n>chr2\n>chr3\nCCC\n")
        self.mark_incomplete()
        self.assertCountEqual(self.run_workflow(), ["chr1", "chr3", "gather", "tabix"])
        self.assertEqual([line.split()[0] for line in self.index.read_text().splitlines()],
                         ["chr1", "chr3"])
        with gzip.open(self.work / TARGET, "rt") as gathered:
            self.assertEqual(gathered.read(), "chr1\t0\t3\nchr3\t0\t3\n")

    def test_gather_without_source_fasta_never_ignores_caller_selection(self):
        self.prepare_detached_gather()
        for flag in ("--forcerun", "--omit-from"):
            with self.subTest(flag=flag):
                calls = self.run_workflow(flag, "gatkhc_cpu_chrom", expected_exit=1)
                self.assertEqual(calls, [])
                self.assertFalse((self.work / TARGET).exists())

    def test_detached_gather_checks_group_membership_even_when_shard_names_match(self):
        # Both plans use chr1 and chr2 shards, but whole-reference chr1 also
        # contains chrUn. Record real Snakemake metadata for the restricted run.
        (self.work / "ref.fa").write_text(">chr1\nAAA\n>chrUn\nCCC\n>chr2\nAAA\n")
        self.index.write_text(FIRST_ROW + "chrUn\t3\t17\t3\t4\nchr2\t3\t27\t3\t4\n")
        restricted = ("--config", "calling_contigs=[chr1,chr2]")
        calls = self.run_workflow(*restricted, "--until", "gatkhc_cpu_chrom")
        self.assertCountEqual(calls, ["chr1", "chr2"])
        (self.work / "ref.fa").unlink()
        self.assertEqual(self.run_workflow(*restricted), ["gather", "tabix"])
        with gzip.open(self.work / TARGET, "rt") as gathered:
            self.assertEqual(gathered.read(), "chr1\t0\t3\nchr2\t0\t3\n")

        (self.work / TARGET).unlink()
        (self.work / (TARGET + ".tbi")).unlink()
        self.assertEqual(self.run_workflow(expected_exit=1), [])
        self.assertFalse((self.work / TARGET).exists())

    def replace_prebuilt_bed(self, chrom, content):
        # Exercise interval validation independently of mtime-based reruns.
        bed = self.checkpoint.parent / f"{chrom}.bed"
        previous = bed.stat()
        bed.write_text(content)
        os.utime(bed, ns=(previous.st_atime_ns, previous.st_mtime_ns))

    def test_detached_gather_accepts_equivalent_prebuilt_beds(self):
        self.prepare_detached_gather()
        self.replace_prebuilt_bed("chr1", "chr1\t0\t3\tregion1\n")
        self.replace_prebuilt_bed("chr2", "chr2\t0\t3")
        self.assertEqual(self.run_workflow(), ["gather", "tabix"])
        with gzip.open(self.work / TARGET, "rt") as gathered:
            self.assertEqual(gathered.read(), "chr1\t0\t3\nchr2\t0\t3\n")

    def test_detached_gather_rejects_mismatched_prebuilt_bed_without_metadata(self):
        self.prepare_detached_gather()
        for content in ("chr1\t0\t3\nchrUn\t0\t3\n", "chr1\t1\t3\n", "chr1\t0\t2\tregion1\n"):
            with self.subTest(content=content):
                self.replace_prebuilt_bed("chr1", content)
                self.assertEqual(self.run_workflow(expected_exit=1), [])
                self.assertFalse((self.work / TARGET).exists())

    def test_detached_until_ignores_stale_bed_outside_requested_jobs(self):
        self.prepare_detached_gather()
        bed = self.checkpoint.parent / "chr1.bed"
        bed.unlink()
        self.replace_prebuilt_bed("chr2", "chr2\t0\t2\n")
        for boundary, output, expected in (
            ("small_variant_scatter_index", self.checkpoint, FULL_INDEX),
            (str(bed.relative_to(self.work)), bed, "chr1\t0\t3\n"),
        ):
            with self.subTest(boundary=boundary):
                self.assertFalse(output.exists())
                self.assertEqual(self.run_workflow("--until", boundary), [])
                self.assertEqual(output.read_text(), expected)
                self.assertEqual((bed.parent / "chr2.bed").read_text(), "chr2\t0\t2\n")
                self.assertFalse((self.work / TARGET).exists())
                self.assertFalse((self.work / (TARGET + ".tbi")).exists())

    def test_detached_until_interval_rule_builds_beds_without_calling(self):
        self.prepare_detached_gather()
        beds = [self.checkpoint.parent / f"{chrom}.bed" for chrom in ("chr1", "chr2")]
        for bed in beds:
            bed.unlink()
        self.assertEqual(self.run_workflow("--until", "small_variant_scatter_interval"), [])
        self.assertEqual([bed.read_text() for bed in beds], ["chr1\t0\t3\n", "chr2\t0\t3\n"])
        self.assertFalse((self.work / TARGET).exists())

    def test_detached_until_rejects_incomplete_source_index(self):
        self.prepare_detached_gather()
        bed = self.checkpoint.parent / "chr1.bed"
        bed.unlink()
        # A syntactically valid partial FAI must never supply interval lengths.
        self.index.write_text("chr1\t2\t6\t2\t3\n")
        self.mark_incomplete()
        for boundary, output in (
            ("small_variant_scatter_index", self.checkpoint),
            (str(bed.relative_to(self.work)), bed),
        ):
            with self.subTest(boundary=boundary):
                self.assertEqual(self.run_workflow("--until", boundary, expected_exit=1), [])
                self.assertFalse(output.exists())
                self.assertTrue(self.incomplete_marker(self.index.name).exists())
                self.assertFalse((self.work / TARGET).exists())

    def check_detached_mixed_selection(self, boundary):
        self.prepare_detached_gather()
        # Record real inputs for the gather. Snakemake 7 can reselect it when
        # --omit-from prunes the plain VCF job after --until selects an upstream job.
        self.assertEqual(self.run_workflow(), ["gather", "tabix"])
        outputs = (self.work / TARGET, self.work / (TARGET + ".tbi"))
        before = [(f.read_bytes(), f.stat().st_mtime_ns) for f in outputs]
        plain = TARGET.removesuffix(".gz")
        calls = self.run_workflow("--until", boundary, "--omit-from", "gatkhc_cpu_plain_gvcf",
                                  target=plain, expected_exit=1)
        self.assertEqual(calls, [])
        self.assertEqual([(f.read_bytes(), f.stat().st_mtime_ns) for f in outputs], before)
        self.assertFalse((self.work / plain).exists())

    def test_detached_mixed_selection_preserves_gather_at_checkpoint(self):
        self.check_detached_mixed_selection("small_variant_scatter_index")

    def test_detached_mixed_selection_preserves_gather_at_interval_rule(self):
        self.check_detached_mixed_selection("small_variant_scatter_interval")

    def check_detached_selection(self, flag, boundary):
        self.prepare_detached_gather()
        self.assertEqual(self.run_workflow(flag, boundary, expected_exit=1), [])
        self.assertFalse((self.work / TARGET).exists())
        self.assertFalse((self.work / (TARGET + ".tbi")).exists())

    def test_detached_gather_rejects_omitted_index_rule(self):
        self.check_detached_selection("--omit-from", "genome_faidx")

    def test_detached_gather_rejects_omitted_interval_file(self):
        self.check_detached_selection("--omit-from", "output/small_variant_intervals/chr1.bed")

    def test_detached_gather_rejects_forced_interval_rule(self):
        self.check_detached_selection("--forcerun", "small_variant_scatter_interval")
