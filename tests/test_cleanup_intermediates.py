"""Exercise the cleanup CLI only on synthetic, isolated workflow outputs."""
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "scripts/cleanup_intermediates.py"
VCF = (b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
       b"chr1\t42\t.\tA\tC\t.\tPASS\t.\n")
COPIES = ("deepvariant_pb/C.deepvariant.g.vcf", "gatkhc_pb/C.gatk.g.vcf",
          "gatk_genotype_gvcf_pb/F.genotype_gvcf.g.vcf", "svimmer/F.merged.vcf")


def write(path, data=b"fixture"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return path


class CleanupTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.out = self.root / "output"
        self.summary = write(self.out / "dnm_vcf_summary/DNM_summary.txt", b"TrioID\tDNM_Cnt\nF\t1\n")
        self.final = write(self.out / "dnm_vcf/F.dnm.vcf.gz", gzip.compress(VCF))
        write(self.final.with_suffix(".gz.tbi"))

    def pair(self, name):
        plain = write(self.out / name, VCF)
        write(plain.with_suffix(".vcf.gz"), gzip.compress(VCF))
        write(plain.with_suffix(".vcf.gz.tbi"))
        return plain

    def cli(self, *args, success=True):
        result = subprocess.run([sys.executable, "-B", str(SCRIPT), str(self.out), *args],
                                cwd=self.root, capture_output=True, text=True)
        if success is not None:
            self.assertEqual(result.returncode == 0, success, result.stdout + result.stderr)

    def test_preview_verify_delete_and_repeat(self):
        copies = [self.pair(name) for name in COPIES]
        kept = [self.pair("slivar/DV_F.dnm.vcf"), self.pair("deepvariant_pb/unrelated.vcf"),
                write(self.out / "fq2bam/C.bam"), write(self.out / "fastp/C.R1.fastp.fastq.gz"),
                write(self.out / "bam2bam/C.triocompass.addRG.redup.bam"), self.summary, self.final]
        for path in copies:
            kept.extend([path.with_suffix(".vcf.gz"), path.with_suffix(".vcf.gz.tbi")])
        before = {path: path.read_bytes() for path in kept}
        self.cli()
        self.cli("--verify")
        for path in copies:
            self.assertEqual(path.read_bytes(), VCF)
        self.cli("--delete")
        self.cli("--delete")
        for path in copies:
            self.assertFalse(path.exists())
        for path, data in before.items():
            self.assertEqual(path.read_bytes(), data)

    def test_bad_last_pair_blocks_entire_deletion(self):
        good, bad = self.pair(COPIES[0]), self.pair(COPIES[-1])
        for compressed in (gzip.compress(VCF.replace(b"42", b"43")), gzip.compress(VCF)[:-5]):
            with self.subTest(size=len(compressed)):
                write(bad.with_suffix(".vcf.gz"), compressed)
                self.cli("--verify", success=False)
                self.cli("--delete", success=False)
                self.assertEqual(good.read_bytes(), VCF)
                self.assertEqual(bad.read_bytes(), VCF)

    def test_incomplete_failed_or_locked_run(self):
        plain = self.pair(COPIES[0])
        for path, data in ((self.summary, b"TrioID\tDNM_Cnt\n"), (self.final, b""),
                           (self.root / "state.json", b'{"state":"failed","status":"failed","exit_code":1}'),
                           (self.root / "validation/validation.json", b'{"validation_passed": false}'),
                           (self.root / "state.json", b'{"state":"completed","exit_code":1}'),
                           (self.root / ".snakemake/locks/0.output.lock", b"output/dnm_vcf/F.dnm.vcf.gz\n")):
            with self.subTest(path=path.name):
                original = path.read_bytes() if path.exists() else None
                write(path, data)
                self.cli("--delete", success=False)
                self.assertEqual(plain.read_bytes(), VCF)
                if original is None:
                    path.unlink()
                else:
                    write(path, original)

    def test_reject_symlink_and_hardlink(self):
        plain = self.pair(COPIES[0])
        original = plain.rename(self.root / "original.vcf")
        plain.symlink_to(original)
        self.cli("--delete", success=False)
        self.assertTrue(plain.is_symlink())
        plain.unlink()
        os.link(original, plain)
        self.cli("--delete", success=False)
        self.assertEqual(plain.read_bytes(), VCF)
        self.assertEqual(original.read_bytes(), VCF)

    def test_ignore_linked_directory(self):
        plain = self.pair(COPIES[0])
        external = plain.parent.rename(self.root / "elsewhere")
        plain.parent.symlink_to(external, target_is_directory=True)
        self.cli("--delete", success=None)
        self.assertEqual(plain.read_bytes(), VCF)

    def test_missing_index_and_stale_call_summary(self):
        plain = self.pair(COPIES[0])
        index = plain.with_suffix(".vcf.gz.tbi")
        index.unlink()
        self.cli("--delete", success=False)
        self.assertEqual(plain.read_bytes(), VCF)
        write(index)
        write(self.summary, b"TrioID\tDNM_Cnt\nF\t0\n")
        self.cli("--delete", success=False)
        self.assertEqual(plain.read_bytes(), VCF)

    def test_delete_flag_cannot_be_abbreviated(self):
        plain = self.pair(COPIES[0])
        self.cli("--d", success=False)
        self.assertEqual(plain.read_bytes(), VCF)

    def test_only_explicit_completed_rufus_hashes(self):
        rufus = self.out / "rufus"
        published = write(rufus / "F.rufus.vcf", VCF)
        summary = write(rufus / "rufus_summary.tsv",
                        b"Family\tTotalRecords\tSNV\tMNV\tINDEL\tSYMBOLIC\tBND\tMIXED\tOTHER\tSVTYPE_counts\n"
                        b"F\t1\t1\t0\t0\t0\t0\t0\t0\t{}\n")
        kept = [published, summary]
        hashes = []
        for status in ("complete", "started", "failed"):
            work = rufus / "work/F" / ("attempt-" + status.ljust(8, "x"))
            raw = write(work / "child.bam.generator.V2.overlap.hashcount.fastq.bam.FINAL.vcf", VCF)
            manifest = dict(family="F", status=status, work_dir=str(work), output=str(published),
                            raw_final_vcf=str(raw), finished_utc="2026-01-01T00:00:00+00:00",
                            counts={"total_records": 1})
            kept.extend([raw, write(work / "run.json", json.dumps(manifest).encode()),
                         write(work / "caller.log"), write(work / "other.bam.generator.Jhash")])
            for role in ("child", "father", "mother"):
                path = write(work / (role + ".bam.generator.Jhash"))
                (hashes if status == "complete" else kept).append(path)
        self.cli("--delete")
        self.cli("--rufus-hashes")
        self.assertTrue(all(path.exists() for path in hashes))
        write(published, VCF.split(b"chr1")[0])
        self.cli("--delete", "--rufus-hashes", success=False)
        self.assertTrue(all(path.exists() for path in hashes))
        write(published, VCF.replace(b"42", b"43"))
        self.cli("--delete", "--rufus-hashes", success=False)
        self.assertTrue(all(path.exists() for path in hashes))
        write(published, VCF)
        self.cli("--delete", "--rufus-hashes")
        self.assertTrue(all(not path.exists() for path in hashes))
        self.assertTrue(all(path.exists() for path in kept))


if __name__ == "__main__":
    unittest.main()
