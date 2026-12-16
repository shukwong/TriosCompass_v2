"""Exercise the trio GraphTyper2 runner with indexed synthetic inputs and a mock caller."""
import hashlib
import importlib.util
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

try:
    import pysam
except ImportError:
    pysam = None


SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/sv_genotype.py"
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
FAKE = r'''#!/usr/bin/env python3
import gzip
from pathlib import Path
import sys

assert sys.argv[1] == "genotype_sv"
assert Path(sys.argv[2]).is_file() and Path(sys.argv[3]).is_file()
opts = dict(x.split("=", 1) for x in sys.argv[4:])
assert opts["--threads"] == "1"
paths = Path(opts["--sams"]).read_text().splitlines()
assert len(paths) == 3 and len(set(paths)) == 3
assert all(Path(p).is_file() and Path(p + ".bai").is_file() for p in paths)
region = opts["--region"]
chrom = region.split(":")[0]
assert chrom != "chr3", "Do not launch work for empty chromosomes"
with gzip.open(sys.argv[3], "rt") as f:
    rows = [x.split("\t") for x in f if x.startswith(chrom + "\t")]
assert len(rows) == 3
dest = Path(opts["--output"]) / chrom
dest.mkdir(parents=True)
mode = Path(sys.argv[0]).stem
if mode == "no-output":
    sys.exit(0)
if mode == "failure":
    sys.exit(8)
samples = ["kid", "dad", "mom"]
if mode == "wrong-id":
    samples[0] = "other"
if mode == "duplicate":
    samples[0] = "dad"
with gzip.open(dest / "chunk.vcf.gz", "wt") as out:
    out.write("##fileformat=VCFv4.2\n")
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
    for row in reversed(rows):
        for model in ("COVERAGE", "BREAKPOINT", "AGGREGATED"):
            out.write("\t".join(row[:7]) + "\t" + row[7].strip() + ";SVMODEL=" + model +
                      "\tGT:FT\t0/1:PASS\t0/0:FAIL1\t0/0:PASS\n")
'''


@unittest.skipUnless(pysam, "pysam required")
class SvGenotypeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        spec = importlib.util.spec_from_file_location("sv_genotype", SCRIPT)
        cls.runner = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.runner)

    def setUp(self):
        tempdir = tempfile.TemporaryDirectory(prefix="joint SV ")
        self.addCleanup(tempdir.cleanup)
        self.root = Path(tempdir.name)
        self.ref = self.root / "trio ref.fa"
        self.chroms = ["chr1", "chr2", "chr3"]
        self.ref.write_text("".join(f">{c}\n" + "A" * 2000 + "\n" for c in self.chroms))
        pysam.faidx(str(self.ref))
        self.sites = self.root / "all sites.vcf.gz"
        self.write_sites(self.chroms[:2])
        self.samples = ["dad", "mom", "kid"]
        self.bams = []
        for sample in self.samples:
            path = self.root / sample / "a.bam"
            path.parent.mkdir()
            header = {"SQ": [{"SN": c, "LN": 2000} for c in self.chroms],
                      "RG": [{"ID": "rg1", "SM": sample}]}
            with pysam.AlignmentFile(str(path), "wb", header=header):
                pass
            pysam.index(str(path))
            self.bams.append(path)
        self.output = self.root / "results" / "calls.vcf.gz"

    def write_sites(self, chroms):
        with pysam.BGZFile(str(self.sites), "wb") as out:
            out.write((HEADER + "\n").encode())
            for c in chroms:
                for pos, length in ((156, 831), (441, 135), (441, 297)):
                    out.write((f"{c}\t{pos}\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={pos+length}\n").encode())
        pysam.tabix_index(str(self.sites), preset="vcf", force=True)

    def invoke(self, mode="ok", **overrides):
        fake = self.root / f"{mode}.py"
        fake.write_text(FAKE)
        fake.chmod(0o700)
        from types import SimpleNamespace
        params = dict(reference=self.ref, sites=self.sites, samples=self.samples, bams=self.bams,
                      indexes=None, output=self.output, graphtyper=str(fake), regions=None, threads=1)
        params.update(overrides)
        self.runner.run(SimpleNamespace(**params))

    def test_competing_alleles_models_order_and_index(self):
        self.invoke(indexes=[Path(str(p) + ".bai") for p in self.bams])
        with pysam.TabixFile(str(self.output)) as out:
            self.assertEqual(out.contigs, ["chr1", "chr2"])
            self.assertEqual(out.header[-1].split("\t")[9:], self.samples)
            for chrom in out.contigs:
                rows = [r.split("\t") for r in out.fetch(chrom)]
                self.assertEqual([int(r[1]) for r in rows], [156] * 3 + [441] * 6)
                self.assertEqual(len({r[7] for r in rows}), 9)
                for row in rows:
                    self.assertEqual(row[9:], ["0/0:FAIL1", "0/0:PASS", "0/1:PASS"])

    def test_regions_by_start_and_empty_chromosomes(self):
        self.invoke(regions=["chr3", "chr2:441-445", "chr1:156-160"])
        with pysam.TabixFile(str(self.output)) as out:
            self.assertEqual(len(list(out.fetch("chr1"))), 3)
            self.assertEqual(len(list(out.fetch("chr2"))), 6)
        for regions in (["chr2:20-10"], ["chr1:1-2010"], ["chr3; touch failed"], ["chr1", "chr1:2-4"]):
            with self.subTest(regions=regions), self.assertRaisesRegex(ValueError, "region"):
                self.invoke(regions=regions)

    def test_empty_catalog_has_index_and_trio_header(self):
        self.write_sites([])
        self.invoke("failure")
        with pysam.TabixFile(str(self.output)) as out:
            self.assertEqual(out.header[-1].split("\t")[9:], self.samples)
            self.assertEqual(out.contigs, [])

    def test_reference_digest_on_evaluated_contigs(self):
        for sequence, valid in [(b"T", False), (b"A", True)]:
            path = self.bams[2]
            with pysam.AlignmentFile(str(path), "rb") as bam:
                header = bam.header.to_dict()
            header["SQ"][0]["M5"] = hashlib.md5(sequence * 2000).hexdigest().upper()
            header["SQ"][2]["M5"] = hashlib.md5(b"C" * 2000).hexdigest()  # unused contig
            with pysam.AlignmentFile(str(path), "wb", header=header):
                pass
            pysam.index(str(path))
            if valid:
                self.invoke()
            else:
                with self.assertRaisesRegex(ValueError, "M5"):
                    self.invoke("failure")
                self.assertFalse(self.output.exists())

    def test_stale_and_replaced_empty_catalog_index(self):
        index = Path(str(self.sites) + ".tbi")
        self.write_sites([])
        empty = index.read_bytes()
        self.write_sites(self.chroms[:2])
        os.utime(index, (10, 10))
        with self.assertRaisesRegex(ValueError, "index"):
            self.invoke("failure")
        index.write_bytes(empty)
        with self.assertRaisesRegex(ValueError, "index"):
            self.invoke("failure")
        self.assertFalse(self.output.exists())

    def test_reject_bam_or_index_mismatch(self):
        with self.assertRaisesRegex(ValueError, "sample mismatch"):
            self.invoke(bams=list(reversed(self.bams)))
        with self.assertRaisesRegex(ValueError, "distinct"):
            self.invoke(samples=["dad", "dad", "kid"])
        Path(str(self.bams[0]) + ".bai").unlink()
        with self.assertRaisesRegex(ValueError, "index"):
            self.invoke()

    def test_bad_caller_cannot_publish_partial_or_stale_shards(self):
        for mode in ("wrong-id", "duplicate", "no-output", "failure"):
            with self.subTest(mode=mode), self.assertRaises((ValueError, subprocess.CalledProcessError)):
                self.invoke(mode)
            self.assertEqual(list(self.output.parent.iterdir()), [])

    def test_avoid_overwriting_catalog(self):
        with self.assertRaisesRegex(ValueError, "overwrite"):
            self.invoke(output=self.sites)
        with pysam.TabixFile(str(self.sites)) as sites:
            self.assertEqual(len(list(sites.fetch("chr2"))), 3)


if __name__ == "__main__":
    unittest.main()
