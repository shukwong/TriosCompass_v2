"""Verify BED input handling and production POS-anchor exclusion on small synthetic trios."""

import gzip
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from test_calibration_manifest import TOOLS, write_vcf


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from repeat_bed import optional_repeat_bed, prepare_repeat_bed, repeat_target_args


class RepeatBedTests(unittest.TestCase):
    def test_prepare_bed_and_empty_mask(self):
        with tempfile.TemporaryDirectory() as tmp:
            mask = Path(tmp) / "user tracks.gz"
            dest = Path(tmp) / "canonical.bed"
            with gzip.open(mask, "wt") as stream:
                stream.write("track name=repeats\nbrowser position chr1:1-50\n# metadata\n"
                             "chr1\t20\t25\tlabel\nchr1\t4\t6\nchr1\t12\t12\n")
            prepare_repeat_bed(mask, dest)
            self.assertEqual(dest.read_text(), "chr1\t20\t25\nchr1\t4\t6\n")
            self.assertEqual(repeat_target_args(dest), ["--targets-overlap", "0", "-T", "^" + str(dest)])
            self.assertEqual(repeat_target_args(dest, exclude=False)[-1], str(dest))
            mask.write_text("# no intervals\n")
            prepare_repeat_bed(mask, dest)
            self.assertEqual(repeat_target_args(dest), [])
            self.assertEqual(repeat_target_args(None), [])

    def test_invalid_coordinates_do_not_replace_prepared_mask(self):
        with tempfile.TemporaryDirectory() as tmp:
            src, dst = Path(tmp) / "source", Path(tmp) / "keep.bed"
            dst.write_text("chr1\t10\t15\n")
            for line in ("chr1\t5\t2", "chr1\t-1\t2", "\t0\t1\t2", "chr1\t2", "chr1\tx\t4"):
                with self.subTest(line=line):
                    src.write_text("# comment\n" + line + "\n")
                    with self.assertRaisesRegex(ValueError, "source:2"):
                        prepare_repeat_bed(src, dst)
                    self.assertEqual(dst.read_text(), "chr1\t10\t15\n")
        for value in ("", "  ", [], True):
            with self.assertRaises(ValueError):
                optional_repeat_bed(value)
        self.assertIsNone(optional_repeat_bed(None))


@unittest.skipUnless(TOOLS and shutil.which("tabix") and importlib.util.find_spec("snakemake"),
                     "requires Snakemake, Slivar, bcftools, tabix, and pysam")
class ProductionRepeatBedTests(unittest.TestCase):
    def test_final_calls_with_and_without_strand_filtering(self):
        import pysam
        import yaml

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref = root / "ref.fa"
            ref.write_text(">chr1\n" + "A" * 4 + "C" + "A" * 55 + "\n")
            pysam.faidx(str(ref))
            (root / "ped").mkdir()
            (root / "ped/F.ped").write_text("F\tF_child\tF_dad\tF_mom\t1\t2\n"
                                           "F\tF_dad\t0\t0\t1\t1\nF\tF_mom\t0\t0\t2\t1\n")
            (root / "callable.bed").write_text("chr1\t0\t20\n")
            mask = root / "user repeats.bed.gz"
            with gzip.open(mask, "wt") as stream:
                stream.write("chr1\t11\t12\nchr1\t5\t8\n")
            positions = (5, 6, 8, 9, 12, 30)
            # Both callers use the same normalized variants. The deletion at POS 5
            # spans into the repeat, but its anchor is outside and should survive.
            source = root / "source.vcf.gz"
            write_vcf(source, "F", [(p, 16, 16) for p in positions])
            normalized = root / "trio.vcf.gz"
            with pysam.VariantFile(str(source)) as original:
                with pysam.VariantFile(str(normalized), "wz", header=original.header) as dest:
                    for record in original:
                        if record.pos == 5:
                            record.alleles = ("CAA", "C")
                        dest.write(record)
            cutoffs = dict(min_00_gq=20, min_01_gq=20, min_dp=10, max_dp=100, min_PL=20)
            snakefile = root / "Snakefile"
            snakefile.write_text("output_dir = config['output_dir']\nfam_ids = ['F']\n"
                                 "CHILD_DICT = {'F': 'F_child'}\ngenome='ref.fa'\ngenome_fai='ref.fa.fai'\n"
                                 "chromosome_coverage_gate = []\noptional_output = []\n"
                                 "def tc_container(key, fallback=None): return None\n"
                                 f"include: {str(ROOT / 'workflow/rules/call_dnm.smk')!r}\n")
            env = dict(os.environ, XDG_CACHE_HOME=str(root / "cache"))
            env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env["PATH"]
            for mode in ("original", "repeat", "strand_and_repeat"):
                outdir = root / mode
                for subpath in ("glnexus/F.dv_combined.vcf.gz", "gatk_cgp/F.cgp_norm.vcf.gz"):
                    path = outdir / subpath
                    path.parent.mkdir(parents=True)
                    path.symlink_to(normalized)
                settings = dict(interval="callable.bed", AB=0.25, max_err=0.02, dv=cutoffs.copy(), hc=cutoffs.copy())
                if mode != "original":
                    settings["exclude_regions_bed"] = mask.name
                if mode == "strand_and_repeat":
                    settings["hc"]["child_strand_bias"] = {}
                    gvcf = outdir / "gatkhc_pb/F_child.gatk.g.vcf.gz"
                    gvcf.parent.mkdir()
                    header = pysam.VariantHeader()
                    header.contigs.add("chr1", length=60)
                    header.formats.add("SB", 4, "Integer", "Strand counts")
                    header.add_sample("F_child")
                    with pysam.VariantFile(str(gvcf), "wz", header=header) as dest:
                        for pos in positions:
                            alleles = ("CAA", "C", "<NON_REF>") if pos == 5 else ("A", "G", "<NON_REF>")
                            rec = dest.new_record(contig="chr1", start=pos-1, stop=pos-1+len(alleles[0]), alleles=alleles)
                            rec.samples["F_child"]["SB"] = (8, 8, 8, 8)
                            dest.write(rec)
                    pysam.tabix_index(str(gvcf), preset="vcf")
                cfg = dict(call_dnm=settings, output_dir=mode, ped_dir="ped", phasing={"enable": False})
                (root / "config.yaml").write_text(yaml.safe_dump(cfg))
                final = "dnm_vcf/F.dnm.vcf.gz"
                run = subprocess.run([sys.executable, "-m", "snakemake", "--cores", "1", "--nolock", "--snakefile",
                                      str(snakefile), "--configfile", "config.yaml", "--", mode + "/" + final],
                                     cwd=root, env=env,
                                     text=True, capture_output=True, timeout=90)
                self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
                expected = [5, 6, 8, 9, 12] if mode == "original" else [5, 9]
                for output in ("slivar/DV_F.dnm.vcf.gz", "slivar/GATK_F.dnm.vcf.gz",
                               "GATK_DV/D_and_G.F.dnm.vcf.gz", final):
                    with pysam.VariantFile(str(outdir / output)) as result:
                        self.assertEqual([record.pos for record in result], expected, (mode, output))
