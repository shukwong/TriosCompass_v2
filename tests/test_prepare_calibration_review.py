import csv
import json
from argparse import Namespace
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

try:
    import pysam
except ImportError:
    pysam = None

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))


@unittest.skipUnless(pysam and shutil.which("bcftools") and shutil.which("slivar"),
                     "review integration requires pysam, bcftools, and slivar")
class TestPrepareCalibrationReview(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d = Path(self.tmp.name)
        self.ref = self.d / "ref.fa"
        self.ref.write_text(">chr1\nAAAAAAAAAAAA\n")
        pysam.faidx(str(self.ref))
        (self.d / "F.ped").write_text("F\tC\tD\tM\t1\t2\nF\tD\t0\t0\t1\t1\nF\tM\t0\t0\t2\t1\n")
        interval = self.d / "full.bed"
        interval.write_text("chr1\t0\t12\n")
        caller = dict(min_dp=20, max_dp=150, min_PL=20, min_00_gq=20, min_01_gq=20)
        self.config = dict(ref=dict(sequence=str(self.ref), build="toy"), ped_dir=str(self.d),
                           output_dir=str(self.d), call_dnm=dict(AB=0.30, max_err=0.02, hc=caller,
                                                                 dv=caller, interval=str(interval)))

    def vcf(self, path, positions, order, child_gt=(1, 0), duplicate_pos=None):
        path.parent.mkdir(exist_ok=True, parents=True)
        hdr = pysam.VariantHeader()
        hdr.contigs.add("chr1", length=12)
        for tag, size, kind in (("GT", 1, "String"), ("AD", "R", "Integer"),
                                ("GQ", 1, "Integer"), ("PL", "G", "Integer")):
            hdr.formats.add(tag, size, kind, tag)
        for name in order:
            hdr.add_sample(name)
        with pysam.VariantFile(str(path), "wz", header=hdr) as out:
            for pos, balance in positions.items():
                alleles = ("A", "AT") if pos == 9 else ("A", "G")
                site = hdr.new_record(contig="chr1", start=pos - 1, alleles=alleles)
                site.filter.add("PASS")
                for sample in order:
                    person = site.samples[sample]
                    person["GT"] = child_gt if sample == "C" else (0, 0)
                    person.phased = (sample == "C" and child_gt == (1, 0))
                    person["AD"] = (100 - balance, balance) if sample == "C" else (60, 0)
                    person["GQ"] = 40
                    person["PL"] = (40, 0, 40) if sample == "C" else (0, 40, 90)
                out.write(site)
                if pos == duplicate_pos:
                    out.write(site)
        pysam.tabix_index(str(path), preset="vcf", force=True)

    def test_review_entry_point_with_current_and_near_miss_alleles(self):
        from calibrate_small_variants import family_inputs
        from calibration_evidence import read_reviews
        from prepare_calibration_review import prepare

        f = family_inputs(self.config, "F")
        dv = {1: 50, 2: 50, 3: 50, 4: 25, 5: 25, 7: 25, 8: 15, 9: 50}
        hc = {1: 50, 2: 50, 3: 25, 4: 50, 5: 25, 8: 25, 9: 50}
        self.vcf(f["dv_vcf"], dv, "CDM")
        self.vcf(f["hc_vcf"], hc, "MDC", child_gt=(0, 1))
        for stage, positions in (("dv", (1, 2, 3, 9)), ("hc", (1, 2, 4, 9)), ("consensus", (1, 2, 9))):
            self.vcf(f["archive"][stage], dict.fromkeys(positions, 50), "CDM")
        relaxed = self.d / "relaxed.yaml"
        relaxed.write_text("AB: 0.20\n")
        out = self.d / "out"
        args = Namespace(config=None, settings_json=json.dumps(self.config), reference_build="toy", family="F",
                         discovery_profile=str(relaxed), per_group=1, seed="fixed", outdir=out)
        prepare(args)
        self.assertFalse((out / "INCOMPLETE").exists())

        with (out / "sampling.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        strata = {int(r["pos_1based"]): r["sampling_group"] for r in rows}
        kept = set(strata) & {1, 2}
        self.assertEqual(len(kept), 1)
        chosen = kept.pop()
        self.assertEqual(strata, {chosen: "current_consensus", 3: "current_dv_only", 4: "current_hc_only",
                                  5: "near_miss_both", 7: "near_miss_dv", 8: "near_miss_hc", 9: "current_consensus"})
        self.assertEqual(next(r for r in rows if r["pos_1based"] == str(chosen))["sampling_fraction"], "0.5")
        self.assertEqual(next(r for r in rows if r["pos_1based"] == "9")["variant_class"], "indel")
        imported = read_reviews([(out / "review.tsv", None)], self.ref, "toy")
        self.assertEqual({r["pos_1based"] for r in imported}, set(strata))
        self.assertEqual({r["label"] for r in imported}, {"unreviewed"})
        with (out / "review.tsv").open() as stream:
            columns = next(csv.reader(stream, delimiter="\t"))
        self.assertNotIn("sampling_group", columns)
        self.assertNotIn("gt_source", columns)
        self.assertEqual({int(r["pos_1based"]) for r in rows if r["gt_source"] == "hc"}, {4, 8})
        with pysam.VariantFile(str(out / "F.review.vcf")) as vcf:
            records = list(vcf)
            self.assertEqual(set(vcf.header.samples), set("CDM"))
        self.assertEqual([r.pos for r in records], sorted(strata))
        for r in records:
            self.assertEqual(list(r.format), ["GT"])
            hc_supported = r.pos in (4, 8)
            self.assertEqual(r.samples["C"]["GT"], (0, 1) if hc_supported else (1, 0))
            self.assertEqual(r.samples["C"].phased, not hc_supported)
            self.assertEqual(r.samples["D"]["GT"], (0, 0))
            self.assertEqual(dict(r.info), {})
            self.assertIsNone(r.qual)
            self.assertEqual(r.id, f"{r.chrom}:{r.pos}:{r.ref}:{r.alts[0]}")

        # The discovery pass must not reintroduce masked alleles as near misses.
        repeat_bed = self.d / "repeats.bed"
        repeat_bed.write_text("chr1\t4\t5\n")
        self.config["call_dnm"]["exclude_regions_bed"] = str(repeat_bed)
        args.settings_json = json.dumps(self.config)
        args.outdir = self.d / "masked-review"
        prepare(args)
        with (args.outdir / "sampling.tsv").open() as stream:
            masked_positions = {int(r["pos_1based"]) for r in csv.DictReader(stream, delimiter="\t")}
        self.assertEqual(set(strata) - {5}, masked_positions)

    def test_duplicate_supporting_record_is_reported(self):
        from prepare_calibration_review import write_review

        files = {key: self.d / f"{key}.vcf.gz" for key in ("dv_vcf", "hc_vcf")}
        self.vcf(files["dv_vcf"], {4: 25}, "MDC")
        self.vcf(files["hc_vcf"], {4: 50}, "CDM", duplicate_pos=4)
        selected = {("chr1", 4, "A", "G"): ("current_hc_only", "SNV", 1, 1)}
        with self.assertRaisesRegex(ValueError, "Duplicate review allele.*supporting hc VCF"):
            write_review(self.d, selected, "F", "C", "toy", files, str(self.ref))
