import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "scripts"))
from calibration_evidence import extract_family, read_reviews


@unittest.skipUnless(shutil.which("bcftools"), "bcftools required for evidence extraction")
class TestCalibrationEvidence(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d = Path(self.tmp.name)
        self.ref = self.d / "ref.fa"
        self.ref.write_text(">chr1\nCAAAAAAAGTT\n")
        Path(str(self.ref) + ".fai").write_text("chr1\t11\t6\t11\t12\n")
        self.ped = self.d / "f.ped"
        self.ped.write_text("F child father mother 1 1\nF father 0 0 1 1\nF mother 0 0 2 1\n")
        self.bed = self.d / "callable.bed"
        self.bed.write_text("chr1\t1\t2\n")
        self.labels = self.d / "labels.tsv"
        self.header = "family_id\tchild_id\tchrom\tpos_1based\tref\talt\tlabel\n"
        self.labels.write_text(self.header + "F\tchild\tchr1\t6\tAA\tA\tTP\n"
                               "F\tchild\tchr1\t1\tCA\tC\tFP\nF\tchild\tchr1\t9\tG\tA\tuncertain\n"
                               "F\tchild\tchr1\t10\tT\tC\tunreviewed\n")
        self.vcf_header = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=11>
##INFO=<ID=QD,Number=1,Type=Float,Description="QD">
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	mother	child	father
"""
        self.formats = "60\tPASS\tQD=2.4\tGT:AD:DP:GQ:PL\t0/0:.,.:15:30:0,30,90\t1|0:10,12:25:42:70,0,40\t0/0:20,0:21:50:0,50,99\n"

    def vcf(self, name, fields, index=True):
        vcf = self.d / f"{name}.vcf"
        vcf.write_text(self.vcf_header + "".join(f"chr1\t{pos}\t.\t{ref}\t{alt}\t{self.formats}"
                                                  for pos, ref, alt in fields))
        compressed = str(vcf) + ".gz"
        subprocess.run(["bcftools", "view", "-Oz", "-o", compressed, str(vcf)], check=True)
        if index:
            subprocess.run(["bcftools", "index", compressed], check=True)
        return compressed

    def test_join_preserves_normalized_conflict_and_recovers_removed_hc(self):
        reviews = read_reviews([(self.labels, None)], self.ref, "test")
        self.assertEqual(len(reviews), 3)
        self.assertEqual((reviews[0]["pos_1based"], reviews[0]["ref"], reviews[0]["label"], reviews[0]["reviews"]),
                         (1, "CA", "conflict", 2))
        dv = self.vcf("dv", [(1, "CA", "C"), (9, "G", "A")])
        post = self.vcf("post", [(9, "G", "A")])
        raw = self.vcf("raw", [(6, "AA", "A"), (9, "G", "A")], index=False)
        for indexed in (False, True):
            with self.subTest(indexed=indexed):
                if indexed:
                    subprocess.run(["bcftools", "index", raw], check=True)
                deletion, snv, missing = extract_family(reviews, self.ped, self.ref, dv, post,
                                                        raw, self.d / "extract", interval=self.bed)
                self.assertEqual((deletion["dv_present"], deletion["hc_present"], deletion["hc_raw_present"],
                                  deletion["hc_metric_source"], deletion["callable"]), (1, 0, 1, "raw_joint", 1))
                self.assertEqual((deletion["hc_child_GT"], deletion["hc_child_AD"], deletion["hc_child_DP"],
                                  deletion["hc_child_AD_depth"], deletion["hc_child_AF"]),
                                 ("1|0", "10,12", "25", 22, 12 / 22))
                self.assertEqual((deletion["hc_mother_AF"], deletion["hc_father_AF"]), (".", 0.0))
                self.assertEqual((snv["hc_present"], snv["hc_metric_source"], snv["hc_QD"], snv["callable"]),
                                 (1, "post_site_filter", "2.4", 0))
                self.assertEqual((missing["dv_present"], missing["hc_raw_present"], missing["dv_child_GT"]),
                                 (0, 0, "."))
        dv_copy = self.vcf("dupe", [(1, "CA", "C"), (1, "CA", "C")])
        ambiguous = extract_family(reviews[:1], self.ped, self.ref, dv_copy, post, raw, self.d)[0]
        self.assertEqual((ambiguous["evidence_status"], ambiguous["dv_status"], ambiguous["dv_child_DP"]),
                         ("ambiguous", "ambiguous", "."))

    def test_bad_reference_and_fixed_label(self):
        self.labels.write_text(self.header + "F\tchild\tchr1\t9\tT\tA\tTP\n")
        with self.assertRaisesRegex(ValueError, "Reference allele mismatch"):
            read_reviews([(self.labels, None)], self.ref, "test")
        with self.assertRaisesRegex(ValueError, "inconsistent review label"):
            read_reviews([(self.labels, "FP")], self.ref, "test")
        self.labels.write_text(self.header.rstrip().removesuffix("\tlabel") +
                               "\nF\tchild\tchr1\t9\tG\tA\n")
        self.assertEqual(read_reviews([(self.labels, "TP")], self.ref, "test")[0]["label"], "TP")
