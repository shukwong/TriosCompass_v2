"""Synthetic end-to-end checks for the child scoring masks, denominators and assignment."""
import argparse
import csv
import gzip
import importlib.util
from pathlib import Path
import tempfile
import unittest

import pysam

spec = importlib.util.spec_from_file_location("score_child", Path(__file__).with_name("score_child.py"))
score = importlib.util.module_from_spec(spec)
spec.loader.exec_module(score)


def make_vcf(path, sample, sites, indexed=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = path.with_suffix("")
    with raw.open("w") as f:
        f.write('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n'
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+sample+'\n')
        for pos, gt in sites:
            f.write(f"chr1\t{pos}\t.\tA\tT\t60\tPASS\t.\tGT\t{gt}\n")
    if indexed:
        pysam.tabix_index(str(raw),preset="vcf",force=True)
    else:
        with gzip.open(path,"wt") as f:
            f.write(raw.read_text())
        raw.unlink()


class ChildScoringTest(unittest.TestCase):
    def test_raw_padded_snv_matches_correct_genotype_allele(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'input.vcf'
            path.write_text('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n'
                            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild\n'
                            'chr1\t10\t.\tGA\tG,GT\t50\tPASS\t.\tGT\t0/2\n')
            with pysam.VariantFile(pysam.tabix_index(str(path), preset='vcf')) as source:
                self.assertEqual(score.observed_genotype(source, ('chr1',11,'A','T'), 'child'), (1,1,'0/2'))
                self.assertEqual(score.observed_genotype(source, ('chr1',10,'G','T'), 'child'), (0,0,'.'))

    def test_end_to_end_masks_and_vaf(self):
        with tempfile.TemporaryDirectory() as tmp:
            run=Path(tmp)
            truth=run/"truth"
            archive=run/"archive"
            results=run/"results"
            results.mkdir()
            stem="HG002_GRCh38_MosaicSNVv1.1"
            pos=[11,21,31,41,51]
            positives=[(p,"0/1") for p in pos]
            make_vcf(truth/(stem+".vcf.gz"),"HG002",positives)
            make_vcf(truth/(stem+"_GermlineV4.2.1.vcf.gz"),"HG002",sorted(positives+[(16,"0/1")]),True)
            (truth/(stem+".bed")).write_text("chr1\t0\t90\n")
            with gzip.open(results/"GIAB.callable.bed.gz","wt") as f:
                f.write("chr1\t0\t20\nchr1\t30\t100\n")
            (run/"shards.tsv").write_text("core\tchr1:1-100\n")
            make_vcf(run/"discovery/GIAB/core.vcf.gz","kid",[(11,"0/1"),(41,"0/1")],True)
            make_vcf(archive/"glnexus/GIAB.dv_combined.vcf.gz","kid",[(21,"0/1"),(51,"0/0")],True)
            make_vcf(archive/"gatk_genotype_gvcf_pb/GIAB.genotype_gvcf.g.vcf.gz","kid",[(31,"0/1")],True)
            make_vcf(archive/"dnm_vcf/GIAB.dnm.vcf.gz","kid",[(41,"0/1")])
            with (truth/"HG002_GRCh38_mosaic_database.tsv").open("w",newline="") as f:
                cols=["CHROM","POS","REF","ALT","x_ci","n_ci"]
                for tech in (*score.PLATFORMS,"Illumina"):
                    cols += [tech+"_alt_depth",tech+"_depth"]
                w=csv.DictWriter(f,cols,delimiter="\t")
                w.writeheader()
                for p,a in zip(pos,(4,6,15,23,9)):
                    row=dict(CHROM="chr1",POS=p,REF="A",ALT="T",x_ci=a+int(p==11)*3,n_ci=110)
                    for platform in score.PLATFORMS:
                        row.update({platform+"_alt_depth":a if platform=="Duplex" else 0,
                                    platform+"_depth":25})
                    row.update(Illumina_alt_depth=int(p==11)*3,Illumina_depth=10)
                    w.writerow(row)
            samples=[(11,"child_mosaic","PASS",4),(16,"child_mosaic","PASS",10),
                     (17,"child_mosaic","REVIEW",12),(21,"paternal_mosaic","PASS",48),
                     (28,"child_mosaic","REVIEW",21),(31,"child_mosaic","REVIEW",15),
                     (95,"child_mosaic","PASS",9)]
            with gzip.open(results/"GIAB.evidence.tsv.gz","wt") as f:
                f.write("chrom\tpos\tref\talt\tclassification\ttier\tsources\treason\tchild_alt\tchild_dp\tchild_vaf\n")
                for p,c,t,a in samples:
                    f.write(f"chr1\t{p}\tA\tT\t{c}\t{t}\tM2\tfixture\t{a}\t100\t{a/100}\n")
            out=run/"score"
            out.mkdir()
            inputs = argparse.Namespace(
                truth_dir=truth, mosaic_prefix=results/"GIAB", shards=run/"shards.tsv",
                discovery_dir=run/"discovery/GIAB", dv_vcf=archive/"glnexus/GIAB.dv_combined.vcf.gz",
                hc_vcf=archive/"gatk_genotype_gvcf_pb/GIAB.genotype_gvcf.g.vcf.gz",
                baseline_vcf=archive/"dnm_vcf/GIAB.dnm.vcf.gz", child="kid", giab_sample="HG002",
                expected_truth=5)
            summary=score.score(inputs,out)
            self.assertEqual(summary["raw_discovered"],4)
            self.assertEqual(summary["trio_remeasured"],3)
            self.assertEqual(summary["child_pass"],1)
            self.assertEqual(summary["child_pass_or_review"],2)
            self.assertEqual(summary["coverage_callable_truth"],4)
            self.assertEqual(summary["GIAB_callable_intersection_bp"],80)
            self.assertEqual(summary["genome_wide_child_calls"],{"PASS":3,"PASS+REVIEW":6})
            def rows(path):
                with (out/path).open() as f: return list(csv.DictReader(f,delimiter="\t"))
            bins=rows("child_recall_by_vaf.tsv")
            self.assertEqual(next(r for r in bins if r["scope"]=="all_truth" and r["vaf_bin"]=="<5%")["child_pass"],"1")
            published=rows("child_recall_published_vaf.tsv")
            self.assertEqual(next(r for r in published if r["scope"]=="all_truth" and r["vaf_bin"]=="<5%")["n_truth"],"0")
            precision=rows("child_precision_by_vaf.tsv")
            def cell(t,s):
                return next(r for r in precision if r["tier"]==t and r["scope"]==s and r["observed_vaf_bin"]=="5-30%")
            self.assertEqual(cell("PASS","GIAB_BED_and_callable")["known_germline_nontruth"],"1")
            self.assertEqual(cell("PASS+REVIEW","GIAB_BED_and_callable")["other_nontruth"],"1")
            self.assertEqual(cell("PASS+REVIEW","GIAB_BED_and_callable")["truth_match"],"1")
            self.assertEqual(cell("PASS+REVIEW","GIAB_BED")["other_nontruth"],"2")
            truthrows={int(r["pos"]):r for r in rows("child_per_truth.tsv")}
            self.assertEqual(truthrows[41]["outcome"],"not_trio_selected")
            self.assertEqual(truthrows[51]["outcome"],"absent_upstream")
            self.assertEqual(truthrows[21]["outcome"],"paternal_mosaic_pass")
            self.assertEqual(truthrows[51]["raw_dv_allele"],"1")
            self.assertEqual(truthrows[51]["raw_dv_child_carrier"],"0")


if __name__=="__main__":
    unittest.main()
