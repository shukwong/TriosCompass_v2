"""Check the effect of exact, neighboring nominated alleles on phase-dependent PASS."""
import csv
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import mosaic_report as report
import mosaic_snv as mosaic


class CandidatePhaseTests(unittest.TestCase):
    def test_malformed_phase_evidence_identifies_allele(self):
        row = dict(chrom="chr1", pos=40, ref="A", alt="G", classification="child_mosaic",
                   tier="PASS", reason="passed", phase_required_roles="child", child_marker_pos=".")
        with self.assertRaisesRegex(ValueError, "Missing required child phase marker at chr1:40"):
            list(mosaic.guard_candidate_phase([row]))
        with self.assertRaisesRegex(ValueError, "Duplicate nominated allele chr1:40 A>G"):
            list(mosaic.guard_candidate_phase([row, row]))

    def test_positive_phase_dependence_is_role_specific(self):
        def person(n, alt, phase):
            return dict(dp=n, alt=alt, vaf=alt/n, phase=phase, other=0, alt_forward=alt//2,
                        alt_reverse=alt-alt//2, alt_end=0, alt_noisy=0)
        child = person(60, 20, "complete_haplotype")
        father = person(76, 28, "partial_haplotype")
        mother = person(80, 0, "uninformative")
        trio = (child, father, mother)
        cls, tier, _ = mosaic.classify(trio)
        self.assertEqual((cls, tier), ("paternal_mosaic", "PASS"))
        self.assertEqual(mosaic.phase_required_roles(trio, cls, tier), ["child", "father"])
        # Child mosaic PASS can also depend on a partial haplotype.
        trio = (father, mother, mother)
        cls, tier, _ = mosaic.classify(trio)
        self.assertEqual((cls, tier), ("child_mosaic", "PASS"))
        self.assertEqual(mosaic.phase_required_roles(trio, cls, tier), ["child"])
        # An independently sufficient imbalance keeps PASS even with a nominated marker.
        trio = (person(80, 8, "partial_haplotype"), mother, mother)
        self.assertEqual(mosaic.phase_required_roles(trio, *mosaic.classify(trio)[:2]), [])

    def test_exact_allele_inherited_marker_and_negative_phase(self):
        def candidate(pos, alt, label, tier, **extra):
            return dict(chrom="chr1", pos=pos, ref="A", alt=alt, classification=label, tier=tier,
                        reason="passed" if tier == "PASS" else "original_veto", **extra)
        target = candidate(200, "G", "maternal_mosaic", "PASS", phase_required_roles="child,mother",
                           child_marker_pos=50, child_marker_ref="A", child_marker_alt="C",
                           mother_marker_pos=350, mother_marker_ref="A", mother_marker_alt="C")
        left = candidate(50, "C", "unresolved", "REVIEW")
        right = candidate(350, "C", "inherited", "REJECT")
        sibling = candidate(350, "T", "artifact", "REJECT")
        def call(*markers):
            data = sorted([dict(target), *(dict(m) for m in markers)], key=lambda r: r["pos"])
            return list(mosaic.guard_candidate_phase(data))
        solo, = call()
        self.assertEqual(solo["tier"], "PASS")  # neither marker was nominated
        rows = call(left, right, sibling)
        self.assertEqual(rows[1]["reason"], "candidate_phase_marker_child")
        self.assertEqual(rows[-2]["reason"], "original_veto")
        self.assertEqual(rows[0]["tier"], "REVIEW")
        rows = call(left, dict(right, classification="artifact"))
        self.assertEqual(rows[1]["reason"], "candidate_phase_marker_child,candidate_phase_marker_mother")
        self.assertEqual(rows, list(mosaic.guard_candidate_phase(rows)))
        rows = call(dict(left, chrom="chr2"))
        self.assertEqual(rows[-1]["tier"], "PASS")

    def test_cross_shard_marker_requires_its_owning_mutect_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            ref = work / "ref.fa"
            ref.write_text(">chr1\n" + "A"*400 + "\n")
            pysam.faidx(str(ref))
            common = dict(reference=str(ref))
            for role in mosaic.ROLES:
                bam = work / (role + ".bam")
                header = {"SQ": [{"SN": "chr1", "LN": 400}], "RG": [{"ID": "rg", "SM": role}]}
                with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
                    for i in range(76):
                        read = pysam.AlignedSegment(out.header)
                        read.query_name = str(i)
                        read.flag = 16 if i % 2 else 0
                        read.reference_id, read.reference_start = 0, 69
                        read.mapping_quality, read.cigarstring = 60, "80M"
                        bases = list("A"*80)
                        if (role == "father" and i < 28) or (role == "child" and i < 38):
                            bases[30] = "T"
                        if role == "father" and i < 36:
                            bases[32] = "C"
                        read.query_sequence = "".join(bases)
                        read.query_qualities = [35]*80
                        read.set_tag("RG", "rg")
                        out.write(read)
                pysam.index(str(bam))
                common.update({role+"_id": role, role+"_bam": str(bam), role+"_index": None})

            def vcf(name, samples, lines, gq=True):
                path = work / (name + ".vcf")
                header = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=400>\n"
                          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                          '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n')
                if gq:
                    header += '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
                path.write_text(header+"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                                +"\t".join(samples)+"\n"+"".join(line+"\n" for line in lines))
                return pysam.tabix_index(str(path), preset="vcf", force=True)
            # The marker's child is called REF and father's 35.5% genotype balance
            # passes marker eligibility but falls below the inheritance prefilter.
            dv = vcf("dv", mosaic.ROLES, [
                "chr1\t100\t.\tA\tT\t.\t.\t.\tGT:AD:GQ\t0/1:38,38:40\t./.:.,.:.\t0/0:76,0:40",
                "chr1\t102\t.\tA\tC\t.\t.\t.\tGT:AD:GQ\t0/0:76,0:40\t0/1:49,27:40\t0/0:76,0:40"])
            hc = vcf("hc", mosaic.ROLES, [], gq=False)
            left = vcf("m2_left", ["child"], [])
            right = vcf("m2_right", ["child"], ["chr1\t101\t.\tAAA\tA,ACA\t.\t.\t.\tGT:AD\t0/2:70,0,6"])
            shards = []
            for region, m2 in (("chr1:1-100", left), ("chr1:101-400", right), ("chr1:1-400", right)):
                path = work / (region + ".tsv")
                with path.open("w") as out, self.assertLogs(level="WARNING") as log:
                    mosaic.run(SimpleNamespace(**common, region=region, mutect=m2, dv=dv, hc=hc, handle=out))
                self.assertEqual(sum("FORMAT/GQ" in msg for msg in log.output), 1)
                shards.append(path)
            def read(path):
                with path.open() as f:
                    return list(csv.DictReader(f, delimiter="\t"))
            focal, = read(shards[0])
            self.assertEqual((focal["tier"], focal["father_phase"], focal["phase_marker_outside_region_roles"]),
                             ("PASS", "partial_haplotype", "father"))
            marker, = read(shards[1])
            self.assertEqual((marker["pos"], marker["ref"], marker["alt"], marker["sources"],
                              marker["classification"]), ("102", "A", "C", "M2", "artifact"))
            focal, marker = read(shards[2])
            self.assertEqual((focal["tier"], focal["reason"], focal["father_marker_alt"]),
                             ("REVIEW", "candidate_phase_marker_father", "C"))
            with self.assertLogs(level="WARNING"):
                report.gather(SimpleNamespace(**common, family="test", shards=shards[:2],
                                              provenance_json="", callable_beds=[]), work/"trio")
            with pysam.VariantFile(str(work/"trio.vcf.gz")) as output:
                called, = output.fetch()
                self.assertEqual((called.pos, list(called.filter), called.info["REASON"]),
                                 (100, ["REVIEW"], ("candidate_phase_marker_father",)))
            summary = json.loads((work/"trio.summary.json").read_text())
            self.assertEqual(summary["candidate_phase_guard"]["review_reasons"], {"candidate_phase_marker_father": 1})


if __name__ == "__main__":
    unittest.main()
