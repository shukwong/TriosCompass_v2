"""Inspect original review notes and position-overlapping, individual gVCF records."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/inspect_heldout_fps.py"


def write_tsv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


@unittest.skipUnless(shutil.which("bcftools"), "requires bcftools")
class InspectHeldoutTests(unittest.TestCase):
    def test_remarks_and_original_trio_records_overlapping_kept_fp(self):
        with tempfile.TemporaryDirectory() as temporary:
            results = Path(temporary)
            archive = results / "analysis with spaces" / "output"
            family, child, mother, father = "FAM_003", "003", "001", "002"
            run = str(archive)
            (results / "run.json").write_text(json.dumps({"heldout_families": [family], "runs": {
                run: {"dataset_output": str(archive), "families": [family]},
            }}))

            notes = [{"Source": "DV", "Remark": "strand\tpattern", "source_row": "Review A.tsv:2"},
                     {"Source": "HC", "Remark": "reviewed twice", "source_row": "Review B.tsv:4"}]
            evidence, decisions = [], []
            for pos, split, pass_call in ((15, "heldout", 1), (40, "heldout", 0),
                                          (60, "tuning", 1), (80, "heldout", 1)):
                uid = dict(run_id=run, family_id=family if split == "heldout" else "training",
                           child_id=child, chrom="chr1", pos_1based=pos, ref="A", alt="G", label="FP")
                evidence.append(dict(uid, mother_id=mother, father_id=father,
                                     evidence_status="ambiguous" if pos == 80 else "resolved",
                                     review_provenance=json.dumps(notes if pos == 15 else [
                                         {"Source": "DV", "Remark": "", "source_row": f"Review A.tsv:{pos}"}])))
                decisions.append(dict(uid, split=split, profile="auto_17", consensus=pass_call))
                decisions.append(dict(uid, split=split, profile="baseline", consensus=1))
            write_tsv(results / "reviewed_evidence.tsv", evidence)
            write_tsv(results / "decisions.tsv", decisions)

            for folder, caller in (("gatkhc_pb", "gatk"), ("deepvariant_pb", "deepvariant")):
                source = archive / folder
                source.mkdir(parents=True)
                for sample in (child, mother, father):
                    # The parents' original POS is before the reviewed site, inside INFO/END.
                    records = [(15, "G,<NON_REF>", ".", "0/1")] if sample == child else [
                        (5, "<NON_REF>", "END=24", "0/0")]
                    records.extend((pos, "G,<NON_REF>", ".", "0/1") for pos in (40, 60, 80))
                    vcf = (
                        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n"
                        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
                        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n" +
                        "".join(f"chr1\t{pos}\t{caller}\tA\t{alt}\t.\tPASS\t{info}\tGT\t{gt}\n"
                                for pos, alt, info, gt in records))
                    target = source / f"{sample}.{caller}.g.vcf.gz"
                    if caller == "gatk" and sample == father:
                        target.with_suffix("").write_text(vcf)
                        continue
                    subprocess.run(["bcftools", "view", "-Oz", "-o", str(target), "-"],
                                   input=vcf, text=True, capture_output=True, check=True)
                    if caller != "gatk" or sample != mother:
                        subprocess.run(["bcftools", "index", "-t", str(target)], check=True)

            result = subprocess.run([sys.executable, str(SCRIPT), "--profile", "auto_17", "--gvcf", "dv", "hc"],
                                    cwd=results, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            with (results / "heldout_fp_origins_auto_17.tsv").open(newline="") as stream:
                table = {r["pos"]: r for r in csv.DictReader(stream, delimiter="\t")}
            self.assertEqual({p: r["result"] for p, r in table.items()}, {"15": "kept", "40": "filtered"})
            self.assertEqual(table["15"]["child"], child)
            for note in notes:
                self.assertIn(note["Remark"], table["15"]["Remark"])
                self.assertIn(note["source_row"], table["15"]["IGV source @ review file:line"])
            hits = []
            for vcf in (results / "heldout_fp_gvcfs_auto_17").rglob("*.g.vcf.gz"):
                hits.append(subprocess.check_output(
                    ["bcftools", "query", "-f", "%ID\t%POS\t%END[\t%SAMPLE\t%GT]\n", str(vcf)],
                    text=True).strip())
            self.assertCountEqual(hits, [f"{caller}\t{pos}\t{end}\t{sample}\t{gt}"
                                         for caller in ("gatk", "deepvariant")
                                         for sample, pos, end, gt in ((child, 15, 15, "0/1"),
                                                                     (mother, 5, 24, "0/0"),
                                                                     (father, 5, 24, "0/0"))])
