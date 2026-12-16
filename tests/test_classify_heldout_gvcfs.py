"""Compare each original single-sample gVCF call with the reviewed joint allele."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "workflow/scripts/classify_heldout_gvcfs.py"
MEMBERS = {"child": "003", "father": "002", "mother": "001"}


def write_table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def make_archive(root):
    archive = root / "analysis with spaces" / "output"
    fasta = root / "genome.fa"
    # An A insertion is left-normalized to C>CA at position 5.
    sequence = "C" * 5 + "A" * 6 + "C" * 39
    fasta.write_text(f">chr1\n{sequence}\n")
    Path(str(fasta) + ".fai").write_text("chr1\t50\t6\t50\t51\n")
    family = "FAM_003"
    (root / "run.json").write_text(json.dumps({
        "heldout_families": [family], "working_directory": str(root),
        "runs": {"case": {"dataset_output": str(archive), "reference": str(fasta), "families": [family]}},
    }))
    evidence, decisions = [], []
    for pos, alt in ((5, "CA"), (16, "T"), (20, "G"), (25, "A")):
        key = dict(run_id="case", family_id=family, child_id=MEMBERS["child"], chrom="chr1",
                   pos_1based=pos, ref="C", alt=alt, label="FP")
        row = dict(key, father_id=MEMBERS["father"], mother_id=MEMBERS["mother"], evidence_status="resolved",
                   review_provenance=json.dumps([{"Source": "IGV", "Remark": "", "source_row": "fake:2"}]))
        for caller in ("dv", "hc"):
            for role in MEMBERS:
                row[f"{caller}_{role}_GT"] = "0/1" if role == "child" else "0/0"
                row[f"{caller}_{role}_AD"] = "5,5" if role == "child" else "10,0"
        evidence.append(row)
        decisions.append(dict(key, split="heldout", profile="auto_17", consensus=int(pos != 25)))
    write_table(root / "decisions.tsv", decisions)
    write_table(root / "reviewed_evidence.tsv", evidence)
    for role, sample in MEMBERS.items():
        for folder, caller, symbolic in (("deepvariant_pb", "deepvariant", "<*>"),
                                         ("gatkhc_pb", "gatk", "<NON_REF>")):
            # A concrete ALT can be present on a record with a reference genotype.
            # The father's GATK insertion is within the A run, beyond the reviewed anchor.
            if role == "child":
                records = [(5, "C", f"CA,{symbolic}", ".", "0/1"),
                           (16, "C", f"G,T,{symbolic}", ".", "0|2"),
                           (20, "C", f"G,{symbolic}", ".", "0/1")]
            elif role == "father":
                records = [(1, "C", symbolic, "END=8", "0/0")] if caller == "gatk" else [
                    (1, "C", symbolic, "END=12", "0/0")]
                if caller == "gatk":
                    records.append((9, "A", f"AA,{symbolic}", ".", "0/1"))
                records.append((16, "C", f"T,{symbolic}", ".", "0/0"))
            else:
                records = [(1, "C", symbolic, "END=12", "0/0"),
                           (16, "C", f"A,{symbolic}", ".", "0/1"),
                           (20, "C", symbolic, "END=22", "./.")]
            directory = archive / folder
            directory.mkdir(parents=True, exist_ok=True)
            path = directory / f"{sample}.{caller}.g.vcf.gz"
            header = ('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=50>\n'
                      '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
                      '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + sample + '\n')
            vcf = header + "".join(f"chr1\t{p}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\tGT\t{gt}\n"
                                    for p, ref, alt, info, gt in records)
            subprocess.run(["bcftools", "view", "-Oz", "-o", str(path), "-"],
                           input=vcf, text=True, check=True, capture_output=True)
            subprocess.run(["bcftools", "index", "-t", str(path)], check=True)


@unittest.skipUnless(shutil.which("bcftools"), "requires bcftools")
class ClassifyOriginalCallsTests(unittest.TestCase):
    def test_reference_blocks_concrete_alleles_and_repeat_shift(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            make_archive(root)
            result = subprocess.run([sys.executable, str(SCRIPT), "--profile", "auto_17"],
                                    cwd=root, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("joint GT called reference: 1 sample/caller row", result.stdout)
            with (root / "heldout_fp_gvcf_classification_auto_17.tsv").open(newline="") as stream:
                table = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(table), 18)
        hits = {(int(row["pos_1based"]), row["caller"], row["role"]): row for row in table}

        def check(pos, caller, role, record, genotype):
            row = hits[pos, caller, role]
            self.assertEqual((row["record_class"], row["gt_class"]), (record, genotype), (pos, caller, role))
            self.assertEqual(row["sample_id"], MEMBERS[role])
            return row

        # The nearby reference block cannot conceal the same A insertion called four bases later.
        father = check(5, "hc", "father", "explicit_reviewed_alt", "reviewed_alt")
        self.assertEqual((father["original_pos"], father["original_gt"], father["joint_gt"], father["joint_ad"]),
                         ("9", "0/1", "0/0", "10,0"))
        reference_block = check(5, "dv", "father", "reference_block", "hom_ref")
        self.assertEqual((reference_block["original_pos"], reference_block["original_end"]), ("1", "12"))
        for caller in ("hc", "dv"):
            check(5, caller, "child", "explicit_reviewed_alt", "reviewed_alt")
            check(5, caller, "mother", "reference_block", "hom_ref")
            child = check(16, caller, "child", "explicit_reviewed_alt", "reviewed_alt")
            self.assertEqual(child["original_gt"], "0|2")
            check(16, caller, "father", "explicit_reviewed_alt", "hom_ref")
            check(16, caller, "mother", "other_alt", "other_alt")
            check(20, caller, "father", "no_record", "no_record")
            check(20, caller, "mother", "reference_block", "missing")
