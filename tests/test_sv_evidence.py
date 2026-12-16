"""Regression tests for pedigree-aware GraphTyper2 evidence integration."""
import contextlib
import csv
import gzip
import io
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
import sv_evidence as sv


# Deliberately use child, mother, father in VCF, the reverse of the supplied trio.
HEADER = ("##fileformat=VCFv4.2\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tmom\tdad\n")
REF = "0/0:PASS:20,0:99"
HET = "0/1:PASS:12,8:99"


def allele(name="a135", pos=20360441, size=135, kind="DEL", status="READY"):
    return [name, "c1", "chr22", pos, pos if kind == "INS" else pos + size, kind,
            -size if kind == "DEL" else size, "G", f"<{kind}>", "manta,smoove", "m1,s1", status, "."]


def record(model, site=None, dad=REF, mom=REF, kid=HET, filt="PASS"):
    site = site or allele()
    _, _, chrom, pos, end, kind, length, *_ = site
    if kind == "INS":
        end = pos + 1
    info = f"END={end};SVTYPE={kind};SVLEN={abs(length)};SVMODEL={model}"
    return (f"{chrom}\t{pos}\told\tG\t<{kind}>\t60\t{filt}\t{info}\tGT:FT:AD:GQ"
            f"\t{kid}\t{mom}\t{dad}\n")


def models(site=None, **samples):
    site = site or allele()
    return [record(model, site, **samples) for model in sv.REQUIRED[site[5]]]


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name)
        self.catalog = folder / "catalog.tsv"
        self.calls = folder / "calls.vcf.gz"
        self.output = folder / "report.tsv"
        self.vcf = folder / "candidates.vcf"
        self.args = ["--alleles", str(self.catalog), "--calls", str(self.calls),
                     "--samples", "dad", "mom", "kid", "--output", str(self.output),
                     "--vcf", str(self.vcf)]

    def run_report(self, entries, records, header=HEADER, extra=()):
        with self.catalog.open("w", newline="") as fh:
            writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
            header_columns = list(sv.CATALOG)
            if entries and len(entries[0]) > len(header_columns):
                header_columns.extend(sv.OPTIONAL_CATALOG)
            writer.writerow(header_columns)
            writer.writerows(entries)
        with gzip.open(self.calls, "wt") as fh:
            fh.write(header + "".join(records))
        sv.main(self.args + list(extra))
        with self.output.open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(rows), len(entries))
        self.assertTrue(self.vcf.read_text().startswith(header))
        accepted = [v.split("\t") for v in self.vcf.read_text().splitlines() if not v.startswith("#")]
        return rows, accepted

    def test_same_start_different_end_reordered_samples_and_original_vcf_order(self):
        a, b = allele(), allele("a297", size=297)
        rows, accepted = self.run_report([b, a], models(a, kid="1|0:PASS:6,5:20") + models(b, dad=HET))
        shared, child = rows
        self.assertEqual(shared["classification"], "FAMILY_SHARED")
        self.assertEqual(child["classification"], "DE_NOVO_CANDIDATE")
        self.assertEqual(child["n_callers"], "2")
        self.assertEqual(child["aggregated_child_GT"], "1|0")
        self.assertEqual(child["breakpoint_father_FT"], "PASS")
        self.assertEqual(child["coverage_child_AD"], "6,5")
        self.assertEqual(len(accepted), 1)
        self.assertEqual(accepted[0][2], "a135")
        self.assertEqual(accepted[0][9:], ["1|0:PASS:6,5:20", REF, REF])
        self.assertIn("SVMODEL=AGGREGATED", accepted[0][7])

    def test_chr22_model_disagreement_and_failed_sample_filters(self):
        # GIAB regional test with four neighboring variants. GQ 99 alone
        # does not make a failed parent genotype reliable.
        a = allele()
        b = allele("a297", size=297)
        c = allele("a831", pos=20360156, size=831)
        bad_ref = "0/0:FAIL1:158,0:99"
        bad_het = "0/1:FAIL1:61,45:99"
        calls = [
            *models(c, kid=REF, filt="LowQD;LowQUAL"),
            record("AGGREGATED", a, dad=bad_ref, kid="0/1:PASS:45,34:99"),
            record("BREAKPOINT", a, dad="0/1:PASS:61,14:99", mom="0/0:FAIL1:35,4:20",
                   kid="0/0:FAIL3:23,3:6"),
            record("COVERAGE", a, kid="0/1:PASS:45,34:99"),
            record("AGGREGATED", b, dad=bad_het, mom=bad_het),
            record("BREAKPOINT", b, dad=HET, mom=HET),
            record("COVERAGE", b),
        ]
        rows, accepted = self.run_report([a, b, c], calls)
        self.assertEqual(accepted, [])
        self.assertEqual([r["aggregate_pattern"] for r in rows],
                         ["CHILD_HET_ONLY", "FAMILY_SHARED", "REFERENCE"])
        self.assertTrue(all(r["classification"] == "REVIEW" for r in rows))
        self.assertIn("MODEL_DISAGREEMENT", rows[0]["review_reasons"])
        self.assertIn("AGGREGATED_FATHER_FT", rows[0]["review_reasons"])
        self.assertIn("BREAKPOINT_CHILD_GQ", rows[0]["review_reasons"])
        self.assertIn("MODEL_DISAGREEMENT", rows[1]["review_reasons"])
        self.assertEqual(rows[2]["coverage_filter"], "LowQD;LowQUAL")

    def test_malformed_no_call_support_and_thresholds(self):
        for call, reason in [("./.:PASS:10,0:99", "NO_CALL"), ("0/0:PASS:10,.:99", "AD"),
                             ("0/0:PASS:10,1:99", "PARENT_BREAKPOINT_ALT"),
                             ("0/0:PASS:0,0:99", "AD"), ("0/0:FAIL1:10,0:99", "FT"),
                             ("0/0:PASS:10,0:.", "GQ"), ("0/0:PASS:10,0:19", "GQ"),
                             ("0/0:PASS:10,0:20", "GQ"), ("0/2:PASS:10,0:99", "NO_CALL")]:
            with self.subTest(call=call):
                rows, accepted = self.run_report([allele()], models(mom=call), extra=["--min-gq", "21"])
                self.assertEqual(accepted, [])
                self.assertIn(reason, rows[0]["review_reasons"])

    def test_unmatched_skipped_and_missing_models(self):
        skipped = allele("extra", kind="BND", status="REVIEW")
        skipped[4] = "."
        skipped[-1] = "unresolved orientation"
        rows, accepted = self.run_report([allele(), skipped], [])
        self.assertFalse(accepted)
        self.assertIn("NO_MATCHING_CALL", rows[0]["review_reasons"])
        self.assertEqual(rows[1]["reason"], "unresolved orientation")
        self.assertEqual(rows[1]["classification"], "REVIEW")
        rows, accepted = self.run_report([allele()], [record("AGGREGATED")])
        self.assertFalse(accepted)
        self.assertIn("MISSING_BREAKPOINT", rows[0]["review_reasons"])
        self.assertIn("MISSING_COVERAGE", rows[0]["review_reasons"])
        rows, accepted = self.run_report([allele()], models(allele(pos=20360442)))
        self.assertIn("NO_MATCHING_CALL", rows[0]["review_reasons"])
        self.assertEqual(self.run_report([], []), ([], []))

    def test_duplicate_model_or_ambiguous_alleles_are_never_promoted(self):
        rows, accepted = self.run_report([allele()], models() + [record("BREAKPOINT", dad=HET)])
        self.assertFalse(accepted)
        self.assertIn("AMBIGUOUS_BREAKPOINT", rows[0]["review_reasons"])
        self.assertEqual(rows[0]["breakpoint_father_GT"], ".")
        a = allele("i1", kind="INS")
        b = allele("i2", kind="INS")
        a[8], b[8] = "G"+"A"*135, "G"+"T"*135
        rows, accepted = self.run_report([a, b], models(a))
        self.assertFalse(accepted)
        self.assertTrue(all("AMBIGUOUS_ALLELE" in r["review_reasons"] for r in rows))

    def test_original_ids_resolve_equal_length_insertions_but_never_override_position(self):
        a, b = allele("i1", kind="INS"), allele("i2", kind="INS")
        a[8], b[8] = "G" + "A" * 135, "G" + "T" * 135
        calls = [line.replace("SVMODEL=", "OLD_VARIANT_ID=i1;SVMODEL=") for line in models(a)]
        calls.extend(line.replace("SVMODEL=", "OLD_VARIANT_ID=i2;SVMODEL=") for line in models(b, kid=REF))
        rows, accepted = self.run_report([a, b], calls)
        self.assertEqual([row[2] for row in accepted], ["i1"])
        self.assertEqual(rows[1]["classification"], "REFERENCE")
        calls[0] = calls[0].replace("20360441", "20360442")
        rows, accepted = self.run_report([a, b], calls)
        self.assertFalse(accepted)
        self.assertIn("ALLELE_ID_MISMATCH", rows[0]["review_reasons"])

    def test_insertions_use_length_and_two_breakpoints(self):
        a, b = allele("i1", kind="INS"), allele("i2", size=98, kind="INS")
        rows, accepted = self.run_report([a, b], models(a) + models(b, kid=REF))
        self.assertEqual([row[2] for row in accepted], ["i1"])
        self.assertEqual(rows[0]["breakpoint2_child_GT"], "0/1")
        self.assertEqual(rows[1]["classification"], "REFERENCE")

    def test_explicit_allele_or_sequence_conflict_overrides_coordinates_and_id(self):
        ins = allele("i1", size=70, kind="INS")
        ins[8] = "G" + "A" * 70
        for original in ("", "OLD_VARIANT_ID=i1;"):
            calls = [line.replace("SVMODEL=", original + "SVMODEL=") for line in models(ins)]
            explicit = [line.replace("<INS>", ins[8]) for line in calls]
            self.assertEqual(len(self.run_report([ins], explicit)[1]), 1)
            for conflicting in (calls[0].replace("<INS>", "G" + "T" * 70),
                                calls[0].replace("SVTYPE=", "SEQ=" + "T" * 70 + ";SVTYPE="),
                                explicit[0].replace("SVTYPE=", "SVINSSEQ=" + "T" * 70 + ";SVTYPE=")):
                rows, accepted = self.run_report([ins], [conflicting, *calls[1:]])
                self.assertFalse(accepted)
                self.assertIn("ALLELE_MISMATCH", rows[0]["review_reasons"])

    def test_graphtyper_symbolic_alleles_and_insertion_end_conventions(self):
        ins = allele("i1", size=70, kind="INS")
        ins[8] = "G" + "A" * 70
        calls = [record(model, ins).replace("G\t<INS>", f"N\t<INS:SVSIZE=70:{model}>")
                 .replace("SVTYPE=", "SEQ=" + "A" * 70 + ";SVTYPE=")
                 for model in sv.REQUIRED["INS"]]
        for end in (ins[3], ins[3] + 1, 40000000):
            records = [line.replace("END=20360442", f"END={end}") for line in calls]
            rows, accepted = self.run_report([ins], records)
            self.assertEqual(bool(accepted), end != 40000000)
            if not accepted:
                self.assertEqual(rows[0]["classification"], "REVIEW")
        calls = models()
        for alt in ("<DUP>", "<DEL:SVSIZE=134:AGGREGATED>", "<DEL:SVSIZE=135:COVERAGE>"):
            rows, accepted = self.run_report([allele()], [calls[0].replace("<DEL>", alt), *calls[1:]])
            self.assertFalse(accepted)
            self.assertIn("ALLELE_MISMATCH", rows[0]["review_reasons"])

    def test_junction_sequence_and_orientation_must_agree_when_reported(self):
        def evaluate(site, annotation, expected):
            records = [line.replace("SVTYPE=", annotation + ";SVTYPE=") for line in models(site)]
            rows, accepted = self.run_report([site], records)
            self.assertEqual(bool(accepted), expected, annotation)
            if not expected:
                self.assertIn("ALLELE_MISMATCH", rows[0]["review_reasons"])
            return rows[0]

        deletion = allele() + ["ACC", "."]
        result = evaluate(deletion, "SVINSSEQ=ACC;SVINSLEN=3", True)
        self.assertEqual(result["junction_sequence"], "ACC")
        for annotation in ("SVINSSEQ=TTT", "INSSEQ=AAA", "SVINSLEN=2", "INV3", "LEFT_SVINSSEQ=AC"):
            evaluate(deletion, annotation, False)
        evaluate(allele(), "SVINSSEQ=ACC", False)
        evaluate(allele(), "SVINSLEN=3", False)
        inversion = allele(kind="INV") + [".", "++"]
        result = evaluate(inversion, "INV3;STRANDS=++:7", True)
        self.assertEqual(result["orientation"], "++")
        for annotation in ("INV5", "INV3;INV5", "STRANDS=--:7", "INV3;STRANDS=--:2"):
            evaluate(inversion, annotation, False)

    def test_missing_identity_fields_without_id_block_only_plausible_matches(self):
        short, long = allele(), allele("a297", size=297)
        paternal = record("BREAKPOINT", short, dad=HET)
        calls = models(short) + models(long)
        for missing in ("SVLEN=135;", "END=20360576;", "SVTYPE=DEL;"):
            with self.subTest(missing=missing):
                rows, accepted = self.run_report([short, long], calls + [paternal.replace(missing, "")])
                self.assertEqual(rows[0]["classification"], "REVIEW")
                self.assertIn("INVALID_SITE", rows[0]["review_reasons"])
                self.assertEqual([r[2] for r in accepted], ["a297"])

        # With neither END nor length, both deletions at this anchor are plausible.
        ambiguous = paternal.replace("END=20360576;", "").replace("SVLEN=135;", "SVLEN=.;")
        rows, accepted = self.run_report([short, long], [ambiguous, *calls])
        self.assertFalse(accepted)
        self.assertTrue(all("INVALID_SITE" in row["review_reasons"] for row in rows))
        other = ambiguous.replace("20360441", "20360442")
        self.assertEqual(len(self.run_report([short, long], calls + [other])[1]), 2)

    def test_contradictory_site_fields_do_not_hide_parental_support(self):
        short, long = allele(), allele("a297", size=297)
        paternal = record("BREAKPOINT", short, dad=HET)
        calls = models(short) + models(long)
        for bad in (paternal.replace("SVLEN=135", "SVLEN=136"),
                    paternal.replace("END=20360576", "END=20360577"),
                    paternal.replace("SVTYPE=DEL", "SVTYPE=DUP")):
            with self.subTest(bad=bad):
                rows, accepted = self.run_report([short, long], calls + [bad])
                self.assertEqual(rows[0]["classification"], "REVIEW")
                self.assertEqual([r[2] for r in accepted], ["a297"])

        # The endpoint identifies the shorter deletion, the length the longer.
        conflict = paternal.replace("SVLEN=135", "SVLEN=297")
        rows, accepted = self.run_report([short, long], calls + [conflict])
        self.assertFalse(accepted)
        self.assertTrue(all("INVALID_SITE" in row["review_reasons"] for row in rows))

    def test_conflicting_insertion_size_sources_block_both_possible_alleles(self):
        short, long, other = (allele(f"i{n}", kind="INS", size=n) for n in (70, 71, 90))
        for site in (short, long, other):
            site[8] = "G" + "A" * site[6]
        paternal = record("BREAKPOINT1", long, dad=HET)
        calls = models(short) + models(long) + models(other)
        for bad in (paternal.replace("<INS>", "<INS:SVSIZE=70:BREAKPOINT1>"),
                    paternal.replace("<INS>", short[8]),
                    *(paternal.replace("SVTYPE=", tag + ";SVTYPE=")
                      for tag in ("SVSIZE=70", "SVINSLEN=70", "SEQ=" + "A" * 70,
                                  "INSSEQ=" + "A" * 70, "SVINSSEQ=" + "A" * 70))):
            with self.subTest(bad=bad):
                rows, accepted = self.run_report([short, long, other], calls + [bad])
                self.assertEqual([r[2] for r in accepted], ["i90"])
                self.assertTrue(all("ALLELE_MISMATCH" in r["review_reasons"] for r in rows[:2]))

    def test_mate_chromosome_must_agree_even_with_original_id(self):
        for tag, reason in (("CHR2=chr22", None), ("CHR2=chr7", "ALLELE_MISMATCH"),
                            ("CHR2=chr7;CHR2=chr22", "DUPLICATE_INFO")):
            for original in ("", "OLD_VARIANT_ID=a135;"):
                with self.subTest(tag=tag, original=original):
                    calls = models()
                    calls[1] = calls[1].replace("SVTYPE=", original + tag + ";SVTYPE=")
                    rows, accepted = self.run_report([allele()], calls)
                    self.assertEqual(bool(accepted), reason is None)
                    if reason:
                        self.assertIn(reason, rows[0]["review_reasons"])

    def test_inversion_strand_counts_must_support_catalog_orientation(self):
        for direction, strands, valid in (
                ("++", "++:5,--:0", True), ("--", "++:0,--:4", True),
                (".", "++:5,--:4", True), (".", "++:5,--:0", False),
                ("++", "++:0,--:4", False), ("++", "++:0", False),
                ("++", "++:garbage", False), (".", "++:0,--:0", False)):
            with self.subTest(direction=direction, strands=strands):
                site = allele(kind="INV") + [".", direction]
                calls = models(site)
                calls[1] = calls[1].replace("SVTYPE=", f"STRANDS={strands};SVTYPE=")
                rows, accepted = self.run_report([site], calls)
                self.assertEqual(bool(accepted), valid)
                if not valid:
                    self.assertIn("ALLELE_MISMATCH", rows[0]["review_reasons"])

    def test_malformed_matching_record_does_not_hide_parental_support(self):
        site = allele("x", kind="INS", size=60)
        extra = record("BREAKPOINT1", site, dad=HET).replace("SVLEN=60;", "OLD_VARIANT_ID=x;")
        for bad in [extra, extra.replace("SVTYPE=INS;", ""), extra.replace("SVTYPE=INS", "SVTYPE=BND")]:
            with self.subTest(bad=bad):
                rows, accepted = self.run_report([site], models(site) + [bad])
                self.assertFalse(accepted)
                self.assertIn("INVALID_SITE", rows[0]["review_reasons"])
        for duplicate in ("SVTYPE=DEL", "SVMODEL=COVERAGE", "SVLEN=80", "END=999", "SVTYPE",
                          "OLD_VARIANT_ID=x;OLD_VARIANT_ID=y", "INV3;INV3", "SEQ=TT;SEQ=AA",
                          "SVINSSEQ;SVINSSEQ=AC", "STRANDS=++;STRANDS=--", "SVINSLEN=2;SVINSLEN=0"):
            with self.subTest(duplicate=duplicate):
                records = [line.replace("END=", duplicate + ";END=") for line in models(site)]
                rows, accepted = self.run_report([site], records)
                self.assertFalse(accepted)
                self.assertIn("DUPLICATE_INFO", rows[0]["review_reasons"])

    def test_region_scope_distinguishes_unexamined_from_missing_genotype(self):
        rows, accepted = self.run_report([allele(), allele("chr22b", pos=301)], [],
                                         extra=["--regions", "chr22:20360441-20361000"])
        self.assertFalse(accepted)
        self.assertEqual(rows[0]["classification"], "REVIEW")
        self.assertIn("NO_MATCHING_CALL", rows[0]["review_reasons"])
        self.assertEqual(rows[1]["classification"], "NOT_TESTED")
        self.assertEqual(rows[1]["review_reasons"], "OUTSIDE_REQUESTED_REGIONS")

    def test_wrong_duplicate_or_unrelated_trio_is_rejected(self):
        for header in (HEADER.replace("mom", "sib"), HEADER.replace("dad", "kid"),
                       HEADER.rstrip() + "\tother\n"):
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                self.run_report([allele()], models(), header=header)

    def test_aliases_cannot_clobber_input(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.run_report([allele()], models(), extra=["--output", str(self.catalog)])
        self.assertTrue(self.catalog.read_text().startswith("allele_id\t"))


if __name__ == "__main__":
    unittest.main()
