"""Annotate biallelic candidates with strand evidence from the PED child's original GATK gVCF."""
import argparse
from contextlib import ExitStack
import math
import re

import pysam


REFERENCE_PLACEHOLDERS = {"<NON_REF>", "<*>", "."}
INFO_FIELDS = (
    ("CHILD_FS", "Float", "Child-only Phred-scaled two-sided Fisher strand score derived from GATK FORMAT/SB"),
    ("CHILD_SOR", "Float", "Child-only symmetric strand odds ratio derived from GATK FORMAT/SB"),
    ("CHILD_ALT_STRAND_MIN", "Integer", "Minimum of child forward and reverse alternate-allele read counts"),
)


def _usable_counts(counts):
    return (isinstance(counts, (list, tuple)) and len(counts) == 4 and
            all(type(x) is int and x >= 0 for x in counts) and any(counts))


def child_strand_metrics(counts):
    """Return FS, SOR and the smaller ALT strand count for a usable GATK SB table."""
    if not _usable_counts(counts):
        return None
    alt_fw, alt_rv = counts[2:]
    total = sum(counts)
    # GATK FisherStrand normalizes to ~200 observations only once the sum exceeds 400.
    table = [int(x / (total / 200.0)) for x in counts] if total > 400 else counts
    a, b, c, d = table
    ref_total, alt_total, forward = a + b, c + d, a + c
    denom = math.comb(ref_total + alt_total, forward)
    numerators = [math.comb(ref_total, i) * math.comb(alt_total, forward - i)
                  for i in range(max(0, forward - alt_total), min(forward, ref_total) + 1)]
    observed = math.comb(ref_total, a) * math.comb(alt_total, c)
    # Match GATK FisherExactTest's relative tolerance on the log-probability.
    cutoff = math.log(observed / denom) * (1 - 1e-6)
    prob = sum(n for n in numerators if math.log(n / denom) <= cutoff) / denom
    fs = abs(-10 * math.log10(prob))
    a, b, c, d = (x + 1 for x in counts)
    odds = (a / b) * (d / c)
    ref_ratio = min(a, b) / max(a, b)
    alt_ratio = min(c, d) / max(c, d)
    sor = math.log(odds + 1 / odds) + math.log(ref_ratio) - math.log(alt_ratio)
    return round(fs, 3), round(sor, 3), min(alt_fw, alt_rv)


def search_end(fasta, allele):
    """Rightmost span to inspect for an equivalent representation of a left-normalized allele."""
    chrom, pos, ref, alt = allele
    end = pos + len(ref) - 1
    if fasta.fetch(chrom, pos - 1, end).upper() != ref:
        raise ValueError(f"Reference mismatch for {chrom}:{pos} {ref}>{alt} in {fasta.filename!r}")
    if len(ref) == len(alt):
        return end
    # Shifting one base preserves the edited sequence iff REF and ALT have the same first base.
    # Their new last base is the next reference base. There is no fixed repeat-length cutoff.
    while ref[0] == alt[0]:
        following = fasta.fetch(chrom, end, end + 4096).upper()
        if not following:
            break
        for base in following:
            if ref[0] != alt[0]:
                break
            ref, alt = ref[1:] + base, alt[1:] + base
            end += 1
    return end


def equivalent(fasta, allele, rec, source_alt):
    """Compare the two edited sequences across the union of their reference spans."""
    chrom, pos, ref, alt = allele
    if not re.fullmatch("[ACGTN]+", source_alt) or len(alt) - len(ref) != len(source_alt) - len(rec.ref):
        return False
    lo, hi = min(pos, rec.pos), max(pos + len(ref), rec.pos + len(rec.ref))
    sequence = fasta.fetch(chrom, lo - 1, hi - 1).upper()
    if sequence[rec.pos - lo:rec.pos - lo + len(rec.ref)] != rec.ref.upper():
        raise ValueError(f"Source REF disagrees with FASTA at {chrom}:{rec.pos} ({rec.ref})")
    reviewed = sequence[:pos - lo] + alt + sequence[pos - lo + len(ref):]
    original = sequence[:rec.pos - lo] + source_alt + sequence[rec.pos - lo + len(rec.ref):]
    return original == reviewed


class ChildStrandSource:
    """Look up allele-specific counts in an original, single-sample, indexed GATK gVCF."""

    def __init__(self, child_gvcf, child, reference=None):
        self.path = str(child_gvcf)
        self.child = child
        self.reference = str(reference) if reference else None

    def __enter__(self):
        with ExitStack() as stack:
            self.vcf = stack.enter_context(pysam.VariantFile(self.path))
            if list(self.vcf.header.samples) != [self.child]:
                raise ValueError(f"{self.path}: expected only PED child {self.child!r}, "
                                 f"found {list(self.vcf.header.samples)!r}")
            sb = self.vcf.header.formats.get("SB")
            if sb is None or sb.number != 4 or sb.type != "Integer":
                raise ValueError(f"{self.path}: child gVCF must declare FORMAT/SB with Number=4, Type=Integer")
            if self.vcf.index is None:
                raise ValueError(f"{self.path}: an indexed child gVCF (.tbi or .csi) is required")
            self.fasta = stack.enter_context(pysam.FastaFile(self.reference)) if self.reference else None
            self.resources = stack.pop_all()
        return self

    def __exit__(self, *exc_info):
        self.resources.close()

    def lookup(self, chrom, pos, ref, alt):
        """Find a unique concrete ALT matching this 1-based, left-normalized candidate."""
        ref, alt = ref.upper(), alt.upper()
        if not re.fullmatch("[ACGTN]+", ref) or not re.fullmatch("[ACGTN]+", alt):
            return None
        if chrom not in self.vcf.header.contigs:
            return None
        allele = chrom, pos, ref, alt
        end = search_end(self.fasta, allele) if self.fasta else pos + len(ref) - 1
        result = None
        found = False
        for rec in self.vcf.fetch(chrom, pos - 1, end):
            alts = [a.upper() for a in rec.alts or () if a.upper() not in REFERENCE_PLACEHOLDERS]
            for source_alt in alts:
                same = pos == rec.pos and ref == rec.ref.upper() and alt == source_alt
                if not same and not (self.fasta and equivalent(self.fasta, allele, rec, source_alt)):
                    continue
                # SB pools every non-reference allele, including a spanning deletion.
                if found or len(alts) != 1:
                    return None
                found = True
                result = rec.samples[self.child].get("SB")
        return result if _usable_counts(result) else None


def _annotation_header(header):
    header = header.copy()
    for name, typ, description in INFO_FIELDS:
        if name not in header.info:
            header.info.add(name, 1, typ, description)
        elif header.info[name].number != 1 or header.info[name].type != typ:
            raise ValueError(f"Incompatible input INFO/{name} definition")
    if "SB" not in header.formats:
        header.formats.add("SB", 4, "Integer", "Per-sample strand counts: REF forward, REF reverse, ALT forward, ALT reverse")
    elif header.formats["SB"].number != 4 or header.formats["SB"].type != "Integer":
        raise ValueError("Incompatible input FORMAT/SB definition")
    return header


def annotate_vcf(input_vcf, output_vcf, child_gvcf, child, reference=None):
    """Write an annotated VCF retaining each input record, sample, and existing site score."""
    mode = "wz" if str(output_vcf).endswith(".gz") else "w"
    with ChildStrandSource(child_gvcf, child, reference) as source, pysam.VariantFile(str(input_vcf)) as inp:
        if child not in inp.header.samples:
            raise ValueError(f"{input_vcf}: PED child {child!r} missing from candidate VCF")
        header = _annotation_header(inp.header)
        with pysam.VariantFile(str(output_vcf), mode, header=header) as out:
            for rec in inp:
                rec.translate(header)
                counts = None
                if rec.alts and len(rec.alts) == 1:
                    counts = source.lookup(rec.chrom, rec.pos, rec.ref, rec.alts[0])
                metrics = child_strand_metrics(counts)
                if metrics is not None:
                    rec.samples[child]["SB"] = counts
                    for (key, _, _), value in zip(INFO_FIELDS, metrics):
                        rec.info[key] = value
                else:
                    # An upstream normalization may have split a pooled table across ALTs.
                    if "SB" in rec.format:
                        rec.samples[child]["SB"] = (None,) * 4
                    for key, _, _ in INFO_FIELDS:
                        if key in rec.info:
                            del rec.info[key]
                out.write(rec)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Candidate VCF containing the PED child")
    parser.add_argument("--output", required=True, help="Annotated .vcf or .vcf.gz")
    parser.add_argument("--gvcf", required=True, help="Original indexed single-sample GATK child gVCF")
    parser.add_argument("--child", required=True, help="Exact PED child sample ID")
    parser.add_argument("--reference", help="Indexed original FASTA for matching equivalent normalized alleles")
    args = parser.parse_args()
    annotate_vcf(args.input, args.output, args.gvcf, args.child, args.reference)


if __name__ == "__main__":
    main()
