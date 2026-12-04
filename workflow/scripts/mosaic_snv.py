"""Discover and classify autosomal trio mosaic SNV candidates from genome-wide VCFs and BAMs."""
import argparse
import bisect
import csv
import gzip
import math
import os
import tempfile
from collections import Counter, defaultdict
from contextlib import ExitStack
from dataclasses import dataclass, field
from pathlib import Path
from statistics import median

import pysam


ROLES = ("child", "father", "mother")
BASES = frozenset("ACGT")
BLOCK = 65536
EVIDENCE_BATCH = 8
MAPQ = 30
BASEQ = 20
MIN_DP, MAX_DP = 20, 200
MIN_ALT = 4
ERROR_RATE = 0.001
HET_RHO = 0.005
METRICS = ("dp", "ref", "alt", "other", "vaf", "ci_low", "ci_high", "alt_forward",
           "alt_reverse", "alt_end", "alt_mapq", "alt_bq", "alt_noisy", "phase")
HEADER = ["chrom", "pos", "ref", "alt", "sources", "classification", "tier", "reason"]
HEADER += [f"{role}_{field}" for role in ROLES for field in METRICS]
HEADER += ["mutect_filters", "mutect_status", "dv_state", "hc_state"]


def balance_z(n, alt, rho=HET_RHO):
    """Standardized deficiency from a heterozygote under a beta-binomial variance."""
    if n == 0:
        return 0.0
    return (0.5 * n - alt) / math.sqrt(n * 0.25 * (1 + (n - 1) * rho))


def error_llr(n, alt, error=ERROR_RATE):
    """Maximized ALT fraction versus the nominal fragment error probability, in natural log units."""
    if not n or alt / n <= error:
        return 0.0
    p = alt / n
    return (alt * math.log(p / error) +
            ((n - alt) * math.log((1 - p) / (1 - error)) if alt < n else 0.0))


def genotype(sample, allele_index):
    gt = sample.get("GT") or ()
    ad = sample.get("AD") or ()
    a = ad[allele_index] if len(ad) > allele_index else None
    n = sum(i for i in ad if i is not None)
    return gt, n, a


def is_anchor(sample, ix):
    gt, n, a = genotype(sample, ix)
    gq = sample.get("GQ")
    return (len(gt) == 2 and 0 in gt and ix in gt and n >= 20 and a is not None
            and 0.35 <= a / n <= 0.65 and (gq is None or gq >= 20))


def family_state(samples, ix, rho=HET_RHO):
    """Broad prefilter. One credible source is enough to trigger BAM remeasurement."""
    child_gt, _, _ = genotype(samples[0], ix)
    for sample in samples[1:]:
        gt, n, alt = genotype(sample, ix)
        gq = sample.get("GQ")
        genotype_ok = len(gt) == 2 and None not in gt and (gq is None or gq >= 10)
        if (genotype_ok and ix in gt and n >= (20 if gq is None else 10)
                and alt is not None and alt / n >= 0.4
                and (gt.count(ix) == 2 or balance_z(n, alt, rho) < 1.5)):
            return "inherited"
    if len(child_gt) == 2 and None not in child_gt and child_gt.count(ix) == 1:
        return "candidate"
    return "unknown"


@dataclass
class AlleleEvidence:
    family_states: dict = field(default_factory=dict)
    mutect_status: str = "absent"
    mutect_filters: tuple = ()

    def nominations(self):
        routes = [name for name, state in self.family_states.items() if state == "candidate"]
        # Either joint caller can rescue a candidate. Ordinary inheritance from a joint
        # caller vetoes a Mutect2-only nomination.
        if self.mutect_status == "eligible" and (routes or "inherited" not in self.family_states.values()):
            routes.append("M2")
        return sorted(routes)


def read_inputs(contig, lo, hi, streams, ids, contig_len, rho):
    evidence = defaultdict(AlleleEvidence)
    anchors = [dict() for _ in ROLES]
    for name, vcf in streams:
        if contig not in vcf.header.contigs:
            continue
        pad = 0 if name == "M2" else 180
        for rec in vcf.fetch(contig, max(0, lo - pad), min(contig_len, hi + pad)):
            if rec.ref not in BASES:
                continue
            samples = [rec.samples[s] for s in (ids[:1] if name == "M2" else ids)]
            for ix, alt in enumerate(rec.alts or (), 1):
                if alt not in BASES or alt == rec.ref:
                    continue
                if name != "M2":
                    for anchor, sample in zip(anchors, samples):
                        if is_anchor(sample, ix):
                            pair = (rec.ref, alt)
                            # Do not phase through discordant marker genotypes across callers.
                            if anchor.setdefault(rec.start, pair) != pair:
                                anchor[rec.start] = None
                if not lo <= rec.start < hi:
                    continue
                data = evidence[rec.start, rec.ref, alt]
                if name == "M2":
                    _, n, a = genotype(samples[0], ix)
                    if n == 0 or a is None or a / n <= 0.50:
                        data.mutect_status = "eligible"
                    elif data.mutect_status != "eligible":
                        data.mutect_status = "above_child_af_cutoff"
                    data.mutect_filters = tuple(sorted(set(data.mutect_filters).union(rec.filter)))
                else:
                    state = family_state(samples, ix, rho)
                    prior = data.family_states.get(name, "unknown")
                    if prior == "unknown" or state == "candidate":
                        data.family_states[name] = state
    selected = [(key, data) for key, data in sorted(evidence.items()) if data.nominations()]
    anchors = [{pos: pair for pos, pair in anchor.items() if pair is not None} for anchor in anchors]
    return selected, anchors


def nearest_anchor(pos, positions, alleles):
    pivot = bisect.bisect_left(positions, pos)
    adjacent = [p for p in positions[max(0, pivot - 1):pivot + 2] if p != pos and abs(p - pos) <= 150]
    if adjacent:
        marker = min(adjacent, key=lambda p: (abs(p - pos), p))
        return marker, alleles[marker]
    return None


def aligned_query_index(read, pos):
    """Map one reference coordinate through the CIGAR without allocating all aligned pairs."""
    r = read.reference_start
    q = 0
    for op, length in read.cigartuples or ():
        if op in (0, 7, 8):
            if r <= pos < r + length:
                return q + pos - r
            r += length
            q += length
        elif op in (2, 3):
            if r <= pos < r + length:
                return None
            r += length
        elif op in (1, 4):
            q += length
    return None


def evidence_at_sites(bam, chrom, positions, markers):
    # Subclusters avoid decompressing an entire sparse 64-kb block for a single allele.
    reads = {p: {} for p in positions}
    groups = []
    for pos in positions:
        if not groups or pos - groups[-1][-1] > 2048:
            groups.append([])
        groups[-1].append(pos)
    for group in groups:
        # A marker can be covered only by the mate. Fetch both coordinates and link
        # high-quality observations by read group and template name, once per fragment.
        target_positions = set(group)
        marker_calls = {markers[pos][0]: {} for pos in group if markers[pos] is not None}
        points = sorted(target_positions.union(marker_calls))
        for read in bam.fetch(chrom, points[0], points[-1] + 1):
            if read.flag & (4 | 256 | 512 | 1024 | 2048) or read.mapping_quality < MAPQ or read.reference_end is None:
                continue
            left = bisect.bisect_left(points, read.reference_start)
            right = bisect.bisect_left(points, read.reference_end)
            if left == right:
                continue
            seq, quals = read.query_sequence, read.query_qualities
            if seq is None or quals is None:
                continue
            key = (read.get_tag("RG") if read.has_tag("RG") else "", read.query_name)
            nm = read.get_tag("NM") if read.has_tag("NM") else 0
            for pos in points[left:right]:
                q = aligned_query_index(read, pos)
                if q is None or quals[q] < BASEQ or seq[q] not in BASES:
                    continue
                base = seq[q]
                if pos in marker_calls:
                    calls = marker_calls[pos]
                    if calls.setdefault(key, base) != base:
                        calls[key] = "!"
                if pos in target_positions:
                    end = min(q - read.query_alignment_start, read.query_alignment_end - 1 - q)
                    obs = (base, int(quals[q]), end, not read.is_reverse, read.mapping_quality, nm, "")
                    prev = reads[pos].get(key)
                    if prev is None:
                        reads[pos][key] = obs
                    elif prev[0] != base:
                        reads[pos][key] = ("!",)
                    else:
                        reads[pos][key] = max(prev, obs, key=lambda o: (o[1], o[2], o[4]))
        for pos in group:
            marker = markers[pos]
            if marker is None:
                continue
            for key, obs in reads[pos].items():
                linked = marker_calls[marker[0]].get(key)
                if obs[0] != "!" and linked in marker[1]:
                    reads[pos][key] = obs[:6] + (linked,)
    return reads


def wilson(alt, n):
    if not n:
        return ".", "."
    z2 = 1.96 ** 2
    center = (alt + z2 / 2) / (n + z2)
    half = 1.96 / (n + z2) * math.sqrt(alt * (1 - alt / n) + z2 / 4)
    return round(max(0, center - half), 5), round(min(1, center + half), 5)


def measurements(observations, ref, alt, marker):
    usable = [v for v in observations.values() if v[0] != "!"]
    n = len(usable)
    nr = sum(v[0] == ref for v in usable)
    alt_reads = [v for v in usable if v[0] == alt]
    na = len(alt_reads)
    low, high = wilson(na, n)
    phase = "uninformative"
    if marker is not None:
        links = Counter((v[0], v[6]) for v in usable if v[6])
        for same, other in (marker[1], marker[1][::-1]):
            if links[alt, same] >= 3 and links[alt, other] == 0 and links[ref, other] >= 3:
                if links[ref, same] >= 3:
                    phase = "partial_haplotype"
                elif links[ref, same] == 0 and links[alt, same] >= 8 and links[ref, other] >= 8:
                    phase = "complete_haplotype"
    return dict(zip(METRICS, (
        n, nr, na, n - nr - na, round(na / n, 6) if n else 0.0, low, high,
        sum(v[3] for v in alt_reads), sum(not v[3] for v in alt_reads),
        sum(v[2] < 5 for v in alt_reads),
        median([v[4] for v in alt_reads]) if na else 0,
        median([v[1] for v in alt_reads]) if na else 0,
        sum(v[5] > 3 for v in alt_reads), phase)))


def quality_reasons(person, error):
    a = person["alt"]
    why = []
    if a < MIN_ALT or error_llr(person["dp"], a, error) < 8:
        why.append("weak_alt_support")
    if not (person["alt_forward"] and person["alt_reverse"]):
        why.append("single_strand")
    if a and (person["alt_end"] > a / 2 or person["alt_noisy"] > a / 2):
        why.append("read_context")
    return why


def mosaic_shape(e, strict, rho):
    if e["vaf"] > 0.5 or e["phase"] == "complete_haplotype":
        return False
    return (e["phase"] == "partial_haplotype" or
            balance_z(e["dp"], e["alt"], rho) >= (3.0 if strict else 1.6))


def classify(people, rho=HET_RHO, error=ERROR_RATE):
    child, father, mother = people
    if any(p["dp"] < 8 or p["dp"] >= 2000 for p in people):
        return "unresolved", "REVIEW", "insufficient_or_extreme_depth"
    if child["alt"] < 2:
        return "artifact", "REJECT", "insufficient_child_alt"
    flags = []
    if any(p["dp"] < MIN_DP or p["dp"] > MAX_DP for p in people):
        flags.append("depth")
    if any(p["other"] >= max(3, 0.05 * p["dp"]) for p in people):
        flags.append("multiallelic_evidence")
    paternal, maternal = father["alt"], mother["alt"]
    child_het = (0.25 <= child["vaf"] <= 0.75 and
                 abs(balance_z(child["dp"], child["alt"], rho)) <= 3 and
                 child["phase"] != "partial_haplotype")
    parents = (father, mother)
    plausible_transmitting = []
    for i, (parent, other) in enumerate((parents, parents[::-1])):
        if parent["alt"] >= 2 and (other["alt"] <= 1 and other["vaf"] <= 0.05):
            plausible_transmitting.append((i, parent))
    if child_het and plausible_transmitting:
        i, parent = plausible_transmitting[0]
        if not mosaic_shape(parent, False, rho):
            return "inherited", "REJECT", "parent_consistent_with_heterozygosity"
        if not mosaic_shape(parent, True, rho):
            flags.append("borderline_parent_balance")
        if mosaic_shape(child, False, rho):
            flags.append("borderline_child_balance")
        flags.extend(quality_reasons(parent, error))
        label = ("paternal_mosaic", "maternal_mosaic")[i]
    elif paternal <= 1 and maternal <= 1 and max(father["vaf"], mother["vaf"]) <= 0.05:
        if not mosaic_shape(child, False, rho):
            if paternal + maternal:
                return "unresolved", "REVIEW", "single_parent_fragment"
            return "constitutional_de_novo", "REJECT", "child_consistent_with_heterozygosity"
        label = "child_mosaic"
        if not mosaic_shape(child, True, rho):
            flags.append("borderline_child_balance")
        flags.extend(quality_reasons(child, error))
        if paternal and maternal:
            flags.append("background_both_parents")
    else:
        if any(p["vaf"] >= 0.4 and not mosaic_shape(p, False, rho) for p in parents):
            return "inherited", "REJECT", "parent_supports_inheritance"
        return "unresolved", "REVIEW", "conflicting_trio_evidence"
    return label, ("REVIEW" if flags else "PASS"), (",".join(flags) if flags else "passed")


def run(args):
    roles = [getattr(args, role + "_id") for role in ROLES]
    rho = getattr(args, "het_rho", HET_RHO)
    error = getattr(args, "error_rate", ERROR_RATE)
    if not (0 <= rho < 1 and 0 < error < 0.5):
        raise ValueError("Expected het_rho in [0,1) and error_rate in (0,0.5)")
    if len(set(roles)) != 3:
        raise ValueError("Expected three distinct pedigree sample IDs")
    with ExitStack() as stack:
        fasta = stack.enter_context(pysam.FastaFile(args.reference))
        chrom, sep, bounds = args.region.partition(":")
        if chrom.removeprefix("chr") not in {str(i) for i in range(1, 23)}:
            raise ValueError(f"Expected a human autosome, got {chrom}")
        length = fasta.get_reference_length(chrom)
        if sep:
            first, last = (int(x) for x in bounds.split("-"))
        else:
            first, last = 1, length
        if not 1 <= first <= last <= length:
            raise ValueError(f"Invalid region {args.region}")
        bams = []
        for role in ROLES:
            bam = stack.enter_context(pysam.AlignmentFile(
                getattr(args, role + "_bam"), "rb", reference_filename=args.reference,
                index_filename=getattr(args, role + "_index")))
            if bam.get_reference_length(chrom) != length:
                raise ValueError(f"Reference length differs for {role} on {chrom}")
            groups = bam.header.to_dict().get("RG", [])
            samples = {group.get("SM") for group in groups}
            if samples != {getattr(args, role + "_id")}:
                raise ValueError(f"{role} BAM read groups identify {samples}, expected {getattr(args, role + '_id')}")
            bam.check_index()
            bams.append(bam)
        streams = []
        for name, path in (("M2", args.mutect), ("DV", args.dv), ("HC", args.hc)):
            if path:
                vcf = stack.enter_context(pysam.VariantFile(path))
                required = roles[:1] if name == "M2" else roles
                if not set(required).issubset(vcf.header.samples):
                    raise ValueError(f"Missing {name} sample(s) from {required}")
                if chrom not in vcf.header.contigs:
                    raise ValueError(f"Missing required contig {chrom} in {name} VCF header")
                streams.append((name, vcf))
        if not streams:
            raise ValueError("Specify at least one variant discovery input")
        writer = csv.DictWriter(args.handle, fieldnames=HEADER, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for lo in range(first - 1, last, BLOCK):
            hi = min(lo + BLOCK, last)
            selected, anchors = read_inputs(chrom, lo, hi, streams, roles, length, rho)
            if not selected:
                continue
            bases = fasta.fetch(chrom, lo, hi).upper()
            anchor_positions = [sorted(anchor) for anchor in anchors]
            # Cap live fragment dictionaries in high-depth regions. Anchor selection still
            # sees the complete padded VCF block, regardless of evidence batch boundaries.
            for offset in range(0, len(selected), EVIDENCE_BATCH):
                batch = selected[offset:offset + EVIDENCE_BATCH]
                positions = sorted({key[0] for key, _ in batch})
                trio_by_allele = [[] for _ in batch]
                for bam, anchor, nearby in zip(bams, anchors, anchor_positions):
                    markers = {p: nearest_anchor(p, nearby, anchor) for p in positions}
                    observations = evidence_at_sites(bam, chrom, positions, markers)
                    for ((pos, ref, alt), _), people in zip(batch, trio_by_allele):
                        people.append(measurements(observations[pos], ref, alt, markers[pos]))
                    del observations
                for ((pos, ref, alt), data), people in zip(batch, trio_by_allele):
                    if bases[pos - lo] != ref:
                        raise ValueError(f"Reference mismatch at {chrom}:{pos + 1} ({ref})")
                    cls, tier, reason = classify(people, rho, error)
                    row = dict(chrom=chrom, pos=pos + 1, ref=ref, alt=alt, sources=",".join(data.nominations()),
                               classification=cls, tier=tier, reason=reason,
                               mutect_filters=",".join(data.mutect_filters) or ".", mutect_status=data.mutect_status,
                               dv_state=data.family_states.get("DV", "absent"),
                               hc_state=data.family_states.get("HC", "absent"))
                    for role, person in zip(ROLES, people):
                        row.update({role + "_" + k: v for k, v in person.items()})
                    writer.writerow(row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("region", "reference", "output"):
        parser.add_argument("--" + arg, required=True)
    for role in ROLES:
        for suffix in ("id", "bam", "index"):
            parser.add_argument("--" + role + "-" + suffix, required=suffix != "index")
    for source in ("mutect", "dv", "hc"):
        parser.add_argument("--" + source)
    parser.add_argument("--het-rho", type=float, default=HET_RHO,
                        help="Prespecified heterozygote beta-binomial overdispersion (default 0.005)")
    parser.add_argument("--error-rate", type=float, default=ERROR_RATE,
                        help="Prespecified per-ALT fragment error probability (default 0.001)")
    args = parser.parse_args()
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    fd, temp = tempfile.mkstemp(prefix=out.name + ".", dir=out.parent)
    os.close(fd)
    try:
        opener = gzip.open if out.suffix == ".gz" else open
        with opener(temp, "wt") as stream:
            args.handle = stream
            run(args)
        os.replace(temp, out)
    finally:
        if os.path.exists(temp):
            os.unlink(temp)


if __name__ == "__main__":
    main()
