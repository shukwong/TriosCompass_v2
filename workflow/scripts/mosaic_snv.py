"""Discover and classify autosomal trio mosaic SNV candidates from genome-wide VCFs and BAMs."""
import argparse
import bisect
import csv
import gzip
import logging
import math
import os
import tempfile
from collections import Counter, defaultdict, deque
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
MARKER_BP = 150
MIN_DP, MAX_DP = 20, 200
DEPTH_MODES = ("off", "mean", "pairwise", "mean_ci", "pairwise_ci")
MIN_ALT = 4
ERROR_RATE = 0.001
HET_RHO = 0.005
METRICS = ("dp", "ref", "alt", "other", "vaf", "ci_low", "ci_high", "alt_forward",
           "alt_reverse", "alt_end", "alt_mapq", "alt_bq", "alt_noisy", "phase")
HEADER = ["chrom", "pos", "ref", "alt", "sources", "classification", "tier", "reason"]
HEADER += [f"{role}_{field}" for role in ROLES for field in METRICS]
HEADER += ["mutect_filters", "mutect_status", "dv_state", "hc_state"]
HEADER += [role + "_marker_pos" for role in ROLES]
HEADER += [f"{role}_{field}" for role in ROLES for field in ("marker_vetoes", "ref_mapq")]
HEADER += [f"{role}_marker_{allele}" for role in ROLES for allele in ("ref", "alt")]
HEADER += ["phase_required_roles", "phase_marker_outside_region_roles"]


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


def marker_quality_reasons(sample, ix):
    """Quality checks for a proposed diploid REF/ALT phase marker."""
    _, depth, alt = genotype(sample, ix)
    reasons = []
    if depth < 20:
        reasons.append("low_depth")
    if alt is None:
        reasons.append("missing_alt_ad")
    elif depth and not 0.35 <= alt / depth <= 0.65:
        reasons.append("allele_balance")
    if sample.get("GQ") is None:
        reasons.append("missing_gq")
    elif sample["GQ"] < 20:
        reasons.append("low_gq")
    return reasons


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


def normalized_snv(start, ref, alt):
    """Reduce a padded one-base substitution, preserving the original FORMAT/AD index."""
    if len(ref) != len(alt):
        return None
    if len(ref) == 1:
        if ref != alt and ref in BASES and alt in BASES:
            return start, ref, alt
        return None
    for offset, (r, a) in enumerate(zip(ref, alt)):
        if r != a:
            if r in BASES and a in BASES and ref[offset + 1:] == alt[offset + 1:]:
                return start + offset, r, a
            break
    return None


def record_marker(sample, ix, key, source, anchors, calls):
    gt = sample.get("GT") or ()
    if len(gt) != 2 or None in gt:
        return
    pos, ref, alt = key
    pair = (ref, alt)
    # A split multi-allelic record can have 0/0 on a sibling ALT. Store dosages
    # per allele and caller so that this does not veto its 0/1 marker record.
    if ix not in gt:
        state = "absent"
    elif 0 in gt:
        anchors[pos].add(pair)
        reasons = marker_quality_reasons(sample, ix)
        calls[pos][source].update((pair, reason) for reason in reasons or ("ref_alt",))
        return
    else:
        state = "competing_genotype"
    calls[pos][source].add((pair, state))


def non_snv_span(rec, alt):
    """Reference interval affected by a competing allele, retaining an indel's anchor."""
    ref = rec.ref
    if alt in ("<NON_REF>", "<*>") or ref == alt:
        return None
    if alt == "*" or alt.startswith("<") or "[" in alt or "]" in alt:
        return rec.start, rec.stop
    # Joint VCFs can pad one ALT to the length of a sibling ALT. Exclude
    # unchanged flanks while retaining at least one base from each allele.
    end = len(ref)
    alt_end = len(alt)
    while min(end, alt_end) > 1 and ref[end - 1] == alt[alt_end - 1]:
        end -= 1
        alt_end -= 1
    start = 0
    while start + 1 < min(end, alt_end) and ref[start] == alt[start]:
        start += 1
    return rec.start + start, rec.start + end


def concordant_markers(anchors, calls, conflicts):
    confirmed = {}
    rejected = defaultdict(set)
    for pos, pairs in anchors.items():
        # Every called genotype and AD must agree. One balanced call with
        # observed GQ >= 20 is sufficient, including when the other GQ is missing.
        has_gq_support = False
        gq_failures = set()
        for source, votes in calls[pos].items():
            if len(pairs) > 1 or not any(pair in pairs for pair, _ in votes):
                rejected[pos].add(f"{source}.competing_genotype")
            for pair, state in votes:
                if pair in pairs:
                    if state == "ref_alt":
                        has_gq_support = True
                    elif state in ("missing_gq", "low_gq"):
                        gq_failures.add(f"{source}.{state}")
                    else:
                        reason = "competing_genotype" if state == "absent" else state
                        rejected[pos].add(f"{source}.{reason}")
                elif state != "absent":
                    rejected[pos].add(f"{source}.competing_genotype")
        if not has_gq_support and gq_failures:
            rejected[pos].update(gq_failures)
        if pos not in rejected:
            confirmed[pos], = pairs
    # Iterate only proposed marker positions even for a long symbolic deletion.
    positions = sorted(anchors)
    for start, end, source in conflicts:
        for pos in positions[bisect.bisect_left(positions, start):bisect.bisect_left(positions, end)]:
            rejected[pos].add(f"{source}.overlapping_non_snv")
            confirmed.pop(pos, None)
    return confirmed, rejected


def read_inputs(contig, lo, hi, streams, ids, contig_len, rho, *, marker_vetoes=None):
    evidence = defaultdict(AlleleEvidence)
    anchors = [defaultdict(set) for _ in ROLES]
    marker_calls = [defaultdict(lambda: defaultdict(set)) for _ in ROLES]
    conflicts = [[] for _ in ROLES]
    for name, vcf in streams:
        if contig not in vcf.header.contigs:
            continue
        pad = 0 if name == "M2" else 180
        # Indexed fetch includes records whose REF spans the left boundary.
        # Assign core ownership below using the actual substituted base.
        for rec in vcf.fetch(contig, max(0, lo - pad), min(contig_len, hi + pad)):
            samples = [rec.samples[s] for s in (ids[:1] if name == "M2" else ids)]
            for ix, alt in enumerate(rec.alts or (), 1):
                key = normalized_snv(rec.start, rec.ref, alt)
                if key is None:
                    if name != "M2":
                        span = non_snv_span(rec, alt)
                        if span is not None:
                            for sample, blocked in zip(samples, conflicts):
                                gt = sample.get("GT") or ()
                                if len(gt) == 2 and None not in gt and ix in gt:
                                    blocked.append((*span, name))
                    continue
                if name != "M2":
                    for sample, anchor, calls in zip(samples, anchors, marker_calls):
                        record_marker(sample, ix, key, name, anchor, calls)
                if not lo <= key[0] < hi:
                    continue
                data = evidence[key]
                if name == "M2":
                    _, n, a = genotype(samples[0], ix)
                    if a == 0:
                        if data.mutect_status == "absent":
                            data.mutect_status = "zero_alt_support"
                    elif n == 0 or a is None or a / n <= 0.50:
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
    confirmed = []
    for anchor, calls, blocked in zip(anchors, marker_calls, conflicts):
        accepted, rejected = concordant_markers(anchor, calls, blocked)
        confirmed.append(accepted)
        if marker_vetoes is not None:
            marker_vetoes.append(rejected)
    return selected, confirmed


def nearby_vetoes(pos, positions, rejected):
    """All rejected marker positions within 150 bp, excluding the candidate itself."""
    nearby = positions[bisect.bisect_left(positions, pos-MARKER_BP):bisect.bisect_right(positions, pos+MARKER_BP)]
    return "|".join(f"{p+1}={','.join(sorted(rejected[p]))}" for p in nearby if p != pos) or "."


def nearest_anchor(pos, positions, alleles):
    pivot = bisect.bisect_left(positions, pos)
    adjacent = [p for p in positions[max(0, pivot - 1):pivot + 2] if p != pos and abs(p - pos) <= MARKER_BP]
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
            if (read.flag & (4 | 256 | 512 | 1024 | 2048) or not MAPQ <= read.mapping_quality < 255
                    or read.reference_end is None):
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
    usable = [v for v in observations.values() if v[0] != "!" and MAPQ <= v[4] < 255]
    n = len(usable)
    ref_mapqs = [v[4] for v in usable if v[0] == ref]
    nr = len(ref_mapqs)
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
    result = dict(zip(METRICS, (
        n, nr, na, n - nr - na, round(na / n, 6) if n else 0.0, low, high,
        sum(v[3] for v in alt_reads), sum(not v[3] for v in alt_reads),
        sum(v[2] < 5 for v in alt_reads),
        median(v[4] for v in alt_reads) if na else 0,
        median([v[1] for v in alt_reads]) if na else 0,
        sum(v[5] > 3 for v in alt_reads), phase)))
    result["ref_mapq"] = median(ref_mapqs) if ref_mapqs else "."
    return result


def quality_reasons(person, error, min_alt=MIN_ALT):
    a = person["alt"]
    why = []
    if a < min_alt or error_llr(person["dp"], a, error) < 8:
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


def normalized_depth_ratios(depths, medians, carrier):
    """Ratios to mean-relative, child and opposite-parent depth, in that order."""
    other = 3 - carrier
    local = [d / m for d, m in zip(depths, medians)]
    mean = (local[0] + local[other]) / 2
    return tuple(local[carrier] / value if value else None for value in (mean, local[0], local[other]))


def mean_ratio_interval(carrier_count, relative_count, exposure_scale):
    """Wilson interval for the carrier share, transformed to a scaled depth ratio."""
    total = carrier_count + relative_count
    z = 1.96
    midpoint = (carrier_count + z*z / 2) / (total + z*z)
    half = z * math.sqrt(carrier_count * relative_count / total + z*z / 4) / (total + z*z)
    return tuple(exposure_scale * p / (1 - p) for p in (max(0, midpoint - half), midpoint + half))


def normalized_depth_intervals(depths, medians, carrier):
    """Mean-relative and two pairwise 95% intervals; each requires a measured denominator."""
    count = depths[carrier]
    child, other = 0, 3 - carrier
    weights = (1 / medians[child], 1 / medians[other])
    weighted = depths[child] * weights[0] + depths[other] * weights[1]
    mean_interval = None
    if weighted:
        # Match sum(d/m) and its Poisson variance sum(d/m²) to one scaled count.
        variance = depths[child] * weights[0]**2 + depths[other] * weights[1]**2
        effective_count = weighted**2 / variance
        scale = 2 * weighted / (variance * medians[carrier])
        mean_interval = mean_ratio_interval(count, effective_count, scale)
    pairs = tuple(mean_ratio_interval(count, depths[i], medians[i] / medians[carrier])
                  if depths[i] else None for i in (child, other))
    return (mean_interval, *pairs)


def relative_depth_outlier(ratios, intervals=None):
    # The inclusive boundaries can move by an ulp after normalization.
    for i, r in enumerate(ratios):
        if r < 0.7 - 1e-12 or r > 1.4 + 1e-12:
            if intervals is None or intervals[i][1] < 1 - 1e-12 or intervals[i][0] > 1 + 1e-12:
                return True
    return False


def available_mapq(value):
    if value in (None, "", ".", "NA", "nan"):
        return None
    mq = float(value)
    return mq if math.isfinite(mq) and 0 <= mq < 255 else None


def alt_mapq_reasons(person, role, minimum):
    if minimum is not None:
        mq = available_mapq(person.get("alt_mapq"))
        if mq is None:
            return [f"{role}_alt_mapq_unavailable"]
        if mq < minimum:
            return [f"{role}_alt_mapq_below_minimum"]
    return []


def classify(people, rho=HET_RHO, error=ERROR_RATE, *, min_child_alt=MIN_ALT, max_parental_alt=1,
             require_parent_phase=False, max_parent_depths=None, min_parent_balance_z=None,
             parent_relative_depth_mode="off", trio_depth_medians=None, min_parent_alt_mapq=None,
             min_child_alt_mapq=None):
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
        flags.extend("child_" + reason for reason in quality_reasons(child, error))
        if require_parent_phase and parent["phase"] != "partial_haplotype":
            flags.append("parent_phase_required")
        if max_parent_depths is not None and parent["dp"] > max_parent_depths[i]:
            flags.append("high_parent_depth")
        if min_parent_balance_z is not None and balance_z(parent["dp"], parent["alt"], rho) < min_parent_balance_z:
            flags.append("parent_balance_z_below_minimum")
        if parent_relative_depth_mode != "off":
            if trio_depth_medians is None or parent_relative_depth_mode not in DEPTH_MODES:
                raise ValueError("Relative parental depth gating requires a mode and three coverage medians")
            depths = [p["dp"] for p in people]
            ratios = normalized_depth_ratios(depths, trio_depth_medians, i + 1)
            contrasts = slice(0, 1) if parent_relative_depth_mode.startswith("mean") else slice(1, 3)
            intervals = None
            if parent_relative_depth_mode.endswith("_ci"):
                intervals = normalized_depth_intervals(depths, trio_depth_medians, i + 1)[contrasts]
            if relative_depth_outlier(ratios[contrasts], intervals):
                flags.append(f"parent_normalized_{parent_relative_depth_mode}_depth_outlier")
        flags.extend(alt_mapq_reasons(parent, "parent", min_parent_alt_mapq))
        label = ("paternal_mosaic", "maternal_mosaic")[i]
    elif paternal <= 1 and maternal <= 1 and max(father["vaf"], mother["vaf"]) <= 0.05:
        if not mosaic_shape(child, False, rho):
            if paternal + maternal:
                return "unresolved", "REVIEW", "single_parent_fragment"
            return "constitutional_de_novo", "REJECT", "child_consistent_with_heterozygosity"
        label = "child_mosaic"
        if not mosaic_shape(child, True, rho):
            flags.append("borderline_child_balance")
        flags.extend(quality_reasons(child, error, min_alt=min_child_alt))
        if max(paternal, maternal) > max_parental_alt:
            flags.append("parental_alt_above_limit")
        if paternal and maternal:
            flags.append("background_both_parents")
    else:
        if any(p["vaf"] >= 0.4 and not mosaic_shape(p, False, rho) for p in parents):
            return "inherited", "REJECT", "parent_supports_inheritance"
        return "unresolved", "REVIEW", "conflicting_trio_evidence"
    flags.extend(alt_mapq_reasons(child, "child", min_child_alt_mapq))
    return label, ("REVIEW" if flags else "PASS"), (",".join(flags) if flags else "passed")


def phase_required_roles(people, classification, tier, **options):
    """Identify the people whose measured phase is necessary for this origin and PASS."""
    if tier != "PASS":
        return []
    required = []
    for index, (role, person) in enumerate(zip(ROLES, people)):
        if person["phase"] == "uninformative":
            continue
        unphased = list(people)
        unphased[index] = dict(person, phase="uninformative")
        if classify(unphased, **options)[:2] != (classification, "PASS"):
            required.append(role)
    return required


def guard_candidate_phase(rows):
    """Demote dependent PASS calls using the exact nominated alleles in a sorted stream."""
    pending = deque()
    history = deque()
    noninherited = set()

    def finish(row):
        chrom, pos = row["chrom"], int(row["pos"])
        while history and (history[0][0] != chrom or history[0][1] < pos - MARKER_BP):
            noninherited.remove(history.popleft())
        # The same guard also runs at family gather, where a second role's
        # chosen marker can come from a different shard. Keep both reasons.
        if row["tier"] == "PASS" or row["reason"].startswith("candidate_phase_marker_"):
            required = (row.get("phase_required_roles") or ".").split(",")
            reasons = {r for r in row["reason"].split(",") if r.startswith("candidate_phase_marker_")}
            for role in ROLES:
                if role in required:
                    marker_pos = row.get(role + "_marker_pos")
                    if marker_pos in (None, "", "."):
                        raise ValueError(f"Missing required {role} phase marker at {chrom}:{pos}")
                    marker = (chrom, int(marker_pos),
                              row[role + "_marker_ref"], row[role + "_marker_alt"])
                    if marker in noninherited:
                        reasons.add("candidate_phase_marker_" + role)
            if reasons:
                row["tier"] = "REVIEW"
                row["reason"] = ",".join("candidate_phase_marker_" + role for role in ROLES
                                         if "candidate_phase_marker_" + role in reasons)
        return row

    for row in rows:
        chrom, pos = row["chrom"], int(row["pos"])
        while pending and (pending[0]["chrom"] != chrom or int(pending[0]["pos"]) < pos - MARKER_BP):
            yield finish(pending.popleft())
        if row["classification"] != "inherited":
            allele = chrom, pos, row["ref"], row["alt"]
            if allele in noninherited:
                raise ValueError(f"Duplicate nominated allele {chrom}:{pos} {row['ref']}>{row['alt']}")
            noninherited.add(allele)
            history.append(allele)
        pending.append(row)
    while pending:
        yield finish(pending.popleft())


class MissingDepthMedian(ValueError):
    """A requested sample lacks a measurable genome-wide baseline."""


def sample_depth_medians(path, samples):
    """Read positive finite autosomal median depths in pedigree order."""
    depths = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"sample", "autosomal_median_depth"}.issubset(reader.fieldnames or []):
            raise ValueError("Depth table requires sample and autosomal_median_depth columns")
        for row in reader:
            sample = row["sample"]
            if sample not in samples:
                continue
            raw = row["autosomal_median_depth"]
            if raw is None or raw.strip().lower() in ("", ".", "na", "nan"):
                raise MissingDepthMedian(f"Invalid or unavailable autosomal median depth for {sample}")
            try:
                depth = float(raw)
            except (TypeError, ValueError):
                raise ValueError(f"Invalid autosomal median depth for {sample}") from None
            if depth == 0:
                raise MissingDepthMedian(f"Zero autosomal median depth for {sample}")
            if not math.isfinite(depth) or depth < 0:
                raise ValueError(f"Invalid autosomal median depth for {sample}")
            if depths.setdefault(sample, depth) != depth:
                raise ValueError(f"Conflicting autosomal median depths for {sample}")
    missing = set(samples) - depths.keys()
    if missing:
        raise MissingDepthMedian("Missing autosomal median depth for " + ", ".join(sorted(missing)))
    return tuple(depths[sample] for sample in samples)


def parent_depth_limits(path, parents, ratio):
    """Absolute carrier depth limits in father/mother order."""
    return tuple(ratio * median for median in sample_depth_medians(path, parents))


def classified_rows(args):
    roles = [getattr(args, role + "_id") for role in ROLES]
    rho = getattr(args, "het_rho", HET_RHO)
    error = getattr(args, "error_rate", ERROR_RATE)
    if not (0 <= rho < 1 and 0 < error < 0.5):
        raise ValueError("Expected het_rho in [0,1) and error_rate in (0,0.5)")
    min_child_alt = getattr(args, "min_child_alt", MIN_ALT)
    max_parental_alt = getattr(args, "max_parental_alt", 1)
    require_parent_phase = getattr(args, "require_parent_phase", False)
    ratio = getattr(args, "max_parent_depth_ratio", None)
    depth_table = getattr(args, "parent_depth_table", None)
    min_parent_z = getattr(args, "min_parent_balance_z", None)
    relative_mode = getattr(args, "parent_relative_depth_mode", "off")
    trio_table = getattr(args, "trio_depth_table", None)
    min_parent_alt_mapq = getattr(args, "min_parent_alt_mapq", None)
    min_child_alt_mapq = getattr(args, "min_child_alt_mapq", None)
    if relative_mode not in DEPTH_MODES or (relative_mode != "off" and not trio_table):
        raise ValueError("Invalid parental relative depth mode or missing trio depth table for enabled gate")
    for name, floor in (("min_parent_alt_mapq", min_parent_alt_mapq), ("min_child_alt_mapq", min_child_alt_mapq)):
        if floor is not None and (type(floor) is not int or not 0 <= floor <= 254):
            raise ValueError(f"Expected {name} between 0 and 254")
    trio_medians = sample_depth_medians(trio_table, roles) if relative_mode != "off" else None
    if type(min_child_alt) is not int or not MIN_ALT <= min_child_alt <= MAX_DP:
        raise ValueError(f"Expected min_child_alt between {MIN_ALT} and {MAX_DP}")
    if type(max_parental_alt) is not int or max_parental_alt not in (0, 1):
        raise ValueError("Expected max_parental_alt of 0 or 1")
    if (ratio is None) != (depth_table is None):
        raise ValueError("Specify max_parent_depth_ratio and parent_depth_table together")
    if ratio is not None and (not math.isfinite(ratio) or ratio <= 0):
        raise ValueError("Expected positive finite max_parent_depth_ratio")
    if min_parent_z is not None and (not math.isfinite(min_parent_z) or min_parent_z < 0):
        raise ValueError("Expected nonnegative finite min_parent_balance_z")
    depth_limits = parent_depth_limits(depth_table, roles[1:], ratio) if depth_table is not None else None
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
                if name != "M2" and "GQ" not in vcf.header.formats:
                    logging.warning("%s VCF %s does not declare FORMAT/GQ; markers need GQ >=20 "
                                    "from another concordant caller", name, path)
                streams.append((name, vcf))
        if not streams:
            raise ValueError("Specify at least one variant discovery input")
        options = dict(rho=rho, error=error, min_child_alt=min_child_alt,
                       max_parental_alt=max_parental_alt, require_parent_phase=require_parent_phase,
                       max_parent_depths=depth_limits, min_parent_balance_z=min_parent_z,
                       parent_relative_depth_mode=relative_mode, trio_depth_medians=trio_medians,
                       min_parent_alt_mapq=min_parent_alt_mapq, min_child_alt_mapq=min_child_alt_mapq)
        for lo in range(first - 1, last, BLOCK):
            hi = min(lo + BLOCK, last)
            vetoes = []
            selected, anchors = read_inputs(chrom, lo, hi, streams, roles, length, rho, marker_vetoes=vetoes)
            if not selected:
                continue
            bases = fasta.fetch(chrom, lo, hi).upper()
            anchor_positions = [sorted(anchor) for anchor in anchors]
            veto_positions = [sorted(rejected) for rejected in vetoes]
            # Cap live fragment dictionaries in high-depth regions. Anchor selection still
            # sees the complete padded VCF block, regardless of evidence batch boundaries.
            for offset in range(0, len(selected), EVIDENCE_BATCH):
                batch = selected[offset:offset + EVIDENCE_BATCH]
                positions = sorted({key[0] for key, _ in batch})
                trio_by_allele = [[] for _ in batch]
                for bam, anchor, nearby, rejected, veto_pos in zip(bams, anchors, anchor_positions, vetoes, veto_positions):
                    markers = {p: nearest_anchor(p, nearby, anchor) for p in positions}
                    observations = evidence_at_sites(bam, chrom, positions, markers)
                    for ((pos, ref, alt), _), people in zip(batch, trio_by_allele):
                        marker = markers[pos]
                        person = measurements(observations[pos], ref, alt, marker)
                        person["marker_pos"] = marker[0] + 1 if marker is not None else "."
                        person["marker_ref"], person["marker_alt"] = marker[1] if marker is not None else (".", ".")
                        person["marker_vetoes"] = nearby_vetoes(pos, veto_pos, rejected)
                        people.append(person)
                    del observations
                for ((pos, ref, alt), data), people in zip(batch, trio_by_allele):
                    if bases[pos - lo] != ref:
                        raise ValueError(f"Reference mismatch at {chrom}:{pos + 1} ({ref})")
                    cls, tier, reason = classify(people, **options)
                    required = phase_required_roles(people, cls, tier, **options)
                    outside = [role for role, person in zip(ROLES, people)
                               if role in required and not first <= person["marker_pos"] <= last]
                    row = dict(chrom=chrom, pos=pos + 1, ref=ref, alt=alt, sources=",".join(data.nominations()),
                               classification=cls, tier=tier, reason=reason,
                               phase_required_roles=",".join(required) or ".",
                               phase_marker_outside_region_roles=",".join(outside) or ".",
                               mutect_filters=",".join(data.mutect_filters) or ".", mutect_status=data.mutect_status,
                               dv_state=data.family_states.get("DV", "absent"),
                               hc_state=data.family_states.get("HC", "absent"))
                    for role, person in zip(ROLES, people):
                        row.update({role + "_" + k: v for k, v in person.items()})
                    yield row


def run(args):
    writer = csv.DictWriter(args.handle, fieldnames=HEADER, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(guard_candidate_phase(classified_rows(args)))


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
    parser.add_argument("--min-child-alt", type=int, default=MIN_ALT,
                        help="Minimum child ALT fragments for child mosaic PASS (4–200, default 4)")
    parser.add_argument("--max-parental-alt", type=int, choices=(0, 1), default=1,
                        help="Maximum ALT fragments in each parent for child mosaic PASS (default 1)")
    parser.add_argument("--require-parent-phase", action="store_true",
                        help="Require partial parental haplotype evidence for transmitted-parent PASS")
    parser.add_argument("--max-parent-depth-ratio", type=float,
                        help="Maximum carrier fragment depth / sample autosomal median depth for parental PASS")
    parser.add_argument("--parent-depth-table", help="TSV with sample and autosomal_median_depth columns")
    parser.add_argument("--parent-relative-depth-mode", choices=DEPTH_MODES, default="off",
                        help="Gate on normalized depth outside [0.7, 1.4]; *_ci also requires its 95%% interval to exclude 1")
    parser.add_argument("--trio-depth-table", help="Genome-wide QC medians for child, father and mother")
    parser.add_argument("--min-parent-alt-mapq", type=int,
                        help="Minimum known median carrier ALT MAPQ for parental PASS (0–254)")
    parser.add_argument("--min-child-alt-mapq", type=int,
                        help="Minimum known median child ALT MAPQ for child or transmitted parental mosaic PASS (0–254)")
    parser.add_argument("--min-parent-balance-z", type=float,
                        help="Additional minimum parental imbalance z for PASS, including phase-supported calls")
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
