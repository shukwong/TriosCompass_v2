#!/usr/bin/env python3
"""Match GraphTyper2 trio evidence to distinct SV alleles and flag discordant calls.

The aggregated call selects from the underlying models and is not an extra vote.
The report preserves every catalog row, including alleles omitted by GraphTyper2.
"""
import argparse
import csv
import gzip
import os
from collections import defaultdict
from pathlib import Path
import re
import sys

from sv_identity import inversion_strands

ROLES = ("father", "mother", "child")
MODELS = ("AGGREGATED", "BREAKPOINT", "BREAKPOINT1", "BREAKPOINT2", "COVERAGE")
REQUIRED = {
    "DEL": ("AGGREGATED", "BREAKPOINT", "COVERAGE"),
    "DUP": ("AGGREGATED", "BREAKPOINT1", "BREAKPOINT2", "COVERAGE"),
    "INS": ("AGGREGATED", "BREAKPOINT1", "BREAKPOINT2"),
    "INV": ("AGGREGATED", "BREAKPOINT1", "BREAKPOINT2"),
}
FIELDS = ("GT", "GQ", "FT", "AD")
CATALOG = ("allele_id", "cluster_id", "chrom", "pos", "end", "svtype", "svlen",
           "ref", "alt", "callers", "sources", "status", "reason")
OPTIONAL_CATALOG = ("junction_sequence", "orientation")
IDENTITY_INFO = {"SVTYPE", "CHR2", "END", "SVLEN", "OLD_VARIANT_ID", "SVMODEL", "SVSIZE",
                 "SVINSSEQ", "INSSEQ", "SEQ", "SVINSLEN", "LEFT_SVINSSEQ", "RIGHT_SVINSSEQ",
                 "INV3", "INV5", "STRANDS"}
VCF_COLUMNS = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split()


def site_key(chrom, pos, svtype, end, svlen):
    """GraphTyper2 can change the END of an insertion and the sign of SVLEN."""
    pos, length = int(pos), abs(int(svlen))
    svtype = svtype.split(":")[0]
    end = int(end)
    # Catalog DEL, DUP and INV lengths are the span between their breakpoints.
    valid_end = end in (pos, pos + 1) if svtype == "INS" else end == pos + length
    if pos < 1 or not length or not valid_end:
        raise ValueError("Invalid site coordinates")
    return chrom, pos, svtype, None if svtype == "INS" else end, length


def catalog(path):
    # A sequence-resolved REF can exceed csv's 128 KiB default field limit.
    csv.field_size_limit(sys.maxsize)
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = reader.fieldnames or []
        if set(CATALOG) - set(header) or len(set(header)) != len(header):
            raise ValueError(f"Missing or duplicate column in {path}")
        rows = list(reader)
    ids = set()
    matches = defaultdict(dict)
    for row in rows:
        if None in row or None in row.values() or row["status"] not in {"READY", "REVIEW"}:
            raise ValueError(f"Invalid catalog entry in {path}")
        key = row["allele_id"]
        if not key or key == "." or re.search(r"[\s;]", key) or key in ids:
            raise ValueError(f"Invalid or duplicate allele_id {key!r}")
        ids.add(key)
        if row["status"] == "READY":
            try:
                coords = site_key(row["chrom"], row["pos"], row["svtype"], row["end"], row["svlen"])
            except ValueError as exc:
                raise ValueError(f"Invalid coordinates for {key}") from exc
            matches[coords][key] = row
    return rows, matches


def consistent_allele(row, ref, alt, info):
    """An ID or unique coordinate match cannot override contradictory allele evidence."""
    if info.get("CHR2", row["chrom"]) != row["chrom"]:
        return False
    kind = row["svtype"].split(":")[0]
    length = str(abs(int(row["svlen"])))
    expected_ref, expected_alt = row["ref"].upper(), row["alt"].upper()
    if alt.startswith("<"):
        # GraphTyper2 2.7.7 uses REF=N even for sequence-resolved input.
        allowed = {f"<{kind}>", f"<{kind}:SVSIZE={length}:{info['SVMODEL']}>"}
        if kind == "DUP":
            allowed.add("<DUP:TANDEM>")
        if alt not in allowed or ref.upper() not in ("N", expected_ref[:1], expected_ref):
            return False
    elif (ref.upper(), alt.upper()) != (expected_ref, expected_alt):
        return False

    if "SVSIZE" in info and info["SVSIZE"] != length:
        return False
    if kind == "INS":
        # SEQ in GraphTyper excludes the anchor. Check every supplied sequence,
        # including an explicit ALT paired with disagreeing INFO annotations.
        inserted = expected_alt[len(expected_ref):] if expected_alt.startswith(expected_ref) else None
        if any(info[tag].upper() != inserted for tag in ("SEQ", "SVINSSEQ", "INSSEQ") if tag in info):
            return False
        if "SVINSLEN" in info and info["SVINSLEN"] != length:
            return False
    else:
        junction = row.get("junction_sequence", ".").upper()
        if any(info[tag].upper() != junction or junction == "." for tag in ("SVINSSEQ", "INSSEQ") if tag in info):
            return False
        if "SVINSLEN" in info and info["SVINSLEN"] != str(0 if junction == "." else len(junction)):
            return False
    if "LEFT_SVINSSEQ" in info or "RIGHT_SVINSSEQ" in info:
        return False
    direction = row.get("orientation", ".")
    for flag, strand in (("INV3", "++"), ("INV5", "--")):
        if flag in info and (info[flag] or kind != "INV" or direction != strand):
            return False
    if kind == "INV" and "STRANDS" in info:
        try:
            strands = inversion_strands(info["STRANDS"])
        except ValueError:
            return False
        # Smoove may describe both junctions of an inversion in a single record.
        if strands != ({"++", "--"} if direction == "." else {direction}):
            return False
    return True


def identity_hints(ref, alt, info):
    """Collect independent type and size claims before trusting a site key."""
    kinds = {info.get("SVTYPE", "").split(":")[0]}
    sizes = [info.get("SVLEN", ""), info.get("SVSIZE", "")]
    if alt.startswith("<") and alt.endswith(">"):
        kind, *annotations = alt[1:-1].split(":")
        kinds.add(kind)
        sizes.extend(tag[7:] for tag in annotations if tag.startswith("SVSIZE="))
    elif re.fullmatch("[ACGTN]+", alt, re.I) and re.fullmatch("[ACGTN]+", ref, re.I):
        if len(alt) != len(ref) and (alt.upper().startswith(ref.upper()) or ref.upper().startswith(alt.upper())):
            kinds.add("INS" if len(alt) > len(ref) else "DEL")
            sizes.append(str(len(alt) - len(ref)))
    kinds.intersection_update(REQUIRED)
    # SVINSLEN on a deletion describes its junction, not the deleted span.
    if "INS" in kinds:
        sizes.append(info.get("SVINSLEN", ""))
        sizes.extend(str(len(info[tag])) for tag in ("SEQ", "INSSEQ", "SVINSSEQ")
                     if re.fullmatch("[ACGTN]+", info.get(tag, ""), re.I))
    lengths = {abs(int(n)) for n in sizes if re.fullmatch(r"[+-]?[0-9]+", n)}
    lengths.discard(0)
    return kinds, lengths


def plausible_site(coords, info, kinds, lengths):
    """Either the endpoint or a length may be intact in a malformed record."""
    _, pos, kind, end, length = coords
    if kinds and kind not in kinds:
        return False
    raw_end = info.get("END", ".")
    if end is not None and raw_end.isdecimal() and int(raw_end) > pos:
        return end == int(raw_end) or length in lengths
    return not lengths or length in lengths


def calls(path, samples, matches):
    """Match by exact site and, when available, the original catalog ID."""
    header = []
    indices = None
    evidence = defaultdict(dict)
    problems = defaultdict(set)
    known = {key for ids in matches.values() for key in ids}
    by_position = None
    opener = gzip.open if path.suffix in {".gz", ".bgz"} else open
    with opener(path, "rt") as stream:
        for line_num, line in enumerate(stream, 1):
            if line.startswith("##") and indices is None:
                header.append(line)
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "#CHROM" and indices is None:
                if (fields[:9] != VCF_COLUMNS or len(fields) != 12
                        or len(set(samples)) != 3 or set(fields[9:]) != set(samples)):
                    raise ValueError("GraphTyper2 VCF must contain exactly the three pedigree samples")
                indices = [9 + fields[9:].index(sample) for sample in samples]
                header.append(line)
                continue
            if indices is None or len(fields) != 12 or fields[0].startswith("#"):
                raise ValueError(f"Malformed GraphTyper2 VCF at {path}:{line_num}")
            info, originals = {}, set()
            duplicate = False
            for part in fields[7].split(";"):
                name, _, value = part.partition("=")
                if name == "OLD_VARIANT_ID" and value in known:
                    originals.add(value)
                if name in IDENTITY_INFO and name in info:
                    duplicate = True
                info[name] = value
            original = info.get("OLD_VARIANT_ID", ".")
            kind = info.get("SVTYPE", "").split(":")[0]
            kinds, lengths = identity_hints(fields[3], fields[4], info)
            conflict = len(kinds) > 1 or len(lengths) > 1
            coords = None
            if not duplicate and not conflict and kind in REQUIRED:
                try:
                    coords = site_key(fields[0], fields[1], info["SVTYPE"],
                                      info.get("END", "."), info.get("SVLEN", "."))
                except ValueError:
                    pass
            if coords is None:
                # An unnamed, malformed parental call still blocks promotion.
                # With duplicate identity fields neither value is authoritative.
                if by_position is None:
                    by_position = defaultdict(list)
                    for site in matches:
                        by_position[site[:2]].append(site)
                try:
                    pos = int(fields[1])
                except ValueError:
                    pos = 0
                if pos < 1 and not originals:
                    raise ValueError(f"Unidentifiable GraphTyper2 site at {path}:{line_num}")
                for site in by_position.get((fields[0], pos), ()):
                    if duplicate or plausible_site(site, info, kinds, lengths):
                        originals.update(matches[site])
                reason = "ALLELE_MISMATCH" if conflict else "INVALID_SITE"
                for key in originals:
                    problems[key].add("DUPLICATE_INFO" if duplicate else reason)
                continue
            ids = matches.get(coords, ())
            # GraphTyper 2.7.7 usually preserves our ID here. Require the
            # coordinates to agree too. Never guess between equal-size alleles.
            if original != ".":
                if original not in ids:
                    for key in ids:
                        problems[key].add("ALLELE_ID_MISMATCH")
                    if original in known:
                        problems[original].add("ALLELE_ID_MISMATCH")
                    continue
                key = original
            elif len(ids) == 1:
                key, = ids
            else:
                for key in ids:
                    problems[key].add("AMBIGUOUS_ALLELE")
                continue
            model = info.get("SVMODEL")
            if model not in MODELS or "," in fields[4]:
                problems[key].add("UNSUPPORTED_MODEL_OR_ALT")
                continue
            if not consistent_allele(ids[key], fields[3], fields[4], info):
                problems[key].add("ALLELE_MISMATCH")
                continue
            if model in evidence[key]:
                problems[key].add("AMBIGUOUS_" + model)
                evidence[key][model] = None
                continue
            names = fields[8].split(":")
            if len(set(names)) != len(names):
                raise ValueError(f"Duplicate FORMAT field at {path}:{line_num}")
            trio = [dict(zip(names, fields[i].split(":"))) for i in indices]
            evidence[key][model] = (line_num, fields, trio)
    if indices is None:
        raise ValueError(f"Missing GraphTyper2 sample header in {path}")
    return header, evidence, problems


def dosage(gt):
    return gt.count("1") if re.fullmatch(r"[01][/|][01]", gt) else None


def pattern(genotypes):
    father, mother, child = genotypes
    if None in genotypes:
        return "NO_CALL"
    if not child:
        return "PARENT_ONLY" if father or mother else "REFERENCE"
    if father or mother:
        return "FAMILY_SHARED"
    return "CHILD_HET_ONLY" if child == 1 else "CHILD_HOM_ALT_ONLY"


def assess(row, records, problems, min_gq):
    """Return one complete report row, preserving evidence even for failed filters."""
    result = {k: row[k] for k in CATALOG}
    result.update({k: row[k] for k in OPTIONAL_CATALOG if k in row})
    result["n_callers"] = len(set(row["callers"].split(",")) - {"", "."})
    reasons = set(problems)
    required = REQUIRED.get(row["svtype"].split(":")[0], ())
    if row["status"] != "READY":
        reasons.add("CATALOG_REVIEW")
    elif not required:
        reasons.add("UNSUPPORTED_SVTYPE")
    elif not records:
        reasons.add("NO_MATCHING_CALL")
    else:
        for model in required:
            if model not in records:
                reasons.add("MISSING_" + model)

    genotypes = {}
    parent_alt = False
    for model, record in records.items():
        if record is None:
            continue
        _, fields, trio = record
        prefix = model.lower()
        result[prefix + "_filter"] = fields[6]
        if fields[6] != "PASS":
            reasons.add(model + "_SITE_FILTER")
        gt = tuple(dosage(call.get("GT", ".")) for call in trio)
        genotypes[model] = gt
        for role, sample, count in zip(ROLES, trio, gt):
            label = f"{model}_{role.upper()}_"
            for name in FIELDS:
                result[f"{prefix}_{role}_{name}"] = sample.get(name) or "."
            if count is None:
                reasons.add(label + "NO_CALL")
            if sample.get("FT") != "PASS":
                reasons.add(label + "FT")
            gq = sample.get("GQ", ".")
            if not gq.isdecimal() or int(gq) < min_gq:
                reasons.add(label + "GQ")
            ad = sample.get("AD", ".")
            if not re.fullmatch(r"[0-9]+,[0-9]+", ad):
                reasons.add(label + "AD")
                continue
            ref, alt = map(int, ad.split(","))
            if (count in (0, 1) and not ref) or (count in (1, 2) and not alt):
                reasons.add(label + "AD")
            if model.startswith("BREAKPOINT") and role != "child" and alt:
                parent_alt = True

    aggregate = pattern(genotypes.get("AGGREGATED", (None,) * 3))
    if len(set(genotypes.values())) > 1:
        reasons.add("MODEL_DISAGREEMENT")
    if aggregate == "CHILD_HOM_ALT_ONLY":
        reasons.add("CHILD_HOM_ALT_ONLY")
    if aggregate == "CHILD_HET_ONLY" and parent_alt:
        reasons.add("PARENT_BREAKPOINT_ALT")
    result["aggregate_pattern"] = aggregate
    result["classification"] = ("REVIEW" if reasons else
                                "DE_NOVO_CANDIDATE" if aggregate == "CHILD_HET_ONLY" else aggregate)
    result["review_reasons"] = ";".join(sorted(reasons)) or "."
    return result


def requested_regions(regions):
    windows = defaultdict(list)
    for region in regions or ():
        match = re.fullmatch(r"(chr(?:[1-9]|1[0-9]|2[0-2]))(?::([1-9][0-9]*)-([1-9][0-9]*))?", region)
        if not match or int(match[2] or 1) > int(match[3] or sys.maxsize):
            raise ValueError(f"Invalid autosomal region: {region}")
        windows[match[1]].append((int(match[2] or 1), int(match[3] or sys.maxsize)))
    return windows


def report(args):
    paths = [args.alleles, args.calls, args.output, args.vcf]
    for i in (2, 3):
        for other in paths[:i]:
            if paths[i].resolve() == other.resolve() or (
                    paths[i].exists() and other.exists() and os.path.samefile(paths[i], other)):
                raise ValueError("Output paths must be distinct from each other and the inputs")
    windows = requested_regions(args.regions)
    rows, matches = catalog(args.alleles)
    header, evidence, problems = calls(args.calls, args.samples, matches)
    columns = [*CATALOG, "n_callers", "classification", "aggregate_pattern", "review_reasons"]
    for model in MODELS:
        columns.append(model.lower() + "_filter")
        columns.extend(f"{model.lower()}_{role}_{field}" for role in ROLES for field in FIELDS)
    columns.extend(k for k in OPTIONAL_CATALOG if rows and k in rows[0])
    candidates = []
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", restval=".",
                                lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        writer.writeheader()
        for row in rows:
            key = row["allele_id"]
            result = assess(row, evidence[key], problems[key], args.min_gq)
            if windows and row["status"] == "READY" and not any(
                    start <= int(row["pos"]) <= end for start, end in windows.get(row["chrom"], ())):
                result["classification"] = "NOT_TESTED"
                result["review_reasons"] = "OUTSIDE_REQUESTED_REGIONS"
            writer.writerow(result)
            if result["classification"] == "DE_NOVO_CANDIDATE":
                order, fields, _ = evidence[key]["AGGREGATED"]
                fields[2] = key
                candidates.append((order, fields))
    with args.vcf.open("w") as handle:
        handle.writelines(header)
        for _, fields in sorted(candidates):
            handle.write("\t".join(fields) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("alleles", "calls", "output", "vcf"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--samples", nargs=3, required=True, metavar=("FATHER", "MOTHER", "CHILD"))
    parser.add_argument("--min-gq", type=int, default=20)
    parser.add_argument("--regions", nargs="+", help="Same autosomal regions used to genotype this catalog")
    args = parser.parse_args(argv)
    if args.min_gq < 0:
        parser.error("--min-gq must be nonnegative")
    try:
        report(args)
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
