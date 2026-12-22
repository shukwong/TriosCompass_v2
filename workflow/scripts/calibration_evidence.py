"""Join normalized review alleles to both callers' archived trio evidence."""

import csv
import json
import re
import subprocess
import tempfile
from collections import defaultdict
from itertools import chain
from pathlib import Path
from typing import NamedTuple, Optional

from repeat_bed import prepare_repeat_bed, repeat_target_args


ALLELE_COLUMNS = ("chrom", "pos_1based", "ref", "alt")
ROLES = ("child", "father", "mother")
FORMAT_FIELDS = ("GT", "GQ", "PL", "DP", "AD")
HC_INFO = ("QD", "FS", "SOR", "MQ", "MQRankSum", "ReadPosRankSum")
REVIEW_METADATA = ("reason", "reviewer", "screenshot", "sampling_group", "sampling_fraction")
LABELS = {"tp": "TP", "fp": "FP", "uncertain": "uncertain", "unreviewed": "unreviewed"}


def assembly_id(name):
    """Compare common assembly labels; allele matching still uses the exact FASTA."""
    value = name.strip().lower()
    return {"hg38": "grch38", "hg19": "grch37"}.get(value, value)


def allele_key(row):
    return (row["chrom"], int(row["pos_1based"]), row["ref"], row["alt"])


def _bcftools(*args):
    result = subprocess.run(["bcftools", *map(str, args)], stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True)
    if result.returncode:
        raise ValueError(f"bcftools {args[0]} failed: {result.stderr.strip()}")
    return result.stdout


def _contigs(reference):
    try:
        with open(f"{reference}.fai") as index:
            return {fields[0]: int(fields[1]) for fields in (line.split("\t") for line in index)}
    except FileNotFoundError as exc:
        if not Path(reference).is_file():
            raise ValueError(f"Reference FASTA not found at {reference}. "
                             "Use --ref-dir to point to the original reference directory.") from exc
        raise ValueError(f"Missing FASTA index {reference}.fai. Index the original FASTA with samtools faidx, "
                         "or use --ref-dir to select its indexed copy.") from exc


def _sites_vcf(path, records, contigs):
    with open(path, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        for chrom, length in contigs.items():
            out.write(f"##contig=<ID={chrom},length={length}>\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for (chrom, pos, ref, alt), ident in records:
            out.write(f"{chrom}\t{pos}\t{ident}\t{ref}\t{alt}\t.\tPASS\t.\n")


def write_positions_bed(path, positions):
    with path.open("w") as stream:
        for chrom, pos in sorted(positions):
            stream.write(f"{chrom}\t{pos - 1}\t{pos}\n")


class CalibrationMask(NamedTuple):
    full_bed: Optional[Path]
    review_bed: Optional[Path]
    reviewed_positions: set


def prepare_calibration_masks(sources, positions, directory):
    """Intersect each distinct full BED with the pooled review anchors once."""
    sources = sorted(set(sources) - {None})
    masks = {None: CalibrationMask(None, None, set())}
    if not sources:
        return masks

    sites = directory / "review-anchors.vcf"
    positions = sorted(set(positions))
    contigs = {chrom: pos for chrom, pos in positions}  # maximum reviewed position per contig
    _sites_vcf(sites, (((chrom, pos, "N", "A"), ".") for chrom, pos in positions), contigs)
    for i, source in enumerate(sources):
        full = directory / f"mask-{i}.bed"
        prepare_repeat_bed(source, full)
        target = repeat_target_args(full, exclude=False)
        hits = set()
        if target:
            output = _bcftools("query", *target, "-f", "%CHROM\t%POS\n", sites)
            for line in output.splitlines():
                chrom, pos = line.split("\t")
                hits.add((chrom, int(pos)))
        regional = directory / f"mask-{i}-reviewed.bed"
        write_positions_bed(regional, hits)
        masks[source] = CalibrationMask(full, regional, hits)
    return masks


def _review_records(source):
    line_num = 0
    for first_line in source:
        line_num += 1
        if first_line.lstrip().startswith("#"):
            continue
        # Let csv consume the complete record, including any quoted continuation lines.
        reader = csv.reader(chain((first_line,), source), delimiter="\t")
        values = next(reader)
        line_num += reader.line_num - 1
        if values:
            yield line_num, values


def iter_review_tsv(path, required):
    """Read tab-separated review or mapping rows with file and line provenance."""
    with open(path, newline="", encoding="utf-8-sig") as source:
        records = _review_records(source)
        _, fields = next(records, (0, []))
        missing = set(required).difference(fields)
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        if len(set(fields)) != len(fields):
            raise ValueError(f"{path}: duplicate column names")
        for line_num, values in records:
            where = f"{path}:{line_num}"
            if len(values) != len(fields):
                raise ValueError(f"{where}: row length differs from header")
            yield {key: value.strip() for key, value in zip(fields, values)}, where


def read_review_rows(sources):
    """Parse (TSV path, fixed label or None) pairs before selecting the run FASTA."""
    originals = []
    for path, fixed_label in sources:
        required = {"family_id", "child_id", *ALLELE_COLUMNS}
        if fixed_label is None:
            required.add("label")
        for row, where in iter_review_tsv(path, required):
            row_label = row.get("label", "").lower()
            label = str(fixed_label).lower() if fixed_label is not None else row_label
            if label not in LABELS or (row_label and row_label != label):
                raise ValueError(f"{where}: invalid or inconsistent review label")
            row["label"] = LABELS[label]
            if not row["family_id"] or not row["child_id"]:
                raise ValueError(f"{where}: family_id and child_id are required")
            row["source_row"] = where
            originals.append(row)
    if not originals:
        raise ValueError("The review inputs contain no alleles")
    return originals


def read_reviews(sources, reference, reference_build):
    """Return one row per normalized allele in a single run."""
    return normalize_reviews(read_review_rows(sources), reference, reference_build)


def normalize_reviews(rows, reference, reference_build):
    """Validate, normalize and collapse the review rows belonging to one run."""
    contigs = _contigs(reference)
    originals = []
    for original in rows:
        row = dict(original)
        where = row["source_row"]
        build = row.get("reference_build") or reference_build
        if not build or not reference_build or assembly_id(build) != assembly_id(reference_build):
            raise ValueError(f"{where}: expected reference build {reference_build!r}, got {build!r}")
        row["ref"], row["alt"] = row["ref"].upper(), row["alt"].upper()
        if (not all(re.fullmatch("[ACGTN]+", row[field]) for field in ("ref", "alt"))
                or row["ref"] == row["alt"]):
            raise ValueError(f"{where}: expected one sequence-defined alternate allele different from REF")
        try:
            key = allele_key(row)
        except ValueError:
            raise ValueError(f"{where}: invalid pos_1based") from None
        chrom, pos, ref, alt = key
        if chrom not in contigs or pos < 1 or pos + len(ref) - 1 > contigs[chrom]:
            raise ValueError(f"{where}: allele outside reference contigs: {key}")
        row["reference_build"] = build
        originals.append(row)
    with tempfile.TemporaryDirectory(prefix="tc-review-") as tmp:
        sites = Path(tmp) / "review.vcf"
        _sites_vcf(sites, ((allele_key(r), i) for i, r in enumerate(originals)), contigs)
        try:
            normalized = _bcftools("norm", "-f", reference, "-m", "-", "-Ov", sites)
        except ValueError as exc:
            match = re.search(r"Reference allele mismatch at ([^:\s]+):(\d+)", str(exc))
            where = ", ".join(r["source_row"] for r in originals
                              if match and r["chrom"] == match[1] and int(r["pos_1based"]) == int(match[2]))
            raise ValueError(f"Could not normalize reviews {where}: {exc}") from exc
    groups = defaultdict(list)
    for line in normalized.splitlines():
        if line.startswith("#"):
            continue
        chrom, pos, ident, ref, alt = line.split("\t", 5)[:5]
        row = originals[int(ident)]
        groups[(row["family_id"], row["child_id"], chrom, int(pos), ref, alt)].append(row)
    output = []
    for (family, child, chrom, pos, ref, alt), group in sorted(groups.items()):
        labels = set(r["label"] for r in group)
        row = dict(family_id=family, child_id=child, reference_build=reference_build, chrom=chrom,
                   pos_1based=pos, ref=ref, alt=alt, label=next(iter(labels)) if len(labels) == 1 else "conflict",
                   reviews=len(group), review_provenance=json.dumps(group, separators=(",", ":")))
        for name in REVIEW_METADATA:
            row[name] = " | ".join(sorted({r[name] for r in group if r.get(name)})) or "."
        output.append(row)
    return output


def _ped_rows(path):
    with open(path, encoding="utf-8-sig") as source:
        for line_num, line in enumerate(source, 1):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 6:
                raise ValueError(f"{path}:{line_num}: expected six pedigree fields")
            yield line_num, fields


def ped_trio_identity(path):
    """Identify the single proband in an explicit PED and verify both parents exist."""
    children = [(f[0], f[1]) for _, f in _ped_rows(path) if f[2] != "0" and f[3] != "0"]
    if len(children) != 1:
        raise ValueError(f"{path}: expected exactly one trio with two recorded parents, found {len(children)}")
    family, child = children[0]
    _pedigree(path, family, {child})
    return family, child


def _pedigree(path, family, child_ids):
    people = {}
    for line_num, fields in _ped_rows(path):
        if fields[0] == family:
            if fields[1] in people:
                raise ValueError(f"{path}:{line_num}: duplicate individual {fields[1]}")
            people[fields[1]] = fields[2:5]
    complete_children = {child for child, (dad, mom, sex) in people.items()
                         if dad != "0" and mom != "0"}
    if len(complete_children) > 1 or len(child_ids) > 1:
        raise ValueError(f"{path}: DNM calibration requires one proband per family, found {sorted(complete_children | child_ids)}")
    trios = {}
    for child in child_ids:
        if child not in people:
            raise ValueError(f"{path}: child {child!r} absent from family {family!r}")
        father, mother, sex = people[child]
        if len({child, father, mother}) != 3 or not all(p in people for p in (father, mother)):
            raise ValueError(f"{path}: incomplete or invalid pedigree for {family}/{child}")
        trios[child] = (dict(zip(ROLES, (child, father, mother))), sex)
    return trios


def _positions(path, keys):
    with open(path, "w") as out:
        for chrom, pos in sorted({(k[0], k[1]) for k in keys}):
            out.write(f"{chrom}\t{pos}\n")


def _parse_vcf(text, keys, sample_ids):
    """Keep exact biallelic keys, tracking duplicates instead of choosing one."""
    samples = None
    found = defaultdict(list)
    for line in text.splitlines():
        if line.startswith("##"):
            continue
        fields = line.split("\t")
        if fields[0] == "#CHROM":
            samples = fields[9:]
            missing = set(sample_ids) - set(samples)
            if missing:
                raise ValueError(f"Trio VCF missing pedigree samples {sorted(missing)}")
            continue
        key = (fields[0], int(fields[1]), fields[3], fields[4])
        if key not in keys:
            continue
        names = fields[8].split(":")
        record = {"QUAL": fields[5], "FILTER": fields[6],
                  "INFO": dict(kv.split("=", 1) for kv in fields[7].split(";") if "=" in kv),
                  "samples": {sample: dict(zip(names, values.split(":")))
                              for sample, values in zip(samples, fields[9:]) if sample in sample_ids}}
        found[key].append(record)
    if samples is None:
        raise ValueError("VCF is missing its sample header")
    return found


def _raw_hc_records(path, reference, keys, sample_ids, work):
    """Normalize before selecting by position: an indel may shift arbitrarily far left."""
    if not keys:
        return {}
    sites = work / "raw_hc_positions.tsv"
    _positions(sites, keys)
    contigs = work / "raw_hc_contigs.tsv"
    lengths = _contigs(reference)
    contigs.write_text("".join(f"{c}\t1\t{lengths[c]}\n" for c in sorted({k[0] for k in keys})))
    indexed = any(Path(str(path) + ext).is_file() for ext in (".tbi", ".csi"))
    norm_cmd = ["bcftools", "norm", "-f", str(reference), "-m", "-", "-Ou",
                "-R" if indexed else "-T", str(contigs), str(path)]
    with tempfile.TemporaryFile() as err:
        with subprocess.Popen(norm_cmd, stdout=subprocess.PIPE, stderr=err) as norm:
            try:
                keep = subprocess.run(["bcftools", "view", "-T", str(sites), "-Ov", "-"],
                                      stdin=norm.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            finally:
                norm.stdout.close()
        if norm.returncode or keep.returncode:
            err.seek(0)
            raise ValueError(f"Raw HC normalization failed: {err.read().decode().strip()} {keep.stderr.strip()}")
    return _parse_vcf(keep.stdout, keys, sample_ids)


def _callability(reference, keys, interval, work):
    """Use production bcftools record-overlap semantics, including deletion spans."""
    if interval is None:
        return None
    contigs = _contigs(reference)
    order = {chrom: i for i, chrom in enumerate(contigs)}
    sites = work / "callable_sites.vcf"
    sorted_keys = sorted(keys, key=lambda key: (order[key[0]], *key[1:]))
    _sites_vcf(sites, ((key, ".") for key in sorted_keys), contigs)
    gz = str(sites) + ".gz"
    _bcftools("view", "-Oz", "-o", gz, sites)
    _bcftools("index", "-f", gz)
    selected = _bcftools("view", "-H", "-R", interval, gz)
    found = set()
    for line in selected.splitlines():
        chrom, pos, _id, ref, alt = line.split("\t", 5)[:5]
        found.add((chrom, int(pos), ref, alt))
    return found


def _add_metrics(row, caller, records, roles):
    record = records[0] if len(records) == 1 else {}
    for field in ("QUAL", "FILTER"):
        row[f"{caller}_{field}"] = record.get(field, ".")
    if caller == "hc":
        for field in HC_INFO:
            row[f"hc_{field}"] = record.get("INFO", {}).get(field, ".")
    for role, sample in roles.items():
        data = record.get("samples", {}).get(sample, {})
        prefix = f"{caller}_{role}_"
        for field in FORMAT_FIELDS:
            row[prefix + field] = data.get(field, ".")
        ad = data.get("AD", ".").split(",")
        first, second = (ad + [".", "."])[:2]
        row[prefix + "AD_ref"] = first
        row[prefix + "AD_alt"] = second
        depth = int(first) + int(second) if first != "." and second != "." else None
        row[prefix + "AD_depth"] = depth if depth is not None else "."
        row[prefix + "AF"] = int(second) / depth if depth else "."


def _child_strand_evidence(child_gvcf, child, reference, keys):
    from child_strand_bias import ChildStrandSource, child_strand_metrics

    results = {}
    with ChildStrandSource(child_gvcf, child, reference=reference) as source:
        for key in sorted(keys):
            counts = source.lookup(*key)
            metrics = child_strand_metrics(counts)
            fs, sor, minimum = metrics if metrics is not None else (".", ".", ".")
            results[key] = {
                "hc_child_SB": ",".join(map(str, counts)) if counts is not None else ".",
                "hc_child_FS": fs, "hc_child_SOR": sor, "hc_child_ALT_STRAND_MIN": minimum,
            }
    return results


def extract_family(reviews, ped, reference, dv_vcf, hc_vcf, raw_hc_vcf, workdir, interval=None, child_gvcf=None):
    """Return one flat evidence dictionary for each review of a single family.

    *_present refers to the normalized pre-slivar inputs. For HC alleles missing
    there, recover pre-hard-filter metrics from the raw joint VCF where available.
    """
    if not reviews:
        return []
    families = {r["family_id"] for r in reviews}
    if len(families) != 1:
        raise ValueError("extract_family requires reviews from exactly one family")
    trios = _pedigree(ped, next(iter(families)), {r["child_id"] for r in reviews})
    sample_ids = {sample for roles, _ in trios.values() for sample in roles.values()}
    keys = {allele_key(r) for r in reviews}
    work = Path(workdir)
    work.mkdir(parents=True, exist_ok=True)
    positions = work / "positions.tsv"
    _positions(positions, keys)
    dv, hc = (_parse_vcf(_bcftools("view", "--regions-overlap", "0", "-R", positions, path), keys, sample_ids)
              for path in (dv_vcf, hc_vcf))
    raw = _raw_hc_records(raw_hc_vcf, reference, keys.difference(hc), sample_ids, work)
    callable_keys = _callability(reference, keys, interval, work)
    strand = _child_strand_evidence(child_gvcf, next(iter(trios)), reference, keys) if child_gvcf else {}
    output = []
    for review in reviews:
        key = allele_key(review)
        dv_records = dv.get(key, [])
        hc_records = hc.get(key, [])
        before = raw.get(key, [])
        roles, sex = trios[review["child_id"]]
        row = dict(review, father_id=roles["father"], mother_id=roles["mother"], child_sex=sex,
                   dv_present=int(bool(dv_records)), hc_present=int(bool(hc_records)),
                   hc_raw_present=int(bool(hc_records or before)),
                   hc_metric_source="post_site_filter" if hc_records else "raw_joint" if before else ".",
                   callable=int(key in callable_keys) if callable_keys is not None else ".")
        status = {caller: ("ambiguous" if len(records) > 1 else "present" if records else "absent")
                  for caller, records in (("dv", dv_records), ("hc", hc_records or before))}
        row.update(dv_status=status["dv"], hc_status=status["hc"],
                   evidence_status="ambiguous" if "ambiguous" in status.values() else "resolved")
        _add_metrics(row, "dv", dv_records, roles)
        _add_metrics(row, "hc", hc_records or before, roles)
        if strand:
            row.update(strand[key])
        output.append(row)
    return output
