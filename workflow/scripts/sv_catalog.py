#!/usr/bin/env python3
"""Build a trio SV catalog with per-record provenance. SURVIVOR groups loci, never constructs alleles.

On Biowulf, follow BIOWULF_AGENTS.md. The only discovery records exported to
GraphTyper are biallelic sites. Genotypes are deliberately not copied.
"""

import argparse
import csv
from dataclasses import dataclass, field
from functools import lru_cache
import gzip
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from urllib.parse import quote

import pysam


COLUMNS = (
    "allele_id",
    "cluster_id",
    "chrom",
    "pos",
    "end",
    "svtype",
    "svlen",
    "ref",
    "alt",
    "callers",
    "sources",
    "status",
    "reason",
    "junction_sequence",
    "orientation",
)
CALLERS = ("manta", "smoove", "rufus")
AUTOSOMES = tuple("chr" + str(n) for n in range(1, 23))
MIN_SIZE = 50
META = {
    "SVTYPE": ("1", "String", "Structural variant class"),
    "END": ("1", "Integer", "End coordinate"),
    "SVLEN": ("1", "Integer", "Signed structural variant length"),
    "NUM_MERGED_SVS": ("1", "Integer", "Original records supporting this allele"),
    "SVINSLEN": ("1", "Integer", "Length of sequence inserted at the breakpoint"),
    "SVINSSEQ": ("1", "String", "Sequence inserted at the breakpoint"),
    "IMPRECISE": ("0", "Flag", "Imprecise breakpoints"),
    "CIPOS": ("2", "Integer", "Confidence interval for POS"),
    "CIEND": ("2", "Integer", "Confidence interval for END"),
    "HOMLEN": ("1", "Integer", "Length of breakpoint homology"),
    "HOMSEQ": ("1", "String", "Breakpoint homology sequence"),
    "INV3": ("0", "Flag", "Inversion 3-prime junction"),
    "INV5": ("0", "Flag", "Inversion 5-prime junction"),
}


def digest(key):
    return hashlib.sha256(repr(key).encode()).hexdigest()[:20]


class Reference:
    """Cache blocks for the random anchor checks and repeat normalization."""

    def __init__(self, fasta):
        self.fasta = fasta
        self.sizes = dict(zip(fasta.references, fasta.lengths))
        self.block = lru_cache(maxsize=32)(self._fetch)

    def _fetch(self, chrom, block):
        left = block << 20
        return self.fasta.fetch(chrom, left, min(left + 2**20, self.sizes[chrom])).upper()

    def base(self, chrom, pos):
        if not 1 <= pos <= self.sizes.get(chrom, 0):
            raise ValueError("outside_reference")
        return self.block(chrom, (pos - 1) >> 20)[(pos - 1) % (2**20)]

    def sequence(self, chrom, pos, size):
        if size == 1:
            return self.base(chrom, pos)
        n, offset = divmod(pos - 1, 2**20)
        if offset + size <= 2**20:
            return self.block(chrom, n)[offset : offset + size]
        return self.fasta.fetch(chrom, pos - 1, pos - 1 + size).upper()


@dataclass
class Allele:
    chrom: str
    pos: int
    end: int
    kind: str
    length: int
    ref: str
    alt: str
    extra: dict = field(default_factory=dict)
    reason: str = ""
    callers: set = field(default_factory=set)
    sources: list = field(default_factory=list)

    @property
    def key(self):
        if self.reason:
            return (self.reason, self.chrom, self.pos, self.sources[0])
        # Sequence-resolved and symbolic simple deletions can be identical.
        return (
            self.chrom,
            self.pos,
            self.end,
            self.kind,
            self.length,
            self.alt[1:] if self.kind == "INS" else self.extra.get("SVINSSEQ", ""),
            "INV3" in self.extra,
            "INV5" in self.extra,
        )

    @property
    def uid(self):
        return "A" + digest(self.key)

    def rank(self):
        return ("IMPRECISE" in self.extra, self.alt.startswith("<"), self.sources[0])

    @property
    def orientation(self):
        if "INV3" in self.extra:
            return "++"
        if "INV5" in self.extra:
            return "--"
        return None

    def vcf_line(self, projection=False):
        values = dict(SVTYPE=self.kind, END=self.end, SVLEN=self.length)
        if projection and self.orientation:
            values["STRANDS"] = self.orientation
            values["INV3" if self.orientation == "++" else "INV5"] = True
        if not projection:
            values.update(self.extra)
            values["NUM_MERGED_SVS"] = len(self.sources)
        info = ";".join(k if v is True else f"{k}={v}" for k, v in values.items())
        # The temporary clustering projection uses standard symbolic types.
        alt = f"<{self.kind}>" if projection else self.alt
        return "\t".join(
            [
                self.chrom,
                str(self.pos),
                self.uid,
                self.ref[:1] if projection else self.ref,
                alt,
                ".",
                ".",
                info,
            ]
        )


def left_align(ref, chrom, pos, end, insertion):
    """Rotate only across proven microhomology. Coordinates are 1-based anchors."""
    shift = 0
    while pos > 1:
        before = ref.base(chrom, pos)
        last = insertion[-1 - shift % len(insertion)] if insertion else ref.base(chrom, end)
        if before not in "ACGT" or before != last or ref.base(chrom, pos - 1) not in "ACGT":
            break
        pos -= 1
        end -= 1
        shift += 1
    if insertion and shift:
        rotate = shift % len(insertion)
        insertion = insertion[-rotate:] + insertion[:-rotate]
    return pos, end, insertion


def check_junction(kind, info, extra, insertion, explicit):
    """Do not turn a partially described replacement into a simple deletion."""
    if "LEFT_SVINSSEQ" in info or "RIGHT_SVINSSEQ" in info:
        raise ValueError("partial_insertion_sequence")
    sequence = insertion if kind == "INS" else extra.get("SVINSSEQ", "")
    if "SVINSLEN" in info and int(info["SVINSLEN"]) != len(sequence):
        raise ValueError("conflicting_insertion_length" if sequence else "unresolved_insertion")
    if kind == "INS":
        if "N" in sequence or any(info[k] != sequence for k in ("SVINSSEQ", "INSSEQ", "SEQ") if k in info):
            raise ValueError("unresolved_insertion")
        # The graph input carries the full sequence in ALT.
        extra.pop("SVINSSEQ", None)
        extra.pop("SVINSLEN", None)
    elif (explicit and sequence) or ("INSSEQ" in info and info["INSSEQ"] != sequence):
        raise ValueError("conflicting_insertion_sequence")

    flags = {"INV3": "++", "INV5": "--"}
    directions = {strand for flag, strand in flags.items() if flag in extra}
    if len(directions) > 1 or (directions and kind != "INV"):
        raise ValueError("conflicting_orientation")
    if kind == "INV" and "STRANDS" in info:
        # A Smoove inversion can carry one junction or support for both.
        strands = {part.split(":")[0] for part in str(info["STRANDS"]).split(",")}
        if not strands <= {"++", "--"} or (directions and directions != strands):
            raise ValueError("conflicting_orientation")
        if len(strands) == 1:
            extra["INV3" if "++" in strands else "INV5"] = True


def normalize(ref, chrom, pos, raw_ref, alt, info):
    """Return one genotypable allele, None for small variants, or a review reason."""
    kind = str(info.get("SVTYPE", "")).split(":")[0].upper()
    symbolic = re.fullmatch(r"<(DEL|INS|DUP|INV)(?::TANDEM)?>", alt)
    sequence = re.fullmatch("[ACGTN]+", alt) and re.fullmatch("[ACGTN]+", raw_ref)
    # Net length alone misses long replacements and contradictory SV metadata.
    if not kind and sequence and max(len(alt), len(raw_ref)) < MIN_SIZE and "SVLEN" not in info:
        return None
    if chrom not in AUTOSOMES:
        raise ValueError("outside_autosomes")
    if "," in alt or any(c in alt for c in "[]") or kind in ("BND", "TRA", "TRANS"):
        raise ValueError("complex_or_breakend")
    if (not symbolic and not sequence) or (alt.endswith(":TANDEM>") and alt != "<DUP:TANDEM>"):
        raise ValueError("unsupported_representation")
    anchor = ref.base(chrom, pos)
    if anchor not in "ACGT" or not raw_ref:
        raise ValueError("unknown_anchor")
    if raw_ref == "N" and symbolic:
        raw_ref = anchor
    if raw_ref != ref.sequence(chrom, pos, len(raw_ref)):
        raise ValueError("reference_mismatch")
    extra = {k: info[k] for k in META if k in info and k not in ("SVTYPE", "END", "SVLEN", "NUM_MERGED_SVS")}
    if "SVINSSEQ" in extra and not re.fullmatch("[ACGT]+", extra["SVINSSEQ"]):
        raise ValueError("unresolved_insertion")
    for k in ("CIPOS", "CIEND"):
        if k in extra:
            if not re.fullmatch(r"-?\d+,-?\d+", extra[k]):
                raise ValueError("invalid_confidence_interval")
            low, high = map(int, extra[k].split(","))
            if low > high:
                raise ValueError("invalid_confidence_interval")
    if info.get("CHR2", chrom) != chrom:
        raise ValueError("complex_or_breakend")
    insertion = ""
    start = pos
    if sequence:
        # Remove shared suffix and prefix without discarding the anchor.
        n = min(len(alt), len(raw_ref))
        suffix = 0
        while suffix + 1 < n and raw_ref[-suffix - 1] == alt[-suffix - 1]:
            suffix += 1
        a, b = raw_ref[: len(raw_ref) - suffix], alt[: len(alt) - suffix]
        prefix = 0
        while prefix + 1 < min(len(a), len(b)) and a[prefix] == b[prefix]:
            prefix += 1
        pos += prefix
        a, b = a[prefix:], b[prefix:]
        if not kind and max(len(a), len(b)) < MIN_SIZE and "SVLEN" not in info:
            return None
        if min(len(a), len(b)) != 1 or a[0] != b[0] or len(a) == len(b):
            raise ValueError("complex_sequence_replacement")
        length = len(b) - len(a)
        inferred = "DEL" if length < 0 else "INS"
        if kind and kind != inferred:
            raise ValueError("conflicting_type")
        kind, insertion, end = inferred, b[1:], pos + len(a) - 1
    else:
        if len(raw_ref) != 1 or (kind and kind != symbolic[1]):
            raise ValueError("conflicting_symbolic_allele")
        kind = symbolic[1]
        if kind == "INS":
            insertion = info.get("SVINSSEQ") or info.get("INSSEQ") or info.get("SEQ", "")
            if not re.fullmatch("[ACGT]+", insertion):
                raise ValueError("missing_insertion_sequence")
            if int(info.get("END", pos)) not in (pos, pos + 1):
                raise ValueError("complex_insertion_span")
            length, end = len(insertion), pos
        else:
            end = int(info["END"])
            if not pos < end <= ref.sizes[chrom]:
                raise ValueError("invalid_interval")
            length = (end - pos) * (-1 if kind == "DEL" else 1)
    if info.get("SVLEN", ".") != "." and abs(int(info["SVLEN"])) != abs(length):
        raise ValueError("conflicting_length")
    if sequence and "END" in info and int(info["END"]) != start + len(raw_ref) - 1:
        raise ValueError("conflicting_end")
    check_junction(kind, info, extra, insertion, bool(sequence))
    if abs(length) < MIN_SIZE:
        return None
    if kind in ("DEL", "INS") and "SVINSSEQ" not in extra and "IMPRECISE" not in extra:
        pos, end, insertion = left_align(ref, chrom, pos, end, insertion)
    if pos != start:
        for k in ("CIPOS", "CIEND", "HOMLEN", "HOMSEQ"):
            extra.pop(k, None)
    anchor = ref.base(chrom, pos)
    if anchor not in "ACGT":
        raise ValueError("unknown_anchor")
    if kind == "INS":
        raw_ref, alt = anchor, anchor + insertion
    elif sequence:
        raw_ref, alt = ref.sequence(chrom, pos, end - pos + 1), anchor
    else:
        raw_ref = anchor
    return Allele(chrom, pos, end, kind, length, raw_ref, alt, extra)


def read_source(path, caller, expected, ref):
    """Track caller, original ID, row, coordinates and FILTER even after collapsing."""
    opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
    columns = None
    with opener(path, "rt") as handle:
        for line_no, line in enumerate(handle, 1):
            if line.startswith("##"):
                continue
            v = line.rstrip("\n\r").split("\t")
            if v[0] == "#CHROM":
                if columns is not None or v[:8] != [
                    "#CHROM",
                    "POS",
                    "ID",
                    "REF",
                    "ALT",
                    "QUAL",
                    "FILTER",
                    "INFO",
                ]:
                    raise ValueError(f"{path}: invalid VCF header")
                columns = v[9:]
                if (
                    not columns
                    or v[8] != "FORMAT"
                    or len(columns) != len(set(columns))
                    or set(columns) != set(expected)
                ):
                    raise ValueError(f"{path}: expected samples {expected}, found {columns}")
                continue
            if columns is None or len(v) != (9 + len(columns) if columns else 8):
                raise ValueError(f"{path}:{line_no}: invalid VCF column count")
            chrom, pos, name, base, alt, _, filt, raw = v[:8]
            pos = int(pos)
            tags = [t.split("=", 1) if "=" in t else (t, True) for t in raw.split(";") if t != "."]
            info = dict(tags)
            role = columns[0] if len(columns) == 1 else "trio"
            source = f"{caller}:{role}:{line_no}:{quote(name, safe='.:_-')}@{chrom}:{pos}:{filt}"
            try:
                if len(info) != len(tags):
                    raise ValueError("duplicate_info")
                allele = normalize(ref, chrom, pos, base.upper(), alt.upper(), info)
            except (ValueError, KeyError, TypeError) as exc:
                reason = (
                    str(exc)
                    if isinstance(exc, ValueError) and re.fullmatch("[a-z_]+", str(exc))
                    else "invalid_sv_fields"
                )

                def short(seq):
                    return seq if len(seq) <= 256 else f"[{len(seq)} bases]"

                allele = Allele(
                    chrom,
                    pos,
                    info.get("END", "."),
                    info.get("SVTYPE", "UNKNOWN"),
                    info.get("SVLEN", "."),
                    short(base),
                    short(alt),
                    reason=reason,
                )
            if allele is not None:
                allele.callers.add(caller)
                allele.sources.append(source)
                yield allele
    if columns is None:
        raise ValueError(f"{path}: missing VCF header")


def collect(args, ref):
    if len(set(args.samples)) != 3 or len(args.manta) not in (1, 3):
        raise ValueError("Provide three distinct PED samples and one trio or three per-sample Manta files")
    inputs = [
        (p, "manta", [args.samples[i]] if len(args.manta) == 3 else args.samples)
        for i, p in enumerate(args.manta)
    ]
    inputs.extend([(args.smoove, "smoove", args.samples), (args.rufus, "rufus", args.samples)])
    alleles = {}
    for path, caller, samples in inputs:
        for allele in read_source(path, caller, samples, ref):
            key = allele.key
            previous = alleles.get(key)
            if previous:
                # A cluster may contain distinct alleles. Only an equivalent
                # normalized change earns additional caller support.
                allele, other = sorted((allele, previous), key=Allele.rank)
                allele.callers.update(other.callers)
                allele.sources.extend(other.sources)
            alleles[key] = allele
    order = {c: i for i, c in enumerate(ref.sizes)}
    return sorted(alleles.values(), key=lambda a: (order.get(a.chrom, len(order)), a.chrom, a.pos, a.uid))


def header(ref):
    lines = ["##fileformat=VCFv4.2"]
    lines += [f"##contig=<ID={c},length={n}>" for c, n in ref.sizes.items() if c in AUTOSOMES]
    for k, (number, kind, desc) in META.items():
        lines.append(f'##INFO=<ID={k},Number={number},Type={kind},Description="{desc}">')
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    return "\n".join(lines) + "\n"


def cluster(alleles, head, tmp, distance, survivor):
    """Use only cluster membership from SURVIVOR, never its representative SVLEN.

    A 1.0.7 FORMAT/ID can omit all but one member per source. Recover all
    coordinates from CO and always retain unassigned records as singletons.
    """
    if not alleles:
        return {}
    lookup = {}
    inputs = []
    for caller in CALLERS:
        path = tmp / (caller + ".vcf")
        with path.open("w") as f:
            f.write(
                head.replace(
                    "#CHROM\t",
                    '##INFO=<ID=STRANDS,Number=1,Type=String,Description="Junction orientation">\n#CHROM\t',
                )
            )
            for a in alleles:
                if caller not in a.callers:
                    continue
                f.write(a.vcf_line(projection=True) + "\n")
                coord = f"{a.chrom}_{a.pos}-{a.chrom}_{a.end}"
                lookup.setdefault((caller, a.kind, coord), set()).add(a.uid)
        inputs.append(path.name)
    (tmp / "inputs").write_text("\n".join(inputs) + "\n")
    # Sites were size-filtered on ingestion. Keep singleton calls. Match type
    # and orientation, while preserving all alleles within each group.
    executable = shutil.which(survivor)
    if not executable:
        raise FileNotFoundError(f"Could not find SURVIVOR: {survivor}")
    subprocess.run(
        [
            str(Path(executable).absolute()),
            "merge",
            "inputs",
            str(distance),
            "1",
            "1",
            "1",
            "0",
            "0",
            "groups.vcf",
        ],
        check=True,
        cwd=tmp,
    )
    orientations = {a.uid: a.orientation for a in alleles}
    parent = {uid: uid for uid in orientations}

    def root(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    valid_header = False
    with (tmp / "groups.vcf").open() as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            v = line.rstrip().split("\t")
            if v[0] == "#CHROM":
                if v[9:] != inputs:
                    raise ValueError("Unexpected SURVIVOR source columns")
                valid_header = True
                continue
            if not valid_header or len(v) != 12:
                raise ValueError("Malformed SURVIVOR record")
            kind = dict(x.split("=", 1) for x in v[7].split(";") if "=" in x)["SVTYPE"]
            ids = set()
            for name, field in zip(CALLERS, v[9:]):
                fmt = dict(zip(v[8].split(":"), field.split(":")))
                if fmt.get("ID") in parent:
                    ids.add(fmt["ID"])
                for coord in fmt.get("CO", "").split(","):
                    recovered = lookup.get((name, kind, coord), ())
                    if len({orientations[uid] for uid in recovered}) == 1:
                        ids.update(recovered)
            # FORMAT/CO has no strand. A coordinate may refer to both
            # junctions, even when SURVIVOR returned only one source ID.
            by_strand = {}
            for uid in ids:
                by_strand.setdefault(orientations[uid], []).append(uid)
            for members in by_strand.values():
                first = min(root(x) for x in members)
                for uid in members:
                    parent[root(uid)] = first
    if not valid_header:
        raise ValueError("Missing SURVIVOR VCF header")
    return {x: "C" + root(x)[1:] for x in parent}


def build(args):
    sources = [*args.manta, args.smoove, args.rufus, args.reference, args.reference + ".fai"]
    table, vcf = Path(args.output).absolute(), Path(args.sites).absolute()
    index = Path(str(vcf) + ".tbi")
    if args.max_distance < 1 or not vcf.name.endswith(".vcf.gz"):
        raise ValueError("Expected a positive cluster distance and .vcf.gz site output")
    paths = [p.resolve() for p in (table, vcf, index)]
    if len(set(paths)) != 3 or set(paths).intersection(Path(s).resolve() for s in sources):
        raise ValueError("Catalog outputs must be distinct from inputs and each other")
    fai = Path(args.reference + ".fai")
    if not fai.is_file() or not fai.stat().st_size:
        raise ValueError(f"Missing or empty FASTA index: {fai}")
    with pysam.FastaFile(args.reference) as genome:
        ref = Reference(genome)
        if not set(AUTOSOMES).intersection(ref.sizes):
            raise ValueError("Reference must have autosomes named chr1 to chr22")
        all_sites = collect(args, ref)
        head = header(ref)
    ready = [a for a in all_sites if not a.reason]
    table.parent.mkdir(parents=True, exist_ok=True)
    vcf.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=vcf.parent) as staging:
        tmp = Path(staging)
        groups = cluster(ready, head, tmp, args.max_distance, args.survivor)
        with pysam.BGZFile(str(tmp / "sites.vcf.gz"), "wb") as out:
            out.write(head.encode())
            for a in ready:
                out.write((a.vcf_line() + "\n").encode())
        pysam.tabix_index(str(tmp / "sites.vcf.gz"), preset="vcf")
        with (tmp / "catalog.tsv").open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(COLUMNS)
            for a in all_sites:
                writer.writerow(
                    [
                        a.uid,
                        groups.get(a.uid, "."),
                        a.chrom,
                        a.pos,
                        a.end,
                        a.kind,
                        a.length,
                        a.ref,
                        a.alt,
                        ",".join(sorted(a.callers)),
                        ",".join(sorted(a.sources)),
                        "REVIEW" if a.reason else "READY",
                        a.reason or ".",
                        a.extra.get("SVINSSEQ", "."),
                        a.orientation or ".",
                    ]
                )
        os.replace(tmp / "sites.vcf.gz", vcf)
        os.replace(tmp / "sites.vcf.gz.tbi", index)
        os.replace(tmp / "catalog.tsv", table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "smoove", "rufus", "output", "sites"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--samples", nargs=3, required=True, metavar=("FATHER", "MOTHER", "CHILD"))
    parser.add_argument("--manta", nargs="+", required=True)
    parser.add_argument("--max-distance", type=int, default=100)
    parser.add_argument("--survivor", default="SURVIVOR")
    args = parser.parse_args()
    try:
        build(args)
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        parser.exit(2, f"SV catalog: {exc}\n")


if __name__ == "__main__":
    main()
