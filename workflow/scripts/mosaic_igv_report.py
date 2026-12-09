#!/usr/bin/env python3
"""Build an offline igv-reports page for transmitted parental mosaic SNVs."""

import argparse
from contextlib import ExitStack
import csv
import gzip
import hashlib
import html
from importlib.metadata import distribution
from importlib.resources import files
import json
from pathlib import Path
from tempfile import TemporaryDirectory, TemporaryFile
from typing import NamedTuple, Optional

import pysam
from igv_reports.datauri import get_data_uri


ROLES = ("Child", "Father", "Mother")
PARENTS = {"paternal_mosaic": "Father", "maternal_mosaic": "Mother"}
ASSETS = Path(__file__).resolve().parents[1] / "resources" / "igv"
IGV_JS_SHA256 = "0efd638a0997aa90791ce6c83a8b33912d4bc06aed5e28741fc74f32a20998d6"
JS_TAG = '<script src="https://cdn.jsdelivr.net/npm/igv@3.5.2/dist/igv.min.js"></script>'


class Support(NamedTuple):
    alt: Optional[int]
    dp: Optional[int]

    @property
    def vaf(self):
        # DP includes fragments supporting other alleles.
        return self.alt / self.dp if self.alt is not None and self.dp else None

    def display(self):
        pct = f"{100 * self.vaf:.1f}%" if self.vaf is not None else "NA"
        return f"{self.alt if self.alt is not None else 'NA'}/{self.dp if self.dp is not None else 'NA'} ({pct})"


class Candidate(NamedTuple):
    chrom: str
    pos: int
    ref: str
    alt: str
    parent: str
    support: tuple


def selected_rows(vcf, samples):
    rows = []
    with pysam.VariantFile(str(vcf)) as variants:
        if len(set(samples)) != 3 or set(samples) != set(variants.header.samples):
            raise ValueError("Family VCF and trio must have the same three distinct sample IDs")
        if "CLASS" not in variants.header.info:
            raise ValueError("Expected a mosaic family VCF with INFO/CLASS")
        for rec in variants:
            if tuple(rec.filter) != ("PASS",):
                continue
            parent = PARENTS.get(rec.info.get("CLASS"))
            if not parent:
                continue
            if (len(rec.alleles) != 2 or rec.ref == rec.alts[0] or
                    any(base not in {"A", "C", "G", "T"} for base in rec.alleles)):
                raise ValueError(f"Expected a biallelic mosaic SNV at {rec.chrom}:{rec.pos}")
            counts = []
            for sample in samples:
                call = rec.samples[sample]
                ad = call.get("AD")
                counts.append(Support(ad[1] if ad and len(ad) == 2 else None, call.get("DP")))
            rows.append(Candidate(rec.chrom, rec.pos, rec.ref, rec.alts[0], parent, tuple(counts)))
    return rows


def write_variants(path, rows, samples):
    sample_columns = [f"{role.lower()}_{field}" for role in ROLES for field in ("sample", "alt", "dp", "vaf")]
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["chrom", "pos", "ref", "alt", "transmitting_parent", "transmitting_parent_sample",
                         *sample_columns])
        for row in rows:
            fields = []
            for sample, counts in zip(samples, row.support):
                fields.extend((sample, counts.alt, counts.dp, counts.vaf))
            writer.writerow([row.chrom, row.pos, row.ref, row.alt, row.parent.lower(),
                             samples[ROLES.index(row.parent)], *("." if x is None else x for x in fields)])


def browser_table(rows, names):
    headers = ["unique_id", "Chrom", "Pos", "REF", "ALT", "Transmitting parent",
               *(f"{name} (ALT/DP, VAF)" for name in names)]
    # The upstream table assigns these values via innerHTML.
    table_rows = [[idx, html.escape(row.chrom), row.pos, row.ref, row.alt, row.parent,
                   *(counts.display() for counts in row.support)] for idx, row in enumerate(rows)]
    return json.dumps({"headers": [html.escape(k) for k in headers], "rows": table_rows})


def open_track(stack, sample, path, index, reference):
    bam = stack.enter_context(pysam.AlignmentFile(str(path), reference_filename=str(reference),
                                                  index_filename=str(index), require_index=True))
    groups = bam.header.to_dict().get("RG", [])
    if {group.get("SM") for group in groups} != {sample}:
        raise ValueError(f"Alignment read-group sample does not match {sample}")
    lengths = dict(zip(bam.references, bam.lengths))
    # Retain reference IDs, including off-panel mates, and omit source command lines and paths.
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": chrom, "LN": size} for chrom, size in lengths.items()],
        "RG": [{"ID": group["ID"], "SM": sample} for group in groups],
    })
    return bam, lengths, header


def session_for(row, reference, names, tracks):
    chrom, pos, ref = row.chrom, row.pos, row.ref
    length = reference.get_reference_length(chrom)
    # pysam takes zero-based, half-open bounds. IGV loci and FASTA labels use one-based coordinates.
    left, right = max(0, pos - 1 - 150), min(length, pos + 150)
    seq_left, seq_right = max(0, left - 500), min(length, right + 500)
    seq = reference.fetch(chrom, seq_left, seq_right)
    if not 1 <= pos <= length or seq[pos - 1 - seq_left].upper() != ref:
        raise ValueError(f"VCF REF does not match the report reference at {chrom}:{pos}")
    fasta = f">{chrom}:{seq_left + 1}-{seq_right} @len={length}\n{seq}"
    session_tracks = []
    for name, (bam, lengths, header) in zip(names, tracks):
        if lengths.get(chrom) != length:
            raise ValueError(f"Alignment/reference length mismatch at {chrom} for {name}")
        with TemporaryFile() as buffer:
            with pysam.AlignmentFile(buffer, "wb", header=header) as cutout:
                for read in bam.fetch(chrom, left, right):
                    if not (read.is_unmapped or read.is_duplicate or read.is_qcfail or
                            read.is_secondary or read.is_supplementary):
                        cutout.write(read)
            buffer.seek(0)
            bam_uri = get_data_uri(buffer.read())
        session_tracks.append(dict(name=html.escape(name), type="alignment", format="bam", url=bam_uri,
                                   order=len(session_tracks) + 1, height=230, samplingDepth=1000,
                                   sort=dict(option="BASE", chr=chrom, position=str(pos), direction="ASC")))
    session = dict(locus=f"{chrom}:{max(1, pos - 40)}-{min(length, pos + 40)}",
                   reference={"fastaURL": get_data_uri(fasta)}, tracks=session_tracks)
    return get_data_uri(json.dumps(session))


def browser_template(bundle, license_path, title):
    js = gzip.decompress(bundle.read_bytes()) if bundle.suffix == ".gz" else bundle.read_bytes()
    if hashlib.sha256(js).hexdigest() != IGV_JS_SHA256:
        raise ValueError("Expected the unmodified IGV.js 3.5.2 browser bundle")
    template = files("igv_reports").joinpath("templates", "variant_template.html").read_text()
    marker = '"@SESSION_DICTIONARY@"'
    if not all(template.count(token) == 1 for token in (marker, '"@TABLE_JSON@"', JS_TAG)):
        raise ValueError("Expected the variant template from igv-reports 1.17.0")
    # Disable the IGV.js genome-catalog request, since every locus has an embedded reference.
    template = template.replace("showChromosomeWidget: false,", "loadDefaultGenomes: false, showChromosomeWidget: false,")
    template = template.replace("<title>IGV Variant Inspector </title>", f"<title>{title}</title>")
    template = template.replace("<body>", f"<body><h1>{title}</h1><p>Select a variant to inspect the trio reads. "
                                "ALT/DP and VAF use the caller’s fragment counts. IGV shows individual alignments.</p>")
    # Both the browser and the upstream variant-inspector template travel with the report.
    report_license = distribution("igv-reports").read_text("licenses/LICENSE.md")
    licenses = license_path.read_text() + "\n" + (report_license or "")
    script = "<script>\n/*\n" + licenses + "\n*/\n" + js.decode() + "\n</script>"
    return template.replace(JS_TAG, script).split(marker)


def write_report(args):
    rows = selected_rows(args.vcf, args.samples)
    names = [f"{role} {sample}" for role, sample in zip(ROLES, args.samples)]
    title = f"Transmitted parental mosaic SNVs — {html.escape(args.family)}"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as artifacts:
        staged = Path(artifacts.enter_context(TemporaryDirectory(dir=args.output.parent))) / "report.html"
        if args.variants_tsv:
            if args.output.resolve() == args.variants_tsv.resolve():
                raise ValueError("HTML and TSV outputs must have distinct paths")
            args.variants_tsv.parent.mkdir(parents=True, exist_ok=True)
            tsv = Path(artifacts.enter_context(TemporaryDirectory(dir=args.variants_tsv.parent))) / "variants.tsv"
            write_variants(tsv, rows, args.samples)
        with staged.open("w", encoding="utf-8") as out:
            if not rows:
                out.write(f'<!doctype html><html lang="en"><head><meta charset="utf-8"><title>{title}</title>'
                          f"</head><body><h1>{title}</h1><p>No PASS transmitted parental mosaic SNVs.</p></body></html>")
            else:
                before, after = browser_template(args.igv_js, args.igv_license, title)
                out.write(before.replace('"@TABLE_JSON@"', browser_table(rows, names)))
                out.write("{")
                with ExitStack() as stack:
                    reference = stack.enter_context(pysam.FastaFile(str(args.reference)))
                    tracks = [open_track(stack, sample, path, index, args.reference)
                              for sample, path, index in zip(args.samples, args.bams, args.indexes)]
                    # Stream one session at a time so large callsets do not accumulate BAM payloads in RAM.
                    for idx, row in enumerate(rows):
                        if idx:
                            out.write(",")
                        out.write(f'"{idx}":')
                        out.write(json.dumps(session_for(row, reference, names, tracks)))
                out.write("}" + after)
        if args.variants_tsv:
            tsv.replace(args.variants_tsv)
        staged.replace(args.output)
    print(f"Wrote {len(rows)} transmitted parental mosaic SNVs to {args.output}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--family", required=True)
    parser.add_argument("--samples", nargs=3, metavar=("CHILD", "FATHER", "MOTHER"), required=True)
    parser.add_argument("--bams", nargs=3, metavar=("CHILD", "FATHER", "MOTHER"), required=True)
    parser.add_argument("--indexes", nargs=3, metavar=("CHILD", "FATHER", "MOTHER"), required=True)
    parser.add_argument("--igv-js", type=Path, default=ASSETS / "igv-3.5.2.min.js.gz")
    parser.add_argument("--igv-license", type=Path, default=ASSETS / "LICENSE.txt")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--variants-tsv", type=Path, help="Write the same candidates and trio fragment counts as TSV")
    write_report(parser.parse_args(argv))


if __name__ == "__main__":
    main()
