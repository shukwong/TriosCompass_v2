"""Select truth/control alleles from Porubsky et al. Table 10 and map them to GRCh38."""
import argparse
from collections import defaultdict
import csv
import hashlib
from pathlib import Path
import subprocess
import tempfile

import openpyxl
import pysam

FAMILY = {"NA12886": "child", "NA12877": "father", "NA12878": "mother"}
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
SOURCE_SHA = "34279cdd3bf16e250ea25edde1e2d1e5d26e7deb0ca140a24558acebb67b413f"


def lift(rows, chain, exe, work):
    bed = work / "input.bed"
    bed.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
    subprocess.run(
        [exe, "-multiple", "-minMatch=1", str(bed), str(chain), str(work / "out"), str(work / "unmapped")],
        check=True,
    )
    hits = defaultdict(list)
    for line in (work / "out").read_text().splitlines():
        chrom, begin, end, name, _, strand = line.split()[:6]
        hits[name].append((chrom, int(begin), int(end), name, 0, strand))
    return hits


def select(args):
    if hashlib.sha256(args.table.read_bytes()).hexdigest() != SOURCE_SHA:
        raise ValueError("Expected the released Supplementary Table 10 XLSX")
    values = openpyxl.load_workbook(args.table, read_only=True, data_only=True)["SNVs"].values
    next(values)
    headers = list(next(values))
    rows, beds = [], []
    with pysam.FastaFile(str(args.hs1)) as hs1:
        for index, values in enumerate(values, 3):
            v = dict(zip(headers, values))
            sample = v["sample"]
            if sample not in FAMILY:
                continue
            if sample != "NA12886" and "NA12886" not in str(v["children with allele"]).split(";"):
                continue
            kind = v["variant origin"]
            if kind not in ("postzygotic", "germline"):
                raise ValueError(f"Unknown published origin in spreadsheet row {index}")
            chrom, pos = v["chromosome"], int(v["T2T-CHM13v2.0 position"])
            ref, alt = v["reference allele"], v["alternate allele"]
            if hs1.fetch(chrom, pos - 1, pos).upper() != ref:
                raise ValueError(f"Source reference mismatch at {chrom}:{pos}")
            row = dict(
                source_row=index,
                person=sample,
                role=FAMILY[sample],
                origin=kind,
                hs1_chrom=chrom,
                hs1_pos=pos,
                hs1_ref=ref,
                hs1_alt=alt,
                hifi_ab=v["HiFi AB"],
                ont_ab=v["ONT AB"],
                illumina_ab=v["Illumina AB"],
                mapping="nonautosomal" if chrom not in AUTOSOMES else "unmapped",
                chrom=".",
                pos=".",
                ref=".",
                alt=".",
                strand=".",
            )
            rows.append(row)
            if chrom in AUTOSOMES:
                beds.append((chrom, pos - 1, pos, str(index), 0, "+"))
    with tempfile.TemporaryDirectory() as tmp, pysam.FastaFile(str(args.grch38)) as hg:
        work = Path(tmp)
        forward = lift(beds, args.chain, args.lift_over, work)
        reverse = lift(
            [h[0] for h in forward.values() if len(h) == 1], args.reverse_chain, args.lift_over, work
        )
        for row in rows:
            k = str(row["source_row"])
            if row["mapping"] == "nonautosomal" or not forward[k]:
                continue
            if len(forward[k]) != 1:
                row["mapping"] = "multiple"
                continue
            c, a, b, _, _, strand = forward[k][0]
            old = (row["hs1_chrom"], row["hs1_pos"] - 1, row["hs1_pos"], k, 0, "+")
            if reverse.get(k) != [old] or c != row["hs1_chrom"] or b != a + 1:
                row["mapping"] = "nonreciprocal_or_new_chromosome"
                continue
            ref, alt = row["hs1_ref"], row["hs1_alt"]
            if strand == "-":
                ref, alt = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
            if hg.fetch(c, a, b).upper() != ref:
                row["mapping"] = "target_ref_mismatch"
                continue
            row.update(mapping="mapped", chrom=c, pos=b, ref=ref, alt=alt, strand=strand)
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "targets.tsv").open("w") as f:
        w = csv.DictWriter(f, rows[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    # 1 kb upstream and downstream is sufficient for ±150 bp candidate and marker lookup.
    # Merge padded discovery windows, while leaving every publication row in the denominator.
    spans = []
    for row in sorted(
        (r for r in rows if r["mapping"] == "mapped"), key=lambda r: (int(r["chrom"][3:]), r["pos"])
    ):
        c, pos = row["chrom"], row["pos"]
        if spans and spans[-1][0] == c and spans[-1][2] >= pos - 1001:
            spans[-1][2] = pos + 1000
        else:
            spans.append([c, max(0, pos - 1001), pos + 1000])
    (args.out / "regions.bed").write_text("".join(f"{c}\t{a}\t{b}\n" for c, a, b in spans))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("table", "chain", "reverse-chain", "hs1", "grch38", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--lift-over", default="liftOver")
    select(parser.parse_args())
