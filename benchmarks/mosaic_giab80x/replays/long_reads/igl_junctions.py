"""Audit long-read support for deletion junctions between two GRCh38 IGL windows."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path

from count_reads import read_table, SAMPLE_NAMES, sha

HERE = Path(__file__).resolve().parent
LEFT = (22_355_000, 22_405_000)
RIGHT = (22_865_000, 22_915_000)
FLANK_BP = 1000
MIN_ANCHOR = 500
MAX_QUERY_GAP = 100
BREAKPOINT_RADIUS = 150
ANCHOR = ["dataset", "sample", "molecule", "kind", "strand", "flag", "mq", "query_length",
          "query_edge0", "boundary0", "aligned_anchor_bp", "second_boundary0", "second_anchor_bp"]
CALL = ["dataset", "sample", "molecule", "left0", "right0", "method", "strand", "query_gap",
        "left_mq", "right_mq", "left_anchor_bp", "right_anchor_bp"]
CENTER = ["cluster_left0", "cluster_right0"]


def in_window(pos, window):
    return window[0] <= pos < window[1]


def edges(read):
    """Return strand-normalized query edges and adjacent aligned bases for each junction side."""
    blocks, deletions = [], []
    ref, query = read.reference_start, 0
    for op, n in read.cigartuples:
        if op in (0, 7, 8):  # M, =, X
            blocks.append((ref, ref+n, query))
            ref += n
            query += n
        elif op in (1, 4, 5):  # Include both soft and hard clipped query sequence in molecule coordinates.
            query += n
        elif op in (2, 3):
            if op == 2 and in_window(ref, LEFT) and in_window(ref+n, RIGHT):
                deletions.append((ref, ref+n, query))
            ref += n
    if not blocks:
        return
    full_length = query

    def aligned_bases(start, end):
        return sum(max(0, min(end, b) - max(start, a)) for a, b, _ in blocks)

    def anchor(kind, boundary, query_edge, support, second=-1, second_support=0):
        edge0 = full_length - query_edge if read.is_reverse else query_edge
        return [kind, "-" if read.is_reverse else "+", read.flag, read.mapping_quality,
                full_length, edge0, boundary, support, second, second_support]

    begin, end, q_start = blocks[-1]
    if in_window(end, LEFT):
        yield anchor("left", end, q_start + end-begin, aligned_bases(end-FLANK_BP, end))
    start, _, q_start = blocks[0]
    if in_window(start, RIGHT):
        yield anchor("right", start, q_start, aligned_bases(start, start+FLANK_BP))
    for left, right, q_edge in deletions:
        yield anchor("deletion", left, q_edge, aligned_bases(left-FLANK_BP, left),
                     right, aligned_bases(right, right+FLANK_BP))


def collect(bam_dir, sources):
    import pysam
    anchors, inputs = [], {}
    for source in sources:
        dataset, sample = source["dataset"], source["sample"]
        name = f"{dataset}.{sample}"
        path = bam_dir / f"{name}.igl.bam"
        coverage = {"left": set(), "right": set()}
        with pysam.AlignmentFile(str(path), "rb") as bam:
            samples = {g.get("SM") for g in bam.header.to_dict().get("RG", [])}
            if not samples or not samples <= SAMPLE_NAMES[sample] or bam.get_reference_length("chr22") != 50818468:
                raise ValueError(f"Sample or reference differs in {name}")
            for read in bam:
                if read.flag & (4 | 256 | 512 | 1024) or read.reference_name != "chr22":
                    continue
                mol = sha256(read.query_name.encode()).hexdigest()[:20]
                if 30 <= read.mapping_quality < 255:
                    for side, (lo, hi) in [("left", LEFT), ("right", RIGHT)]:
                        if read.reference_start < hi and read.reference_end > lo:
                            coverage[side].add(mol)
                for edge in edges(read):
                    anchors.append(dict(zip(ANCHOR, [dataset, sample, mol, *edge])))
        inputs[name] = dict(slice_sha256=sha(path), source_bai_sha256=sha(bam_dir / f"{name}.source.bai"),
                            window_molecules_mq30={k: len(v) for k, v in coverage.items()})
    return anchors, inputs


def infer(anchors, sources):
    by_molecule = defaultdict(list)
    for raw in anchors:
        row = {f:(int(raw[f]) if f in ANCHOR[5:] else raw[f]) for f in ANCHOR}
        if row["flag"] & (4 | 256 | 512 | 1024) or not 30 <= row["mq"] < 255 or row["aligned_anchor_bp"] < MIN_ANCHOR:
            continue
        by_molecule[tuple(row[f] for f in ANCHOR[:3])].append(row)
    hits = []
    for molecule, rows in by_molecule.items():
        def add_hit(left, right, right0, method, gap, right_anchor):
            values = [*molecule, left["boundary0"], right0, method, left["strand"], gap,
                      left["mq"], right["mq"], left["aligned_anchor_bp"], right_anchor]
            hits.append(dict(zip(CALL, values)))

        for left in rows:
            if left["kind"] == "deletion" and left["second_anchor_bp"] >= MIN_ANCHOR:
                add_hit(left, left, left["second_boundary0"], "CIGAR_D", 0, left["second_anchor_bp"])
            if left["kind"] != "left":
                continue
            for right in rows:
                if (right["kind"] != "right" or left["query_length"] != right["query_length"] or
                        left["strand"] != right["strand"] or
                        bool(left["flag"] & 2048) == bool(right["flag"] & 2048)):
                    continue
                gap = right["query_edge0"] - left["query_edge0"]
                if left["strand"] == "-":
                    gap = -gap
                if abs(gap) <= MAX_QUERY_GAP:
                    add_hit(left, right, right["boundary0"], "split", gap, right["aligned_anchor_bp"])

    # Count unique molecules at exact breakpoint pairs, then take the most supported
    # pair as a cluster center and collect pairs within the radius at both ends.
    distinct = {tuple(h[k] for k in CALL[:5]) for h in hits}
    frequency = Counter(k[-2:] for k in distinct)
    centers = {}
    while frequency:
        center = min(frequency, key=lambda pair: (-frequency[pair], pair))
        for pair in list(frequency):
            if max(abs(a-b) for a,b in zip(center, pair)) <= BREAKPOINT_RADIUS:
                centers[pair] = center
                del frequency[pair]
    support = {}
    for hit in hits:
        pair = (hit["left0"], hit["right0"])
        center = centers[pair]
        hit.update(zip(CENTER, center))
        key = (*center, hit["dataset"], hit["sample"], hit["molecule"])
        # Prefer direct deletion evidence, then the closest query junction and strongest anchor.
        priority = (hit["method"] != "CIGAR_D", abs(hit["query_gap"]),
                    -min(hit["left_anchor_bp"], hit["right_anchor_bp"]), pair)
        if key not in support or priority < support[key][0]:
            support[key] = (priority, hit)
    molecules = [support[k][1] for k in sorted(support)]
    totals = []
    for source in sources:
        for left, right in sorted(set(centers.values())):
            group = [m for m in molecules if m["dataset"] == source["dataset"] and m["sample"] == source["sample"]
                     and (m["cluster_left0"], m["cluster_right0"]) == (left, right)]
            totals.append(dict(dataset=source["dataset"], sample=source["sample"], cluster_left0=left,
                               cluster_right0=right, molecules=len(group),
                               exact_pair=sum((m["left0"], m["right0"]) == (left, right) for m in group),
                               split=sum(m["method"] == "split" for m in group),
                               cigar_deletion=sum(m["method"] == "CIGAR_D" for m in group),
                               forward=sum(m["strand"] == "+" for m in group),
                               reverse=sum(m["strand"] == "-" for m in group)))
    return molecules, totals


def tsv(fields, rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--bam-dir", type=Path, help="Directory produced by fetch_windows.sh")
    action.add_argument("--check", action="store_true", help="Verify packaged molecule evidence and counts offline")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    out = args.output
    sources = read_table(HERE / "sources.tsv")
    ledger = out / "igl_anchors.tsv.gz"
    manifest_path = out / "igl_junction_manifest.json"
    if args.check:
        manifest = json.loads(manifest_path.read_text())
        if sha(ledger) != manifest["sha256"][ledger.name] or sha(HERE / "sources.tsv") != manifest["sources_sha256"]:
            raise ValueError("IGL evidence or data sources differ from the deposited manifest")
        with gzip.open(ledger, "rt") as stream:
            anchors = list(csv.DictReader(stream, delimiter="\t"))
    else:
        anchors, inputs = collect(args.bam_dir, sources)
        out.mkdir(parents=True, exist_ok=True)
        ledger.write_bytes(gzip.compress(tsv(ANCHOR, anchors).encode(), mtime=0))
    molecules, totals = infer(anchors, sources)
    if not totals:
        raise ValueError("No junction groups in the IGL audit")
    results = {"igl_junction_molecules.tsv": tsv([*CENTER, *CALL], molecules),
               "igl_junction_counts.tsv": tsv(totals[0].keys(), totals)}
    if args.check:
        for name, value in results.items():
            if (out / name).read_text() != value or sha(out / name) != manifest["sha256"][name]:
                raise ValueError(f"Junction evidence disagrees with {name}")
    else:
        for name, value in results.items():
            (out / name).write_text(value)
        manifest = dict(reference="GRCh38 chr22", windows_bed0=[LEFT, RIGHT],
                        coordinates="0-based interbase [left0,right0) reference deletion; retained bases (1-based) left0 and right0+1",
                        split_rule="Same read ID, same strand, same unclipped length, one primary and one supplementary alignment",
                        min_mapq=30, unavailable_mapq=255, aligned_flank_bp=FLANK_BP, min_aligned_anchor_bp=MIN_ANCHOR,
                        max_abs_query_gap_bp=MAX_QUERY_GAP, cluster_radius_per_end_bp=BREAKPOINT_RADIUS,
                        sources_sha256=sha(HERE / "sources.tsv"), inputs=inputs,
                        sha256={name: sha(out / name) for name in [ledger.name, *results]})
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"{len(molecules)} junction-supporting molecule groups across {len(sources)} sample/dataset combinations.")


if __name__ == "__main__":
    main()
