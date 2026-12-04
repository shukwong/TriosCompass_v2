"""Score discovery and carrier classification for the GIAB child mosaic SNV benchmark."""
import argparse
from array import array
import bisect
from collections import Counter, defaultdict
import csv
import gzip
import json
import math
from pathlib import Path
import tempfile

import pysam


BINS = ("<5%", "5-<10%", "10-<20%", "20-30%", ">30%")
SCORE_BINS = BINS[1:4]
TIERS = ("PASS", "PASS+REVIEW")
PLATFORMS = ("Duplex", "BGI", "Element", "Pacbio")
ALLELE_COLUMNS = ("chrom", "pos", "ref", "alt")


def bin_vaf(v):
    if not 0 <= v <= 1:
        raise ValueError(f"Invalid VAF {v}")
    if v < 0.05:
        return BINS[0]
    if v < 0.10:
        return BINS[1]
    if v < 0.20:
        return BINS[2]
    return BINS[3] if v <= 0.30 else BINS[4]


def wilson(x, n):
    if not n:
        return ".", ".", "."
    p, z = x / n, 1.95996398454
    denom = 1 + z*z/n
    center = (p + z*z/(2*n)) / denom
    half = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / denom
    return tuple(round(v, 6) for v in (p, max(0, center-half), min(1, center+half)))


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def write_table(path, rows):
    if not rows:
        raise ValueError(f"Missing table rows for {path}")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read_bed(path):
    bed = defaultdict(lambda: (array("I"), array("I")))
    with open_text(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            c, a, b = line.split()[:3]
            start, end = int(a), int(b)
            starts, ends = bed[c]
            if end <= start or start < 0 or (ends and start < starts[-1]):
                raise ValueError(f"Invalid or unsorted interval in {path}: {line.strip()}")
            if ends and start <= ends[-1]:
                ends[-1] = max(ends[-1], end)
            else:
                starts.append(start)
                ends.append(end)
    return dict(bed)


def contains(bed, chrom, pos1):
    starts, ends = bed.get(chrom, ((), ()))
    idx = bisect.bisect_right(starts, pos1 - 1) - 1
    return idx >= 0 and pos1 <= ends[idx]


def mask_size(bed):
    return sum(sum(ends) - sum(starts) for starts, ends in bed.values())


def shared_size(left, right):
    total = 0
    for chrom in left.keys() & right.keys():
        a, b = left[chrom]
        c, d = right[chrom]
        i = j = 0
        while i < len(a) and j < len(c):
            total += max(0, min(b[i], d[j]) - max(a[i], c[j]))
            if b[i] < d[j]:
                i += 1
            else:
                j += 1
    return total


def read_truth(vcf, db, expected):
    truth = {}
    with open_text(vcf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c, p, _, ref, alt = line.rstrip().split("\t", 5)[:5]
            key = (c, int(p), ref, alt)
            if key in truth or ref not in ("A","C","G","T") or alt not in ("A","C","G","T"):
                raise ValueError(f"Unexpected mosaic truth record {key}")
            truth[key] = dict(zip(ALLELE_COLUMNS, key))
    if len(truth) != expected:
        raise ValueError(f"Expected {expected} mosaic truth alleles; found {len(truth)}")
    with open(db) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            c, p, ref, alt, _ = line.split("\t", 4)
            key = c, int(p), ref, alt
            if key not in truth:
                continue
            row = dict(zip(header, line.rstrip().split("\t")))
            item = truth[key]
            if "truth_vaf_orthogonal" in item:
                raise ValueError(f"Duplicate supplementary record for {key}")
            n = sum(int(row[k+"_depth"]) for k in PLATFORMS)
            a = sum(int(row[k+"_alt_depth"]) for k in PLATFORMS)
            nt, at = int(row["n_ci"]), int(row["x_ci"])
            if (nt != n + int(row["Illumina_depth"]) or at != a + int(row["Illumina_alt_depth"])
                    or not (0 < a <= n and 0 < at <= nt)):
                raise ValueError(f"Unexpected official cross-platform pooling at {key}")
            item.update(orthogonal_alt=a, orthogonal_depth=n, truth_vaf_orthogonal=a/n,
                        bin_orthogonal=bin_vaf(a/n), published_alt=at, published_depth=nt,
                        truth_vaf_published=at/nt, bin_published=bin_vaf(at/nt))
    if any("truth_vaf_orthogonal" not in row for row in truth.values()):
        raise ValueError("Supplementary table did not match all GIAB truth alleles")
    return truth


def shard_layout(path):
    shards = {}
    with open(path) as f:
        for line in f:
            shard, region = line.rstrip("\n").split("\t")
            chrom, bounds = region.rsplit(":", 1)
            a, b = map(int, bounds.split("-"))
            intervals = shards.setdefault(chrom, [])
            if b < a or a != (1 if not intervals else intervals[-1][1] + 1):
                raise ValueError(f"Noncontiguous core in {path}: {region}")
            intervals.append((a, b, shard))
    return shards


def observed_genotype(vcf, key, sample):
    chrom, pos, ref, alt = key
    hit, carrier, detail = False, False, []
    for v in vcf.fetch(chrom, pos-1, pos):
        offset = pos - v.pos
        if not 0 <= offset < len(v.ref) or v.ref[offset] != ref:
            continue
        # Upstream callers can retain shared context on an SNV in a mixed record.
        target = v.ref[:offset] + alt + v.ref[offset + 1:]
        if target not in (v.alts or ()):
            continue
        hit = True
        call = v.samples[sample]
        gt = call.get("GT") or ()
        carrier |= (v.alts.index(target) + 1) in gt
        detail.append("/".join("." if g is None else str(g) for g in gt) or ".")
    return int(hit), int(carrier), ",".join(detail) or "."


def raw_routes(truth, paths, sample, shards):
    with pysam.VariantFile(str(paths["dv"])) as dv, pysam.VariantFile(str(paths["hc"])) as hc:
        for key, row in truth.items():
            chrom, pos, _, _ = key
            owners = [s for a, b, s in shards.get(chrom, []) if a <= pos <= b]
            if len(owners) != 1:
                raise ValueError(f"Expected one core owner for {key}")
            row["core_shard"] = owners[0]
            with pysam.VariantFile(str(paths["m2_dir"] / (owners[0] + ".vcf.gz"))) as mutect:
                m2, _, mgt = observed_genotype(mutect, key, sample)
            row.update(raw_mutect=m2, mutect_child_gt=mgt)
            d, dg, dgt = observed_genotype(dv, key, sample)
            h, hg, hgt = observed_genotype(hc, key, sample)
            row.update(raw_dv_allele=d, raw_dv_child_gt=dgt, raw_dv_child_carrier=dg,
                       raw_hc_allele=h, raw_hc_child_gt=hgt, raw_hc_child_carrier=hg,
                       raw_discovered=int(bool(m2 or dg or hg)), germline_consensus=0)
    with open_text(paths["baseline"]) as f:
        for line in f:
            if not line.startswith("#"):
                c, p, _, r, alts = line.rstrip().split("\t",5)[:5]
                for alt in alts.split(","):
                    k = (c,int(p),r,alt)
                    if k in truth:
                        truth[k]["germline_consensus"] = 1


class GermlineSweep:
    """Match exact allele against the combined GIAB VCF in one coordinate-ordered pass."""
    def __init__(self, vcf, sample):
        self.vcf, self.sample = vcf, sample
        self.chrom = None
        self.records = iter(())
        self.next_record = None
        self.last_pos = None
        self.alleles = set()

    def matches(self, key):
        chrom, pos, ref, alt = key
        if chrom != self.chrom:
            self.records = self.vcf.fetch(chrom)
            self.next_record = next(self.records, None)
            self.chrom, self.last_pos = chrom, None
        if self.last_pos != pos:
            self.alleles.clear()
            while self.next_record is not None and self.next_record.pos <= pos:
                rec = self.next_record
                if rec.pos == pos:
                    gt = rec.samples[self.sample].get("GT") or ()
                    self.alleles.update((rec.ref, a) for i, a in enumerate(rec.alts or (), 1) if i in gt)
                self.next_record = next(self.records, None)
            self.last_pos = pos
        return (ref, alt) in self.alleles


def summarize_recall(truth, scheme):
    rows = []
    for scope in ("all_truth", "coverage_callable"):
        for b in ("ALL", *BINS):
            group = [r for r in truth.values() if (scope=="all_truth" or r["coverage_callable"])
                     and (b=="ALL" or r["bin_"+scheme]==b)]
            out = dict(vaf_basis=scheme, scope=scope, vaf_bin=b, n_truth=len(group))
            for label, col in (("raw_discovered", "raw_discovered"),
                               ("trio_remeasured", "selected"), ("child_pass", "pass_child"),
                               ("child_pass_or_review", "pass_or_review_child"),
                               ("archived_germline_overlap", "germline_consensus")):
                count = sum(r[col] for r in group)
                rate, low, high = wilson(count, len(group))
                out[label] = count
                out[label+"_rate"] = rate
                out[label+"_ci_low"] = low
                out[label+"_ci_high"] = high
            rows.append(out)
    return rows


def score(args, tmp):
    prefix = args.mosaic_prefix
    truth_dir = args.truth_dir
    stem = "HG002_GRCh38_MosaicSNVv1.1"
    truth = read_truth(truth_dir/(stem+".vcf.gz"), truth_dir/"HG002_GRCh38_mosaic_database.tsv", args.expected_truth)
    mask = read_bed(truth_dir/(stem+".bed"))
    call = read_bed(Path(str(prefix) + ".callable.bed.gz"))
    callable_bp = mask_size(call)
    giab_bp = mask_size(mask)
    overlap_bp = shared_size(mask,call)
    if not (0 < overlap_bp <= min(callable_bp,giab_bp)):
        raise ValueError("Empty or inconsistent intersected evaluation BED")
    shards = shard_layout(args.shards)
    rank = {chrom:i for i,chrom in enumerate(shards)}
    raw_routes(truth, dict(m2_dir=args.discovery_dir, dv=args.dv_vcf, hc=args.hc_vcf,
                           baseline=args.baseline_vcf), args.child, shards)
    for key, r in truth.items():
        c, pos, _, _ = key
        if not contains(mask, c, pos):
            raise ValueError(f"Official mosaic truth outside declared scoring regions: {key}")
        r.update(coverage_callable=int(contains(call,c,pos)), selected=0, classification=".", tier=".",
                 sources=".", reason=".", child_alt=".", child_dp=".", observed_vaf=".",
                 pass_child=0, pass_or_review_child=0,
                 outcome="not_trio_selected" if r["raw_discovered"] else "absent_upstream")
    germline_vcf = truth_dir/(stem+"_GermlineV4.2.1.vcf.gz")
    counts, burdens = Counter(), Counter()
    query_counts = Counter()
    query_columns = ["chrom","pos","ref","alt","tier","child_dp","child_alt","observed_vaf","observed_bin",
                     "giab_region","coverage_callable","truth_allele","germline_allele","assessment"]
    with pysam.VariantFile(str(germline_vcf)) as combined, gzip.open(tmp/"child_queries.tsv.gz","wt") as fq:
        germ = GermlineSweep(combined, args.giab_sample)
        query = csv.writer(fq, delimiter="\t",lineterminator="\n")
        query.writerow(query_columns)
        previous = None
        with open_text(Path(str(prefix) + ".evidence.tsv.gz")) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                c, pos, ref, alt = row["chrom"],int(row["pos"]),row["ref"],row["alt"]
                key = c,pos,ref,alt
                order = rank[c],pos,ref,alt
                if previous is not None and order <= previous:
                    raise ValueError(f"Duplicate or out-of-order evidence allele: {key}")
                previous = order
                inside, eligible = contains(mask,c,pos), contains(call,c,pos)
                cl, tier = row["classification"],row["tier"]
                if tier not in {"PASS","REVIEW","REJECT"}:
                    raise ValueError(f"Unexpected confidence tier {tier}")
                scopes = ["all_autosomes"]
                if eligible: scopes.append("coverage_callable")
                if inside: scopes.append("GIAB_BED")
                if inside and eligible: scopes.append("GIAB_BED_and_callable")
                for scope in scopes:
                    burdens[scope,cl,tier] += 1
                is_hit = key in truth
                childcall = cl == "child_mosaic" and tier in ("PASS","REVIEW")
                if is_hit:
                    r = truth[key]
                    if r["selected"] or not r["raw_discovered"]:
                        raise ValueError(f"Inconsistent raw discovery or duplicate at {key}")
                    r.update(selected=1, classification=cl,tier=tier,sources=row["sources"],reason=row["reason"],
                             child_dp=row["child_dp"],child_alt=row["child_alt"],observed_vaf=row["child_vaf"],
                             pass_child=int(childcall and tier=="PASS"),pass_or_review_child=int(childcall),
                             outcome="child_"+tier.lower() if childcall else cl+"_"+tier.lower())
                if not childcall:
                    continue
                a,n = int(row["child_alt"]),int(row["child_dp"])
                obs = a/n
                obin = bin_vaf(obs)
                if abs(float(row["child_vaf"])-obs) > 0.000001:
                    raise ValueError(f"Inconsistent counts and VAF at {key}")
                # The combined VCF also contains the 85 mosaics; only non-truth alleles are germline flags.
                gm = not is_hit and germ.matches(key)
                assessed = inside and obin in SCORE_BINS
                label = ("known_mosaic" if is_hit else
                         ("germline_FP" if gm else "nontruth_FP") if assessed else "outside_scoring_range")
                query.writerow([*key,tier,n,a,obs,obin,int(inside),int(eligible),int(is_hit),int(gm),label])
                for threshold in (TIERS if tier == "PASS" else ("PASS+REVIEW",)):
                    query_counts[threshold] += 1
                    if assessed:
                        for scope in ("GIAB_BED", "GIAB_BED_and_callable") if eligible else ("GIAB_BED",):
                            for b in (obin, "5-30%"):
                                counts[threshold,scope,b,"TP" if is_hit else "FP"] += 1
                                if gm: counts[threshold,scope,b,"germline_FP"] += 1
    for r in truth.values():
        if r["raw_discovered"] == 0 and r["selected"]:
            raise ValueError("Raw discovery and evidence accumulation disagree")
    write_table(tmp/"child_per_truth.tsv",list(truth.values()))
    write_table(tmp/"child_recall_by_vaf.tsv",summarize_recall(truth,"orthogonal"))
    write_table(tmp/"child_recall_published_vaf.tsv",summarize_recall(truth,"published"))
    precision = []
    for threshold in TIERS:
        for scope, bases in (("GIAB_BED",giab_bp),("GIAB_BED_and_callable",overlap_bp)):
            for b in ("5-30%", *SCORE_BINS):
                tp,fp,gfp = (counts[threshold,scope,b,k] for k in ("TP","FP","germline_FP"))
                rate,low,high = wilson(tp,tp+fp)
                precision.append(dict(tier=threshold,scope=scope,observed_vaf_bin=b,queries=tp+fp,
                                      truth_match=tp,nontruth=fp,known_germline_nontruth=gfp,
                                      other_nontruth=fp-gfp,precision=rate,ci_low=low,ci_high=high,
                                      bp=bases,false_calls_per_Gb=round(fp*1e9/bases,6)))
    write_table(tmp/"child_precision_by_vaf.tsv",precision)
    write_table(tmp/"genome_wide_burdens.tsv",[dict(scope=c,classification=k,tier=t,count=n)
                for (c,k,t),n in sorted(burdens.items())] or [dict(scope="all_autosomes",classification=".",tier=".",count=0)])
    rows = list(truth.values())
    meta = {
        "truth":len(rows), "raw_discovered":sum(r["raw_discovered"] for r in rows),
        "trio_remeasured":sum(r["selected"] for r in rows), "child_pass":sum(r["pass_child"] for r in rows),
        "child_pass_or_review":sum(r["pass_or_review_child"] for r in rows),
        "coverage_callable_truth":sum(r["coverage_callable"] for r in rows),
        "germline_consensus_overlap":sum(r["germline_consensus"] for r in rows),
        "genome_wide_rows":sum(n for (scope,_,_),n in burdens.items() if scope=="all_autosomes"),
        "genome_wide_child_calls":{t:query_counts[t] for t in TIERS},
        "coverage_callable_bp":callable_bp,"GIAB_bed_bp":giab_bp,"GIAB_callable_intersection_bp":overlap_bp,
        "truth_VAF_orthogonal":"(Duplex+BGI+Element+Pacbio) alternate depths / total depths, excluding Illumina",
        "truth_VAF_published":"x_ci/n_ci; includes 300x Illumina discovery reads for this HG002 batch",
        "raw_discovery":"exact ALT in Mutect2 or exact ALT present in the child's upstream DV or HC GT",
        "child_precision":"correct child class; restrict query to observed 5-30% VAF and indicated BED; exact allele matching",
        "uncertainty":"95% Wilson intervals; empty denominators reported as a dot",
    }
    (tmp/"child_score_summary.json").write_text(json.dumps(meta,indent=2)+"\n")
    return meta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workflow-output", type=Path, required=True,
                        help="TriosCompass output directory for the GRCh38 GIAB family")
    parser.add_argument("--truth-dir", type=Path, required=True, help="Directory populated by get_truth.py")
    parser.add_argument("--out", type=Path, required=True, help="Output directory for scored tables")
    parser.add_argument("--mosaic-prefix", type=Path, help="Override the mosaic family output prefix")
    parser.add_argument("--discovery-dir", type=Path, help="Override the directory of indexed Mutect2 core VCFs")
    parser.add_argument("--dv-vcf", type=Path, help="Override the indexed joint DeepVariant VCF")
    parser.add_argument("--hc-vcf", type=Path, help="Override the indexed GATK genotype VCF")
    parser.add_argument("--baseline-vcf", type=Path, help="Override the archived germline DNM consensus VCF")
    parser.add_argument("--shards", type=Path, default=Path(__file__).with_name("shards.tsv"))
    parser.add_argument("--child", default="HG002_NA24385_son")
    parser.add_argument("--giab-sample", default="HG002")
    args = parser.parse_args()
    args.expected_truth = 85
    root = args.workflow_output
    args.mosaic_prefix = args.mosaic_prefix or root/"mosaic/families/GIAB"
    args.discovery_dir = args.discovery_dir or root/"mosaic/discovery/GIAB"
    args.dv_vcf = args.dv_vcf or root/"glnexus/GIAB.dv_combined.vcf.gz"
    args.hc_vcf = args.hc_vcf or root/"gatk_genotype_gvcf_pb/GIAB.genotype_gvcf.g.vcf.gz"
    args.baseline_vcf = args.baseline_vcf or root/"dnm_vcf/GIAB.dnm.vcf.gz"
    dest = args.out
    dest.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest) as tmpdir:
        tmp=Path(tmpdir)
        meta=score(args,tmp)
        for path in sorted(tmp.iterdir(),key=lambda p:p.name=="child_score_summary.json"):
            path.replace(dest/path.name)
    print(json.dumps(meta,indent=2))


if __name__=="__main__":
    main()
