"""Sample small de novo candidates for IGV review before cutoff calibration."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import tempfile

import pysam

from calibrate_small_variants import configure_run, family_inputs, open_output, read_yaml, run_config
from calibration_profiles import replay_family, resolve_profiles
from repeat_bed import optional_repeat_bed, prepare_repeat_bed


def allele_keys(path):
    with pysam.VariantFile(str(path)) as vcf:
        return {(r.chrom, r.pos, r.ref, r.alts[0]) for r in vcf
                if r.alts and len(r.alts) == 1 and re.fullmatch("[ACGTN]+", r.alts[0])}


def sample_sites(current, relaxed, family, n, seed):
    # The categories are mutually exclusive, so the inclusion probability is
    # sample size divided by group size, also for candidates failing both callers.
    groups = defaultdict(list)
    for key in set.union(*current.values(), *relaxed.values()):
        dv, hc = key in current["dv"], key in current["hc"]
        if key in current["consensus"]:
            group = "current_consensus"
        elif dv and hc:
            group = "current_both_without_consensus"
        elif dv or hc:
            group = "current_dv_only" if dv else "current_hc_only"
        else:
            rdv, rhc = key in relaxed["dv"], key in relaxed["hc"]
            group = "near_miss_both" if rdv and rhc else "near_miss_dv" if rdv else "near_miss_hc"
        variant_class = "SNV" if len(key[2]) == len(key[3]) == 1 else "indel" if len(key[2]) != len(key[3]) else "other"
        groups[group, variant_class].append(key)
    chosen = {}
    for (group, variant_class), keys in groups.items():
        def rank(key):
            ident = json.dumps([seed, family, *key], separators=(",", ":"))
            return hashlib.sha256(ident.encode()).digest()
        for key in sorted(keys, key=rank)[:n]:
            chosen[key] = (group, variant_class, len(keys), min(len(keys), n))
    return chosen


def write_review(outdir, selected, family, child, build, files, reference):
    # Retain genotype only. The viewer and reviewer sheet omit caller name,
    # group, site quality, and the decision being evaluated.
    header = pysam.VariantHeader()
    with pysam.FastaFile(reference) as fasta:
        order = {chrom: i for i, chrom in enumerate(fasta.references)}
        for chrom, length in zip(fasta.references, fasta.lengths):
            header.contigs.add(chrom, length=length)
    header.formats.add("GT", 1, "String", "Genotype")
    samples = None
    sources = {}
    gt_sources = {key: "hc" if group in ("current_hc_only", "near_miss_hc") else "dv"
                  for key, (group, _, _, _) in selected.items()}
    requests = {"dv": defaultdict(set), "hc": defaultdict(set)}
    for key, caller in gt_sources.items():
        requests[caller][key[:2]].add(key)
    for caller, by_pos in requests.items():
        path = files[f"{caller}_vcf"]
        with pysam.VariantFile(str(path)) as vcf:
            if samples is None:
                samples = list(vcf.header.samples)
                for sample in samples:
                    header.add_sample(sample)
            elif set(samples) != set(vcf.header.samples):
                raise ValueError("Caller VCF sample identities differ")
            if child not in samples:
                raise ValueError(f"Child {child!r} missing from {path}")
            for (chrom, pos), keys in by_pos.items():
                if chrom not in vcf.header.contigs:
                    continue
                for record in vcf.fetch(chrom, pos - 1, pos):
                    if not record.alts or len(record.alts) != 1:
                        continue
                    key = (chrom, record.pos, record.ref, record.alts[0])
                    if key not in keys:
                        continue
                    if key in sources:
                        raise ValueError(f"Duplicate review allele {key} in supporting {caller} VCF {path}")
                    sources[key] = {s: (record.samples[s].get("GT"), record.samples[s].phased) for s in samples}
    if sources.keys() != selected.keys():
        missing = sorted(selected.keys() - sources.keys())
        raise ValueError(f"Review allele {missing[0]} absent from its supporting {gt_sources[missing[0]]} VCF "
                         f"({len(missing)} missing)")
    columns = ["family_id", "child_id", "reference_build", "chrom", "pos_1based", "ref", "alt"]
    with (outdir / "review.tsv").open("w") as sheet, (outdir / "sampling.tsv").open("w") as manifest, \
            pysam.VariantFile(str(outdir / f"{family}.review.vcf"), "w", header=header) as vcf:
        review = csv.writer(sheet, delimiter="\t", lineterminator="\n")
        sampling = csv.writer(manifest, delimiter="\t", lineterminator="\n")
        review.writerow([*columns, "label", "reason", "reviewer", "screenshot"])
        sampling.writerow([*columns, "sampling_group", "variant_class", "group_size", "group_sampled", "sampling_fraction", "gt_source"])
        for key in sorted(selected, key=lambda k: (order[k[0]], *k[1:])):
            chrom, pos, ref, alt = key
            group, variant_class, count, n = selected[key]
            identity = [family, child, build, *key]
            review.writerow([*identity, "unreviewed", "", "", ""])
            sampling.writerow([*identity, group, variant_class, count, n, n / count, gt_sources[key]])
            record = header.new_record(contig=chrom, start=pos - 1, alleles=(ref, alt),
                                       id=f"{chrom}:{pos}:{ref}:{alt}")
            for sample in samples:
                gt, phased = sources[key][sample]
                record.samples[sample]["GT"] = gt or (None, None)
                record.samples[sample].phased = phased
            vcf.write(record)


def prepare(args):
    config, build = run_config(args)
    if args.per_group < 1:
        raise ValueError("--per-group must be positive")
    files = family_inputs(config, args.family)
    with files["ped"].open() as ped:
        people = [line.split() for line in ped if line.strip() and not line.lstrip().startswith("#")]
    children = [p[1] for p in people if p[0] == args.family and len(p) >= 6 and p[2] != "0" and p[3] != "0"]
    if len(children) != 1:
        raise ValueError(f"Expected one trio child for {args.family} in {files['ped']}")
    profile = resolve_profiles(config["call_dnm"], {"discovery": read_yaml(args.discovery_profile)})["discovery"]
    strand_inputs = {}
    if "child_strand_bias" in profile["hc"]:
        child = children[0]
        strand_inputs = dict(child=child, reference=config["ref"]["sequence"],
                             child_gvcf=family_inputs(config, args.family, child=child)["child_gvcf"])
    lock = open_output(args.outdir)
    with tempfile.TemporaryDirectory(dir=args.outdir) as scratch:
        source_bed = optional_repeat_bed(config["call_dnm"].get("exclude_regions_bed"))
        prepared_bed = None
        if source_bed is not None:
            prepared_bed = Path(scratch) / "excluded.bed"
            prepare_repeat_bed(source_bed, prepared_bed)
        replay = replay_family(profile, dv_vcf=files["dv_vcf"], hc_vcf=files["hc_vcf"],
                               ped=files["ped"], interval=config["call_dnm"]["interval"], workdir=Path(scratch),
                               exclude_regions_bed=prepared_bed, **strand_inputs)
        current = {name: allele_keys(path) for name, path in files["archive"].items()}
        relaxed = {name: allele_keys(replay[name]) for name in ("dv", "hc")}
        chosen = sample_sites(current, relaxed, args.family, args.per_group, args.seed)
        write_review(args.outdir, chosen, args.family, children[0], build, files, config["ref"]["sequence"])
    provenance = {"family": args.family, "seed": args.seed, "per_group": args.per_group,
                  "discovery_profile": profile, "baseline": config["call_dnm"], "output_dir": str(config["output_dir"])}
    (args.outdir / "sampling.json").write_text(json.dumps(provenance, indent=2) + "\n")
    lock.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    configure_run(parser)
    parser.add_argument("--family", required=True)
    parser.add_argument("--discovery-profile", required=True, help="Partial call_dnm YAML with relaxed review thresholds")
    parser.add_argument("--per-group", default=20, type=int, help="Maximum sites per sampling group and variant class")
    parser.add_argument("--seed", default="1")
    try:
        prepare(parser.parse_args())
    except (ValueError, OSError) as error:
        parser.exit(1, f"Review preparation failed: {error}\n")
