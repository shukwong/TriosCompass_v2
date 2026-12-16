"""Production filter expressions for small de novo variants."""

import math
from decimal import Decimal, ROUND_FLOOR


X_CONTIGS = ("chrX", "X")


def child_strand_expression(hc_cutoffs):
    """Build the optional bcftools gate evaluated after child-specific annotation."""
    if "child_strand_bias" not in hc_cutoffs:
        return None
    settings = hc_cutoffs["child_strand_bias"]
    fields = {"max_fs": ("CHILD_FS", "<="), "max_sor": ("CHILD_SOR", "<="),
              "min_alt_per_strand": ("CHILD_ALT_STRAND_MIN", ">=")}
    if not isinstance(settings, dict) or set(settings) - set(fields):
        raise ValueError("hc.child_strand_bias must be a mapping with keys max_fs, max_sor, or min_alt_per_strand")
    gates = []
    for key, (tag, comparison) in fields.items():
        if key not in settings:
            continue
        cutoff = settings[key]
        if type(cutoff) not in (int, float) or cutoff < 0 or (isinstance(cutoff, float) and not math.isfinite(cutoff)):
            raise ValueError(f"hc.child_strand_bias.{key} must be a finite nonnegative number")
        if key == "min_alt_per_strand" and type(cutoff) is not int:
            raise ValueError("hc.child_strand_bias.min_alt_per_strand must be a nonnegative integer")
        if isinstance(cutoff, float):
            # The saved GATK-style scores have three decimal places. Compare in
            # that domain so VCF Float conversion preserves the cutoff boundary.
            score_limit = Decimal(str(cutoff))
            if score_limit.as_tuple().exponent < -3:
                cutoff = score_limit.quantize(Decimal("0.001"), rounding=ROUND_FLOOR)
        gates.append(f'(INFO/{tag}!="." && INFO/{tag}{comparison}{cutoff})')
    return " && ".join(gates) or None


def dnm_predicates(profile, caller):
    """Return ordered, named predicates shared by production and diagnostic replay."""
    cutoffs = profile[caller]
    on_x = "(" + " || ".join(f"variant.CHROM == '{chrom}'" for chrom in X_CONTIGS) + ")"
    male_x = f"({on_x} && kid.sex == 'male')"
    min_pl = cutoffs["min_PL"]
    child_gq = cutoffs["min_01_gq"]
    parent_gq = cutoffs["min_00_gq"]
    child_het = (
        f"((kid.GQ >= {child_gq} && kid.het) || "
        f"(kid.PL[0] >= {min_pl} && kid.PL[2] >= {min_pl} && kid.PL[1] == 0))"
    )
    child_alt = (
        f"((kid.GQ >= {child_gq} && kid.hom_alt) || "
        f"(kid.PL[0] >= {min_pl} && kid.PL[1] >= {min_pl} && kid.PL[2] == 0))"
    )
    ab = profile["AB"]
    predicates = {
        "child_genotype_quality": f"({male_x} ? {child_alt} : {child_het})",
        "child_allele_balance": f"({male_x} ? kid.AB > 0.98 : (kid.AB > {ab} && kid.AB < 1-{ab}))",
    }
    for sample, label in (("mom", "mother"), ("dad", "father")):
        predicates[f"{label}_genotype_quality"] = (
            f"(({sample}.GQ >= {parent_gq} && {sample}.hom_ref) || "
            f"({sample}.PL[0] == 0 && {sample}.PL[1] >= {min_pl} && {sample}.PL[2] >= {min_pl}))"
        )
        predicates[f"{label}_alternate_fraction"] = (
            f"({sample}.AD[1]/({sample}.AD[0]+{sample}.AD[1]) < {profile['max_err']})"
        )
    divisors = {"child": f"(1+({male_x} ? 1 : 0))", "father": f"(1+({on_x} ? 1 : 0))", "mother": "1"}
    for sample, label in (("kid", "child"), ("mom", "mother"), ("dad", "father")):
        depth = f"({sample}.AD[0]+{sample}.AD[1])"
        predicates[f"{label}_depth"] = (
            f"({depth} >= {cutoffs['min_dp']}/{divisors[label]} && "
            f"{depth} < {cutoffs['max_dp']}/{divisors[label]})"
        )
    # Preserve short-circuit order when a failing gate precedes missing downstream evidence.
    order = ("child_genotype_quality", "child_allele_balance", "child_depth",
             "mother_genotype_quality", "father_genotype_quality",
             "mother_alternate_fraction", "father_alternate_fraction", "mother_depth", "father_depth")
    return {name: predicates[name] for name in order}


def dnm_expression(profile, caller):
    return "denovo:" + " && ".join(dnm_predicates(profile, caller).values())
