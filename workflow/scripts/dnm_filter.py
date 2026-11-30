"""Production slivar predicates for small de novo variants."""


def dnm_predicates(profile, caller):
    """Return ordered, named predicates shared by production and diagnostic replay."""
    cutoffs = profile[caller]
    male_x = "(variant.CHROM == 'chrX' && kid.sex == 'male')"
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
    divisors = {"child": f"(1+({male_x} ? 1 : 0))", "father": "(1+(variant.CHROM == 'chrX' ? 1 : 0))", "mother": "1"}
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
