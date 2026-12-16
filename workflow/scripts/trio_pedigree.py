"""Read trio relationships from PED parent IDs independently of recorded sex."""
from collections import defaultdict
from typing import NamedTuple


class Member(NamedTuple):
    id: str
    father: str
    mother: str
    sex: str


SEX_CODES = {"1": "1", "m": "1", "male": "1", "2": "2", "f": "2", "female": "2",
             **dict.fromkeys(("0", ".", "-9", "na", "unknown"), "0")}


def read_trios(paths):
    """Yield each family ID with its father, mother and child in caller order."""
    families = defaultdict(dict)
    for path in paths:
        with open(path) as handle:
            for n, line in enumerate(handle, 1):
                fields = line.split()
                if not fields or fields[0].startswith("#") or fields[0] == "family_id":
                    continue
                if len(fields) < 6:
                    raise ValueError(f"{path}:{n}: expected at least six PED fields")
                family, sample, father, mother, sex, phenotype = fields[:6]
                sex = SEX_CODES.get(sex.lower())
                if sex is None or phenotype not in ("0", "1", "2", ".", "-9", "NA", "unknown"):
                    raise ValueError(f"{path}:{n}: invalid PED sex or phenotype for {sample}")
                if sample in families[family]:
                    raise ValueError(f"{path}:{n}: duplicate PED record for {family}/{sample}")
                families[family][sample] = Member(sample, father, mother, sex)

    for family, members in families.items():
        children = [p for p in members.values() if p.father not in ("0", ".") and p.mother not in ("0", ".")]
        if not children:
            raise ValueError(f"{family}: no child has two parent IDs in the PED")
        for child in children:
            ids = (child.father, child.mother, child.id)
            if len(set(ids)) != 3 or any(i not in members for i in ids):
                raise ValueError(f"{family}/{child.id}: expected three distinct trio members in the PED")
            yield family, (members[child.father], members[child.mother], child)


def read_members(paths):
    """Deduplicate repeated parents while preserving every trio in a family."""
    members = {}
    for family, trio in read_trios(paths):
        for person, role in zip(trio, ("father", "mother", "child")):
            record = (family, person.id, role, person.sex)
            if members.setdefault((family, person.id), record) != record:
                raise ValueError(f"{family}: inconsistent roles for {person.id}")
    if not members:
        raise ValueError("No pedigree records supplied")
    return list(members.values())


def validate_check_members(paths, rows, *, allow_unassigned=False):
    """Require one result per PED member before issuing a parental pass marker."""
    remaining = set(read_members(paths))
    for row in rows:
        if None in row or None in row.values() or not row.get("status"):
            raise ValueError("Incomplete pedigree check row")
        if allow_unassigned and row["family"] == "NA" and row["role"] == "unassigned":
            continue
        member = (row["family"], row["sample"], row["role"], row["ped_sex"])
        if member not in remaining:
            raise ValueError(f"Unexpected or duplicate pedigree check for {member[0]}/{member[1]}")
        remaining.remove(member)
    if remaining:
        missing = ", ".join(f"{family}/{sample}" for family, sample, _, _ in sorted(remaining))
        raise ValueError(f"Missing pedigree checks for {missing}")
