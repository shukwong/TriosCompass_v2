import sys
sys.path.insert(0, os.path.dirname(workflow.source_path("../scripts/trio_pedigree.py")))
from trio_pedigree import read_trios


ped_dir = config["ped_dir"]
ped_files = sorted(glob.glob(os.path.join(ped_dir, "*.ped")))
families = {}
for family_id, trio in read_trios(ped_files):
    # The caller DAG uses one trio per family ID, as in the original workflow.
    if family_id in families and config.get("sv_integration", {}).get("enable", False):
        raise ValueError(f"{family_id}: expected exactly one complete trio per SV analysis")
    families.setdefault(family_id, trio)

fam_ids = list(families)
CHILD_DICT = {family: child.id for family, (_, _, child) in families.items()}
child_ids = list(CHILD_DICT.values())
final_subjs = sorted({person.id for trio in families.values() for person in trio})
