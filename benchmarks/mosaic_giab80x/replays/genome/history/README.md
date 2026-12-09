# Historical genome evidence and allele comparisons

Each patch restores the complete autosomal evidence table for one earlier caller, including REJECT alleles absent from its VCF. The source is the 739,719-row follow-up table. The original and reviewed tables have 721,755 and 737,346 rows, respectively. The SHA-256 digests were computed from the original uncompressed run outputs. [Follow-up evidence](../followup_default/GIAB.evidence.tsv.gz) · [Historical evidence checksums](evidence.sha256)

Run the verification from `benchmarks/mosaic_giab80x` to check the VCF overlaps, all changed PASS rows and all phase transitions.

```bash
python3 replays/check_genomes.py --check
```

The output option regenerates the two comparison JSONs, the changed-PASS and changed-phase TSVs for each pair, and the three-way overlap summary in another directory.

```bash
python3 replays/check_genomes.py --output /tmp/giab-comparisons
```

The checker restores both earlier input tables in a temporary directory, verifies their digests, then joins the tables by chromosome, one-based position, REF and ALT. The changed-phase files list each shared allele for which at least one family member changed phase category. The six phase columns give the old and new state for all three family members. An allele with changes in two family members appears once. The changed-PASS files also give the old and new classification, tier, reason and agreement of the 11 nonphase fragment metrics per family member. Missing alleles are marked with a dot. [Comparison code](../../compare_evidence.py) · [6,978 changes from the original to the reviewed caller](../fda649c/changed_phase_from_original.tsv.gz) · [4,020 changes from the reviewed caller to the follow-up](../followup_default/changed_phase_from_fda649c.tsv.gz)

## Recover or recreate the underlying evidence files

To retain the recovered TSVs, run the restoration script directly. Allow 1 GiB of scratch space. Bash, GNU patch, GNU coreutils and gzip are required.

```bash
bash replays/genome/history/restore.sh /tmp/giab-evidence
```

The historical columns are a prefix of the follow-up columns. The original caller used the first 51 columns and the reviewed caller used the first 54. The patches record all remaining row and value differences. To recreate a patch from a historical run, set `historical_evidence` to its full compressed evidence file, `version` to `74c5a93` or `fda649c`, and `fields` to 51 or 54, respectively. GNU diff returns status 1 when it finds differences.

```bash
set -eu
work=$(mktemp -d)
gzip -dc replays/genome/followup_default/GIAB.evidence.tsv.gz | cut -f "1-$fields" > "$work/followup.tsv"
gzip -dc "$historical_evidence" > "$work/$version.tsv"
diff --unified=0 --label followup.tsv --label "$version.tsv" \
    "$work/followup.tsv" "$work/$version.tsv" > "$work/$version.patch" || test "$?" = 1
gzip -n -6 -c "$work/$version.patch" > "$work/$version.patch.gz"
```

The follow-up model was frozen on a worktree based on `fda649c`. Its classifier, reporter and child scorer exactly match the three files subsequently committed in `2610686`. Both commit identifiers and the three SHA-256 hashes are recorded in the follow-up manifest. [Follow-up manifest](../followup_default/manifest.json)
