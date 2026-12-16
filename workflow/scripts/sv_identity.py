"""Allele identity checks shared by trio SV discovery and genotyping."""

import re


def inversion_strands(value):
    """Return supported inversion junctions from bare or read-counted STRANDS."""
    seen, supported = set(), set()
    for part in str(value).split(","):
        match = re.fullmatch(r"(\+\+|--)(?::([0-9]+))?", part)
        if not match or match[1] in seen:
            raise ValueError("invalid_inversion_strands")
        strand, count = match.groups()
        seen.add(strand)
        if count is None or int(count) > 0:
            supported.add(strand)
    if not supported:
        raise ValueError("unsupported_inversion_junction")
    return supported
