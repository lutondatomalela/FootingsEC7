"""Identity-based coverage; no repeated numerical case can replace a missing one."""
from collections import Counter


def compare_variant_ids(requested, actual):
    wanted=Counter(requested);got=Counter(actual)
    missing=sorted((wanted-got).elements());extra=sorted((got-wanted).elements())
    return dict(variant_identity_ok=bool(wanted) and not missing and not extra and all(v==1 for v in wanted.values()),missing_variant_ids=missing,unexpected_variant_ids=extra)
