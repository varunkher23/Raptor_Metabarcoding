"""Diet summary table helpers (FOO / RRA aggregation)."""
from __future__ import annotations

import pandas as pd

# Curated DNP rodent genera (Sciuridae + Muridae/Gerbillinae). Lepus = lagomorph, not included.
RODENT_GENERA = frozenset(
    {
        "Meriones",
        "Gerbillus",
        "Tatera",
        "Millardia",
        "Funambulus",
        "Rattus",
        "Mus",
        "Bandicota",
        "Nesokia",
        "Golunda",
        "Hystrix",
    }
)
RODENTIA_LABEL = "Rodentia"


def is_rodent_taxon(name: str) -> bool:
    if not name or name in ("discard", "unassigned"):
        return False
    if name == RODENTIA_LABEL:
        return True
    first = name.split()[0]
    return first in RODENT_GENERA


def collapse_rodents(counts: pd.DataFrame) -> pd.DataFrame:
    """Sum all rodent genus/species columns into a single Rodentia column."""
    if counts.empty:
        return counts
    rodent_cols = [c for c in counts.columns if is_rodent_taxon(str(c))]
    if not rodent_cols:
        return counts.copy()
    out = counts.drop(columns=rodent_cols).copy()
    out[RODENTIA_LABEL] = counts[rodent_cols].sum(axis=1)
    # Keep integer dtype when input was int
    if all(pd.api.types.is_integer_dtype(counts[c]) for c in rodent_cols):
        out[RODENTIA_LABEL] = out[RODENTIA_LABEL].astype(int)
    # stable column order: non-rodents sorted, Rodentia last among diet taxa
    other = sorted(c for c in out.columns if c != RODENTIA_LABEL)
    return out[other + [RODENTIA_LABEL]]


def filter_counts(
    raw: pd.DataFrame,
    samples: list[str],
    min_reads: int,
    min_frac: float,
) -> pd.DataFrame:
    filt = raw.copy()
    for s in samples:
        if s not in filt.index:
            continue
        denom = max(int(filt.loc[s].sum()), 1)
        for t in list(filt.columns):
            c = int(filt.loc[s, t])
            if c < min_reads or (c / denom) < min_frac:
                filt.loc[s, t] = 0
    return filt.loc[:, (filt > 0).any(axis=0)]


def foo_rra_from_raw(
    raw: pd.DataFrame,
    samples: list[str],
    min_reads: int,
    min_frac: float,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Collapse rodents, apply abundance filters, return (filtered, rra, foo)."""
    collapsed = collapse_rodents(raw)
    filt = filter_counts(collapsed, samples, min_reads, min_frac)
    rra = filt.div(filt.sum(axis=1).replace(0, 1), axis=0)
    foo = (filt > 0).astype(int)
    foo.loc["FOO"] = foo.sum(axis=0)
    return filt, rra, foo
