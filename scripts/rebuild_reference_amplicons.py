#!/usr/bin/env python3
"""Rebuild 12SV-mod reference FASTA from already-downloaded merged records (fast)."""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "Reference_data/12sV5"
MERGED = OUT / "merged"
TAXA = OUT / "curated_taxa.csv"

PRIMERS_F = ["GGGATTAGATACCCCACTATGCT", "TTAGATACCCCACTATGC"]
PRIMERS_R = ["CAGGCTCCTCTAGAGGGATATAAA", "TAGAACAGGCTCCTCTAG"]


def rc(s: str) -> str:
    return str(Seq(s).reverse_complement())


def find_approx(seq: str, primer: str, max_mm: int = 2) -> int | None:
    """Fast-ish approximate find: exact first, then seed+check."""
    i = seq.find(primer)
    if i >= 0:
        return i
    # seed: first 10 exact
    seed = primer[:10]
    start = 0
    L = len(primer)
    while True:
        j = seq.find(seed, start)
        if j < 0 or j + L > len(seq):
            break
        window = seq[j : j + L]
        mm = sum(a != b for a, b in zip(window, primer))
        if mm <= max_mm:
            return j
        start = j + 1
    return None


def extract(seq: str) -> str | None:
    s = seq.upper().replace("U", "T")
    if 80 <= len(s) <= 200:
        return s

    # Only scan mitochondrial-length seqs near 12S (typically first ~1.5kb of vertebrate mt)
    # but also try full sequence with exact primers first
    search_regions = [s]
    if len(s) > 3000:
        search_regions = [s[:2500], s[-2500:], s]

    for region in search_regions:
        for f in PRIMERS_F:
            for r in PRIMERS_R:
                for fwd, rev in ((f, r), (rc(r), rc(f))):
                    fi = find_approx(region, fwd, 2)
                    if fi is None:
                        continue
                    rem = region[fi + len(fwd) :]
                    ri = find_approx(rem[:400], rev, 2)
                    if ri is None:
                        continue
                    amp = rem[:ri]
                    if 60 <= len(amp) <= 200:
                        return amp

    # motif fallback
    m = re.search(r"ACCCCACTAT[ACGT]{40,140}GGCTCCTCTA", s)
    if m:
        return m.group(0)
    m = re.search(r"ACCCCACTAT", s)
    if m and len(s) > 120:
        a = max(0, m.start() - 10)
        return s[a : a + 110]
    return None


def main() -> None:
    df = pd.read_csv(TAXA)
    amplicons = []
    coverage = []
    for _, row in df.iterrows():
        name = row.scientific_name
        safe = name.replace(" ", "_")
        path = MERGED / f"{safe}.fasta"
        n_rec = n_amp = 0
        if path.exists():
            for i, rec in enumerate(SeqIO.parse(path, "fasta")):
                n_rec += 1
                amp = extract(str(rec.seq))
                if not amp:
                    continue
                n_amp += 1
                amplicons.append(
                    SeqRecord(
                        Seq(amp),
                        id=f"{safe}|amp{i}|src",
                        description=(
                            f"{name};category={row.category};domestic={row.domestic};"
                            f"rank={row.rank_target}"
                        ),
                    )
                )
        coverage.append(
            {
                "scientific_name": name,
                "category": row.category,
                "n_records": n_rec,
                "n_amplicons": n_amp,
            }
        )
        print(f"{name}: records={n_rec} amplicons={n_amp}", flush=True)

    seen = set()
    final = []
    for r in amplicons:
        key = (str(r.seq), r.id.split("|")[0])
        if key in seen:
            continue
        seen.add(key)
        final.append(r)

    SeqIO.write(final, OUT / "reference_12SVmod.fasta", "fasta")
    cov = pd.DataFrame(coverage)
    cov.to_csv(OUT / "coverage_report.csv", index=False)
    print(f"Rebuilt {len(final)} amplicons; taxa covered {(cov.n_amplicons > 0).sum()}/{len(cov)}")
    miss = cov[cov.n_amplicons == 0]
    if len(miss):
        print("Still missing:")
        print(miss[["scientific_name", "n_records"]].to_string(index=False))


if __name__ == "__main__":
    main()
