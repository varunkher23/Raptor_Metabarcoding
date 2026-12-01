#!/usr/bin/env python3
"""Download 12S / MT-RNR1 sequences for curated taxa from NCBI, ENA(EMBL), DDBJ, BOLD."""
from __future__ import annotations

import csv
import re
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import requests
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from tqdm import tqdm

ROOT = Path(__file__).resolve().parents[1]
TAXA = ROOT / "Reference_data/12sV5/curated_taxa.csv"
OUT = ROOT / "Reference_data/12sV5"
NCBI_DIR = OUT / "ncbi"
ENA_DIR = OUT / "embl"
DDBJ_DIR = OUT / "ddbj"
BOLD_DIR = OUT / "bold"
MERGED = OUT / "merged"

Entrez.email = "metabarcoding@local.project"
Entrez.tool = "tawny_eagle_metabarcoding"

PRIMERS = {
    "F": "GGGATTAGATACCCCACTATGCT",
    "R": "CAGGCTCCTCTAGAGGGATATAAA",
    # classic 12SV5 cores also accepted for in-silico extract
    "F_core": "TTAGATACCCCACTATGC",
    "R_core": "TAGAACAGGCTCCTCTAG",
}


def reverse_complement(s: str) -> str:
    return str(Seq(s).reverse_complement())


def extract_amplicon(seq: str) -> str | None:
    """Extract region between 12SV-mod / 12SV5 primers (allowing either orientation)."""
    s = seq.upper().replace("U", "T")
    candidates = []
    for f in (PRIMERS["F"], PRIMERS["F_core"]):
        for r in (PRIMERS["R"], PRIMERS["R_core"]):
            for fwd, rev in ((f, r), (reverse_complement(r), reverse_complement(f))):
                fi = s.find(fwd)
                if fi < 0:
                    continue
                start = fi + len(fwd)
                ri = s.find(rev, start)
                if ri < 0:
                    continue
                amp = s[start:ri]
                if 50 <= len(amp) <= 200:
                    candidates.append(amp)
    if not candidates:
        # try loose substring around V5 motif
        m = re.search(r"TAGATACCCCACTATG.{40,160}?GGCTCCTCTAG", s)
        if m:
            return m.group(0)
        return None
    # prefer length closest to 100
    return min(candidates, key=lambda x: abs(len(x) - 100))


def ncbi_fetch_taxon(name: str, rank: str, max_n: int = 20) -> list[SeqRecord]:
    term = (
        f'("{name}"[Organism] OR "{name}"[All Fields]) AND '
        f'(12S[All Fields] OR "12S ribosomal"[All Fields] OR MT-RNR1[All Fields] OR '
        f'"small subunit ribosomal RNA"[All Fields] OR rrnS[All Fields]) '
        f'AND (mitochondrion[Filter] OR mito*[All Fields])'
    )
    try:
        h = Entrez.esearch(db="nucleotide", term=term, retmax=max_n)
        ids = Entrez.read(h)["IdList"]
        h.close()
    except Exception as e:
        print(f"  NCBI search fail {name}: {e}")
        return []
    if not ids:
        # broader fallback
        term2 = f'"{name}"[Organism] AND (12S OR MT-RNR1 OR rrnS)'
        try:
            h = Entrez.esearch(db="nucleotide", term=term2, retmax=max_n)
            ids = Entrez.read(h)["IdList"]
            h.close()
        except Exception:
            return []
    if not ids:
        return []
    try:
        h = Entrez.efetch(db="nucleotide", id=",".join(ids), rettype="fasta", retmode="text")
        recs = list(SeqIO.parse(h, "fasta"))
        h.close()
    except Exception as e:
        print(f"  NCBI fetch fail {name}: {e}")
        return []
    out = []
    for r in recs:
        r.id = f"ncbi|{r.id}|{name.replace(' ', '_')}"
        r.description = f"{name} | {r.description}"
        out.append(r)
    time.sleep(0.35)
    return out


def ena_fetch_taxon(name: str, rank: str = "species", max_n: int = 15) -> list[SeqRecord]:
    """ENA/EMBL via Portal API (tax_eq/tax_tree) + FASTA browser endpoint."""
    import sys as _sys
    from pathlib import Path as _P

    _sys.path.insert(0, str(_P(__file__).resolve().parent))
    from ref_fetchers import ena_fetch_taxon as _ena

    return _ena(name, rank=rank, marker="12S", max_n=max_n)

def ddbj_fetch_taxon(name: str, max_n: int = 10) -> list[SeqRecord]:
    """Use DDBJ getentry via accession list from NCBI with DDBJ source, or ENA mirror.

    Practical approach: query NCBI with DDBJ[Property] filter, save under ddbj/.
    """
    term = (
        f'("{name}"[Organism]) AND (12S OR MT-RNR1 OR rrnS) AND '
        f'(mitochondrion[Filter]) AND "ddbj"[Property]'
    )
    try:
        h = Entrez.esearch(db="nucleotide", term=term, retmax=max_n)
        ids = Entrez.read(h)["IdList"]
        h.close()
    except Exception:
        return []
    if not ids:
        return []
    try:
        h = Entrez.efetch(db="nucleotide", id=",".join(ids), rettype="fasta", retmode="text")
        recs = list(SeqIO.parse(h, "fasta"))
        h.close()
    except Exception:
        return []
    out = []
    for r in recs:
        r.id = f"ddbj|{r.id}|{name.replace(' ', '_')}"
        r.description = f"{name} | {r.description}"
        out.append(r)
    time.sleep(0.35)
    return out


def bold_fetch_taxon(name: str, rank: str = "species") -> list[SeqRecord]:
    """BOLD Portal API; keep 12S-marker rows."""
    import sys as _sys
    from pathlib import Path as _P

    _sys.path.insert(0, str(_P(__file__).resolve().parent))
    from ref_fetchers import bold_fetch_taxon as _bold

    return _bold(name, rank=rank, marker="12S")

def write_fasta(path: Path, recs: list[SeqRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if recs:
        SeqIO.write(recs, path, "fasta")


def main() -> None:
    df = pd.read_csv(TAXA)
    for d in (NCBI_DIR, ENA_DIR, DDBJ_DIR, BOLD_DIR, MERGED):
        d.mkdir(parents=True, exist_ok=True)

    provenance = []
    amplicons: list[SeqRecord] = []
    coverage = []

    for _, row in tqdm(df.iterrows(), total=len(df), desc="taxa"):
        name = row.scientific_name
        safe = name.replace(" ", "_")
        rank = row.rank_target
        # dog synonym
        names = [name]
        if name == "Canis lupus familiaris":
            names.append("Canis familiaris")
        if name == "Saara hardwickii":
            names.append("Uromastyx hardwickii")

        all_recs: list[SeqRecord] = []
        for n in names:
            ncbi = ncbi_fetch_taxon(n, rank)
            write_fasta(NCBI_DIR / f"{safe}.fasta", ncbi)
            ena = ena_fetch_taxon(n, rank=rank)
            write_fasta(ENA_DIR / f"{safe}.fasta", ena)
            ddbj = ddbj_fetch_taxon(n)
            write_fasta(DDBJ_DIR / f"{safe}.fasta", ddbj)
            bold = bold_fetch_taxon(n, rank=rank)
            write_fasta(BOLD_DIR / f"{safe}.fasta", bold)
            for src, recs in (("ncbi", ncbi), ("embl", ena), ("ddbj", ddbj), ("bold", bold)):
                for r in recs:
                    provenance.append(
                        {
                            "taxon": name,
                            "source": src,
                            "record_id": r.id,
                            "length": len(r.seq),
                        }
                    )
                    all_recs.append(r)

        # dedup by sequence
        seen = set()
        uniq = []
        for r in all_recs:
            s = str(r.seq).upper()
            if s in seen:
                continue
            seen.add(s)
            uniq.append(r)
        write_fasta(MERGED / f"{safe}.fasta", uniq)

        n_amp = 0
        for i, r in enumerate(uniq):
            amp = extract_amplicon(str(r.seq))
            if amp is None and 70 <= len(r.seq) <= 200:
                # already short fragment — use as-is if looks like 12S region
                amp = str(r.seq).upper().replace("U", "T")
            if amp is None:
                continue
            n_amp += 1
            amplicons.append(
                SeqRecord(
                    Seq(amp),
                    id=f"{safe}|amp{i}|{r.id.split('|')[0]}",
                    description=f"{name};category={row.category};domestic={row.domestic};rank={rank}",
                )
            )
        coverage.append(
            {
                "scientific_name": name,
                "category": row.category,
                "n_records": len(uniq),
                "n_amplicons": n_amp,
            }
        )

    # dedup amplicons
    seen_a = set()
    final = []
    for r in amplicons:
        s = str(r.seq)
        key = (s, r.description.split(";")[0])
        if key in seen_a:
            continue
        seen_a.add(key)
        final.append(r)

    ref_path = OUT / "reference_12SVmod.fasta"
    SeqIO.write(final, ref_path, "fasta")
    pd.DataFrame(provenance).to_csv(OUT / "provenance.tsv", sep="\t", index=False)
    cov = pd.DataFrame(coverage)
    cov.to_csv(OUT / "coverage_report.csv", index=False)
    missing = cov[cov.n_amplicons == 0]
    print(f"Wrote {len(final)} amplicon refs to {ref_path}")
    print(f"Taxa with 0 amplicons: {len(missing)}")
    if len(missing):
        print(missing[["scientific_name", "n_records"]].to_string(index=False))


if __name__ == "__main__":
    main()
