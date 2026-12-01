#!/usr/bin/env python3
"""Download mitochondrial 16S (MT-RNR2 / rrnL) for curated DNP taxa.

Stores outputs under Reference_data/16S/ (separate from 12S library).
Sources: NCBI, ENA/EMBL, DDBJ (via NCBI property filter), BOLD (16S marker).
"""
from __future__ import annotations

import re
import time
from io import StringIO
from pathlib import Path

import pandas as pd
import requests
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from tqdm import tqdm

ROOT = Path(__file__).resolve().parents[1]
TAXA = ROOT / "Reference_data/16S/curated_taxa.csv"
OUT = ROOT / "Reference_data/16S"
NCBI_DIR = OUT / "ncbi"
ENA_DIR = OUT / "embl"
DDBJ_DIR = OUT / "ddbj"
BOLD_DIR = OUT / "bold"
MERGED = OUT / "merged"

Entrez.email = "metabarcoding@local.project"
Entrez.tool = "tawny_eagle_metabarcoding_16S"

# Common vertebrate mito 16S gene length ~900–1700 bp; keep usable fragments
MIN_LEN = 200
MAX_LEN = 2500


def write_fasta(path: Path, recs: list[SeqRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if recs:
        SeqIO.write(recs, path, "fasta")


def looks_like_16s(header: str, seq: str) -> bool:
    h = header.upper()
    # exclude obvious 12S / COI / nuclear 18S when possible
    if re.search(r"\bCOI\b|\bCOX1\b|\bCYTB\b|\b12S\b|MT-RNR1|\bRRNS\b", h) and not re.search(
        r"\b16S\b|MT-RNR2|\bRRNL\b", h
    ):
        return False
    if len(seq) < MIN_LEN:
        return False
    return True


def extract_16s_from_mitogenome(seq: str) -> str | None:
    """Heuristic: vertebrate mt 16S often ~1500 bp; if full mtDNA, try gene annotations absent — keep None.

    Without GenBank features we cannot reliably slice mitogenomes; only keep
    records that already look like gene-length fragments.
    """
    s = seq.upper().replace("U", "T")
    if MIN_LEN <= len(s) <= MAX_LEN:
        return s
    return None


def ncbi_fetch_taxon(name: str, max_n: int = 20) -> list[SeqRecord]:
    term = (
        f'("{name}"[Organism]) AND '
        f'(16S[All Fields] OR "16S ribosomal"[All Fields] OR MT-RNR2[All Fields] OR '
        f'rrnL[All Fields] OR "large subunit ribosomal RNA"[All Fields]) '
        f'AND (mitochondrion[Filter] OR mito*[All Fields])'
    )
    try:
        h = Entrez.esearch(db="nucleotide", term=term, retmax=max_n)
        ids = Entrez.read(h)["IdList"]
        h.close()
    except Exception as e:
        print(f"  NCBI search fail {name}: {e}", flush=True)
        return []
    if not ids:
        term2 = f'"{name}"[Organism] AND (16S OR MT-RNR2 OR rrnL) AND mitochondrion'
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
        print(f"  NCBI fetch fail {name}: {e}", flush=True)
        return []
    out = []
    for r in recs:
        if not looks_like_16s(r.description, str(r.seq)):
            # still keep gene-length seqs
            if not (MIN_LEN <= len(r.seq) <= MAX_LEN):
                continue
        r.id = f"ncbi|{r.id}|{name.replace(' ', '_')}"
        r.description = f"{name} | {r.description}"
        out.append(r)
    time.sleep(0.35)
    return out


def ena_fetch_taxon(name: str, rank: str = "species", max_n: int = 15) -> list[SeqRecord]:
    import sys as _sys
    from pathlib import Path as _P

    _sys.path.insert(0, str(_P(__file__).resolve().parent))
    from ref_fetchers import ena_fetch_taxon as _ena

    return _ena(name, rank=rank, marker="16S", max_n=max_n)


def ddbj_fetch_taxon(name: str, max_n: int = 10) -> list[SeqRecord]:
    term = (
        f'("{name}"[Organism]) AND (16S OR MT-RNR2 OR rrnL) AND '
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
        if len(r.seq) < MIN_LEN:
            continue
        r.id = f"ddbj|{r.id}|{name.replace(' ', '_')}"
        r.description = f"{name} | {r.description}"
        out.append(r)
    time.sleep(0.35)
    return out


def bold_fetch_taxon(name: str, rank: str = "species") -> list[SeqRecord]:
    import sys as _sys
    from pathlib import Path as _P

    _sys.path.insert(0, str(_P(__file__).resolve().parent))
    from ref_fetchers import bold_fetch_taxon as _bold

    return _bold(name, rank=rank, marker="16S")


def main() -> None:
    df = pd.read_csv(TAXA)
    for d in (NCBI_DIR, ENA_DIR, DDBJ_DIR, BOLD_DIR, MERGED):
        d.mkdir(parents=True, exist_ok=True)

    provenance = []
    refs: list[SeqRecord] = []
    coverage = []

    for _, row in tqdm(df.iterrows(), total=len(df), desc="16S taxa"):
        name = row.scientific_name
        safe = name.replace(" ", "_")
        names = [name]
        if name == "Canis lupus familiaris":
            names.append("Canis familiaris")
        if name == "Saara hardwickii":
            names.append("Uromastyx hardwickii")

        all_recs: list[SeqRecord] = []
        for n in names:
            ncbi = ncbi_fetch_taxon(n)
            write_fasta(NCBI_DIR / f"{safe}.fasta", ncbi)
            ena = ena_fetch_taxon(n, rank=row.rank_target)
            write_fasta(ENA_DIR / f"{safe}.fasta", ena)
            ddbj = ddbj_fetch_taxon(n)
            write_fasta(DDBJ_DIR / f"{safe}.fasta", ddbj)
            bold = bold_fetch_taxon(n, rank=row.rank_target)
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

        seen = set()
        uniq = []
        for r in all_recs:
            s = str(r.seq).upper()
            if s in seen:
                continue
            seen.add(s)
            uniq.append(r)
        write_fasta(MERGED / f"{safe}.fasta", uniq)

        n_ref = 0
        for i, r in enumerate(uniq):
            frag = extract_16s_from_mitogenome(str(r.seq))
            if frag is None:
                # keep shorter annotated fragments down to MIN_LEN if header suggests 16S
                if MIN_LEN <= len(r.seq) <= MAX_LEN and looks_like_16s(r.description, str(r.seq)):
                    frag = str(r.seq).upper().replace("U", "T")
                else:
                    continue
            n_ref += 1
            refs.append(
                SeqRecord(
                    Seq(frag),
                    id=f"{safe}|16S{i}|{r.id.split('|')[0]}",
                    description=(
                        f"{name};category={row.category};domestic={row.domestic};"
                        f"rank={row.rank_target};marker=16S"
                    ),
                )
            )
        coverage.append(
            {
                "scientific_name": name,
                "category": row.category,
                "n_records": len(uniq),
                "n_refs": n_ref,
            }
        )

    seen_a = set()
    final = []
    for r in refs:
        key = (str(r.seq), r.id.split("|")[0])
        if key in seen_a:
            continue
        seen_a.add(key)
        final.append(r)

    ref_path = OUT / "reference_16S.fasta"
    SeqIO.write(final, ref_path, "fasta")
    pd.DataFrame(provenance).to_csv(OUT / "provenance.tsv", sep="\t", index=False)
    cov = pd.DataFrame(coverage)
    cov.to_csv(OUT / "coverage_report.csv", index=False)
    print(f"Wrote {len(final)} 16S refs to {ref_path}", flush=True)
    print(f"Taxa with refs: {(cov.n_refs > 0).sum()}/{len(cov)}", flush=True)
    missing = cov[cov.n_refs == 0]
    if len(missing):
        print("Taxa with 0 16S refs:", flush=True)
        print(missing[["scientific_name", "n_records"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
