#!/usr/bin/env python3
"""Re-fetch EMBL (ENA) + BOLD into existing 12S and 16S libraries using fixed APIs."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from tqdm import tqdm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from ref_fetchers import bold_fetch_taxon, ena_fetch_taxon  # noqa: E402

# reuse amplicon extractors
from rebuild_reference_amplicons import extract as extract_12s  # noqa: E402


def write_fasta(path: Path, recs: list[SeqRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if recs:
        SeqIO.write(recs, path, "fasta")
    elif path.exists():
        path.write_text("")


def merge_unique(existing: list[SeqRecord], new: list[SeqRecord]) -> list[SeqRecord]:
    seen = {str(r.seq).upper() for r in existing}
    out = list(existing)
    for r in new:
        s = str(r.seq).upper()
        if s in seen:
            continue
        seen.add(s)
        out.append(r)
    return out


def refresh_library(lib: str, marker: str) -> None:
    out = ROOT / "Reference_data" / lib
    taxa = pd.read_csv(out / "curated_taxa.csv")
    embl_dir = out / "embl"
    bold_dir = out / "bold"
    merged_dir = out / "merged"
    embl_dir.mkdir(exist_ok=True)
    bold_dir.mkdir(exist_ok=True)
    merged_dir.mkdir(exist_ok=True)

    prov_rows = []
    coverage_extra = []

    for _, row in tqdm(taxa.iterrows(), total=len(taxa), desc=f"{lib} EMBL+BOLD"):
        name = row.scientific_name
        safe = name.replace(" ", "_")
        rank = row.rank_target
        names = [name]
        if name == "Canis lupus familiaris":
            names.append("Canis familiaris")
        if name == "Saara hardwickii":
            names.append("Uromastyx hardwickii")

        embl_all: list[SeqRecord] = []
        bold_all: list[SeqRecord] = []
        for n in names:
            try:
                embl = ena_fetch_taxon(n, rank=rank, marker=marker)
            except Exception as e:
                print(f"  ENA error {n}: {e}", flush=True)
                embl = []
            try:
                bold = bold_fetch_taxon(n, rank=rank, marker=marker)
            except Exception as e:
                print(f"  BOLD error {n}: {e}", flush=True)
                bold = []
            embl_all.extend(embl)
            bold_all.extend(bold)

        # dedup within source
        embl_u = merge_unique([], embl_all)
        bold_u = merge_unique([], bold_all)
        write_fasta(embl_dir / f"{safe}.fasta", embl_u)
        write_fasta(bold_dir / f"{safe}.fasta", bold_u)

        for src, recs in (("embl", embl_u), ("bold", bold_u)):
            for r in recs:
                prov_rows.append(
                    {"taxon": name, "source": src, "record_id": r.id, "length": len(r.seq)}
                )

        # update merged
        merged_path = merged_dir / f"{safe}.fasta"
        existing = list(SeqIO.parse(merged_path, "fasta")) if merged_path.exists() else []
        merged = merge_unique(existing, embl_u + bold_u)
        write_fasta(merged_path, merged)
        coverage_extra.append(
            {
                "scientific_name": name,
                "n_embl": len(embl_u),
                "n_bold": len(bold_u),
                "n_merged": len(merged),
            }
        )

    pd.DataFrame(prov_rows).to_csv(out / f"provenance_{marker.lower()}_embl_bold.tsv", sep="\t", index=False)
    pd.DataFrame(coverage_extra).to_csv(out / f"coverage_embl_bold.csv", index=False)
    print(
        f"{lib}: EMBL seqs={sum(r['n_embl'] for r in coverage_extra)} "
        f"BOLD seqs={sum(r['n_bold'] for r in coverage_extra)} "
        f"taxa_with_embl={(sum(1 for r in coverage_extra if r['n_embl']>0))} "
        f"taxa_with_bold={(sum(1 for r in coverage_extra if r['n_bold']>0))}",
        flush=True,
    )


def rebuild_12s() -> None:
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord as SR

    out = ROOT / "Reference_data/12sV5"
    taxa = pd.read_csv(out / "curated_taxa.csv")
    amps = []
    cov = []
    for _, row in taxa.iterrows():
        name = row.scientific_name
        safe = name.replace(" ", "_")
        path = out / "merged" / f"{safe}.fasta"
        n_rec = n_amp = 0
        if path.exists():
            for i, rec in enumerate(SeqIO.parse(path, "fasta")):
                n_rec += 1
                amp = extract_12s(str(rec.seq))
                if not amp:
                    continue
                n_amp += 1
                amps.append(
                    SR(
                        Seq(amp),
                        id=f"{safe}|amp{i}|{rec.id.split('|')[0]}",
                        description=(
                            f"{name};category={row.category};domestic={row.domestic};"
                            f"rank={row.rank_target}"
                        ),
                    )
                )
        cov.append(
            {
                "scientific_name": name,
                "category": row.category,
                "n_records": n_rec,
                "n_amplicons": n_amp,
            }
        )
    seen = set()
    final = []
    for r in amps:
        key = (str(r.seq), r.id.split("|")[0])
        if key in seen:
            continue
        seen.add(key)
        final.append(r)
    SeqIO.write(final, out / "reference_12SVmod.fasta", "fasta")
    pd.DataFrame(cov).to_csv(out / "coverage_report.csv", index=False)
    print(f"Rebuilt 12S library: {len(final)} amplicons, taxa={(pd.DataFrame(cov).n_amplicons>0).sum()}", flush=True)


def rebuild_16s() -> None:
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord as SR

    out = ROOT / "Reference_data/16S"
    taxa = pd.read_csv(out / "curated_taxa.csv")
    MIN_LEN, MAX_LEN = 200, 2500
    refs = []
    cov = []
    for _, row in taxa.iterrows():
        name = row.scientific_name
        safe = name.replace(" ", "_")
        path = out / "merged" / f"{safe}.fasta"
        n_rec = n_ref = 0
        if path.exists():
            for i, rec in enumerate(SeqIO.parse(path, "fasta")):
                n_rec += 1
                s = str(rec.seq).upper().replace("U", "T")
                if not (MIN_LEN <= len(s) <= MAX_LEN):
                    continue
                n_ref += 1
                refs.append(
                    SR(
                        Seq(s),
                        id=f"{safe}|16S{i}|{rec.id.split('|')[0]}",
                        description=(
                            f"{name};category={row.category};domestic={row.domestic};"
                            f"rank={row.rank_target};marker=16S"
                        ),
                    )
                )
        cov.append(
            {
                "scientific_name": name,
                "category": row.category,
                "n_records": n_rec,
                "n_refs": n_ref,
            }
        )
    seen = set()
    final = []
    for r in refs:
        key = (str(r.seq), r.id.split("|")[0])
        if key in seen:
            continue
        seen.add(key)
        final.append(r)
    SeqIO.write(final, out / "reference_16S.fasta", "fasta")
    pd.DataFrame(cov).to_csv(out / "coverage_report.csv", index=False)
    print(f"Rebuilt 16S library: {len(final)} refs, taxa={(pd.DataFrame(cov).n_refs>0).sum()}", flush=True)


def main() -> None:
    refresh_library("12sV5", "12S")
    rebuild_12s()
    refresh_library("16S", "16S")
    rebuild_16s()


if __name__ == "__main__":
    main()
