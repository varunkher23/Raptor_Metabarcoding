#!/usr/bin/env python3
"""VSEARCH 97% OTU clustering + BLAST assignment + FOO/RRA tables (QC pipeline)."""
from __future__ import annotations

import subprocess
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO

from diet_tables import foo_rra_from_raw

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "bin"
PRE = ROOT / "results/preprocess"
REF = ROOT / "Reference_data/12sV5/reference_12SVmod.fasta"
TAXA = ROOT / "Reference_data/12sV5/curated_taxa.csv"
OUT = ROOT / "results/vsearch"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["R6", "R10", "R32", "R39", "R49"]
HOST_KEYS = ("Aquila_rapax", "Aquila rapax", "Homo_sapiens", "Homo sapiens")
MIN_READS = 10
MIN_FRAC = 0.001


def run(cmd: list[str]) -> None:
    print(">", " ".join(map(str, cmd)))
    subprocess.run(cmd, check=True)


def parse_ref_meta() -> dict[str, dict]:
    meta = {}
    for rec in SeqIO.parse(REF, "fasta"):
        # id like Gazella_bennettii|amp0|ncbi
        taxon = rec.id.split("|")[0].replace("_", " ")
        desc = rec.description
        cat = "unknown"
        domestic = "no"
        for part in desc.split(";"):
            if part.startswith("category="):
                cat = part.split("=", 1)[1]
            if part.startswith("domestic="):
                domestic = part.split("=", 1)[1]
        meta[rec.id] = {"taxon": taxon, "category": cat, "domestic": domestic}
    return meta


def main() -> None:
    taxa_df = pd.read_csv(TAXA)
    host_names = set(
        taxa_df.loc[taxa_df.category.isin(["host", "contaminant"]), "scientific_name"]
    )
    host_names |= {"Aquila rapax", "Homo sapiens"}

    vsearch = str(BIN / "vsearch")
    blastn = str(BIN / "blastn")
    makeblastdb = str(BIN / "makeblastdb")

    # BLAST DB
    db = OUT / "ref_db"
    run([makeblastdb, "-in", str(REF), "-dbtype", "nucl", "-out", str(db)])
    ref_meta = parse_ref_meta()

    # Combine all sample reads with sample= in header for global OTUs, then map back
    # Per-sample OTU path (simpler for FOO/RRA)
    raw_counts = defaultdict(lambda: defaultdict(int))  # sample -> taxon -> counts
    host_counts = defaultdict(int)
    human_counts = defaultdict(int)
    total_counts = defaultdict(int)
    otu_info = []

    for sample in SAMPLES:
        fa = PRE / f"{sample}_filtered.fasta"
        if not fa.exists() or fa.stat().st_size == 0:
            print(f"SKIP empty {fa}")
            continue
        derep = OUT / f"{sample}_derep.fasta"
        otus = OUT / f"{sample}_otus.fasta"
        uc = OUT / f"{sample}_otus.uc"
        run(
            [
                vsearch,
                "--derep_fulllength",
                str(fa),
                "--output",
                str(derep),
                "--sizeout",
                "--relabel",
                f"{sample}_",
            ]
        )
        run(
            [
                vsearch,
                "--cluster_size",
                str(derep),
                "--id",
                "0.97",
                "--centroids",
                str(otus),
                "--uc",
                str(uc),
                "--sizein",
                "--sizeout",
            ]
        )
        # map sizes from UC: hit lines C/S have size in label; use centroids size annotations
        # Batch BLAST all OTUs
        blast_tsv = OUT / f"{sample}_blast.tsv"
        run(
            [
                blastn,
                "-query",
                str(otus),
                "-db",
                str(db),
                "-out",
                str(blast_tsv),
                "-outfmt",
                "6 qseqid sseqid pident length qlen slen bitscore",
                "-max_target_seqs",
                "3",
                "-evalue",
                "1e-5",
                "-task",
                "blastn-short",
                "-num_threads",
                "4",
            ]
        )
        # best hit per query
        best = {}
        if blast_tsv.exists() and blast_tsv.stat().st_size:
            with open(blast_tsv) as fh:
                for line in fh:
                    q, s, pident, length, qlen, slen, bits = line.split("\t")
                    pident = float(pident)
                    if q not in best or pident > best[q][1]:
                        best[q] = (s, pident)

        for rec in SeqIO.parse(otus, "fasta"):
            qid = rec.id
            size = 1
            if ";size=" in qid:
                size = int(qid.split(";size=")[1].split(";")[0])
                qkey = qid.split(";")[0]
            else:
                qkey = qid
            # BLAST qseqid may be truncated at ;
            hit = best.get(qid) or best.get(qkey)
            if hit is None:
                # try prefix match
                for k, v in best.items():
                    if k.startswith(qkey) or qkey.startswith(k.split(";")[0]):
                        hit = v
                        break
            if hit is None:
                taxon, ident, level = "unassigned", 0.0, "none"
            else:
                sid, ident = hit
                taxon = ref_meta.get(sid, {}).get("taxon")
                if taxon is None:
                    for k, v in ref_meta.items():
                        if sid in k or k in sid:
                            taxon = v["taxon"]
                            break
                if taxon is None:
                    taxon = sid.split("|")[0].replace("_", " ")
                if ident >= 98.0:
                    level = "species"
                elif ident >= 95.0:
                    taxon = taxon.split()[0]
                    level = "genus"
                else:
                    taxon, level = "discard", "none"

            total_counts[sample] += size
            otu_info.append(
                {
                    "sample": sample,
                    "otu": rec.id,
                    "size": size,
                    "taxon": taxon,
                    "identity": ident,
                    "level": level,
                }
            )
            if taxon in ("discard", "unassigned"):
                continue
            is_host = taxon in host_names or taxon.startswith("Aquila")
            is_human = taxon.startswith("Homo")
            if is_human:
                human_counts[sample] += size
                continue
            if is_host or (level == "genus" and taxon == "Aquila"):
                host_counts[sample] += size
                continue
            raw_counts[sample][taxon] += size

    otu_df = pd.DataFrame(otu_info)
    otu_df.to_csv(OUT / "otu_assignments.csv", index=False)

    # Build tables
    taxa = sorted({t for s in raw_counts.values() for t in s})
    raw = pd.DataFrame(0, index=SAMPLES, columns=taxa, dtype=int)
    for s, d in raw_counts.items():
        for t, c in d.items():
            raw.loc[s, t] = c
    raw.to_csv(OUT / "raw_counts.csv")

    # filter (fine-grained; diagnostics)
    filt = raw.copy()
    for s in SAMPLES:
        non_host = int(raw.loc[s].sum())
        denom = max(non_host, 1)
        for t in taxa:
            c = int(raw.loc[s, t])
            if c < MIN_READS or (c / denom) < MIN_FRAC:
                filt.loc[s, t] = 0
    filt = filt.loc[:, (filt > 0).any(axis=0)]
    filt.to_csv(OUT / "filtered_counts.csv")

    # FOO/RRA: collapse all rodents → Rodentia; keep genus + species for other taxa
    filt_report, rra, foo = foo_rra_from_raw(raw, SAMPLES, MIN_READS, MIN_FRAC)
    rra.to_csv(OUT / "rra.csv")
    foo.to_csv(OUT / "foo.csv")
    filt_report.to_csv(OUT / "filtered_counts_report.csv")

    qc = []
    for s in SAMPLES:
        tot = total_counts.get(s, 0) or 1
        qc.append(
            {
                "sample": s,
                "total_reads": total_counts.get(s, 0),
                "host_reads": host_counts.get(s, 0),
                "human_reads": human_counts.get(s, 0),
                "pct_host": 100 * host_counts.get(s, 0) / tot,
                "pct_human": 100 * human_counts.get(s, 0) / tot,
                "prey_reads_filtered": int(filt_report.loc[s].sum()) if s in filt_report.index else 0,
            }
        )
    pd.DataFrame(qc).to_csv(OUT / "qc_host_human.csv", index=False)
    print("VSEARCH pipeline done:", OUT)


if __name__ == "__main__":
    main()
