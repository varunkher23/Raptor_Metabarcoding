#!/usr/bin/env python3
"""OBITools4 cleaning (primary) + VSEARCH global assignment to curated 12SV-mod refs."""
from __future__ import annotations

import re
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
OUT = ROOT / "results/obitools"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["R6", "R10", "R32", "R39", "R49"]
MIN_READS = 10
MIN_FRAC = 0.001


def run(cmd: list[str], **kw) -> None:
    print(">", " ".join(map(str, cmd)), flush=True)
    subprocess.run(cmd, check=True, **kw)


def main() -> None:
    taxa_df = pd.read_csv(TAXA)
    host_names = set(
        taxa_df.loc[
            taxa_df.category.isin(["host", "contaminant", "host_related"]), "scientific_name"
        ]
    )
    host_names |= {"Aquila rapax", "Homo sapiens", "Aquila"}

    ref_meta = {}
    for rec in SeqIO.parse(REF, "fasta"):
        taxon = rec.id.split("|")[0].replace("_", " ")
        cat = "prey_wild"
        for part in rec.description.split(";"):
            if part.startswith("category="):
                cat = part.split("=", 1)[1]
        ref_meta[rec.id] = {"taxon": taxon, "category": cat}

    obiuniq = str(BIN / "obiuniq")
    obiclean = str(BIN / "obiclean")
    vsearch = str(BIN / "vsearch")

    raw_counts = defaultdict(lambda: defaultdict(int))
    host_counts = defaultdict(int)
    human_counts = defaultdict(int)
    total_counts = defaultdict(int)
    rows = []

    for sample in SAMPLES:
        fa = PRE / f"{sample}_filtered.fasta"
        if not fa.exists() or fa.stat().st_size == 0:
            print(f"SKIP {sample}", flush=True)
            continue
        work = OUT / sample
        work.mkdir(exist_ok=True)

        # Dereplicate with VSEARCH (size annotations) — reliable size tracking
        derep = work / "derep.fasta"
        run(
            [
                vsearch,
                "--derep_fulllength",
                str(fa),
                "--output",
                str(derep),
                "--sizeout",
                "--relabel",
                "seq",
                "--minuniquesize",
                "1",
            ]
        )

        # OBITools obiclean for error filtering (optional; may fail on size headers)
        cleaned = work / "cleaned.fasta"
        try:
            # Convert size= to count= for obitools friendliness
            tmp = work / "for_obi.fasta"
            with open(tmp, "w") as out_fh:
                for rec in SeqIO.parse(derep, "fasta"):
                    size = 1
                    if ";size=" in rec.id:
                        size = int(rec.id.split(";size=")[1].split(";")[0])
                    out_fh.write(f">seq;count={size};\n{rec.seq}\n")
            uniq = work / "uniq.fasta"
            run([obiuniq, str(tmp)], stdout=open(uniq, "w"))
            run([obiclean, "-s", "-r", "0.05", "-d", "1", str(uniq)], stdout=open(cleaned, "w"))
            assign_fa = cleaned
        except Exception as e:
            print(f"obiclean fallback for {sample}: {e}", flush=True)
            assign_fa = derep

        # Length filter
        length_fa = work / "length.fasta"
        run(
            [
                vsearch,
                "--fastx_filter",
                str(assign_fa),
                "--fastq_minlen",
                "80",
                "--fastq_maxlen",
                "130",
                "--fastaout",
                str(length_fa),
            ]
        )
        if not length_fa.exists() or length_fa.stat().st_size == 0:
            # try without maxlen if headers confused
            length_fa = assign_fa

        # Assign with VSEARCH usearch_global
        blast = work / "hits.tsv"
        run(
            [
                vsearch,
                "--usearch_global",
                str(length_fa),
                "--db",
                str(REF),
                "--id",
                "0.95",
                "--blast6out",
                str(blast),
                "--maxaccepts",
                "1",
                "--threads",
                "4",
                "--strand",
                "both",
            ]
        )

        # sizes from query fasta
        sizes = {}
        for rec in SeqIO.parse(length_fa, "fasta"):
            size = 1
            hdr = rec.id + " " + rec.description
            m = re.search(r"(?:size|count)=(\d+)", hdr)
            if m:
                size = int(m.group(1))
            sizes[rec.id.split(";")[0]] = size
            sizes[rec.id] = size

        hits = {}
        if blast.exists():
            with open(blast) as fh:
                for line in fh:
                    parts = line.strip().split("\t")
                    if len(parts) < 3:
                        continue
                    q, s, pident = parts[0], parts[1], float(parts[2])
                    hits[q] = (s, pident)

        assigned_size = 0
        for qid, size in list(sizes.items()):
            # avoid double counting: only keys without ;size=
            if ";size=" in qid or ";count=" in qid:
                continue
            if qid not in hits and not any(k.startswith(qid) for k in hits):
                # unassigned — still count toward total if this is canonical id
                pass

        # Better: iterate sequences once
        seen_q = set()
        for rec in SeqIO.parse(length_fa, "fasta"):
            qid = rec.id
            if qid in seen_q:
                continue
            seen_q.add(qid)
            size = 1
            m = re.search(r"(?:size|count)=(\d+)", qid + " " + rec.description)
            if m:
                size = int(m.group(1))
            total_counts[sample] += size
            hit = hits.get(qid)
            if hit is None:
                for k, v in hits.items():
                    if k.split(";")[0] == qid.split(";")[0]:
                        hit = v
                        break
            if hit is None:
                rows.append(
                    {
                        "sample": sample,
                        "seq_id": qid,
                        "size": size,
                        "taxon": "unassigned",
                        "identity": 0.0,
                        "level": "none",
                    }
                )
                continue
            sid, ident = hit
            taxon = ref_meta.get(sid, {}).get("taxon", sid.split("|")[0].replace("_", " "))
            if ident >= 98.0:
                level = "species"
            elif ident >= 95.0:
                taxon = taxon.split()[0]
                level = "genus"
            else:
                taxon, level = "discard", "none"
            rows.append(
                {
                    "sample": sample,
                    "seq_id": qid,
                    "size": size,
                    "taxon": taxon,
                    "identity": ident,
                    "level": level,
                }
            )
            if taxon == "discard":
                continue
            if taxon.startswith("Homo"):
                human_counts[sample] += size
                continue
            if taxon in host_names or taxon.startswith("Aquila"):
                host_counts[sample] += size
                continue
            raw_counts[sample][taxon] += size

    pd.DataFrame(rows).to_csv(OUT / "sequence_assignments.csv", index=False)
    taxa = sorted({t for s in raw_counts.values() for t in s})
    raw = pd.DataFrame(0, index=SAMPLES, columns=taxa, dtype=int)
    for s, d in raw_counts.items():
        for t, c in d.items():
            raw.loc[s, t] = c
    raw.to_csv(OUT / "raw_counts.csv")

    filt = raw.copy()
    for s in SAMPLES:
        denom = max(int(raw.loc[s].sum()), 1)
        for t in list(filt.columns):
            c = int(filt.loc[s, t])
            if c < MIN_READS or (c / denom) < MIN_FRAC:
                filt.loc[s, t] = 0
    filt = filt.loc[:, (filt > 0).any(axis=0)]
    filt.to_csv(OUT / "filtered_counts.csv")

    # FOO/RRA: collapse all rodents → Rodentia; keep genus + species for other taxa
    _filt_report, rra, foo = foo_rra_from_raw(raw, SAMPLES, MIN_READS, MIN_FRAC)
    rra.to_csv(OUT / "rra.csv")
    foo.to_csv(OUT / "foo.csv")
    _filt_report.to_csv(OUT / "filtered_counts_report.csv")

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
                "prey_reads_filtered": int(_filt_report.loc[s].sum()) if len(_filt_report.columns) else 0,
            }
        )
    pd.DataFrame(qc).to_csv(OUT / "qc_host_human.csv", index=False)
    print("OBITools pipeline done", flush=True)


if __name__ == "__main__":
    main()
