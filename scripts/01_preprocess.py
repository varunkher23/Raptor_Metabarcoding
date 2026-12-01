#!/usr/bin/env python3
"""Adapter/primer trim, PE merge (VSEARCH), length filter for 12SV-mod."""
from __future__ import annotations

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "bin"
ENV_CUTADAPT = ROOT / "env/bin/cutadapt"
RAW = ROOT / "Sequencing_data/N2J_P0585"
OUT = ROOT / "results/preprocess"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = {
    "R6": ("R6_S105_L002_R1_001.fastq.gz", "R6_S105_L002_R2_001.fastq.gz"),
    "R10": ("R10_S106_L002_R1_001.fastq.gz", "R10_S106_L002_R2_001.fastq.gz"),
    "R32": ("R32_S107_L002_R1_001.fastq.gz", "R32_S107_L002_R2_001.fastq.gz"),
    "R39": ("R39_S108_L002_R1_001.fastq.gz", "R39_S108_L002_R2_001.fastq.gz"),
    "R49": ("R49_S109_L002_R1_001.fastq.gz", "R49_S109_L002_R2_001.fastq.gz"),
}

F = "GGGATTAGATACCCCACTATGCT"
R = "CAGGCTCCTCTAGAGGGATATAAA"
ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"


def run(cmd: list[str]) -> None:
    print(">", " ".join(map(str, cmd)))
    subprocess.run(cmd, check=True)


def main() -> None:
    vsearch = str(BIN / "vsearch")
    qc_rows = []
    for sample, (r1n, r2n) in SAMPLES.items():
        r1, r2 = RAW / r1n, RAW / r2n
        trimmed1 = OUT / f"{sample}_R1_trim.fastq.gz"
        trimmed2 = OUT / f"{sample}_R2_trim.fastq.gz"
        # Trim adapters + primers (linked adapters; allow either orientation)
        run(
            [
                str(ENV_CUTADAPT),
                "-j",
                "4",
                "-a",
                f"{R};min_overlap=10",
                "-A",
                f"{F};min_overlap=10",
                "-a",
                ADAPTER,
                "-A",
                ADAPTER_R,
                "-g",
                F,
                "-G",
                R,
                "-g",
                R,
                "-G",
                F,
                "--minimum-length",
                "50",
                "-o",
                str(trimmed1),
                "-p",
                str(trimmed2),
                str(r1),
                str(r2),
            ]
        )
        merged = OUT / f"{sample}_merged.fastq"
        unmerged = OUT / f"{sample}_unmerged.fastq"
        run(
            [
                vsearch,
                "--fastq_mergepairs",
                str(trimmed1),
                "--reverse",
                str(trimmed2),
                "--fastqout",
                str(merged),
                "--fastqout_notmerged_fwd",
                str(unmerged),
                "--fastq_minovlen",
                "20",
                "--fastq_maxdiffs",
                "15",
                "--threads",
                "4",
            ]
        )
        # length + quality filter -> fasta
        filt_fq = OUT / f"{sample}_filtered.fastq"
        filt_fa = OUT / f"{sample}_filtered.fasta"
        run(
            [
                vsearch,
                "--fastq_filter",
                str(merged),
                "--fastq_minlen",
                "80",
                "--fastq_maxlen",
                "130",
                "--fastq_maxee",
                "1.0",
                "--fastqout",
                str(filt_fq),
                "--fastaout",
                str(filt_fa),
            ]
        )
        # count
        n_merged = sum(1 for _ in open(merged) if False)  # placeholder
        n_fa = sum(1 for line in open(filt_fa) if line.startswith(">"))
        qc_rows.append((sample, n_fa))
        print(f"{sample}: {n_fa} filtered merged reads")

    with open(OUT / "preprocess_summary.tsv", "w") as fh:
        fh.write("sample\tn_filtered_fasta\n")
        for s, n in qc_rows:
            fh.write(f"{s}\t{n}\n")


if __name__ == "__main__":
    main()
