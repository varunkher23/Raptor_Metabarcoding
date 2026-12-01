#!/usr/bin/env python3
"""Compare OBITools (primary) vs VSEARCH taxon detections; update Obsidian notes."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OBI = ROOT / "results/obitools"
VS = ROOT / "results/vsearch"
OUT = ROOT / "results/compare"
NOTES = ROOT / "notes"
OUT.mkdir(parents=True, exist_ok=True)


def taxa_from_filtered(path: Path) -> set[str]:
    if not path.exists():
        return set()
    df = pd.read_csv(path, index_col=0)
    df = df.drop(index=["FOO"], errors="ignore")
    return set(df.columns[(df > 0).any(axis=0)])


def main() -> None:
    # Concordance on report tables (rodents collapsed to Rodentia)
    report_o = OBI / "filtered_counts_report.csv"
    report_v = VS / "filtered_counts_report.csv"
    obi_taxa = taxa_from_filtered(report_o if report_o.exists() else OBI / "filtered_counts.csv")
    vs_taxa = taxa_from_filtered(report_v if report_v.exists() else VS / "filtered_counts.csv")
    rows = []
    for t in sorted(obi_taxa | vs_taxa):
        rows.append(
            {
                "taxon": t,
                "in_obitools": t in obi_taxa,
                "in_vsearch": t in vs_taxa,
                "concordant": (t in obi_taxa) and (t in vs_taxa),
            }
        )
    conc = pd.DataFrame(rows)
    conc.to_csv(OUT / "taxon_concordance.csv", index=False)

    # Obsidian QC note
    qc_o = pd.read_csv(OBI / "qc_host_human.csv") if (OBI / "qc_host_human.csv").exists() else pd.DataFrame()
    qc_v = pd.read_csv(VS / "qc_host_human.csv") if (VS / "qc_host_human.csv").exists() else pd.DataFrame()
    pre = ROOT / "results/preprocess/preprocess_summary.tsv"
    pre_df = pd.read_csv(pre, sep="\t") if pre.exists() else pd.DataFrame()

    lines = ["# QC per sample\n", "Primary QC from OBITools; preprocess counts included.\n"]
    lines.append("| Sample | Filtered merged reads | % host (OBI) | % human (OBI) | Prey taxa filtered (OBI) |")
    lines.append("|---|---:|---:|---:|---:|")
    foo = pd.read_csv(OBI / "foo.csv", index_col=0) if (OBI / "foo.csv").exists() else None
    for s in ["R6", "R10", "R32", "R39", "R49"]:
        n_pre = ""
        if len(pre_df) and "sample" in pre_df.columns and s in set(pre_df["sample"]):
            n_pre = int(pre_df.loc[pre_df["sample"] == s, "n_filtered_fasta"].iloc[0])
        if len(qc_o) and s in set(qc_o["sample"]):
            r = qc_o.loc[qc_o["sample"] == s].iloc[0]
            pct_h = f"{r.pct_host:.1f}"
            pct_hu = f"{r.pct_human:.1f}"
        else:
            pct_h = pct_hu = ""
        n_taxa = int((foo.loc[s] > 0).sum()) if foo is not None and s in foo.index else ""
        lines.append(f"| {s} | {n_pre} | {pct_h} | {pct_hu} | {n_taxa} |")
    (NOTES / "02_QC_per_sample.md").write_text("\n".join(lines) + "\n")

    # Results note
    rlines = [
        "# Results — FOO / RRA\n",
        "Primary reporting from **OBITools4**. VSEARCH used for concordance QC.\n",
        "Rodents (Gerbillus, Tatera, Funambulus, Meriones, Millardia, etc.) are "
        "**collapsed to Rodentia** in FOO/RRA; all other taxa retain genus and species columns.\n",
        "## Frequency of occurrence (FOO)\n",
    ]
    if foo is not None and "FOO" in foo.index:
        rlines.append("| Taxon | FOO (n/5) |")
        rlines.append("|---|---:|")
        for t, v in foo.loc["FOO"].sort_values(ascending=False).items():
            if v > 0:
                rlines.append(f"| {t} | {int(v)} |")
    rlines.append("\n## Relative read abundance (RRA)\n")
    rra = OBI / "rra.csv"
    if rra.exists():
        rlines.append(f"Full matrix: `{rra.relative_to(ROOT)}`.\n")
        rdf = pd.read_csv(rra, index_col=0)
        means = rdf.mean().sort_values(ascending=False)
        rlines.append("| Taxon | Mean RRA |")
        rlines.append("|---|---:|")
        for t, v in means.items():
            if v > 0:
                rlines.append(f"| {t} | {v:.3f} |")
    rlines.append("\n## Pipeline concordance\n")
    rlines.append(f"- OBITools taxa: {len(obi_taxa)}")
    rlines.append(f"- VSEARCH taxa: {len(vs_taxa)}")
    rlines.append(f"- Shared: {len(obi_taxa & vs_taxa)}")
    rlines.append(f"- OBITools only: {sorted(obi_taxa - vs_taxa)}")
    rlines.append(f"- VSEARCH only: {sorted(vs_taxa - obi_taxa)}")
    rlines.append(f"\nFull table: `results/compare/taxon_concordance.csv`.\n")
    rlines.append(
        "\n## Caveats\n\n- RRA ≠ biomass (PCR bias).\n"
        "- No blanks/replicates; filters ≥10 reads and ≥0.1% non-host "
        "(applied after rodent collapse for FOO/RRA).\n"
        "- 12S ~100 bp: genus-level calls expected for some taxa.\n"
    )
    (NOTES / "03_Results_FOO_RRA.md").write_text("\n".join(rlines) + "\n")

    # Coverage into curated note appendix
    cov = ROOT / "Reference_data/12sV5/coverage_report.csv"
    if cov.exists():
        cdf = pd.read_csv(cov)
        missing = cdf[cdf.n_amplicons == 0]
        note = (NOTES / "01_Curated_taxa.md").read_text()
        if "## Reference download coverage" not in note:
            note += "\n## Reference download coverage\n\n"
            note += f"Amplicon refs built for {int((cdf.n_amplicons > 0).sum())}/{len(cdf)} taxa.\n\n"
            if len(missing):
                note += "### Taxa with 0 amplicons\n\n"
                for _, r in missing.iterrows():
                    note += f"- *{r.scientific_name}* (records downloaded: {r.n_records})\n"
            (NOTES / "01_Curated_taxa.md").write_text(note)

    print("Wrote concordance and Obsidian notes")


if __name__ == "__main__":
    main()
