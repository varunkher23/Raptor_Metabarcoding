# Raptor Metabarcoding

Diet metabarcoding of **Tawny Eagle** (*Aquila rapax*) faecal samples from Desert National Park, Rajasthan, India.

Five Illumina paired-end amplicon libraries (R6, R10, R32, R39, R49) are processed with a locked **12SV-mod** marker workflow. Primary taxonomic assignment uses **OBITools4**; a parallel **VSEARCH + BLAST** OTU pipeline provides concordance QC. Diet summaries are reported as frequency of occurrence (FOO), relative read abundance (RRA), and raw counts.

> **Note:** Raw FASTQs, downloaded reference dumps, local binaries, and the Python venv are **not** in this repository (see [Data not in Git](#data-not-in-git)). Scripts, curated taxon lists, final reference FASTAs, summary tables, and methods notes are.

## Methods snapshot

| Item | Choice |
|---|---|
| Marker | 12SV-mod (`GGGATTAGATACCCCACTATGCT` / `CAGGCTCCTCTAGAGGGATATAAA`) |
| Samples | 5 faecal PE libraries; no blanks/replicates |
| Reference | Curated DNP vertebrates — birds at **genus**; mammals/reptiles/livestock at **species** |
| Length filter | Merged reads **80–130 bp** (~100 bp expected) |
| Abundance filters | ≥10 reads **and** ≥0.1% of non-host reads (per sample) |
| Assignment | ≥98% → species; 95–98% → genus; &lt;95% discarded |
| Pipelines | OBITools4 (primary); VSEARCH 97% OTUs + BLAST (QC) |
| Diet metrics | FOO + RRA + raw counts; rodents collapsed to **Rodentia** in FOO/RRA |

Full locked decisions live in [`notes/00_Methods_decisions.md`](notes/00_Methods_decisions.md). Result highlights: [`notes/03_Results_FOO_RRA.md`](notes/03_Results_FOO_RRA.md).

## Repository layout

```text
scripts/                 # Download refs + preprocess + OBITools + VSEARCH + compare
Reference_data/
  12sV5/                 # curated_taxa.csv, coverage*, provenance*, reference_12SVmod.fasta
  16S/                   # optional 16S library (same pattern)
results/
  obitools/              # FOO / RRA / counts / assignments (primary)
  vsearch/               # OTU QC tables
  compare/               # Pipeline concordance
notes/                   # Obsidian methods + results vault
requirements.txt         # Python deps for the analysis scripts
```

## Requirements

- Python 3.9+ with a venv
- External tools on `PATH` (not shipped here):
  - [OBITools4](https://git.metabarcoding.org/obitools/obitools4)
  - [VSEARCH](https://github.com/torognes/vsearch)
  - [BLAST+](https://www.ncbi.nlm.nih.gov/books/NBK569861/) (`blastn`, `makeblastdb`)
- Raw reads under `Sequencing_data/N2J_P0585/` (local only)

## Setup

```bash
python3 -m venv env
source env/bin/activate
pip install -r requirements.txt

# Put OBITools4 / VSEARCH / BLAST+ on PATH, e.g.:
# export PATH="/path/to/obitools4:/path/to/ncbi-blast/bin:$PATH"
```

Place Illumina R1/R2 FASTQs for samples R6, R10, R32, R39, R49 in:

```text
Sequencing_data/N2J_P0585/
```

## Run the pipeline

```bash
source env/bin/activate

# 1) Build / refresh references (after editing curated_taxa.csv)
python scripts/download_references.py
python scripts/rebuild_reference_amplicons.py
python scripts/refresh_embl_bold.py          # EMBL (ENA) + BOLD into 12S and 16S libs
# Optional 16S library:
# python scripts/download_16S_references.py

# 2–5) Analysis
python scripts/01_preprocess.py              # trim / merge / length-filter
python scripts/02_obitools_pipeline.py       # primary assignment + FOO/RRA
python scripts/03_vsearch_pipeline.py        # OTU QC
python scripts/04_compare_and_document.py    # concordance + notes refresh
```

Or, after references exist:

```bash
bash scripts/run_analysis.sh
```

Open `notes/` in [Obsidian](https://obsidian.md/) for the methods vault.

## Key outputs

| Path | Description |
|---|---|
| `results/obitools/foo.csv` | Frequency of occurrence (primary) |
| `results/obitools/rra.csv` | Relative read abundance (primary) |
| `results/obitools/raw_counts.csv` / `filtered_counts.csv` | Count matrices |
| `results/obitools/qc_host_human.csv` | Host / human QC |
| `results/vsearch/` | Parallel OTU tables |
| `results/compare/taxon_concordance.csv` | OBITools vs VSEARCH taxa |
| `Reference_data/12sV5/reference_12SVmod.fasta` | Final 12SV-mod reference DB |

## Data not in Git

Excluded via `.gitignore` (too large or regenerable):

- `Sequencing_data/` — raw FASTQ/FQ
- `Reference_data/*/ncbi|embl|ddbj|bold|merged/` and `.cache/` — downloaded sequence dumps
- `results/preprocess/`, `results/mgi_16s/`, per-sample OBITools intermediates, VSEARCH BLAST/OTU FASTAs
- `env/`, `bin/` — local venv and tool binaries

Rebuild references with the download/rebuild scripts above; rerun preprocessing from local FASTQs.

## Citation / context

Project context and paper notes: [`notes/04_Papers.md`](notes/04_Papers.md).
