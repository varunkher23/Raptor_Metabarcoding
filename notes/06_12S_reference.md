# 12S reference library (12SV-mod)

Primary diet marker library for curated DNP vertebrates.

| Item | Path |
|---|---|
| Taxa list | `Reference_data/12sV5/curated_taxa.csv` |
| Combined FASTA | `Reference_data/12sV5/reference_12SVmod.fasta` |
| Coverage | `Reference_data/12sV5/coverage_report.csv` |
| EMBL/BOLD refresh | `coverage_embl_bold.csv`, `provenance_12s_embl_bold.tsv` |
| By source | `ncbi/`, `embl/`, `ddbj/`, `bold/`, `merged/` |

Scripts: `scripts/download_references.py`, `scripts/ref_fetchers.py`, `scripts/refresh_embl_bold.py`, `scripts/rebuild_reference_amplicons.py`.

## EMBL (ENA) and BOLD wiring

Same fetchers as 16S (`scripts/ref_fetchers.py`):

- **ENA:** `tax_eq`/`tax_tree` + `description="*12S*"` (or rrnS / MT-RNR1); FASTA via browser API.
- **BOLD:** Portal preprocessor → query → TSV; local filter for 12S / rrnS. Vertebrate **12S is sparse on BOLD** (mostly COI); expect few hits.

## Coverage (after EMBL+BOLD refresh)

**277** 12SV-mod amplicons covering **61/73** taxa.

| Source | Sequences | Taxa with ≥1 seq |
|---|---:|---:|
| EMBL/ENA | 368 | 52 |
| BOLD | 5 | 5 |

BOLD 12S hits: *Vulpes vulpes*, *Felis silvestris*, *Bos taurus*, *Bubalus bubalis*, *Coturnix*.

Host *Aquila rapax* has merged records but **0 extractable 12SV-mod amplicons** (primer region missing/mismatch); genus *Aquila* still covers related eagles for assignment context.
