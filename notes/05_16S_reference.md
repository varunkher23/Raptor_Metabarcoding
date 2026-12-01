# 16S reference library

Mitochondrial **16S** (MT-RNR2 / rrnL) for the same curated DNP taxa as the 12S library.

| Item | Path |
|---|---|
| Taxa list | `Reference_data/16S/curated_taxa.csv` (copy of 12S list) |
| Combined FASTA | `Reference_data/16S/reference_16S.fasta` |
| Coverage | `Reference_data/16S/coverage_report.csv` |
| EMBL/BOLD refresh | `coverage_embl_bold.csv`, `provenance_16s_embl_bold.tsv` |
| By source | `ncbi/`, `embl/`, `ddbj/`, `bold/`, `merged/` |

Scripts: `scripts/download_16S_references.py`, shared fetchers in `scripts/ref_fetchers.py`, refresh via `scripts/refresh_embl_bold.py`.

Note: this is **vertebrate mitochondrial 16S**, not bacterial 16S metabarcoding.

## EMBL (ENA) and BOLD wiring

| Source | API | Notes |
|---|---|---|
| **EMBL/ENA** | Portal search `tax_eq`/`tax_tree` + `description="*16S*"`; FASTA from `ena/browser/api/fasta/{acc}` | Do not use old `taxon:"Name"` queries. Description wildcards must be compact (`*16S*`); space-containing patterns return 0. |
| **BOLD** | Portal API: preprocessor → query → documents TSV download | Old `API_Public/sequence` is dead (404). Marker terms in the query mis-resolve to IDs — filter TSV rows locally for 16S / rrnL. TSV cache: `Reference_data/.cache/bold_tsv/`. |

## Coverage (after EMBL+BOLD refresh)

**488** refs covering **59/73** taxa (`reference_16S.fasta`).

| Source | Sequences | Taxa with ≥1 seq |
|---|---:|---:|
| EMBL/ENA | 368 | 53 |
| BOLD | 36 | 7 |

BOLD 16S hits: *Bos taurus*, *Capra hircus*, *Bubalus bubalis*, *Cyrtopodion scabrum*, *Hemidactylus flaviviridis*, *Echis carinatus*, *Varanus griseus*.

### No usable 16S ref (14 taxa)

- *Aquila rapax*, *Vulpes bengalensis*, *Herpestes edwardsii*, *Herpestes javanicus*
- *Meriones hurrianae*, *Gerbillus gleadowi*, *Millardia gleadowi*, *Paraechinus micropus*
- *Bufoniceps laungwalaensis*, *Ophiomorus tridactylus*
- *Chlamydotis*, *Ortygornis*, *Gyps*, *Merops*
