# Results — FOO / RRA

Primary reporting from **OBITools4**. VSEARCH used for concordance QC.

Rodents (Gerbillus, Tatera, Funambulus, Meriones, Millardia, etc.) are **collapsed to Rodentia** in FOO/RRA; all other taxa retain genus and species columns.

## Frequency of occurrence (FOO)

| Taxon | FOO (n/5) |
|---|---:|
| Bos | 5 |
| Bos taurus | 5 |
| Canis lupus familiaris | 5 |
| Ovis | 5 |
| Ovis aries | 5 |
| Vulpes | 5 |
| Canis | 4 |
| Capra hircus | 4 |
| Boselaphus | 3 |
| Capra | 3 |
| Gazella bennettii | 3 |
| Boselaphus tragocamelus | 2 |
| Vulpes vulpes | 2 |

## Relative read abundance (RRA)

Full matrix: `results/obitools/rra.csv`.

| Taxon | Mean RRA |
|---|---:|
| Bos taurus | 0.822 |
| Ovis aries | 0.101 |
| Vulpes | 0.032 |
| Canis lupus familiaris | 0.014 |
| Bos | 0.013 |
| Capra hircus | 0.006 |
| Gazella bennettii | 0.004 |
| Ovis | 0.002 |
| Canis | 0.002 |
| Capra | 0.001 |
| Boselaphus | 0.001 |
| Boselaphus tragocamelus | 0.001 |
| Vulpes vulpes | 0.000 |

## Pipeline concordance

- OBITools taxa: 13
- VSEARCH taxa: 15
- Shared: 12
- OBITools only: ['Canis']
- VSEARCH only: ['Bubalus', 'Equus', 'Rodentia']

Full table: `results/compare/taxon_concordance.csv`.


## Caveats

- RRA ≠ biomass (PCR bias).
- No blanks/replicates; filters ≥10 reads and ≥0.1% non-host (applied after rodent collapse for FOO/RRA).
- 12S ~100 bp: genus-level calls expected for some taxa.

