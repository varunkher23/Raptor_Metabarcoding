# Methods decisions (locked)

Tawny Eagle (*Aquila rapax*) faecal diet metabarcoding — Desert National Park, Rajasthan.

| Topic | Decision |
|---|---|
| Marker | **12SV-mod** only (`GGGATTAGATACCCCACTATGCT` / `CAGGCTCCTCTAGAGGGATATAAA`) |
| Samples | Five faecal Illumina PE samples: R6, R10, R32, R39, R49 (no blanks/replicates) |
| Reference | Curated DNP vertebrates; birds at **genus**; mammals/reptiles/livestock at **species** |
| Livestock | Separate taxa; separate FOO/RRA; no collapsing |
| Host / human | In library; removed from diet; % reported as QC |
| Abundance filters | ≥10 reads **and** ≥0.1% of non-host reads per sample; keep raw + filtered |
| Length filter | Merged reads **80–130 bp** (12SV-mod expected ~100 bp) |
| Assignment | ≥98% → species; 95–98% → genus; <95% discard; nt BLAST for leftovers |
| Pipelines | **OBITools4 primary**; VSEARCH 97% OTUs + BLAST as QC |
| Metrics | FOO + RRA + raw counts; **all rodents collapsed to Rodentia** in FOO/RRA; other taxa kept at genus and species |
| Notebook | This Obsidian vault (`notes/`) |

## Primers

- Forward (12SV-mod): `GGGATTAGATACCCCACTATGCT`
- Reverse (12SV-mod): `CAGGCTCCTCTAGAGGGATATAAA`

## Key papers

See [[04_Papers]].

## Paths

- Sequencing: `Sequencing_data/N2J_P0585/`
- References: `Reference_data/12sV5/`
- Results: `results/obitools/`, `results/vsearch/`, `results/compare/`
