#!/usr/bin/env python3
"""Shared EMBL (ENA) and BOLD Portal fetchers for reference libraries."""
from __future__ import annotations

import csv
import io
import time
from pathlib import Path
from typing import Iterable

import requests
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

Entrez.email = "metabarcoding@local.project"
Entrez.tool = "tawny_eagle_metabarcoding"

SESSION = requests.Session()
SESSION.headers.update(
    {
        "User-Agent": "MetabarcodingRefLib/1.0 (research; local diet study)",
        "Accept": "application/json,text/tab-separated-values,*/*",
    }
)

BOLD_BASE = "https://portal.boldsystems.org/api"
ENA_SEARCH = "https://www.ebi.ac.uk/ena/portal/api/search"
ENA_FASTA = "https://www.ebi.ac.uk/ena/browser/api/fasta"


def resolve_taxid(name: str) -> str | None:
    """Resolve scientific name to NCBI taxonomy ID."""
    try:
        h = Entrez.esearch(db="taxonomy", term=f"{name}[Scientific Name]", retmax=1)
        ids = Entrez.read(h)["IdList"]
        h.close()
        if ids:
            return ids[0]
        h = Entrez.esearch(db="taxonomy", term=name, retmax=1)
        ids = Entrez.read(h)["IdList"]
        h.close()
        return ids[0] if ids else None
    except Exception as e:
        print(f"  taxid resolve fail {name}: {e}", flush=True)
        return None


def _ena_description_matches(desc: str, marker: str) -> bool:
    """Keep mito-ish 12S/16S hits; drop obvious off-target nuclear/bacterial noise."""
    d = (desc or "").upper()
    if marker.upper() == "12S":
        return ("12S" in d) or ("RRNS" in d) or ("MT-RNR1" in d)
    # Prefer mitochondrial 16S / rrnL; allow complete mito genomes mentioning 16S.
    if ("16S" not in d) and ("RRNL" not in d) and ("MT-RNR2" not in d):
        return False
    if "BACTER" in d or "16S RRNA GENE, PARTIAL SEQUENCE; 16S-23S" in d:
        return False
    return True


def ena_fetch_taxon(
    name: str,
    rank: str,
    marker: str,
    max_n: int = 20,
) -> list[SeqRecord]:
    """Fetch mitochondrial 12S/16S-like sequences from ENA via Portal API + FASTA.

    marker: '12S' or '16S'
    """
    taxid = resolve_taxid(name)
    if not taxid:
        print(f"  ENA skip {name}: no taxid", flush=True)
        return []

    # ENA wildcards do not match across spaces: "*16S ribosomal*" → 0 hits;
    # use compact tokens like "*16S*" / "*12S*".
    if marker.upper() == "12S":
        desc_terms = [
            'description="*12S*"',
            'description="*rrnS*"',
            'description="*MT-RNR1*"',
        ]
    else:
        desc_terms = [
            'description="*16S*"',
            'description="*rrnL*"',
            'description="*MT-RNR2*"',
        ]

    tax_clause = f"tax_tree({taxid})" if rank == "genus" else f"tax_eq({taxid})"
    accessions: list[str] = []
    meta: dict[str, tuple[str, str]] = {}

    for desc_clause in desc_terms:
        query = f"{tax_clause} AND {desc_clause}"
        try:
            r = SESSION.get(
                ENA_SEARCH,
                params={
                    "result": "sequence",
                    "query": query,
                    "fields": "accession,scientific_name,description",
                    "format": "tsv",
                    "limit": str(max_n),
                },
                timeout=60,
            )
        except Exception as e:
            print(f"  ENA search fail {name}: {e}", flush=True)
            continue
        if r.status_code != 200:
            # try without quotes wildcards variant already used
            print(f"  ENA status {r.status_code} for {name}: {r.text[:120]}", flush=True)
            continue
        lines = r.text.strip().splitlines()
        if len(lines) <= 1:
            continue
        header = lines[0].split("\t")
        for line in lines[1:]:
            cols = line.split("\t")
            row = dict(zip(header, cols))
            acc = row.get("accession")
            if not acc or acc in meta:
                continue
            desc = row.get("description", "") or ""
            if not _ena_description_matches(desc, marker):
                continue
            meta[acc] = (row.get("scientific_name", name), desc)
            accessions.append(acc)
        if len(accessions) >= max_n:
            break
        time.sleep(0.2)

    accessions = accessions[:max_n]
    if not accessions:
        return []

    recs: list[SeqRecord] = []
    # batch fasta fetch
    for i in range(0, len(accessions), 10):
        batch = accessions[i : i + 10]
        try:
            fr = SESSION.get(f"{ENA_FASTA}/{','.join(batch)}", timeout=90)
        except Exception as e:
            print(f"  ENA fasta fail {name}: {e}", flush=True)
            continue
        if fr.status_code != 200 or not fr.text.startswith(">"):
            print(f"  ENA fasta status {fr.status_code} {name}", flush=True)
            continue
        for rec in SeqIO.parse(io.StringIO(fr.text), "fasta"):
            # header like ENA|AB098844|AB098844.1 ...
            parts = rec.id.split("|")
            acc = parts[1] if len(parts) >= 2 else rec.id
            sci, desc = meta.get(acc, (name, rec.description))
            out = SeqRecord(
                rec.seq,
                id=f"embl|{acc}|{name.replace(' ', '_')}",
                description=f"{sci} | {desc}",
            )
            recs.append(out)
        time.sleep(0.25)
    return recs


def _bold_matched_query(name: str, rank: str) -> str | None:
    if rank == "genus":
        submitted = f"tax:genus:{name}"
    else:
        submitted = f"tax:species:{name}"
    try:
        r = SESSION.get(
            f"{BOLD_BASE}/query/preprocessor",
            params={"query": submitted},
            timeout=90,
        )
    except Exception as e:
        print(f"  BOLD preprocess fail {name}: {e}", flush=True)
        return None
    if r.status_code != 200:
        print(f"  BOLD preprocess status {r.status_code} {name}: {r.text[:160]}", flush=True)
        return None
    data = r.json()
    terms = data.get("successful_terms") or []
    if not terms:
        # BOLD sometimes puts a usable match under failed_terms (e.g. species→subspecies)
        failed = data.get("failed_terms") or []
        recovered = [t for t in failed if t.get("matched")]
        if recovered:
            terms = recovered
    if not terms:
        # try bare tax:Name
        try:
            r = SESSION.get(
                f"{BOLD_BASE}/query/preprocessor",
                params={"query": f"tax:{name}"},
                timeout=90,
            )
            data = r.json() if r.status_code == 200 else {}
            terms = data.get("successful_terms") or []
            if not terms:
                failed = data.get("failed_terms") or []
                terms = [t for t in failed if t.get("matched")]
        except Exception:
            terms = []
    if not terms:
        return None
    return ";".join(t["matched"] for t in terms)


def _marker_matches(row: dict, marker: str) -> bool:
    m = marker.upper().replace("-", "")
    # common fields (BOLD TSVs sometimes yield None column names)
    candidates = []
    for k, v in row.items():
        if k is None or v is None:
            continue
        lk = str(k).lower()
        if any(x in lk for x in ("mark", "record_id", "gene", "locus")):
            candidates.append(str(v).upper())
    blob = " ".join(candidates)
    if marker.upper() == "12S":
        return ("12S" in blob) or ("RRNS" in blob) or ("MT-RNR1" in blob)
    if marker.upper() == "16S":
        # avoid matching COI-5P accidentally; require 16S / rrnL
        return ("16S" in blob) or ("RRNL" in blob) or ("MT-RNR2" in blob)
    return m in blob.replace("-", "")


def _bold_get(url: str, params: dict, timeout: int, retries: int = 3):
    last_err = None
    for attempt in range(retries):
        try:
            return SESSION.get(url, params=params, timeout=timeout)
        except Exception as e:
            last_err = e
            time.sleep(2 * (attempt + 1))
    raise last_err  # type: ignore[misc]


_BOLD_TSV_CACHE: dict[str, str] = {}
_BOLD_CACHE_DIR = Path(__file__).resolve().parents[1] / "Reference_data" / ".cache" / "bold_tsv"


def _bold_tsv_for_taxon(name: str, rank: str) -> str | None:
    """Download (or reuse cached) full BOLD TSV for a taxon; marker filtered later."""
    key = f"{rank}__{name.replace(' ', '_')}"
    if key in _BOLD_TSV_CACHE:
        return _BOLD_TSV_CACHE[key]
    _BOLD_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache_path = _BOLD_CACHE_DIR / f"{key}.tsv"
    if cache_path.exists() and cache_path.stat().st_size > 0:
        text = cache_path.read_text(errors="replace")
        _BOLD_TSV_CACHE[key] = text
        return text

    matched = _bold_matched_query(name, rank)
    if not matched:
        print(f"  BOLD no match for {name}", flush=True)
        return None
    try:
        qr = _bold_get(
            f"{BOLD_BASE}/query",
            params={"query": matched, "extent": "full"},
            timeout=120,
        )
    except Exception as e:
        print(f"  BOLD query fail {name}: {e}", flush=True)
        return None
    if qr.status_code != 200:
        print(f"  BOLD query status {qr.status_code} {name}: {qr.text[:160]}", flush=True)
        return None
    qid = qr.json().get("query_id")
    if not qid:
        return None
    try:
        dr = _bold_get(
            f"{BOLD_BASE}/documents/{qid}/download",
            params={"format": "tsv"},
            timeout=300,
        )
    except Exception as e:
        print(f"  BOLD download fail {name}: {e}", flush=True)
        return None
    if dr.status_code != 200 or not dr.text.strip():
        print(f"  BOLD download status {dr.status_code} {name}", flush=True)
        return None
    text = dr.text
    if text.startswith("{") or text.startswith("<!"):
        print(f"  BOLD unexpected payload for {name}: {text[:80]}", flush=True)
        return None
    try:
        cache_path.write_text(text)
    except OSError:
        pass
    _BOLD_TSV_CACHE[key] = text
    time.sleep(0.5)
    return text


def bold_fetch_taxon(
    name: str,
    rank: str,
    marker: str,
    max_n: int = 30,
) -> list[SeqRecord]:
    """Fetch sequences from BOLD Portal API; keep rows matching 12S/16S marker."""
    text = _bold_tsv_for_taxon(name, rank)
    if not text:
        return []

    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    recs: list[SeqRecord] = []
    for row in reader:
        if not _marker_matches(row, marker):
            continue
        seq = row.get("nucleotides") or row.get("nuc") or row.get("sequence") or ""
        seq = seq.replace("-", "").replace(" ", "")
        if len(seq) < 50:
            continue
        pid = row.get("processid") or row.get("record_id") or f"row{len(recs)}"
        species = row.get("species") or row.get("genus") or name
        mark = ""
        for k, v in row.items():
            if k and v and "mark" in str(k).lower():
                mark = str(v)
                break
        if not mark and row.get("record_id") and "." in str(row["record_id"]):
            mark = str(row["record_id"]).split(".")[-1]
        recs.append(
            SeqRecord(
                Seq(seq),
                id=f"bold|{pid}|{name.replace(' ', '_')}",
                description=f"{species} | marker={mark} | {name}",
            )
        )
        if len(recs) >= max_n:
            break
    if not recs:
        print(f"  BOLD {name}: downloaded rows but no {marker} marker hits", flush=True)
    return recs
