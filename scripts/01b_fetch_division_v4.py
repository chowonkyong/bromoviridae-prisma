#!/usr/bin/env python3
"""Re-parse the GenBank division field for the fixed v3 accession list (v4).

The original retrieval (2026-12-25, Bromoviridae[Organism], 11,531 records)
did not retain GBSeq_division, so patent detection relied on definition /
journal patterns only. This script re-fetches ONLY the division field for
exactly those accessions (no new search, cohort unchanged), using
seq_start=1&seq_stop=1 to keep the response small. Output:
data_v4/bromoviridae_division_20261225_v4.csv (accession, division).
"""
import csv, time, urllib.request, urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
RAW = BASE / "data/bromoviridae_raw_20261225.csv"
OUT = BASE / "data_v4/bromoviridae_division_20261225_v4.csv"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

with open(RAW, newline="", encoding="utf-8") as f:
    accessions = [r["accession"] for r in csv.DictReader(f)]
print(f"accessions in fixed cohort: {len(accessions)}")

def fetch(ids):
    q = urllib.parse.urlencode(dict(db="nucleotide", id=",".join(ids),
        rettype="gb", retmode="xml", seq_start=1, seq_stop=1)).encode()
    req = urllib.request.Request(EUTILS + "efetch.fcgi", data=q,
        headers={"User-Agent": "bromoviridae-prisma/1.0 (research)"})
    with urllib.request.urlopen(req, timeout=180) as r:
        return r.read()

rows = {}
BATCH = 400
for start in range(0, len(accessions), BATCH):
    batch = accessions[start:start + BATCH]
    root = ET.fromstring(fetch(batch))
    for seq in root.findall("GBSeq"):
        acc = seq.findtext("GBSeq_primary-accession", "").strip()
        div = seq.findtext("GBSeq_division", "").strip()
        if acc:
            rows[acc] = div
    print(f"{min(start + BATCH, len(accessions))}/{len(accessions)} "
          f"parsed={len(rows)}", flush=True)
    time.sleep(0.4)

missing = [a for a in accessions if a not in rows]
print(f"missing (not returned by efetch): {len(missing)} {missing[:20]}")
OUT.parent.mkdir(exist_ok=True)
with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["accession", "division"])
    for a in accessions:
        w.writerow([a, rows.get(a, "")])
from collections import Counter
print(Counter(rows.values()))
print(f"saved -> {OUT}")
