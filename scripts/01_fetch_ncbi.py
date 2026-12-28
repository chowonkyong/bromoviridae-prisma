#!/usr/bin/env python3
"""Fetch Bromoviridae[Organism] nucleotide records from NCBI eutils (2026-12-25)."""
import csv, json, time, urllib.request, urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / "data" / "bromoviridae_raw_20261225.csv"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TERM = "Bromoviridae[Organism]"

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "bromoviridae-prisma/1.0 (research)"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()

# esearch with history
q = urllib.parse.urlencode(dict(db="nucleotide", term=TERM, usehistory="y", retmax=0, retmode="json"))
res = json.loads(get(EUTILS + "esearch.fcgi?" + q))["esearchresult"]
count = int(res["count"]); webenv = res["webenv"]; qk = res["querykey"]
print(f"count={count} querykey={qk}")
(BASE / "data" / "esearch_meta.json").write_text(json.dumps(
    {"term": TERM, "count": count, "retrieval_date": "2026-12-25"}, indent=2))

def txt(el, tag):
    e = el.find(tag)
    return e.text.strip() if e is not None and e.text else ""

rows = []
BATCH = 500
for start in range(0, count, BATCH):
    q = urllib.parse.urlencode(dict(db="nucleotide", query_key=qk, WebEnv=webenv,
        retstart=start, retmax=BATCH, rettype="gb", retmode="xml"))
    data = get(EUTILS + "efetch.fcgi?" + q)
    root = ET.fromstring(data)
    for seq in root.findall("GBSeq"):
        row = {
            "accession": txt(seq, "GBSeq_primary-accession"),
            "version": txt(seq, "GBSeq_accession-version"),
            "definition": txt(seq, "GBSeq_definition"),
            "organism": txt(seq, "GBSeq_organism"),
            "taxonomy": txt(seq, "GBSeq_taxonomy"),
            "length": txt(seq, "GBSeq_length"),
            "mol_type": txt(seq, "GBSeq_moltype"),
            "create_date": txt(seq, "GBSeq_create-date"),
            "update_date": txt(seq, "GBSeq_update-date"),
        }
        # source feature qualifiers
        quals = {}
        for feat in seq.findall("./GBSeq_feature-table/GBFeature"):
            if txt(feat, "GBFeature_key") == "source":
                for qual in feat.findall("./GBFeature_quals/GBQualifier"):
                    quals[txt(qual, "GBQualifier_name")] = txt(qual, "GBQualifier_value")
        for k in ["host", "geo_loc_name", "collection_date", "isolate", "strain",
                  "segment", "note", "country", "lab_host", "clone", "isolation_source"]:
            row[k] = quals.get(k, "")
        # references: affiliation + journal (submitter country proxy)
        affs, journals = [], []
        for ref in seq.findall("./GBSeq_references/GBReference"):
            a = txt(ref, "GBReference_affiliation")
            j = txt(ref, "GBReference_journal")
            if a: affs.append(a)
            if j: journals.append(j)
        row["affiliation"] = " | ".join(affs)
        row["journal"] = " | ".join(journals)
        rows.append(row)
    print(f"{start+len(root.findall('GBSeq'))}/{count}", flush=True)
    time.sleep(0.4)

fields = list(rows[0].keys())
with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)
print(f"saved {len(rows)} rows -> {OUT}")
assert len(rows) == count, f"MISMATCH {len(rows)} vs {count}"
