#!/usr/bin/env python3
"""PRISMA filtering + segment assignment + stratification for Bromoviridae records (v4).
v4: duplicate-accession check moved to the first exclusion step (no
duplicates present, so results are identical to v3); patent detection now
uses the re-parsed GenBank division field (PAT) OR definition/journal
patterns, unified with the Betaflexiviridae audit (division PAT = 288,
exactly the v3 pattern-based set, so the cohort is unchanged); batch-
excluded country mismatch, complete-like +/-5% and upper-bound
sensitivity, and ICTV MSL41 species representation added. Common
country-parsing rule as in v3. Reference titles were not retained at
retrieval, so no reference-mention sensitivity analysis is performed.
Retrieved 2026-12-25 from NCBI nucleotide, Bromoviridae[Organism].
Segments are never summed; every record is one deposited sequence."""
import json, re
import pandas as pd
from pathlib import Path
from collections import Counter

BASE = Path(__file__).resolve().parent.parent
df = pd.read_csv(BASE/"data/bromoviridae_raw_20261225.csv", dtype=str).fillna("")
df["length"] = df["length"].astype(int)
N0 = len(df)

# ---------- taxonomy / genus ----------
def genus_of(tax):
    parts = [p.strip() for p in tax.split(";")]
    for g in ["Alfamovirus","Anulavirus","Bromovirus","Cucumovirus","Ilarvirus","Oleavirus"]:
        if g in parts: return g
    return "Unclassified Bromoviridae" if "Bromoviridae" in parts else "Non-Bromoviridae"
df["genus"] = df["taxonomy"].apply(genus_of)
# GenBank division re-parsed for the fixed accession list (script 01b, v4)
_div = pd.read_csv(BASE/"data_v4/bromoviridae_division_20261225_v4.csv", dtype=str).fillna("")
df = df.merge(_div, on="accession", how="left")
assert df["division"].ne("").all(), "division missing for some accessions"
# CMV cohort (v2): deposited organism label set, NOT the taxonomy string alone.
# The taxonomy final element "Cucumovirus CMV" (5,355 included records) misses
# 24 included records whose organism label is CMV but whose taxonomy string
# ends at the genus "Cucumovirus" (22 "Cucumovirus CMV" + 2 "Cucumber mosaic virus").
CMV_LABELS = {"cucumber mosaic cucumovirus", "Cucumovirus CMV", "Cucumber mosaic virus"}
df["is_cmv"] = (df["organism"].isin(CMV_LABELS)
                | df["organism"].str.startswith("Cucumber mosaic virus (strain")
                | df["organism"].str.startswith("Cucumber mosaic virus isolate"))
df["cmv_taxonomy_element"] = df["taxonomy"].str.split(";").apply(
    lambda p: "Cucumovirus CMV" in [x.strip() for x in p])

# ---------- exclusion hierarchy (mutually exclusive, in order) ----------
patent_def = df["definition"].str.contains(
    r"patent|^[A-Z]{2}\s?\d{6,}.*-A\d?[/:]|sequence \d+ from patent", case=False, regex=True)
patent_journal = df["journal"].str.contains(r"(^|\|)\s*[A-Z]{2}\d{6,}-[A-Z]", regex=True)
synthetic = df["definition"].str.contains(
    r"synthetic|expression vector|recombinant vector|plasmid vector|viral vector|cloning vector|sgRNA4 cDNA construct|genomic DNA of leader",
    case=False, regex=True)
satellite = df["definition"].str.contains(r"satellite", case=False)
# standalone subgenomic RNA4 (not an RNA3 record that merely spans the RNA4 cds)
sgrna4 = (df["definition"].str.contains(r"RNA ?4", case=False)
          & ~df["definition"].str.contains(r"RNA ?3", case=False)
          & (df["length"] < 1500))

reason = pd.Series("", index=df.index)
dup = df.duplicated("accession", keep="first")
reason[dup] = "Duplicate accession"
reason[(reason == "") & (df["genus"] == "Non-Bromoviridae")] = "Non-Bromoviridae (taxonomy)"
reason[(reason == "") & ((df["division"] == "PAT") | patent_def | patent_journal)] = "Patent sequence"
reason[(reason == "") & synthetic] = "Synthetic/vector construct"
reason[(reason == "") & satellite] = "Satellite RNA (non-genomic)"
reason[(reason == "") & sgrna4] = "Standalone subgenomic RNA4 (non-genomic)"
reason[(reason == "") & (df["length"] < 200)] = "Length <200 nt"
df["exclusion_reason"] = reason
inc = df[reason == ""].copy()
exc = df[reason != ""].copy()
assert len(inc) + len(exc) == N0

# ---------- segment assignment (explicit > gene-inferred > unassigned) ----------
def segment_of(row):
    if row["length"] > 4000:
        return "Multiple/concatenated", "length >4,000 nt (anomalous for one segment)"
    seg_q = row["segment"].strip().upper().replace(" ", "").replace("-", "")
    m = re.fullmatch(r"(?:SEGMENT)?RNA([123])", seg_q) or re.fullmatch(r"([123])", seg_q)
    if m: return f"RNA{m.group(1)}", "explicit (segment qualifier)"
    d = row["definition"]
    m = re.search(r"\bRNA[ -]?([123])\b", d)
    # avoid 'RNA 3/RNA 4 3' end' fragments being read as full segment: still RNA3-derived, fine
    if m: return f"RNA{m.group(1)}", "explicit (definition)"
    dl = d.lower()
    if re.search(r"\b1a\b|methyltransferase|helicase", dl): return "RNA1", "gene-inferred (1a)"
    if re.search(r"\b2a\b|\b2b\b|rna-dependent rna polymerase|rdrp|polymerase", dl):
        return "RNA2", "gene-inferred (2a/2b/RdRp)"
    if re.search(r"movement protein|coat protein|capsid protein|\bcp gene\b", dl):
        return "RNA3", "gene-inferred (MP/CP)"
    return "Unassigned", "no segment evidence"

seg = inc.apply(segment_of, axis=1, result_type="expand")
inc["segment_assigned"], inc["segment_basis"] = seg[0], seg[1]

# complete-like: length proxy per segment (genus-typical full lengths, ICTV profile)
THRESH = {"RNA1": 2900, "RNA2": 2300, "RNA3": 1900}
inc["complete_like"] = [s in THRESH and l >= THRESH[s]
                        for s, l in zip(inc["segment_assigned"], inc["length"])]
inc["definition_complete"] = inc["definition"].str.contains(r"complete", case=False)

# ---------- common country rule (shared with Betaflexiviridae v3) ----------
COUNTRY_ALIASES = {
    "usa": "United States", "u.s.a.": "United States", "u.s.": "United States",
    "us": "United States", "u s a": "United States",
    "united states of america": "United States",
    "uk": "United Kingdom", "u.k.": "United Kingdom", "u k": "United Kingdom",
    "england": "United Kingdom", "scotland": "United Kingdom",
    "wales": "United Kingdom", "great britain": "United Kingdom",
    "korea": "South Korea", "republic of korea": "South Korea",
    "korea, republic of": "South Korea", "south korea": "South Korea",
    "north korea": "North Korea",
    "p.r. china": "China", "people's republic of china": "China",
    "turkiye": "Turkey", "türkiye": "Turkey",
    "the netherlands": "Netherlands", "holland": "Netherlands",
    "nederland": "Netherlands",
    "czechia": "Czech Republic", "viet nam": "Vietnam",
    "russian federation": "Russia", "iran (islamic republic of)": "Iran",
    "taiwan, province of china": "Taiwan",
    "brasil": "Brazil", "espana": "Spain", "españa": "Spain",
    "espanya": "Spain", "italia": "Italy", "polska": "Poland",
    "saudia arabia": "Saudi Arabia", "macedonia": "North Macedonia",
    "réunion": "Reunion",
}
COUNTRIES = sorted(set([
    "Afghanistan","Albania","Algeria","Angola","Antarctica","Argentina",
    "Armenia","Australia","Austria","Azerbaijan","Bangladesh","Belarus",
    "Belgium","Benin","Bhutan","Bolivia","Bosnia and Herzegovina",
    "Botswana","Brazil","Bulgaria","Burundi","Cambodia","Cameroon",
    "Canada","Central African Republic","Chile","China","Colombia",
    "Costa Rica","Cote d'Ivoire","Croatia","Cuba","Cyprus",
    "Czech Republic","Democratic Republic of the Congo","Denmark",
    "Dominican Republic","East Timor","Ecuador","Egypt","Estonia",
    "Ethiopia","Finland","France","French Polynesia","Georgia","Germany",
    "Ghana","Greece","Guadeloupe","Guatemala","Honduras","Hong Kong",
    "Hungary","Iceland","India","Indonesia","Iran","Iraq","Ireland",
    "Israel","Italy","Jamaica","Japan","Jordan","Kazakhstan","Kenya",
    "Kosovo","Kuwait","Kyrgyzstan","Laos","Latvia","Lebanon","Liberia",
    "Libya","Lithuania","Luxembourg","Madagascar","Malawi","Malaysia",
    "Malta","Mauritius","Mexico","Moldova","Mongolia","Montenegro",
    "Morocco","Mozambique","Myanmar","Namibia","Nepal","Netherlands",
    "New Zealand","Nicaragua","Niger","Nigeria","North Korea",
    "North Macedonia","Norway","Oman","Pakistan","Palestine","Panama",
    "Papua New Guinea","Paraguay","Peru","Philippines","Poland",
    "Portugal","Puerto Rico","Qatar","Reunion","Romania","Russia",
    "Rwanda","Saudi Arabia","Senegal","Serbia","Sierra Leone","Singapore",
    "Slovakia","Slovenia","South Africa","South Korea","Spain","Sri Lanka",
    "Sudan","Suriname","Sweden","Switzerland","Syria","Taiwan","Tanzania",
    "Thailand","Tonga","Trinidad and Tobago","Tunisia","Turkey",
    "Turkmenistan","Uganda","Ukraine","United Arab Emirates",
    "United Kingdom","United States","Uruguay","Uzbekistan","Venezuela",
    "Vietnam","Yemen","Zambia","Zimbabwe",
    "USA","U.S.A.","U.S.","US","U S A","UK","U.K.","U K","England",
    "Scotland","Wales","Korea","Republic of Korea","Czechia","Türkiye",
    "Turkiye","Viet Nam","Russian Federation","P.R. China","Brasil",
    "Espana","España","Espanya","Italia","Polska","Nederland",
    "Saudia Arabia","Macedonia","Réunion",
]), key=len, reverse=True)
COUNTRY_PATTERNS = [(c, re.compile(r"(?<![A-Za-z])" + re.escape(c) + r"(?![A-Za-z])", re.I))
                    for c in COUNTRIES]
def canon_country(name):
    s = re.sub(r"\s+", " ", str(name or "")).strip().strip(",")
    if not s or s.lower() in {"na","n/a","none","unknown","not applicable","not provided","missing"}:
        return ""
    return COUNTRY_ALIASES.get(s.lower(), s)
def country_from_affiliation(text):
    best, best_end = "", -1
    for name, pat in COUNTRY_PATTERNS:
        for m in pat.finditer(text or ""):
            if m.end() > best_end or (m.end() == best_end and len(name) > len(best)):
                best, best_end = name, m.end()
    return canon_country(best)
def country_mentioned(text):
    best, best_start = "", 10**9
    for name, pat in COUNTRY_PATTERNS:
        m = pat.search(text or "")
        if m and m.start() < best_start:
            best, best_start = name, m.start()
    return canon_country(best)

# ---------- metadata normalization ----------
inc["sample_country"] = (inc["geo_loc_name"].str.split(":").str[0]
                         .apply(canon_country))
inc["collection_year"] = inc["collection_date"].str.extract(r"(\d{4})")[0]
inc["submission_year"] = inc["create_date"].str.extract(r"(\d{4})")[0]

def submitter_country(journal):
    # Direct Submission affiliation address only: the text after the first
    # "Submitted (date)" in the reference journal field. Country is the
    # name/alias occurring latest in that address (common rule). A country
    # mentioned in a journal citation is never used.
    m = re.search(r"Submitted \(\d{2}-[A-Z]{3}-\d{4}\) (.+?)(?:\s*\||$)", journal)
    if not m: return ""
    return country_from_affiliation(m.group(1))
inc["submitter_country"] = inc["journal"].apply(submitter_country)

HOST_MAP = {"chilli":"Capsicum annuum","chili":"Capsicum annuum","hot pepper":"Capsicum annuum","sweet pepper":"Capsicum annuum","sour cherry":"Prunus cerasus","sour orange":"Citrus aurantium","sweet orange":"Citrus sinensis","lycopersicon esculentum":"Solanum lycopersicum","tomato":"Solanum lycopersicum","pepper":"Capsicum annuum","cucumber":"Cucumis sativus",
 "melon":"Cucumis melo","apple":"Malus domestica","cherry":"Prunus avium","sweet cherry":"Prunus avium",
 "peach":"Prunus persica","alfalfa":"Medicago sativa","banana":"Musa acuminata","potato":"Solanum tuberosum",
 "tobacco":"Nicotiana tabacum","grapevine":"Vitis vinifera","grape":"Vitis vinifera","soybean":"Glycine max",
 "strawberry":"Fragaria x ananassa","plum":"Prunus domestica","almond":"Prunus dulcis",
 "squash":"Cucurbita pepo","zucchini":"Cucurbita pepo","pumpkin":"Cucurbita maxima",
 "watermelon":"Citrullus lanatus","eggplant":"Solanum melongena","lettuce":"Lactuca sativa",
 "spinach":"Spinacia oleracea","bean":"Phaseolus vulgaris","common bean":"Phaseolus vulgaris",
 "peanut":"Arachis hypogaea","maize":"Zea mays","corn":"Zea mays","wheat":"Triticum aestivum",
 "barley":"Hordeum vulgare","oat":"Avena sativa","olive":"Olea europaea","citrus":"Citrus sp.",
 "rose":"Rosa sp.","blueberry":"Vaccinium corymbosum","blackberry":"Rubus sp.","raspberry":"Rubus idaeus",
 "apricot":"Prunus armeniaca","nectarine":"Prunus persica","pear":"Pyrus communis","fig":"Ficus carica",
 "kiwifruit":"Actinidia deliciosa","passion fruit":"Passiflora edulis","papaya":"Carica papaya",
 "cassava":"Manihot esculenta","sweet potato":"Ipomoea batatas","carrot":"Daucus carota",
 "celery":"Apium graveolens","parsley":"Petroselinum crispum","basil":"Ocimum basilicum",
 "mint":"Mentha sp.","petunia":"Petunia x hybrida","geranium":"Pelargonium sp.","lily":"Lilium sp.",
 "tulip":"Tulipa sp.","orchid":"Orchidaceae","sunflower":"Helianthus annuus","sorghum":"Sorghum bicolor",
 "millet":"Panicum miliaceum","rice":"Orya sativa" if False else "Oryza sativa","sugarcane":"Saccharum officinarum",
 "cotton":"Gossypium hirsutum","coffee":"Coffea arabica","tea":"Camellia sinensis","hazelnut":"Corylus avellana",
 "walnut":"Juglans regia","chestnut":"Castanea sativa","pomegranate":"Punica granatum","avocado":"Persea americana",
 "mango":"Mangifera indica","pineapple":"Ananas comosus","ginger":"Zingiber officinale","turmeric":"Curcuma longa",
 "garlic":"Allium sativum","onion":"Allium cepa","leek":"Allium porrum","pea":"Pisum sativum",
 "chickpea":"Cicer arietinum","lentil":"Lens culinaris","faba bean":"Vicia faba","broad bean":"Vicia faba",
 "cowpea":"Vigna unguiculata","mung bean":"Vigna radiata","clover":"Trifolium sp.","vetch":"Vicia sp.",
 "hop":"Humulus lupulus","hemp":"Cannabis sativa","flax":"Linum usitatissimum","safflower":"Carthamus tinctorius",
 "rapeseed":"Brassica napus","cabbage":"Brassica oleracea","cauliflower":"Brassica oleracea",
 "broccoli":"Brassica oleracea","kale":"Brassica oleracea","turnip":"Brassica rapa",
 "radish":"Raphanus sativus","mustard":"Brassica juncea","beet":"Beta vulgaris","sugar beet":"Beta vulgaris"}
def norm_host(h):
    h = h.strip()
    if not h: return ""
    key = re.sub(r"\s+L\..*$|\s+\(.*\)$","",h).strip().lower()
    if key in HOST_MAP: return HOST_MAP[key]
    if h.lower() in HOST_MAP: return HOST_MAP[h.lower()]
    return h
inc["host_norm"] = inc["host"].apply(norm_host)
inc["host_genus"] = inc["host_norm"].str.split().str[0].fillna("")


# ---------- ICTV MSL41 species representation (v4) ----------
# 52 species in 6 genera (ICTV Master Species List 2025, MSL41.v1).
# A record is assigned to an MSL species only on an exact binomial match of
# the taxonomy-string final element OR the deposited organism label.
# No sequence-based verification; traditional-name labels that match neither
# field stay unassigned even if they may belong to an MSL species.
MSL_SPECIES = {
 "Alfamovirus": ["Alfamovirus AMV"],
 "Anulavirus": ["Anulavirus ALMMV", "Anulavirus GLPV", "Anulavirus PZSV"],
 "Bromovirus": ["Bromovirus BBMV", "Bromovirus BMV", "Bromovirus CCMV",
   "Bromovirus CYBV", "Bromovirus MYFV", "Bromovirus SBLV", "Bromovirus SVS"],
 "Cucumovirus": ["Cucumovirus CMV", "Cucumovirus GMMV", "Cucumovirus PSV",
   "Cucumovirus TAV"],
 "Ilarvirus": ["Ilarvirus AGLV", "Ilarvirus AIV2", "Ilarvirus APLPV",
   "Ilarvirus ApMV", "Ilarvirus ApNMV", "Ilarvirus AV2", "Ilarvirus AYRSpV",
   "Ilarvirus BabIV1", "Ilarvirus BCRV", "Ilarvirus BSV", "Ilarvirus CarIV1",
   "Ilarvirus CLRV", "Ilarvirus CVV", "Ilarvirus EMoV", "Ilarvirus FCILV",
   "Ilarvirus HdVBV", "Ilarvirus HJLV", "Ilarvirus LLCV", "Ilarvirus LRMV",
   "Ilarvirus PDV", "Ilarvirus PMV", "Ilarvirus PNRSV", "Ilarvirus PrRSV",
   "Ilarvirus PrV1", "Ilarvirus RIV1", "Ilarvirus RIV2", "Ilarvirus SLV",
   "Ilarvirus SnIV1", "Ilarvirus SNSV", "Ilarvirus SolV1", "Ilarvirus TAMV",
   "Ilarvirus TIV1", "Ilarvirus TomNSV", "Ilarvirus ToNSV", "Ilarvirus TSV",
   "Ilarvirus WCVA"],
 "Oleavirus": ["Oleavirus OLV2"],
}
_all_msl = {sp for v in MSL_SPECIES.values() for sp in v}
assert len(_all_msl) == 52
inc["taxonomy_final"] = inc["taxonomy"].str.split(";").apply(lambda p: p[-1].strip())
inc["msl_species"] = [tf if tf in _all_msl else (org if org in _all_msl else "")
                      for tf, org in zip(inc["taxonomy_final"], inc["organism"])]

(BASE/"data_v4").mkdir(exist_ok=True)
inc.to_csv(BASE/"data_v4/bromoviridae_included_20261225_v4.csv", index=False)
exc.to_csv(BASE/"data_v4/bromoviridae_excluded_20261225_v4.csv", index=False)

# ---------- summary ----------
def wilson95(k, n):
    if not n: return [0.0, 0.0]
    import math
    z = 1.959964; phat = k / n
    den = 1 + z * z / n
    centre = (phat + z * z / (2 * n)) / den
    half = z * math.sqrt(phat * (1 - phat) / n + z * z / (4 * n * n)) / den
    return [round(100 * (centre - half), 2), round(100 * (centre + half), 2)]

def vc(s, n=None):
    c = s[s != ""].value_counts()
    return (c.head(n) if n else c).to_dict()

both = inc[(inc.sample_country != "") & (inc.submitter_country != "")]
mismatch = both[both.sample_country != both.submitter_country]
korea = inc[inc.sample_country == "South Korea"]
cmv = inc[inc.is_cmv]
summary = {
 "retrieval_date": "2026-12-25", "query": "Bromoviridae[Organism]",
 "retrieved": N0, "included": len(inc), "excluded": len(exc),
 "exclusion_reasons": exc["exclusion_reason"].value_counts().to_dict(),
 "genus": inc["genus"].value_counts().to_dict(),
 "organism_top25": inc["organism"].value_counts().head(25).to_dict(),
 "n_organism_labels": int(inc["organism"].nunique()),
 "cmv_n": len(cmv), "cmv_pct_included": round(100*len(cmv)/len(inc), 2),
 "cmv_definition": "deposited organism label set (see Methods 2.5)",
 "cmv_taxonomy_element_n": int(inc["cmv_taxonomy_element"].sum()),
 "cmv_label_only_added_n": int((inc["is_cmv"] & ~inc["cmv_taxonomy_element"]).sum()),
 "cmv_organism_labels": cmv["organism"].value_counts().to_dict(),
 "segment": inc["segment_assigned"].value_counts().to_dict(),
 "segment_basis": inc["segment_basis"].value_counts().to_dict(),
 "segment_by_genus": pd.crosstab(inc.genus, inc.segment_assigned).to_dict(),
 "complete_like_by_segment": inc[inc.complete_like].segment_assigned.value_counts().to_dict(),
 "complete_like_total": int(inc.complete_like.sum()),
 "cmv_segment": cmv["segment_assigned"].value_counts().to_dict(),
 "cmv_complete_like": cmv[cmv.complete_like].segment_assigned.value_counts().to_dict(),
 "length_median": float(inc.length.median()),
 "metadata_completeness_pct": {
   "host": round(100*(inc.host!="").mean(),1),
   "sample_country": round(100*(inc.sample_country!="").mean(),1),
   "collection_date": round(100*(inc.collection_date!="").mean(),1),
   "collection_year": round(100*inc.collection_year.notna().mean(),1),
   "isolate": round(100*(inc.isolate!="").mean(),1),
   "segment_qualifier": round(100*(inc.segment!="").mean(),1),
   "submitter_country_parsed": round(100*(inc.submitter_country!="").mean(),1)},
 "host_genus_top20": vc(inc.host_genus, 20),
 "n_host_genera": int(inc.loc[inc.host_genus!="","host_genus"].nunique()),
 "n_host_labels_raw": int(inc.loc[inc.host!="","host"].nunique()),
 "sample_country_top20": vc(inc.sample_country, 20),
 "n_sample_countries": int(inc.loc[inc.sample_country!="","sample_country"].nunique()),
 "collection_year_counts": {str(k): int(v) for k, v in
    inc.collection_year.dropna().value_counts().sort_index().items()},
 "submission_year_counts": {str(k): int(v) for k, v in
    inc.submission_year.dropna().value_counts().sort_index().items()},
 "mismatch_n": len(mismatch), "mismatch_denom": len(both),
 "mismatch_pct": round(100*len(mismatch)/len(both), 2) if len(both) else None,
 "mismatch_top_pairs": (mismatch.sample_country + " -> " + mismatch.submitter_country
                        ).value_counts().head(10).to_dict(),
 "mismatch_wilson95": wilson95(len(mismatch), len(both)),
 # Common country-audit format (shared with Betaflexiviridae PRISMA):
 # denominator is paired records only; missingness is itemised.
 "country_audit": {
   "included_n": int(len(inc)),
   "sample_country_present_n": int((inc.sample_country != "").sum()),
   "submitter_country_present_n": int((inc.submitter_country != "").sum()),
   "paired_n": int(len(both)),
   "sample_country_only_n": int(((inc.sample_country != "") & (inc.submitter_country == "")).sum()),
   "submitter_country_only_n": int(((inc.sample_country == "") & (inc.submitter_country != "")).sum()),
   "neither_country_n": int(((inc.sample_country == "") & (inc.submitter_country == "")).sum()),
   "mismatch_n": int(len(mismatch)),
   "mismatch_pct_of_paired": round(100*len(mismatch)/len(both), 2) if len(both) else None,
   "mismatch_wilson95": wilson95(len(mismatch), len(both)),
   "reference_mention_sensitivity": "not performed (reference titles not retained at retrieval)",
 },
 "metadata_completeness_n": {
   "host": int((inc.host != "").sum()),
   "sample_country": int((inc.sample_country != "").sum()),
   "collection_date": int((inc.collection_date != "").sum()),
   "isolate": int((inc.isolate != "").sum()),
   "segment_qualifier": int((inc.segment != "").sum()),
   "submitter_country_parsed": int((inc.submitter_country != "").sum())},
 "korea_n": len(korea),
 "korea_organism": korea.organism.value_counts().head(15).to_dict(),
 "korea_segment": korea.segment_assigned.value_counts().to_dict(),
 "korea_cmv_n": int(korea.is_cmv.sum()),
 "korea_complete_like": int(korea.complete_like.sum()),
 "korea_host_genus_top10": vc(korea.host_genus, 10),
 "korea_collection_years": {str(k): int(v) for k, v in
    korea.collection_year.dropna().value_counts().sort_index().items()},
 "cmv_country_top15": vc(cmv.sample_country, 15),
 "cmv_host_genus_top15": vc(cmv.host_genus, 15),
 "cmv_korea_n": int((cmv.sample_country=="South Korea").sum()),
 "genus_complete_like": inc[inc.complete_like].genus.value_counts().to_dict(),
 "unassigned_by_genus": inc[inc.segment_assigned=="Unassigned"].genus.value_counts().to_dict(),
}

# ---------- v4 additions: batch-excluded mismatch, sensitivity, MSL ----------
_batch = both[(both.sample_country == "Tunisia") & (both.submitter_country == "France")]
summary["mismatch_batch_excluded"] = {
  "batch": "Tunisia sample -> France submitter",
  "batch_n": int(len(_batch)),
  "batch_pct_of_mismatch": round(100*len(_batch)/len(mismatch), 2),
  "batch_pct_of_paired": round(100*len(_batch)/len(both), 2),
  "mismatch_n_excl_batch": int(len(mismatch) - len(_batch)),
  "paired_n_excl_batch": int(len(both) - len(_batch)),
  "mismatch_pct_excl_batch": round(100*(len(mismatch)-len(_batch))/(len(both)-len(_batch)), 2),
  "mismatch_wilson95_excl_batch": wilson95(len(mismatch)-len(_batch), len(both)-len(_batch)),
}
def _complete_at(factor, caps=None, frame=None):
    frame = inc if frame is None else frame
    out = {}
    for seg, thr in THRESH.items():
        sub = frame[frame.segment_assigned == seg]
        ok = sub.length >= thr * factor
        if caps: ok = ok & (sub.length <= caps[seg])
        out[seg] = {"n": int(ok.sum()), "denom": int(len(sub)),
                    "pct": round(100*ok.mean(), 2) if len(sub) else None}
    out["total_n"] = int(sum(v["n"] for k, v in out.items()))
    out["total_pct_of_included"] = round(100*out["total_n"]/len(frame), 2)
    return out
summary["complete_like_sensitivity"] = {
  "thresholds_nt": THRESH,
  "minus_5pct": _complete_at(0.95),
  "primary": _complete_at(1.0),
  "plus_5pct": _complete_at(1.05),
  "upper_bound_caps_nt": {"RNA1": 3800, "RNA2": 3300, "RNA3": 2900},
  "with_upper_bound": _complete_at(1.0, caps={"RNA1": 3800, "RNA2": 3300, "RNA3": 2900}),
  "korea_minus_5pct_n": _complete_at(0.95, frame=korea)["total_n"],
  "korea_primary_n": _complete_at(1.0, frame=korea)["total_n"],
  "korea_plus_5pct_n": _complete_at(1.05, frame=korea)["total_n"],
}
_assigned = inc[inc.msl_species != ""]
summary["msl41"] = {
  "source": "ICTV Master Species List 2025 (MSL41.v1)",
  "species_total": 52,
  "species_by_genus": {g: len(v) for g, v in MSL_SPECIES.items()},
  "species_represented": int(_assigned.msl_species.nunique()),
  "represented_by_genus": {g: int(_assigned[_assigned.genus == g].msl_species.nunique())
                           for g in MSL_SPECIES},
  "records_assigned_n": int(len(_assigned)),
  "records_assigned_pct": round(100*len(_assigned)/len(inc), 2),
  "records_unassigned_n": int(len(inc) - len(_assigned)),
  "species_counts": _assigned.msl_species.value_counts().to_dict(),
  "missing_species": sorted(_all_msl - set(_assigned.msl_species)),
  "korea_species_represented": int(korea.loc[korea.msl_species != "", "msl_species"].nunique()),
  "korea_records_assigned_n": int((korea.msl_species != "").sum()),
}
summary["division_counts"] = df["division"].value_counts().to_dict()
summary["patent_division_pat_n"] = int((df["division"] == "PAT").sum())
summary["duplicate_accessions_n"] = int(dup.sum())

(BASE/"data_v4/summary_v4.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False, default=str))
print(json.dumps(summary, indent=1, ensure_ascii=False, default=str)[:6000])
