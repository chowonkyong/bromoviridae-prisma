#!/usr/bin/env python3
"""Main tables (CSV) + Supplementary Excel for Bromoviridae PRISMA."""
import json
import pandas as pd
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
S = json.loads((BASE/"data_v4/summary_v4.json").read_text())
inc = pd.read_csv(BASE/"data_v4/bromoviridae_included_20261225_v4.csv", dtype=str).fillna("")
exc = pd.read_csv(BASE/"data_v4/bromoviridae_excluded_20261225_v4.csv", dtype=str).fillna("")
inc["length"] = inc["length"].astype(int)
inc["complete_like"] = inc["complete_like"] == "True"
N = len(inc)
pct = lambda n, d=N: round(100*n/d, 2)

# Table 1: PRISMA flow + segment
t1 = pd.DataFrame([
 ["Retrieved (Bromoviridae[Organism], 2026-12-25)", S["retrieved"], 100.0],
 *[[f"Excluded: {k}", v, pct(v, S["retrieved"])] for k, v in S["exclusion_reasons"].items()],
 ["Included", S["included"], pct(S["included"], S["retrieved"])],
 *[[f"Segment: {k}", v, pct(v)] for k, v in S["segment"].items()],
 *[[f"Complete-like {k}", v, pct(v, S["segment"][k])] for k, v in S["complete_like_by_segment"].items()],
 ["Complete-like total (primary thresholds)", S["complete_like_sensitivity"]["primary"]["total_n"],
  S["complete_like_sensitivity"]["primary"]["total_pct_of_included"]],
 ["Complete-like total (thresholds -5%)", S["complete_like_sensitivity"]["minus_5pct"]["total_n"],
  S["complete_like_sensitivity"]["minus_5pct"]["total_pct_of_included"]],
 ["Complete-like total (thresholds +5%)", S["complete_like_sensitivity"]["plus_5pct"]["total_n"],
  S["complete_like_sensitivity"]["plus_5pct"]["total_pct_of_included"]],
 ["Complete-like total (with upper-bound caps)", S["complete_like_sensitivity"]["with_upper_bound"]["total_n"],
  S["complete_like_sensitivity"]["with_upper_bound"]["total_pct_of_included"]],
], columns=["Category", "n", "% (of retrieved / included / segment)"])

# Table 2: genus x segment + complete-like
rows = []
for g, n in S["genus"].items():
    sub = inc[inc.genus == g]
    rows.append([g, n, pct(n)] + [int((sub.segment_assigned == s).sum())
                for s in ["RNA1","RNA2","RNA3","Unassigned","Multiple/concatenated"]]
                + [int(sub.complete_like.sum()), pct(int(sub.complete_like.sum()), n)])
t2 = pd.DataFrame(rows, columns=["Genus (NCBI taxonomy)","n","%","RNA1","RNA2","RNA3",
                                 "Unassigned","Multiple/concatenated","Complete-like n","Complete-like %"])

# Table 3: top organism labels
t3 = pd.DataFrame([(k, v, pct(v)) for k, v in list(S["organism_top25"].items())[:20]],
                  columns=["Deposited organism label","n","% of included"])

# Table 4: metadata completeness + country audit (common format with
# Betaflexiviridae PRISMA Table 4) + batch-excluded mismatch + MSL + Korea indicators
mc = S["metadata_completeness_pct"]; mn = S["metadata_completeness_n"]
ca = S["country_audit"]
t4 = pd.DataFrame([
 ["Host present", mn["host"], mc["host"]],
 ["Sample country present", mn["sample_country"], mc["sample_country"]],
 ["Submitter country present (Direct Submission affiliation)",
  mn["submitter_country_parsed"], mc["submitter_country_parsed"]],
 ["Collection date present", mn["collection_date"], mc["collection_date"]],
 ["Isolate present", mn["isolate"], mc["isolate"]],
 ["Segment qualifier present", mn["segment_qualifier"], mc["segment_qualifier"]],
 ["Paired sample and submitter country (comparison denominator)",
  ca["paired_n"], pct(ca["paired_n"])],
 ["Excluded from comparison: sample country only",
  ca["sample_country_only_n"], pct(ca["sample_country_only_n"])],
 ["Excluded from comparison: submitter country only",
  ca["submitter_country_only_n"], pct(ca["submitter_country_only_n"])],
 ["Excluded from comparison: neither country",
  ca["neither_country_n"], pct(ca["neither_country_n"])],
 ["Country mismatch (primary)", ca["mismatch_n"],
  f"{ca['mismatch_pct_of_paired']:.2f}% of paired (95% CI "
  f"{ca['mismatch_wilson95'][0]:.2f}-{ca['mismatch_wilson95'][1]:.2f})"],
 ["Country mismatch (batch-excluded sensitivity)",
  S["mismatch_batch_excluded"]["mismatch_n_excl_batch"],
  f"{S['mismatch_batch_excluded']['mismatch_pct_excl_batch']:.2f}% of "
  f"{S['mismatch_batch_excluded']['paired_n_excl_batch']:,} paired excl. "
  f"Tunisia sample to France submitter batch (95% CI "
  f"{S['mismatch_batch_excluded']['mismatch_wilson95_excl_batch'][0]:.2f}-"
  f"{S['mismatch_batch_excluded']['mismatch_wilson95_excl_batch'][1]:.2f})"],
 ["ICTV MSL41 species represented (exact binomial match)",
  f"{S['msl41']['species_represented']}/{S['msl41']['species_total']}",
  f"{S['msl41']['records_assigned_n']:,} records assigned "
  f"({S['msl41']['records_assigned_pct']:.2f}% of included)"],
 ["Reference mention fallback sensitivity", "not performed",
  "reference titles not retained at retrieval"],
 ["South Korea records", S["korea_n"], pct(S["korea_n"])],
 ["CMV within South Korea", S["korea_cmv_n"],
  f"{pct(S['korea_cmv_n'], S['korea_n'])}% of South Korea records"],
 ["Complete-like within South Korea", S["korea_complete_like"],
  f"{pct(S['korea_complete_like'], S['korea_n'])}% of South Korea records"],
], columns=["Item", "Records", "% of included (unless stated)"])

for name, t in [("Table1_flow_segment", t1), ("Table2_genus_segment", t2),
                ("Table3_organism_labels", t3), ("Table4_metadata_korea", t4)]:
    t.to_csv(BASE/f"data_v4/{name}_v4.csv", index=False)
    print(name, t.shape)

# Supplementary Excel
keep = ["accession","version","organism","genus","is_cmv","definition","length",
        "segment","segment_assigned","segment_basis","complete_like","host","host_norm",
        "host_genus","sample_country","submitter_country","collection_date",
        "collection_year","submission_year","isolate","strain","taxonomy","division","msl_species"]
with pd.ExcelWriter(BASE/"Supplementary_Tables_v4.xlsx", engine="openpyxl") as xl:
    inc[keep].to_excel(xl, sheet_name="S1_included_records", index=False)
    exc[["accession","organism","genus","definition","length","division","exclusion_reason"]
        ].to_excel(xl, sheet_name="S2_excluded_records", index=False)
    inc[inc.sample_country == "South Korea"][keep].to_excel(
        xl, sheet_name="S3_south_korea", index=False)
    inc[inc.is_cmv == "True"][keep].to_excel(xl, sheet_name="S4_cmv", index=False)
    _sens = S["complete_like_sensitivity"]
    pd.DataFrame(
        [(seg, _sens["thresholds_nt"][seg],
          _sens["minus_5pct"][seg]["n"], _sens["minus_5pct"][seg]["pct"],
          _sens["primary"][seg]["n"], _sens["primary"][seg]["pct"],
          _sens["plus_5pct"][seg]["n"], _sens["plus_5pct"][seg]["pct"],
          _sens["upper_bound_caps_nt"][seg],
          _sens["with_upper_bound"][seg]["n"], _sens["with_upper_bound"][seg]["pct"])
         for seg in ["RNA1", "RNA2", "RNA3"]],
        columns=["Segment", "Primary threshold (nt)", "n at -5%", "% at -5%",
                 "n primary", "% primary", "n at +5%", "% at +5%",
                 "Upper-bound cap (nt)", "n with cap", "% with cap"]
    ).to_excel(xl, sheet_name="S5_complete_like_sens", index=False)
    pd.DataFrame(sorted(S["msl41"]["species_counts"].items(),
                        key=lambda kv: -kv[1]),
                 columns=["ICTV MSL41 species (exact binomial match)", "Records"]
    ).to_excel(xl, sheet_name="S6_msl41_species", index=False)
    for name, t in [("Table1", t1), ("Table2", t2), ("Table3", t3), ("Table4", t4)]:
        t.to_excel(xl, sheet_name=name, index=False)
    pd.DataFrame([("Retrieval date","2026-12-25"),("Query","Bromoviridae[Organism] (NCBI Nucleotide)"),
                  ("Retrieved",S["retrieved"]),("Included",S["included"]),
                  ("Segment rule",">4,000 nt = multiple/concatenated (checked first); then explicit qualifier/definition > gene-inferred (1a=RNA1; 2a/2b/RdRp=RNA2; MP/CP=RNA3); segments never summed"),
                  ("CMV definition","Deposited organism label set: cucumber mosaic cucumovirus (5,345) + Cucumovirus CMV (22) + Cucumber mosaic virus (2) + strain/isolate labels (10) = 5,379. Taxonomy-string element Cucumovirus CMV alone gives 5,355 and misses 24 label records whose taxonomy ends at genus Cucumovirus."),
                  ("Complete-like","Length proxy: RNA1 >=2,900 nt; RNA2 >=2,300 nt; RNA3 >=1,900 nt. Sensitivity: thresholds +/-5% and upper-bound caps RNA1 <=3,800, RNA2 <=3,300, RNA3 <=2,900 nt (sheet S5)."),
                  ("Exclusion order","Duplicate accession first (none present), then non-Bromoviridae taxonomy, patent, synthetic/vector, satellite RNA, standalone RNA4, length <200 nt. Patent: GenBank division PAT (re-parsed for the fixed accession list) OR patent word/number in definition OR patent number in journal field; division PAT = 288, identical to the pattern-based set."),
                  ("Country rule","Sample country from geo_loc_name before colon. Submitter country only from the Direct Submission address after Submitted (date) in the journal field; latest country name/alias in the address, case-insensitive, common alias list shared with the companion family audits. Mismatch denominator is paired records only; missingness itemised in Table4. Reference-mention sensitivity not performed: reference titles were not retained at retrieval."),
                  ("ICTV note","Genus from NCBI taxonomy; deposited organism labels reported as-is. MSL41 (52 species, 6 genera) representation by exact binomial match of taxonomy-string final element or organism label only (sheet S6); no sequence-based species verification.")],
                 columns=["Item","Detail"]).to_excel(xl, sheet_name="README", index=False)
print("Supplementary_Tables_v4.xlsx written")
