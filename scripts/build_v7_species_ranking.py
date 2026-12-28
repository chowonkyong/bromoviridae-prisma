#!/usr/bin/env python3
"""v7 (2026-12-28): Table 3 and Figure 2B ranked by ICTV MSL41 binomial species.

Species assignment is NOT redone here. It reuses the existing msl_species
column from data_v4 (exact binomial match of taxonomy-string final element
OR deposited organism label; scripts_v4/02_filter_analyze_v4.py). Records
matching neither field stay unassigned and are never merged into a species.
References / EndNote fields in the v6 DOCX are not touched (v6 contains no
EN.CITE fields; reference paragraphs are verified unchanged by hash).
"""
import hashlib, json, re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from docx import Document
from docx.shared import Pt, Inches

BASE = Path(__file__).resolve().parent.parent
FIG = BASE / "figures_v7"; FIG.mkdir(exist_ok=True)
DATA = BASE / "data_v7"; DATA.mkdir(exist_ok=True)

inc = pd.read_csv(BASE / "data_v4/bromoviridae_included_20261225_v4.csv",
                  dtype=str, low_memory=False).fillna("")
S = json.loads((BASE / "data_v4/summary_v4.json").read_text())
n_inc = len(inc)
assigned = inc[inc.msl_species != ""]
n_asg = len(assigned); n_un = n_inc - n_asg
sc = assigned.msl_species.value_counts()
assert (n_inc, n_asg, n_un, len(sc)) == (11152, 10836, 316, 52), (n_inc, n_asg, n_un, len(sc))
assert sc.to_dict() == S["msl41"]["species_counts"], "species counts differ from summary_v4"
assert S["retrieved"] == 11531 and S["korea_n"] == 667 and S["mismatch_pct"] == 15.68

top20 = sc.head(20); top15 = sc.head(15)
other_n = int(sc.iloc[20:].sum())
rows = []
for rank, (sp, n) in enumerate(top20.items(), 1):
    rows.append([rank, sp, int(n), round(100*n/n_inc, 2), round(100*n/n_asg, 2)])
rows.append(["", "Other 32 MSL41 species", other_n,
             round(100*other_n/n_inc, 2), round(100*other_n/n_asg, 2)])
rows.append(["", "Unassigned at species level (not a species)", n_un,
             round(100*n_un/n_inc, 2), ""])
rows.append(["", "Total included", n_inc, 100.0, ""])
pd.DataFrame(rows, columns=["Rank", "ICTV binomial species (MSL41)", "n",
                            "% of included (n=11,152)",
                            "% of species-assigned (n=10,836)"]).to_csv(
    DATA / "Table3_ICTV_species_v7.csv", index=False)
# full 52-species ranking for audit
pd.DataFrame({"rank": range(1, 53), "msl41_species": sc.index, "n": sc.values,
              "pct_of_included": [round(100*v/n_inc, 2) for v in sc.values],
              "pct_of_assigned": [round(100*v/n_asg, 2) for v in sc.values]}).to_csv(
    DATA / "species_ranking_all52_v7.csv", index=False)
un = inc[inc.msl_species == ""].organism.value_counts()
un.rename_axis("deposited_organism_label").reset_index(name="n").to_csv(
    DATA / "species_unassigned_labels_v7.csv", index=False)
print("top20 sum", int(top20.sum()), "other32", other_n, "unassigned", n_un)
print(top20.to_string())

# ---------------- Figure 2 (panel A unchanged data, panel B species) ----------------
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 10, "figure.dpi": 200})
C = {"teal": "#0f766e", "amber": "#d97706", "blue": "#2563eb", "rose": "#be123c",
     "violet": "#7c3aed", "grey": "#6b7280", "green": "#65a30d"}
GENUS_C = {"Cucumovirus": C["teal"], "Ilarvirus": C["blue"], "Alfamovirus": C["amber"],
           "Bromovirus": C["violet"], "Anulavirus": C["rose"], "Oleavirus": C["green"],
           "Unclassified Bromoviridae": C["grey"]}

def panel(ax, label, title):
    ax.set_title(title, loc="left", fontweight="bold", pad=14)
    ax.text(-0.02, 1.06, label, transform=ax.transAxes, fontsize=13,
            fontweight="bold", va="bottom", ha="right")

def hbar(ax, labels, values, colors):
    y = list(range(len(labels)))
    ax.barh(y, values, color=colors, height=0.68)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8.5)
    ax.invert_yaxis(); ax.set_xlabel("Records")
    for i, v in enumerate(values):
        ax.text(v, i, f" {v:,}", va="center", fontsize=8.5)
    ax.set_xlim(0, max(values) * 1.18)

fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), gridspec_kw={"width_ratios": [1, 1.35]})
ax = axes[0]; panel(ax, "A", "Records by genus (NCBI taxonomy)")
g = S["genus"]; labels = list(g.keys())
hbar(ax, [f"${l}$" if l != "Unclassified Bromoviridae" else "Unclassified" for l in labels],
     list(g.values()), [GENUS_C[l] for l in labels])
ax = axes[1]; panel(ax, "B", "Top ICTV binomial species (MSL41)")
sp_labels = [f"${sp.split()[0]}$ {' '.join(sp.split()[1:])}" for sp in top15.index]
hbar(ax, sp_labels, [int(v) for v in top15.values],
     [GENUS_C[sp.split()[0]] for sp in top15.index])
ax.text(0.98, 0.05,
        "Species-assigned: 10,836/11,152 (97.2%)\n"
        "Unassigned: 316 (2.8%), not plotted\n"
        "CMV label-set cohort: 5,379 (Section 2.5)",
        transform=ax.transAxes, ha="right", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.4", fc="#ecfdf5", ec="none"))
fig.tight_layout()
fig.savefig(FIG / "Figure2_genus_species.png", dpi=300, bbox_inches="tight")
fig.savefig(FIG / "Figure2_genus_species.pdf", bbox_inches="tight")
plt.close(fig); print("figure done")

# ---------------- DOCX v6 -> v7 ----------------
doc = Document(BASE / "Bromoviridae_PRISMA_manuscript_v6.docx")
ref_before = [p.text for p in doc.paragraphs[84:117]]  # References heading + 32 refs
ref_hash = hashlib.sha256("\n".join(ref_before).encode()).hexdigest()

def set_para(p, markup):
    """Replace paragraph text; *italic* and **bold** markup, Times 12."""
    for r in list(p.runs):
        r._r.getparent().remove(r._r)
    for tok in re.split(r"(\*\*.+?\*\*|\*.+?\*)", markup):
        if not tok:
            continue
        r = p.add_run(tok.strip("*"))
        r.font.name = "Times New Roman"; r.font.size = Pt(12)
        if tok.startswith("**"):
            r.bold = True
        elif tok.startswith("*"):
            r.italic = True

def find(startswith):
    hits = [p for p in doc.paragraphs if p.text.startswith(startswith)]
    assert len(hits) == 1, (startswith, len(hits))
    return hits[0]

def replace_in(p, old, new_markup):
    assert old in p.text, old[:80]
    # rebuild with italics for genus/family names already italicised where simple:
    text = p.text.replace(old, new_markup)
    set_para(p, text)

# Abstract: species ranking + unassigned + CMV 5,377 vs cohort 5,379
p = doc.paragraphs[3]
assert p.text.startswith("Public sequence records")
t = p.text
t = t.replace(
    "All 52 species in the ICTV Master Species List (MSL41) were represented by exact binomial name matching, which assigned 10,836 records (97.2%).",
    "All 52 species in the ICTV Master Species List (MSL41) were represented by exact binomial name matching, which assigned 10,836 records (97.2%); 316 records (2.8%) matched no binomial name in either the taxonomy string or the organism label and remained unassigned at species level. Ranked by ICTV binomial species, *Cucumovirus* CMV was largest with 5,377 records (48.2% of included), followed by *Alfamovirus* AMV (1,243; 11.1%) and *Ilarvirus* PNRSV (1,014; 9.1%).")
t = t.replace(
    "Cucumovirus accounted for 5,702 records (51.1%) and cucumber mosaic virus (CMV), defined by the deposited organism label set (Section 2.5), alone for 5,379 (48.2%).",
    "*Cucumovirus* accounted for 5,702 records (51.1%). The cucumber mosaic virus (CMV) cohort defined by the deposited organism label set for segment, host, and country analyses (Section 2.5) numbered 5,379 (48.2%), two records more than the *Cucumovirus* CMV species count, because two records labelled Cucumber mosaic virus matched no binomial name and stayed unassigned at species level.")
t = t.replace("in silico", "*in silico*").replace("Bromoviridae records", "*Bromoviridae* records")
set_para(p, t)

# Introduction closing paragraph
p = find("Deposited organism labels were reported as deposited.")
set_para(p, "Species counts in Table 3 and Figure 2B are ranked by ICTV binomial species name (MSL41), not by deposited organism label, so records of one species deposited under several labels are counted together. Species assignment used exact binomial name matching only (Section 2.5). Deposited organism labels were retained to define the CMV cohort and to describe records that matched no binomial name. No sequence based species verification was performed, so a matched name is not proof that the sequence belongs to that species, and unassigned records were not merged into any species.")

# Methods 2.5
p = find("Genus was taken from the NCBI taxonomy string")
t = p.text.replace(
    "Figure 2B and Table 3 count single deposited organism labels, so the top label count of 5,345 is not the CMV cohort total.",
    "Figure 2B and Table 3 therefore rank records by assigned ICTV binomial species, not by single deposited organism label. On that basis *Cucumovirus* CMV holds 5,377 records, two fewer than the 5,379 record CMV cohort: the two records labelled Cucumber mosaic virus have taxonomy strings ending at the genus *Cucumovirus*, so they match no binomial name in either field and remain unassigned at species level. They were not merged into *Cucumovirus* CMV in the species ranking, and the 5,379 record label set cohort is retained for the CMV segment, host, and country analyses.")
t = t.replace("Records matching neither field were left unassigned at species level.",
              "Records matching neither field were left unassigned at species level, excluded from the species ranking, and kept in the included record denominator. No traditional name was mapped to a binomial species by judgement.")
t = t.replace("for example Alfamovirus AMV", "for example *Alfamovirus* AMV")
t = t.replace("under Ilarvirus PNRSV", "under *Ilarvirus* PNRSV")
set_para(p, t)

# Section 3.2 heading + body
set_para(find("3.2. Genera and Deposited Organism Labels"),
         "**3.2. Genera and ICTV Binomial Species**")
p = find("The included cohort carried 122 deposited organism labels")
set_para(p,
    "Exact binomial matching assigned 10,836 of the 11,152 included records (97.2%) to an MSL41 species and left 316 (2.8%) unassigned at species level (Figure 2B, Table 3). Ranked by ICTV binomial species, *Cucumovirus* CMV held 5,377 records (48.2% of included; 49.6% of species assigned), followed by *Alfamovirus* AMV (1,243; 11.1%), *Ilarvirus* PNRSV (1,014; 9.1%), *Ilarvirus* PDV (680; 6.1%), and *Ilarvirus* TSV (579; 5.2%). The top 20 species held 10,487 records, 94.0% of included and 96.8% of species assigned records. All 52 species were represented (52 of 52), in every genus: *Alfamovirus* 1 of 1, *Anulavirus* 3 of 3, *Bromovirus* 7 of 7, *Cucumovirus* 4 of 4, *Ilarvirus* 36 of 36, and *Oleavirus* 1 of 1. Representation is therefore complete at name level but extremely uneven: the five largest species hold 8,893 records, 82.1% of assigned records, while 25 species hold 15 records or fewer. "
    "The species ranking removes the split seen under deposited organism labels. The cohort carried 122 deposited organism labels, and one species could appear under several of them: *Cucumovirus* CMV was deposited under six assigned labels, led by cucumber mosaic cucumovirus (5,345), and *Ilarvirus* TSV under Tobacco streak virus (569), Sunflower necrosis virus (9), and *Ilarvirus* TSV (1). Smaller consolidations of the same kind give *Cucumovirus* TAV 114 records and *Ilarvirus* PrV1 37. These consolidations come only from the exact binomial match in the taxonomy string or organism label. The 316 unassigned records, led by Potato yellowing virus (106) and Cape gooseberry ilarvirus 1 (36), match no MSL41 binomial name in either field, so they appear in neither Figure 2B nor the species rows of Table 3 and were not merged into any species. They are not evidence of species outside MSL41. Traditional and unclassified labels can belong to a listed species without matching its binomial name in either field. The *Cucumovirus* CMV species count (5,377) and the CMV cohort defined by the organism label set (5,379) differ by the two unassigned Cucumber mosaic virus records (Section 2.5); CMV segment, host, and country results below use the 5,379 record cohort.")

# Figure 2 image (2nd inline image) + caption
img_para = [p for p in doc.paragraphs if p._p.xpath('.//a:blip')][1]
run = [r for r in img_para.runs if r._r.xpath('.//a:blip')][0]
for blip in run._r.xpath('.//a:blip'):
    rid = blip.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed')
    doc.part.related_parts[rid]._blob = (FIG / "Figure2_genus_species.png").read_bytes()
set_para(find("Figure 2. A. Included records by genus"),
         "**Figure 2.** A. Included records by genus from NCBI taxonomy. B. Top 15 ICTV binomial species (MSL41), ranked by records assigned by exact binomial name matching in the taxonomy string or organism label (Section 2.5); bar colour follows the genus colours of panel A. Species assigned records numbered 10,836 of 11,152 included (97.2%). The 316 records (2.8%) matching no binomial name are not plotted and were not merged into any species. *Cucumovirus* CMV holds 5,377 records on this basis; the CMV cohort defined by the deposited organism label set and used for segment, host, and country analyses is 5,379 records.")

# Table 3 caption + table body
set_para(find("Table 3. Top 20 deposited organism labels"),
         "**Table 3.** Top 20 ICTV binomial species (MSL41) among included records, ranked by records assigned by exact binomial name matching (Section 2.5). Percentages use the 11,152 included records and the 10,836 species assigned records as denominators. The remaining 32 species and the 316 records unassigned at species level are shown below the ranking so that the table sums to the included total; unassigned records were not merged into any species. *Cucumovirus* CMV (5,377) differs from the 5,379 record CMV cohort defined by the deposited organism label set by two unassigned Cucumber mosaic virus records.")
tbl = doc.tables[2]
while len(tbl.columns) < 5:
    tbl.add_column(Inches(1.2))
while len(tbl.rows) < len(rows) + 1:
    tbl.add_row()
header = ["Rank", "ICTV binomial species (MSL41)", "n",
          "% of included (n = 11,152)", "% of species assigned (n = 10,836)"]
def set_cell(cell, markup, bold=False, size=9):
    p = cell.paragraphs[0]
    p.paragraph_format.line_spacing = 1.0
    for r in list(p.runs):
        r._r.getparent().remove(r._r)
    for tok in re.split(r"(\*.+?\*)", markup):
        if not tok:
            continue
        r = p.add_run(tok.strip("*"))
        r.font.name = "Times New Roman"; r.font.size = Pt(size)
        r.bold = bold
        if tok.startswith("*"):
            r.italic = True
for ci, h in enumerate(header):
    set_cell(tbl.cell(0, ci), h, bold=True)
for ri, row in enumerate(rows, 1):
    rank, sp, n, pct_inc, pct_asg = row
    sp_markup = f"*{sp.split()[0]}* {' '.join(sp.split()[1:])}" if sp.split()[0] in GENUS_C else sp
    vals = [str(rank), sp_markup, f"{n:,}",
            f"{pct_inc:.2f}" if pct_inc != "" else "",
            f"{pct_asg:.2f}" if pct_asg != "" else ""]
    bold = sp in ("Total included",)
    for ci, v in enumerate(vals):
        set_cell(tbl.cell(ri, ci), v, bold=bold)

# keep the 5-column Table 3 inside the text width (6.5 in)
tbl.autofit = False
widths = [Inches(0.6), Inches(2.4), Inches(0.9), Inches(1.3), Inches(1.3)]
for row in tbl.rows:
    for ci, w in enumerate(widths):
        row.cells[ci].width = w
for ci, w in enumerate(widths):
    tbl.columns[ci].width = w

# Introduction research question + supplementary file name
p = find("Public records for this family are reused at scale.")
if "deposited organism labels" in p.text:
    t = p.text.replace("How are records distributed across genera, deposited organism labels, and segments?",
                       "How are records distributed across genera, ICTV binomial species, and segments?")
    set_para(p, t)
p = find("Supplementary Tables S1 to S6")
t = p.text.replace("Supplementary_Tables_v4.xlsx", "Supplementary_Tables_v5.xlsx")
t = t.replace("S6 lists record counts for the 52 MSL41 species.",
              "S6 lists record counts for the 52 MSL41 species, ranked as in Table 3 and Figure 2B; Table 3 in the workbook is the ICTV binomial species ranking, with the 316 species unassigned records shown separately.")
set_para(p, t)

out = BASE / "Bromoviridae_PRISMA_manuscript_v7.docx"
doc.save(out)
# verify references untouched
doc2 = Document(out)
ref_after = [p.text for p in doc2.paragraphs[84:117]]
assert hashlib.sha256("\n".join(ref_after).encode()).hexdigest() == ref_hash
print("saved", out, "references unchanged, hash", ref_hash[:12])

# Supplementary workbook v5: only Table3 sheet + README ICTV note change
import openpyxl
from copy import copy
wb = openpyxl.load_workbook(BASE / "Supplementary_Tables_v4.xlsx")
ws = wb["Table3"]
ws.delete_rows(1, ws.max_row)
if ws.max_column > 5:
    ws.delete_cols(6, ws.max_column - 5)
for ci, h in enumerate(header, 1):
    c = ws.cell(row=1, column=ci, value=h)
    c.font = openpyxl.styles.Font(bold=True)
for ri, row in enumerate(rows, 2):
    for ci, v in enumerate(row, 1):
        ws.cell(row=ri, column=ci, value=(v if v != "" else None))
for col, w in zip("ABCDE", [8, 46, 12, 24, 30]):
    ws.column_dimensions[col].width = w
ws.freeze_panes = "A2"
readme = wb["README"]
for r in readme.iter_rows(min_row=2):
    if r[0].value == "ICTV note":
        r[1].value = ("Genus from NCBI taxonomy. Table 3 and Figure 2B rank records by ICTV "
                      "binomial species (MSL41, 52 species, 6 genera), assigned by exact binomial "
                      "match of taxonomy-string final element or organism label only (sheet S6); "
                      "10,836 assigned, 316 unassigned at species level and not merged into any "
                      "species. Cucumovirus CMV = 5,377 by binomial matching; the CMV cohort by "
                      "deposited organism label set = 5,379 (difference: 2 unassigned Cucumber "
                      "mosaic virus records). No sequence-based species verification.")
wb.save(BASE / "Supplementary_Tables_v5.xlsx")
print("saved Supplementary_Tables_v5.xlsx")
