#!/usr/bin/env python3
"""Six figures for Bromoviridae PRISMA (data retrieved 2026-12-25)."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

BASE = Path(__file__).resolve().parent.parent
FIG = BASE / "figures_v4"; FIG.mkdir(exist_ok=True)
S = json.loads((BASE/"data_v4/summary_v4.json").read_text())
inc = pd.read_csv(BASE/"data_v4/bromoviridae_included_20261225_v4.csv", dtype=str).fillna("")
inc["length"] = inc["length"].astype(int)
inc["complete_like"] = inc["complete_like"] == "True"

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 10, "figure.dpi": 200})
C = {"teal":"#0f766e","amber":"#d97706","blue":"#2563eb","rose":"#be123c",
     "violet":"#7c3aed","grey":"#6b7280","green":"#65a30d","cyan":"#0891b2"}
GENUS_C = {"Cucumovirus":C["teal"],"Ilarvirus":C["blue"],"Alfamovirus":C["amber"],
           "Bromovirus":C["violet"],"Anulavirus":C["rose"],"Oleavirus":C["green"],
           "Unclassified Bromoviridae":C["grey"]}
SEG_C = {"RNA1":C["blue"],"RNA2":C["teal"],"RNA3":C["amber"],
         "Unassigned":C["grey"],"Multiple/concatenated":C["rose"]}

def panel(ax, label, title):
    ax.set_title(title, loc="left", fontweight="bold", pad=14)
    ax.text(-0.02, 1.06, label, transform=ax.transAxes, fontsize=13,
            fontweight="bold", va="bottom", ha="right")
def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIG/f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG/f"{name}.pdf", bbox_inches="tight")
    plt.close(fig); print(name)
def hbar(ax, labels, values, colors, xlabel="Records"):
    y = range(len(labels))
    ax.barh(list(y), values, color=colors, height=0.68)
    ax.set_yticks(list(y)); ax.set_yticklabels(labels, fontsize=8.5)
    ax.invert_yaxis(); ax.set_xlabel(xlabel)
    for i, v in enumerate(values):
        ax.text(v, i, f" {v:,}", va="center", fontsize=8.5)
    ax.set_xlim(0, max(values)*1.18)

# ---------------- Figure 1: flow + segment ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios":[1.05,1]})
ax = axes[0]; ax.axis("off"); panel(ax, "A", "PRISMA record flow")
steps = [(f"Retrieved: Bromoviridae[Organism]\nn = {S['retrieved']:,}", C["blue"]),
         ("Excluded n = {:,}\n".format(S["excluded"]) +
          "\n".join(f"  {k}: {v:,}" for k, v in S["exclusion_reasons"].items()), C["rose"]),
         (f"Included records\nn = {S['included']:,}", C["teal"])]
ys = [0.88, 0.52, 0.13]
for (text, col), y in zip(steps, ys):
    h = 0.30 if y == 0.52 else 0.20
    ax.add_patch(FancyBboxPatch((0.08, y-h/2), 0.84, h,
                 boxstyle="round,pad=0.02", fc="white", ec=col, lw=1.6))
    ax.text(0.5, y, text, ha="center", va="center", fontsize=8.6)
for y1, y2 in [(0.78, 0.68), (0.37, 0.24)]:
    ax.annotate("", xy=(0.5, y2), xytext=(0.5, y1),
                arrowprops=dict(arrowstyle="->", lw=1.4))
ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.text(0.5, -0.02, "Retrieval date: 25 December 2026 (NCBI Nucleotide)",
        ha="center", fontsize=8, color=C["grey"])

ax = axes[1]; panel(ax, "B", "Segment assignment (never summed)")
order = ["RNA3","RNA2","RNA1","Unassigned","Multiple/concatenated"]
vals = [S["segment"][k] for k in order]
hbar(ax, order, vals, [SEG_C[k] for k in order])
ax.text(0.98, 0.04, "Explicit qualifier/definition: {:,}\nGene-inferred: {:,}\nUnassigned: {:,}\nMultiple/concatenated (>4,000 nt): {:,}".format(
    S["segment_basis"]["explicit (segment qualifier)"]+S["segment_basis"]["explicit (definition)"],
    sum(v for k, v in S["segment_basis"].items() if k.startswith("gene")),
    S["segment"]["Unassigned"], S["segment"]["Multiple/concatenated"]), transform=ax.transAxes, ha="right", fontsize=8.5,
    bbox=dict(boxstyle="round,pad=0.4", fc="#f3f4f6", ec="none"))
save(fig, "Figure1_flow_segment")

# ---------------- Figure 2: genus / organism ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), gridspec_kw={"width_ratios":[1,1.35]})
ax = axes[0]; panel(ax, "A", "Records by genus (NCBI taxonomy)")
g = S["genus"]; labels = list(g.keys())
hbar(ax, [f"${l}$" if l != "Unclassified Bromoviridae" else "Unclassified" for l in labels],
     list(g.values()), [GENUS_C[l] for l in labels])
ax = axes[1]; panel(ax, "B", "Top deposited organism labels")
top = list(S["organism_top25"].items())[:15]
cols = [C["teal"] if "cucumber mosaic" in k.lower() or k == "Cucumovirus CMV" else C["grey"]
        for k, _ in top]
hbar(ax, [k for k, _ in top], [v for _, v in top], cols)
ax.text(0.98, 0.05, f"CMV cohort (organism label set): {S['cmv_n']:,} "
        f"({S['cmv_pct_included']:.1f}% of included)\nTop bar is one label only: 5,345\n122 deposited organism labels in total",
        transform=ax.transAxes, ha="right", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.4", fc="#ecfdf5", ec="none"))
save(fig, "Figure2_genus_organism")

# ---------------- Figure 3: completeness + years + complete-like ----------------
fig, axes = plt.subplots(1, 3, figsize=(13, 4.4))
ax = axes[0]; panel(ax, "A", "Metadata completeness")
mc = S["metadata_completeness_pct"]
names = {"sample_country":"Sample country","isolate":"Isolate","host":"Host",
         "submitter_country_parsed":"Submitter country\n(affiliation)","collection_date":"Collection date",
         "segment_qualifier":"Segment qualifier"}
items = sorted(((names[k], v) for k, v in mc.items() if k in names), key=lambda x: -x[1])
hbar(ax, [k for k, _ in items], [v for _, v in items], [C["blue"]]*len(items), xlabel="% of included")
ax.set_xlim(0, 112)
for i, (_, v) in enumerate(items):
    ax.text(v, i, f" {v:.1f}%", va="center", fontsize=8.5)
# remove duplicate numeric labels added by hbar (they show raw %) - redraw clean:
ax.clear(); panel(ax, "A", "Metadata completeness")
ax.barh(range(len(items)), [v for _, v in items], color=C["blue"], height=0.68)
ax.set_yticks(range(len(items))); ax.set_yticklabels([k for k, _ in items], fontsize=8.5)
ax.invert_yaxis(); ax.set_xlabel("% of included records"); ax.set_xlim(0, 112)
for i, (_, v) in enumerate(items):
    ax.text(v+1, i, f"{v:.1f}%", va="center", fontsize=8.5)

ax = axes[1]; panel(ax, "B", "Collection vs submission year")
cy = {int(k): v for k, v in S["collection_year_counts"].items() if int(k) >= 1990}
sy = {int(k): v for k, v in S["submission_year_counts"].items() if int(k) >= 1990}
ax.bar([y-0.2 for y in sy], list(sy.values()), width=0.4, color=C["grey"], label="Submission (create date)")
ax.bar([y+0.2 for y in cy], list(cy.values()), width=0.4, color=C["teal"], label="Collection")
ax.set_xlabel("Year"); ax.set_ylabel("Records"); ax.legend(fontsize=8, frameon=False)

ax = axes[2]; panel(ax, "C", "Complete-like rate by segment")
segs = ["RNA1","RNA2","RNA3"]
tot = [S["segment"][s] for s in segs]; cl = [S["complete_like_by_segment"][s] for s in segs]
ax.bar(segs, tot, color="#e5e7eb", label="All assigned")
ax.bar(segs, cl, color=[SEG_C[s] for s in segs], label="Complete-like (length)")
for i, (t, c) in enumerate(zip(tot, cl)):
    ax.text(i, t, f" {c:,}/{t:,}\n {100*c/t:.1f}%", ha="center", va="bottom", fontsize=8.5)
ax.set_ylabel("Records"); ax.set_ylim(0, max(tot)*1.22); ax.legend(fontsize=8, frameon=False)
save(fig, "Figure3_completeness_years")

# ---------------- Figure 4: hosts ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), gridspec_kw={"width_ratios":[1.1,1]})
ax = axes[0]; panel(ax, "A", "Top host genera (normalised)")
h = list(S["host_genus_top20"].items())[:15]
hbar(ax, [f"${k}$" for k, _ in h], [v for _, v in h], [C["green"]]*len(h))
ax = axes[1]; panel(ax, "B", "CMV vs other Bromoviridae hosts")
cmv = inc[inc.is_cmv == "True"]; rest = inc[inc.is_cmv != "True"]
top_hosts = [k for k, _ in list(S["host_genus_top20"].items())[:10]]
import numpy as np
y = np.arange(len(top_hosts))
a = [(cmv.host_genus == t).sum() for t in top_hosts]
b = [(rest.host_genus == t).sum() for t in top_hosts]
ax.barh(y-0.2, a, height=0.4, color=C["teal"], label="CMV")
ax.barh(y+0.2, b, height=0.4, color=C["grey"], label="Other Bromoviridae")
ax.set_yticks(y); ax.set_yticklabels([f"${t}$" for t in top_hosts], fontsize=8.5)
ax.invert_yaxis(); ax.set_xlabel("Records"); ax.legend(fontsize=8.5, frameon=False)
save(fig, "Figure4_hosts")

# ---------------- Figure 5: country + mismatch ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), gridspec_kw={"width_ratios":[1.1,1]})
ax = axes[0]; panel(ax, "A", "Top sample countries")
ct = list(S["sample_country_top20"].items())[:15]
cols = [C["rose"] if k == "South Korea" else C["blue"] for k, _ in ct]
hbar(ax, [k for k, _ in ct], [v for _, v in ct], cols)
ax = axes[1]; panel(ax, "B", "Sample vs submitter country mismatch")
pairs = list(S["mismatch_top_pairs"].items())[:10]
hbar(ax, [k.replace(" -> ", " → ") for k, _ in pairs], [v for _, v in pairs],
     [C["amber"]]*len(pairs), xlabel="Mismatched records")
_be = S["mismatch_batch_excluded"]
ax.text(0.98, 0.05, f"Mismatch: {S['mismatch_n']:,}/{S['mismatch_denom']:,} "
        f"({S['mismatch_pct']:.2f}%)\nExcl. Tunisia→France batch: "
        f"{_be['mismatch_n_excl_batch']:,}/{_be['paired_n_excl_batch']:,} "
        f"({_be['mismatch_pct_excl_batch']:.2f}%)",
        transform=ax.transAxes, ha="right", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.4", fc="#fffbeb", ec="none"))
save(fig, "Figure5_country_mismatch")

# ---------------- Figure 6: CMV + Korea ----------------
fig, axes = plt.subplots(1, 3, figsize=(13, 4.8))
ax = axes[0]; panel(ax, "A", "CMV segments and complete-like")
segs = ["RNA1","RNA2","RNA3"]
tot = [S["cmv_segment"][s] for s in segs]; cl = [S["cmv_complete_like"][s] for s in segs]
ax.bar(segs, tot, color="#e5e7eb", label="All CMV")
ax.bar(segs, cl, color=[SEG_C[s] for s in segs], label="Complete-like")
for i, (t, c) in enumerate(zip(tot, cl)):
    ax.text(i, t, f" {c:,}/{t:,}", ha="center", va="bottom", fontsize=8.5)
ax.set_ylabel("Records"); ax.set_ylim(0, max(tot)*1.2); ax.legend(fontsize=8, frameon=False)
ax.set_title(f"CMV segments (n = {S['cmv_n']:,})", loc="left", fontweight="bold", pad=14)

ax = axes[1]; panel(ax, "B", f"South Korea cohort (n = {S['korea_n']:,})")
ko = list(S["korea_organism"].items())[:10]
hbar(ax, [k for k, _ in ko], [v for _, v in ko],
     [C["rose"] if "cucumber" in k.lower() or "CMV" in k else C["grey"] for k, _ in ko])
ax.text(0.98, 0.05, "CMV cohort: 536/667\n= 527 + 6 + 3 strain Mf\n(strain Mf not in top 10)",
        transform=ax.transAxes, ha="right", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.4", fc="#fff1f2", ec="none"))

ax = axes[2]; panel(ax, "C", "South Korea: segment and host genus")
ks = S["korea_segment"]
order = ["RNA3","RNA2","RNA1","Unassigned","Multiple/concatenated"]
vals = [ks.get(k, 0) for k in order]
ax.barh(range(len(order)), vals, color=[SEG_C[k] for k in order], height=0.62)
ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=8.5)
ax.invert_yaxis(); ax.set_xlabel("Records")
for i, v in enumerate(vals):
    ax.text(v, i, f" {v:,}", va="center", fontsize=8.5)
ax.set_xlim(0, max(vals)*1.25)
kh = ", ".join(f"{k} {v}" for k, v in list(S["korea_host_genus_top10"].items())[:5])
ax.text(0.0, -0.22, f"Top host genera: {kh}\nComplete-like: {S['korea_complete_like']:,}/{S['korea_n']:,}",
        transform=ax.transAxes, fontsize=8.5, color=C["grey"])
save(fig, "Figure6_cmv_korea")
print("done")
