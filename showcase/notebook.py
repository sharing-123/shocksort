"""Writes shocksort.ipynb and runs it, so the saved outputs always come from the code above them."""

import sys
from pathlib import Path

import nbformat as nf
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parent.parent
REPO = "https://github.com/sharing-123/shocksort"
SITE = "https://sharing-123.github.io/shocksort/"
RAW = "https://raw.githubusercontent.com/sharing-123/shocksort/main/assets/"
cells = []
md = lambda s: cells.append(nf.v4.new_markdown_cell(s.strip()))
code = lambda s: cells.append(nf.v4.new_code_cell(s.strip()))
clip = lambda name, alt: f'<p align="center"><img src="{RAW}{name}.webp" width="100%" alt="{alt}"></p>'

md(f"""{clip("banner", "shocksort in platinum letters under two glass vessels")}

<p align="center"><a href="{SITE}">Live 3D page</a> &nbsp;·&nbsp; <a href="{REPO}">Repository</a> &nbsp;·&nbsp; <a href="https://osf.io/ywhc2">Registration</a></p>

# Is it infection, or is it the heart?

Septic and cardiogenic shock can look alike when a patient arrives. This notebook takes a blood signature of sepsis published in 2015, applies it without any training, and asks how well it separates sepsis from illness that is not an infection.

Choose Runtime and then Run all. It takes about a minute and downloads no expression data. For research, not diagnosis.""")
md("## The live page\n\nScroll inside the frame to zoom from two blood vessels down to the results.")
code(f'from IPython.display import IFrame\n\nIFrame("{SITE}", width="100%", height=640)')
md("## 1. Fetch the code and the results")
code(f"""import json
import os
import sys

if not os.path.exists("results/external.json"):
    !git clone -q --depth 1 {REPO}
    %cd -q shocksort
sys.path.insert(0, "src")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import shocksort

locked = json.load(open("results/external.json"))
opened = json.load(open("results/open.json"))
pooled = locked["gabungan"]
print("shocksort", shocksort.__version__)""")
md(f"""## 2. The signature

{clip("rna", "A strand of RNA with eleven large beads named after genes")}

Six genes rise in sepsis and five fall. The score is the geometric mean of the first group minus that of the second, on log2 values. Nothing is fitted.""")
code("""for name, s in shocksort.SIGNATURES.items():
    print(f"{name:13s} up {', '.join(s.up)}\\n{'':13s} down {', '.join(s.down)}\\n{'':13s} doi {s.doi}\\n")""")
md("## 3. Score a matrix\n\nThe example file is synthetic. Replace it with your own table of log2 values, with gene symbols in the first column.")
code("""expr = pd.read_csv("examples/synthetic.csv", index_col=0)
print(shocksort.check(expr))
shocksort.score(expr).round(2)""")
md("Remove a few genes and the tool refuses, which is kinder than a number that means nothing.")
code("""try:
    shocksort.score(expr.drop(index=["BATF", "GNA15", "TGFBI"]))
except shocksort.LowCoverage as error:
    print(error)""")
md(f"""## 4. Thirty-two patients in shock

{clip("sorting", "Thirty-two beads sorted into two glass columns")}

This cohort (GSE131411) had been seen before the protocol was written. It shows where the question began and proves little.""")
code("""INK, PANEL, TEXT, MUTED, GRAPE, ICE, ROSE = "#0d0716", "#150c24", "#eceaf3", "#a9a2bd", "#c391ff", "#8fd6ff", "#ff8096"
plt.rcParams.update({
    "figure.facecolor": INK, "axes.facecolor": PANEL, "savefig.facecolor": INK, "axes.edgecolor": "#3a2b55", "text.color": TEXT,
    "axes.labelcolor": TEXT, "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 11, "axes.spines.top": False,
    "axes.spines.right": False, "figure.dpi": 110,
})


def swarm(ax, groups, seed=0):
    rng = np.random.default_rng(seed)
    for i, (label, values, color) in enumerate(groups):
        ax.scatter(i + rng.uniform(-0.22, 0.22, len(values)), values, s=26 if len(values) < 100 else 9, color=color, alpha=0.75, linewidth=0)
        ax.hlines(np.median(values), i - 0.3, i + 0.3, color=TEXT, linewidth=2)
    ax.set_xticks(range(len(groups)), [f"{g[0]}\\nn = {len(g[1])}" for g in groups])


shock = pd.DataFrame(json.load(open("results/open_scores.json"))["shock"], columns=["septic", "score"])
print(shocksort.auc(shock.score, shock.septic == 1))
fig, ax = plt.subplots(figsize=(6, 4.2))
swarm(ax, [("septic", shock.score[shock.septic == 1], GRAPE), ("cardiogenic", shock.score[shock.septic == 0], ICE)])
ax.set_ylabel("eleven-gene score")
plt.show()""")
md(f"""## 5. The locked cohorts

{clip("test", "Four glass tubes with confidence intervals above a red plate")}

These were scored after the [registration](https://osf.io/ywhc2). The AUC is recomputed here from the score of every patient.""")
code("""names = {"GSE134347": "non-infectious ICU", "GSE65682": "non-infectious ICU", "GSE236713": "cardiac arrest"}
fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
rows = {}
for ax, (accession, other) in zip(axes, names.items()):
    t = pd.read_csv(f"results/scores_{accession}.csv")
    rows[accession] = shocksort.auc(t.z, t.y == 1)
    swarm(ax, [("sepsis", t.z[t.y == 1], GRAPE), (other, t.z[t.y == 0], ICE)])
    ax.set_title(f"{accession}, AUC {rows[accession]['auc']:.2f}", loc="left")
axes[0].set_ylabel("score, standardised")
plt.tight_layout()
plt.show()
m = pooled["meta"]
print(f"pooled AUC {m['auc']:.3f}, 95% CI {m['lo']:.3f} to {m['hi']:.3f}")
print("registered threshold (0.80 with a lower limit of 0.70) met:", m["auc"] >= 0.80 and m["lo"] >= 0.70)
pd.DataFrame(rows).T.round(3)""")
md("Well above chance, and just short of what we had asked for. What that means at the bedside is easier to see as a count.")
code("""for accession, other in names.items():
    t = pd.read_csv(f"results/scores_{accession}.csv")
    sepsis, rest = np.sort(t.z[t.y == 1]), t.z[t.y == 0]
    cut = sepsis[int(0.1 * len(sepsis))]
    print(f"{accession}  catches {np.mean(sepsis >= cut):.0%} of sepsis and clears {np.sum(rest < cut)} of {len(rest)} others ({np.mean(rest < cut):.0%})")""")
md(f"""## 6. Would any eleven genes do?

{clip("random", "A histogram of ice blue columns with a grape blade to its right")}

Severe illness moves thousands of genes. We drew 5,000 sets with the same expression and variance and learned their directions in another cohort.""")
code("""r = pooled["acak_gabungan"]
edges = np.linspace(0, 1, 41)
fig, ax = plt.subplots(figsize=(9, 3.8))
ax.bar(edges[:-1], r["hist"], width=0.024, align="edge", color=ICE, alpha=0.7)
ax.axvline(r["rerata_auc_meta"], color=GRAPE, linewidth=3)
ax.axvline(0.5, color=ROSE, linewidth=1)
ax.set(xlim=(0.38, 0.86), xlabel="mean AUC over the three cohorts", ylabel="random sets")
ax.set_title(f"median of random sets {r['median_acak']:.2f}, published score {r['rerata_auc_meta']:.2f}", loc="left")
plt.show()
print("P =", round(r["p"], 5))""")
md(f"""## 7. Is it only counting white cells?

{clip("cells", "Beads that sink as small particles drift away")}""")
code("""before_after = {a: locked["dataset"][a]["kontras"]["utama"] for a in names} | {"GSE131411 (open)": opened["GSE131411_T1"]}
table = pd.DataFrame({k: {"published": v["meta"]["auc"], "white cells removed": v["meta_sisa_sel"]["auc"]} for k, v in before_after.items()}).T
table.loc["pooled, locked"] = [pooled["meta"]["auc"], pooled["meta_sisa_sel"]["auc"]]
table.round(2)""")
md("Partly. The cell signals were estimated from genes and not counted, so this is an approximation in both directions.")
md("## 8. The signal fades with time")
code("""days = locked["dataset"]["GSE236713"]["kontras"]
fig, ax = plt.subplots(figsize=(7, 3.8))
for key, label, color in (("meta", "eleven genes", GRAPE), ("rapid", "PLAC8 and PLA2G7", ICE)):
    v = [days[d][key] for d in ("utama", "hari2", "hari5")]
    ax.errorbar(range(3), [a["auc"] for a in v], [[a["auc"] - a["lo"] for a in v], [a["hi"] - a["auc"] for a in v]], color=color, marker="o", capsize=3, label=label)
ax.axhline(0.5, color=ROSE, linewidth=1)
ax.set_xticks(range(3), ["day 1", "day 2", "day 5"])
ax.set(ylabel="AUC, sepsis against cardiac arrest", ylim=(0.4, 1))
ax.legend(frameon=False)
plt.show()""")
md(f"""## 9. Where it blurs

{clip("boundary", "Three glass columns of beads whose heights overlap")}

Some patients lose vascular tone after heart surgery without a proven infection. These scores were measured in purified neutrophils and not in whole blood.""")
code("""for key, label in (("GSE302306_vasoplegia24", "vasoplegia"), ("GSE302306_bedah_kontrol24", "surgery without vasoplegia")):
    v = opened[key]["meta"]
    print(f"septic shock against {label}, {v['n1']} and {v['n0']} patients, AUC {v['auc']:.2f} ({v['lo']:.2f} to {v['hi']:.2f})")""")
md(f"""## 10. What to keep in mind

Only 11 patients had cardiogenic shock. Cardiac arrest is a different illness. The locked cohorts enrolled sepsis of any severity, and two of them come from the same Dutch programme. A 2017 benchmark had already scored part of GSE65682, which we noticed after our analysis.

To rebuild the locked results from the original files, run `python study/reproduce.py` in the [repository]({REPO}).""")

for i, cell in enumerate(cells):
    cell["id"] = f"cell-{i:02d}"
nb = nf.v4.new_notebook(cells=cells, metadata={"colab": {"provenance": [], "toc_visible": True}, "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"}, "language_info": {"name": "python"}})  # fmt: skip
NotebookClient(nb, timeout=120, record_timing=False, resources={"metadata": {"path": str(ROOT)}}).execute()
nb.metadata["language_info"] = {"name": "python"}
nf.validate(nb)
out = nf.writes(nb) + "\n"
if str(ROOT).lower().replace("\\", "/") in out.lower().replace("\\\\", "/") or "c:\\\\users" in out.lower():
    sys.exit("an output contains a local path")
(ROOT / "shocksort.ipynb").write_text(out, encoding="utf-8", newline="\n")
for c in cells:
    for o in c.get("outputs", []):
        print(">>", "".join(o.get("text", "") or o.get("data", {}).get("text/plain", "")).strip()[:500])
