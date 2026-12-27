"""Fills the numbers of README.md from docs/evidence.json and results/."""

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def load(path):
    return json.loads((ROOT / path).read_text("utf8"))


e, x, s, o = load("docs/evidence.json"), load("results/external.json"), load("results/summary.json"), load("results/open.json")
sets, pooled = {k: v["kontras"] for k, v in x["dataset"].items()}, x["gabungan"]
main = [sets[k]["utama"] for k in ("GSE134347", "GSE65682", "GSE236713")]


def ci(r):
    low, high = r.get("lo", r.get("low")), r.get("hi", r.get("high"))
    return f"{r['auc']:.2f} (95% CI {low:.2f} to {high:.2f})"


rows = [("Eleven genes, `metascore`", "meta"), ("PLAC8 and PLA2G7", "rapid"), ("Four genes", "lab"), ("Eleven genes, white cells removed", "meta_sisa_sel")]
table = "| AUC | GSE134347<br>non-infectious ICU | GSE65682<br>non-infectious ICU | GSE236713<br>cardiac arrest | Pooled, 95% CI |\n|---|---|---|---|---|\n" + "\n".join(
    f"| {name} | " + " | ".join(f"{m[k]['auc']:.2f}" for m in main) + f" | {pooled[k]['auc']:.2f} ({pooled[k]['lo']:.2f} to {pooled[k]['hi']:.2f}) |" for name, k in rows
)
clear = sorted(v["spes"] for v in s["spesifisitas"].values())
values = {
    "shock": f"{e['shock']['auc']:.2f}", "pooled": f"{pooled['meta']['auc']:.2f}", "median": f"{e['random']['median']:.2f}", "adjusted": f"{pooled['meta_sisa_sel']['auc']:.2f}",
    "n1": o["GSE131411_T1"]["meta"]["n1"], "n0": o["GSE131411_T1"]["meta"]["n0"], "N1": sum(m["meta"]["n1"] for m in main), "N0": sum(m["meta"]["n0"] for m in main),
    "pooled_ci": ci(pooled["meta"]), "adjusted_ci": ci(pooled["meta_sisa_sel"]), "vaso_ci": ci(e["vasoplegia"]), "table": table, "spec": f"{clear[0]:.0%} to {clear[-1]:.0%}",
    "d1": f"{sets['GSE236713']['utama']['meta']['auc']:.2f}", "d5": f"{sets['GSE236713']['hari5']['meta']['auc']:.2f}",
}  # fmt: skip
text = (ROOT / "showcase" / "README.template.md").read_text("utf8")
(ROOT / "README.md").write_text(re.sub(r"\{(\w+)\}", lambda m: str(values[m[1]]), text), "utf8", newline="\n")
