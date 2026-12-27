"""Collects every number that the page shows from results/ into docs/evidence.json.

python showcase/evidence.py
"""

import json
import sys
from pathlib import Path

from shocksort import SIGNATURES

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
MAIN = [("GSE134347", "MARS series 1"), ("GSE65682", "MARS series 2"), ("GSE236713", "cardiac arrest")]


def read(name):
    return json.loads((RESULTS / f"{name}.json").read_text("utf8"))


def interval(r):
    return {"auc": round(r["auc"], 4), "low": round(r["lo"], 4), "high": round(r["hi"], 4)}


def collect(external):
    opened, scores = read("open"), read("open_scores")
    pooled, sets = external["gabungan"], {k: v["kontras"]["utama"] for k, v in external["dataset"].items()}
    up, down = SIGNATURES["metascore"].up, SIGNATURES["metascore"].down
    bins = external["gabungan"]["acak_gabungan"]["hist"]
    first, last = next(i for i, v in enumerate(bins) if v), max(i for i, v in enumerate(bins) if v)
    last = max(last, int(pooled["acak_gabungan"]["rerata_auc_meta"] * 40))  # room for the published score
    adjusted = [(label, sets[k]) for k, label in MAIN] + [("septic vs cardiogenic", opened["GSE131411_T1"])]
    return {
        "genes": [{"name": g, "up": g in up} for g in (*up, *down)],
        "shock": {"scores": scores["shock"], **interval(opened["GSE131411_T1"]["meta"])},
        "later": [interval(opened[f"GSE131411_T{i}"]["meta"]) for i in (1, 2, 3)],
        "external": [{"label": label, **interval(sets[k]["meta"]), "pooled": False} for k, label in MAIN]
        + [{"label": "pooled", **interval(pooled["meta"]), "pooled": True}],
        "cleared": [round(v["spes"], 4) for v in read("summary")["spesifisitas"].values()],
        "two_genes": interval(pooled["rapid"]),
        "random": {
            "counts": bins[first : last + 1],
            "low": first / 40,
            "high": (last + 1) / 40,
            "observed": round(pooled["acak_gabungan"]["rerata_auc_meta"], 4),
            "median": round(pooled["acak_gabungan"]["median_acak"], 4),
            "p": pooled["acak_gabungan"]["p"],
        },
        "adjusted": [
            {"label": label, "before": round(r["meta"]["auc"], 4), "after": round(r["meta_sisa_sel"]["auc"], 4)}
            for label, r in adjusted
        ],
        "adjusted_pooled": interval(pooled["meta_sisa_sel"]),
        "vasoplegia": interval(opened["GSE302306_vasoplegia24"]["meta"]),
        "boundary": [
            {"label": "septic shock", "scores": [v for y, v in scores["vasoplegia24"] if y]},
            {"label": "vasoplegia", "scores": [v for y, v in scores["vasoplegia24"] if not y]},
            {"label": "after surgery", "scores": [v for y, v in scores["bedah_kontrol24"] if not y]},
        ],
    }


def placeholder():
    """Invented numbers, used only to look at the scenes before the locked data are opened."""
    r = {"auc": 0.7, "lo": 0.55, "hi": 0.82}
    hist = [0] * 10 + [int(560 * 2.718 ** (-(((i - 10) / 5) ** 2))) for i in range(22)] + [0] * 8
    one = {"meta": r, "meta_sisa_sel": {**r, "auc": 0.6}}
    pooled = {"meta": r, "rapid": r, "meta_sisa_sel": r}
    pooled["acak_gabungan"] = {"rerata_auc_meta": 0.7, "median_acak": 0.5, "p": 0.5, "hist": hist}
    return {"dataset": {k: {"kontras": {"utama": one}} for k, _ in MAIN}, "gabungan": pooled}


if __name__ == "__main__":
    invented = "placeholder" in sys.argv
    out = {**({"invented": True} if invented else {}), **collect(placeholder() if invented else read("external"))}
    (ROOT / "docs" / "evidence.json").write_text(json.dumps(out, separators=(",", ":")), "utf8", newline="\n")
    print({k: len(json.dumps(v)) for k, v in out.items()})
