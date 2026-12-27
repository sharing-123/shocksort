"""Draws the still figures of the README from docs/evidence.json, once for each GitHub theme."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
E = json.loads((ROOT / "docs" / "evidence.json").read_text("utf8"))
SANS, SERIF = "Figtree,Segoe UI,Helvetica,Arial,sans-serif", "Marcellus,Palatino Linotype,Palatino,Cambria,serif"
THEMES = {
    "dark": {"card": "#0d0716", "edge": "#3a2b55", "text": "#eceaf3", "muted": "#a9a2bd", "grape": "#c391ff", "ice": "#8fd6ff", "rose": "#ff8096"},
    "light": {"card": "#faf9fc", "edge": "#d8d2e4", "text": "#1d1030", "muted": "#625a75", "grape": "#6a1bb8", "ice": "#0f6b9e", "rose": "#c22145"},
}


def save(name, theme, height, label, body, c):
    frame = f'<rect x="1" y="1" width="1198" height="{height - 2}" rx="18" fill="{c["card"]}" stroke="{c["edge"]}"/>'
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="{height}" viewBox="0 0 1200 {height}" role="img" aria-label="{label}">{frame}{body}</svg>\n'
    (ROOT / "assets" / f"{name}-{theme}.svg").write_text(svg, encoding="utf8", newline="\n")


def text(x, y, words, size, fill, family=SANS, anchor="start", extra=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" font-family="{family}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" {extra}>{words}</text>'


def stats(theme, c):
    cards = [
        (f"{E['shock']['auc']:.2f}", "septic vs cardiogenic", "small open cohort", "ice"),
        (f"{E['external'][3]['auc']:.2f}", "pooled AUC", "three locked cohorts", "grape"),
        (f"{E['random']['median']:.2f}", "median AUC", "5,000 random scores", "text"),
        (f"{E['adjusted_pooled']['auc']:.2f}", "pooled AUC", "white cells removed", "text"),
    ]
    body = ""
    for i, (value, label, under, hue) in enumerate(cards):
        x = 150 + i * 300
        body += text(x, 92, value, 66, c[hue], SERIF, "middle") + text(x, 130, label, 19, c["text"], anchor="middle")
        body += text(x, 156, under, 17, c["muted"], anchor="middle")
        if i:
            body += f'<path d="M{x - 150} 44V154" stroke="{c["edge"]}"/>'
    save("stats", theme, 188, ", ".join(f"{v} {a}, {b}" for v, a, b, _ in cards), body, c)


def forest(theme, c):
    shock = [("Septic vs cardiogenic shock", {**E["later"][0], "open": True}, "16 h, open"), ("", {**E["later"][1], "open": True}, "48 h, open"), ("", {**E["later"][2], "open": True}, "day 7, open")]
    names = ["Sepsis vs non-infectious ICU", "Sepsis vs non-infectious ICU", "Sepsis vs cardiac arrest", "Three locked cohorts"]
    tags = ["GSE134347", "GSE65682", "GSE236713", "pooled"]
    rows = shock + list(zip(names, E["external"], tags, strict=True)) + [("After removing cell balance", {**E["adjusted_pooled"], "pooled": True}, "pooled"), ("Septic shock vs vasoplegia", {**E["vasoplegia"], "open": True}, "open")]
    x = lambda v: 500 + (v - 0.3) / 0.7 * 480
    bottom, body = 60 + len(rows) * 44, ""
    for v in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        chance = v == 0.5
        hue, width = (c["rose"], 2) if chance else (c["edge"], 1)
        body += f'<path d="M{x(v):.1f} 38V{bottom}" stroke="{hue}" stroke-width="{width}"/>'
        body += text(x(v), bottom + 26, "chance" if chance else f"{v:.1f}", 16, c["rose"] if chance else c["muted"], anchor="middle")
    for i, (name, r, tag) in enumerate(rows):
        y, hue = 66 + i * 44, c["ice"] if r.get("open") else c["grape"]
        body += text(330, y + 6, name, 18, c["text"], anchor="end", extra='font-weight="600"' if r.get("pooled") else "")
        body += text(350, y + 6, tag, 15, c["muted"])
        body += f'<path d="M{x(r["low"]):.1f} {y}H{x(r["high"]):.1f}" stroke="{hue}" stroke-width="{6 if r.get("pooled") else 3}" stroke-linecap="round"/>'
        m = x(r["auc"])
        body += f'<path d="M{m - 11:.1f} {y}L{m:.1f} {y - 11}L{m + 11:.1f} {y}L{m:.1f} {y + 11}Z" fill="{hue}"/>' if r.get("pooled") else f'<circle cx="{m:.1f}" cy="{y}" r="7.5" fill="{hue}"/>'
        body += text(1010, y + 6, f"{r['auc']:.2f} ({r['low']:.2f} to {r['high']:.2f})", 17, c["text"])
    save("forest", theme, bottom + 48, "AUC of the eleven-gene score with 95% confidence intervals in open and locked cohorts", body, c)


for name, colors in THEMES.items():
    stats(name, colors)
    forest(name, colors)
