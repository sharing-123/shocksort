"""Rebuilds the primary results from GEO with the released package and compares them with results/external.json.

pip install shocksort
python study/reproduce.py GSE236713 GSE134347 GSE65682 GSE74224      # downloads go to .cache/

This is a second implementation. It shares no code with the locked analysis, only the rules written in the protocol.
"""

import csv
import gzip
import io
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

import shocksort

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / ".cache"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
TABLE = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?targ=self&form=text&view=data&acc="
HGNC = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
PLATFORM = {"GSE134347": "GPL17586", "GSE65682": "GPL13667", "GSE236713": "GPL17077", "GSE74224": "GPL5175"}


def fetch(url, name):
    path = CACHE / name
    if not path.exists():
        CACHE.mkdir(exist_ok=True)
        part = path.with_suffix(".part")
        request = urllib.request.Request(url, headers={"User-Agent": "shocksort-study"})
        with urllib.request.urlopen(request, timeout=300) as source, open(part, "wb") as sink:
            expected = source.headers.get("Content-Length")
            while chunk := source.read(1 << 20):
                sink.write(chunk)
        if expected and part.stat().st_size != int(expected):
            raise OSError(f"{name} arrived incomplete, run the script again")
        part.rename(path)
    return path


def opened(path):
    return gzip.open(path, "rt", errors="replace") if path.suffix == ".gz" else open(path, encoding="utf8", errors="replace")


def current_symbols():
    """Approved symbols, and former or alias symbols that point to exactly one of them."""
    table = pd.read_csv(fetch(HGNC, "hgnc.txt"), sep="\t", dtype=str, usecols=["symbol", "status", "alias_symbol", "prev_symbol"]).fillna("")
    table = table[table.status == "Approved"]
    approved, former = set(table.symbol), {}
    for column in ("prev_symbol", "alias_symbol"):
        targets = {}
        for symbol, names in zip(table.symbol, table[column], strict=True):
            for name in names.split("|"):
                if name and name not in approved:
                    targets.setdefault(name, set()).add(symbol)
        for name, symbols in targets.items():
            if len(symbols) == 1:
                former.setdefault(name, next(iter(symbols)))
    return {**former, **{s: s for s in approved}}


def probe_genes(platform, symbols):
    path = next(CACHE.glob(f"{platform}.*"), None) or fetch(TABLE + platform, f"{platform}.txt")
    with opened(path) as lines:
        rows = csv.reader((x for x in lines if x[0] not in "!#^" and x.strip()), delimiter="\t", quoting=csv.QUOTE_NONE)
        head = [h.strip().lower() for h in next(rows)]
        column = next(head.index(h) for h in ("gene symbol", "gene_symbol", "gene_assignment") if h in head)
        genes = {}
        for row in rows:
            if len(row) <= column:
                continue
            parts = row[column].split("///")
            if head[column] == "gene_assignment":  # the first assignment listed by Affymetrix
                parts = [parts[0].split("//")[1]] if "//" in parts[0] else []
            found = {symbols.get(p.strip()) for p in parts} - {None}
            if len(found) == 1:
                genes[row[0]] = found.pop()
    return genes


def series(accession):
    """Expression by probe, and the sample annotation."""
    name = f"{accession}_series_matrix.txt.gz"
    notes, table, inside = {}, [], False
    with opened(fetch(f"{GEO}/{accession[:-3]}nnn/{accession}/matrix/{name}", name)) as lines:
        for line in lines:
            if line.startswith("!series_matrix_table"):
                inside = "begin" in line
            elif inside:
                table.append(line)
            elif line.startswith("!Sample_"):
                key, *cells = [c.strip().strip('"') for c in line.rstrip("\n").split("\t")]
                if key == "!Sample_geo_accession":
                    samples = cells
                elif key == "!Sample_source_name_ch1":
                    notes["source"] = dict(enumerate(cells))
                elif key == "!Sample_characteristics_ch1":
                    for i, cell in enumerate(cells):
                        field, colon, value = cell.partition(":")
                        if colon:
                            notes.setdefault(field.strip(), {})[i] = value.strip()
    values = pd.read_csv(io.StringIO("".join(table)), sep="\t", index_col=0, na_values=["null", "NULL", ""], low_memory=False)
    values.index = values.index.astype(str)
    return values.astype(float), pd.DataFrame(notes).reindex(range(len(samples))).set_axis(samples).reindex(values.columns)


def by_gene(values, genes):
    if np.nanpercentile(values, 99) > 50:
        values = np.log2(values.clip(lower=1))
    values = values[values.isna().mean(axis=1) <= 0.2]
    grid = values.to_numpy()
    values = pd.DataFrame(np.where(np.isnan(grid), np.nanmedian(grid, axis=1, keepdims=True), grid), values.index, values.columns)
    names = values.index.map(genes)
    return values[names.notna()].groupby(names.dropna()).mean()


def groups(accession, notes):
    """Which samples are sepsis and which are the non-infectious comparator."""
    if accession == "GSE134347":
        return notes["disease state"] == "sepsis", notes["disease state"] == "noninfectious"
    if accession == "GSE74224":
        return notes["group"] == "Sepsis", notes["group"] == "post-surgical"
    if accession == "GSE65682":
        sepsis = notes["endotype_cohort"].isin(["discovery", "validation"])
        other = (notes["pneumonia diagnoses"] == "no-cap") | (notes["abdominal_sepsis_and_controls"] == "ctrl_GI")
        return sepsis, other & ~sepsis
    day = notes["source"].str.extract(r"Day: (.*)$")[0].str.strip()
    once = ~pd.DataFrame({"id": notes["patient id"], "d": notes["disease 2"], "day": day}).duplicated()
    return (day == "1") & (notes["disease"] == "Sepsis") & once, (day == "1") & (notes["disease 2"] == "OOHCA") & once


def rebuild(accession, symbols):
    values, notes = series(accession)
    expr = by_gene(values, probe_genes(PLATFORM[accession], symbols))
    sepsis, other = groups(accession, notes)
    used = expr.loc[:, (sepsis | other).to_numpy()]
    out = {}
    for name in shocksort.SIGNATURES:
        if shocksort.check(used, name)["scorable"]:
            out[name] = shocksort.auc(shocksort.score(used, name), sepsis[used.columns])
    return out


if __name__ == "__main__":
    symbols, worst = current_symbols(), 0.0
    published = json.loads((ROOT / "results" / "external.json").read_text("utf8"))["dataset"]
    names = {"metascore": "meta", "plac8_pla2g7": "rapid", "four_gene": "lab"}
    for accession in sys.argv[1:] or PLATFORM:
        for name, r in rebuild(accession, symbols).items():
            before = published[accession]["kontras"]["utama"][names[name]]
            worst = max(worst, abs(before["auc"] - r["auc"]))
            print(f"{accession} {name:13s} {r['n_sepsis']} vs {r['n_other']}  AUC {r['auc']:.4f}, locked run {before['auc']:.4f}")
    if worst > 0.002:
        sys.exit(f"largest difference {worst:.4f}")
