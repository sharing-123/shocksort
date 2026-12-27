"""Command line: shocksort genes | check FILE | score FILE."""

from __future__ import annotations

import argparse
import json
import sys

import pandas as pd

from . import __version__
from .core import SIGNATURES, check, score

NOTE = "For research, not diagnosis. Scores rank samples within one dataset and have no cut-off."


def _read(path: str) -> pd.DataFrame:
    name = path.lower().removesuffix(".gz")
    return pd.read_csv(path, sep="\t" if name.endswith((".tsv", ".txt")) else ",", index_col=0)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="shocksort", description="Score published blood sepsis signatures. " + NOTE)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="command", required=True)
    genes = sub.add_parser("genes", help="list the locked signatures")
    genes.add_argument("--json", action="store_true")
    for name, text in (("check", "see which signature genes a matrix has"), ("score", "score every sample")):
        s = sub.add_parser(name, help=text)
        s.add_argument("file", help="CSV or TSV, genes in rows, samples in columns, log2 values")
        s.add_argument("--signature", choices=list(SIGNATURES), default="metascore")
        s.add_argument("--json", action="store_true")
    a = p.parse_args(argv)
    try:
        if a.command == "genes":
            out = {k: {"up": v.up, "down": v.down, "doi": v.doi, "discovery": v.discovery} for k, v in SIGNATURES.items()}
            text = "\n".join(f"{k}\n  up    {' '.join(v['up'])}\n  down  {' '.join(v['down'])}\n  doi   {v['doi']}" for k, v in out.items())
        elif a.command == "check":
            out = check(_read(a.file), a.signature)
            text = f"{len(out['found'])} genes found, missing: {', '.join(out['missing']) or 'none'}\nscorable: {'yes' if out['scorable'] else 'no'}"
            if not out["scorable"]:
                print(json.dumps(out) if a.json else text)
                return 1
        else:
            values = score(_read(a.file), a.signature)
            out = {"signature": a.signature, "scores": {str(k): float(v) for k, v in values.items()}, "note": NOTE}
            text = "\n".join(f"{k}\t{v:.4f}" for k, v in out["scores"].items()) + f"\n# {NOTE}"
    except (OSError, KeyError, TypeError, ValueError) as error:
        print(f"shocksort: {error}", file=sys.stderr)
        return 2
    print(json.dumps(out) if a.json else text)
    return 0
