"""Locked signatures, coverage checks and scores."""

from __future__ import annotations

from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import pandas as pd


class LowCoverage(ValueError):
    """Too few signature genes were measured to give a score."""


class NotLog2(ValueError):
    """The values do not look like log2 expression."""


@dataclass(frozen=True)
class Signature:
    name: str
    up: tuple[str, ...]
    down: tuple[str, ...]
    min_coverage: float
    doi: str
    discovery: tuple[str, ...]
    geometric: bool = False

    @property
    def genes(self) -> tuple[str, ...]:
        return self.up + self.down


# Discovery datasets are listed because a test in them is not external validation.
SIGNATURES = MappingProxyType(
    {
        "metascore": Signature(
            "metascore",
            ("CEACAM1", "ZDHHC19", "NMRK1", "GNA15", "BATF", "C3AR1"),
            ("ATOSA", "TGFBI", "MTCH1", "RPGRIP1", "HLA-DPB1"),
            0.8,
            "10.1126/scitranslmed.aaa5993",
            ("GSE28750", "GSE32707", "GSE40012"),
            geometric=True,
        ),
        "plac8_pla2g7": Signature("plac8_pla2g7", ("PLAC8",), ("PLA2G7",), 1.0, "10.3390/jcm13051194", ("GSE74224", "GSE28750")),
        "four_gene": Signature("four_gene", ("PLAC8", "LAMP1"), ("PLA2G7", "CEACAM4"), 1.0, "10.1371/journal.pmed.1001916", ("GSE74224", "GSE28750")),
    }
)

# Former symbols that older arrays and annotation files still use.
FORMER = MappingProxyType({"KIAA1370": "ATOSA", "FAM214A": "ATOSA", "C9ORF95": "NMRK1", "NRK1": "NMRK1"})


def _signature(signature: str | Signature) -> Signature:
    if isinstance(signature, Signature):
        return signature
    if signature not in SIGNATURES:
        raise KeyError(f"unknown signature {signature!r}; choose from {', '.join(SIGNATURES)}")
    return SIGNATURES[signature]


def _tidy(expr: pd.DataFrame) -> pd.DataFrame:
    if not isinstance(expr, pd.DataFrame) or expr.empty:
        raise TypeError("expr must be a non-empty DataFrame with genes in rows and samples in columns")
    names = expr.index.astype(str).str.strip().str.upper()
    out = expr.set_axis([FORMER.get(n, n) for n in names], axis=0)
    try:
        out = out.astype(float)
    except (TypeError, ValueError) as error:
        raise TypeError("every column of expr must be numeric; put gene symbols in the index") from error
    return out


def check(expr: pd.DataFrame, signature: str | Signature = "metascore") -> dict:
    """Say which signature genes are measured, and whether a score is allowed."""
    sig, tidy = _signature(signature), _tidy(expr)
    usable = set(tidy.index[tidy.notna().all(axis=1)])
    found = [g for g in sig.genes if g in usable]
    share = len(found) / len(sig.genes)
    allowed = share >= sig.min_coverage and any(g in usable for g in sig.up) and any(g in usable for g in sig.down)
    return {
        "signature": sig.name,
        "found": found,
        "missing": [g for g in sig.genes if g not in usable],
        "coverage": share,
        "required": sig.min_coverage,
        "scorable": allowed,
    }


def score(expr: pd.DataFrame, signature: str | Signature = "metascore") -> pd.Series:
    """Score each sample. Higher means more sepsis-like. Rows are genes, columns are samples, values are log2.

    Scores rank samples within one dataset. They have no cut-off and cannot be compared across datasets.
    """
    sig, tidy = _signature(signature), _tidy(expr)
    report = check(expr, sig)
    if not report["scorable"]:
        raise LowCoverage(
            f"{sig.name}: {len(report['found'])} of {len(sig.genes)} genes measured, "
            f"{sig.min_coverage:.0%} required. Missing: {', '.join(report['missing'])}"
        )
    values = tidy.to_numpy()
    if not np.isfinite(values[~np.isnan(values)]).all():
        raise ValueError("expr holds infinite values")
    if np.nanmax(values) > 50:
        raise NotLog2("values above 50 are not log2 expression; use np.log2(cpm + 1) or np.log2(intensity)")
    # The shift uses the whole matrix, so score the full matrix, not a few genes cut out of it.
    low = np.nanmin(values)
    genes = tidy.loc[tidy.index.isin(report["found"])].groupby(level=0).mean()
    up, down = [g for g in sig.up if g in genes.index], [g for g in sig.down if g in genes.index]
    if sig.geometric:
        genes = np.log((genes + abs(low) + 1 if low < 0 else genes).clip(lower=1e-9))
        result = np.exp(genes.loc[up].mean()) - np.exp(genes.loc[down].mean())
    else:
        result = genes.loc[up].sum() - genes.loc[down].sum()
    return result.rename(sig.name)


def auc(scores, is_sepsis) -> dict:
    """AUC with a DeLong 95% interval on the logit scale. The interval is None when it is not defined."""
    s, y = np.asarray(scores, float), np.asarray(is_sepsis, bool)
    if s.shape != y.shape or s.ndim != 1:
        raise ValueError("scores and is_sepsis must have the same length")
    if np.isnan(s).any():
        raise ValueError("scores hold missing values")
    pos, neg = s[y], s[~y]
    if len(pos) < 2 or len(neg) < 2:
        raise ValueError("each group needs at least two samples")
    wins = (pos[:, None] > neg) + 0.5 * (pos[:, None] == neg)
    a = float(wins.mean())
    var = float(wins.mean(1).var(ddof=1) / len(pos) + wins.mean(0).var(ddof=1) / len(neg))
    out = {"auc": a, "low": None, "high": None, "n_sepsis": len(pos), "n_other": len(neg)}
    if 0 < a < 1 and var > 0:
        logit, se = np.log(a / (1 - a)), np.sqrt(var) / (a * (1 - a))
        out["low"], out["high"] = (float(1 / (1 + np.exp(-(logit + k * se)))) for k in (-1.959964, 1.959964))
    return out
