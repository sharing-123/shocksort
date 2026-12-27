"""The published numbers have to agree with each other. Skipped when the study files are not there, as in the sdist."""

import json
from pathlib import Path

import pandas as pd
import pytest

import shocksort

ROOT = Path(__file__).resolve().parent.parent
if not (ROOT / "results").exists():
    pytest.skip("study files are not part of the package", allow_module_level=True)


def load(path):
    return json.loads((ROOT / path).read_text("utf8"))


@pytest.mark.parametrize("accession", ["GSE134347", "GSE65682", "GSE236713", "GSE74224"])
def test_scores_give_the_locked_auc(accession):
    table = pd.read_csv(ROOT / "results" / f"scores_{accession}.csv")
    ours, locked = shocksort.auc(table.z, table.y == 1), load("results/external.json")["dataset"][accession]["kontras"]["utama"]["meta"]
    assert ours["auc"] == pytest.approx(locked["auc"], abs=2e-4)
    assert (ours["low"], ours["high"]) == pytest.approx((locked["lo"], locked["hi"]), abs=3e-4)
    assert (ours["n_sepsis"], ours["n_other"]) == (locked["n1"], locked["n0"])


def test_the_page_shows_the_results():
    page, pooled = load("docs/evidence.json"), load("results/external.json")["gabungan"]
    assert "invented" not in page
    assert page["external"][3]["auc"] == pytest.approx(pooled["meta"]["auc"], abs=1e-4)
    assert sum(page["random"]["counts"]) == 5000
    assert len(page["shock"]["scores"]) == 32


def test_the_registered_threshold_was_missed():
    pooled = load("results/external.json")["gabungan"]["meta"]
    assert pooled["lo"] > 0.5
    assert not (pooled["auc"] >= 0.8 and pooled["lo"] >= 0.7)
