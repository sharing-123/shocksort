import json

import numpy as np
import pandas as pd
import pytest

import shocksort as ss
from shocksort.cli import main

M = ss.SIGNATURES["metascore"]


@pytest.fixture
def matrix():
    rng = np.random.default_rng(0)
    genes = list(dict.fromkeys(g for s in ss.SIGNATURES.values() for g in s.genes)) + [f"X{i}" for i in range(50)]
    return pd.DataFrame(rng.normal(8, 1, (len(genes), 12)), genes, [f"s{i}" for i in range(12)])


def test_metascore_matches_hand_formula(matrix):
    got = ss.score(matrix)
    for s in matrix:
        up = np.prod(matrix.loc[list(M.up), s]) ** (1 / 6)
        down = np.prod(matrix.loc[list(M.down), s]) ** (1 / 5)
        assert got[s] == pytest.approx(up - down)


def test_two_and_four_gene_scores(matrix):
    assert np.allclose(ss.score(matrix, "plac8_pla2g7"), matrix.loc["PLAC8"] - matrix.loc["PLA2G7"])
    want = matrix.loc["PLAC8"] - matrix.loc["PLA2G7"] + matrix.loc["LAMP1"] - matrix.loc["CEACAM4"]
    assert np.allclose(ss.score(matrix, "four_gene"), want)


def test_negative_values_are_shifted_by_the_whole_matrix(matrix):
    low = matrix - 12
    shift = abs(low.to_numpy().min()) + 1
    assert np.allclose(ss.score(low), ss.score(low + shift))


def test_former_symbols_and_case(matrix):
    old = matrix.rename(index={"ATOSA": "KIAA1370", "NMRK1": "C9orf95", "GNA15": "gna15"})
    assert np.allclose(ss.score(old), ss.score(matrix))


def test_duplicate_rows_are_averaged(matrix):
    twice = pd.concat([matrix, matrix.loc[["BATF"]] + 2])
    by_hand = matrix.copy()
    by_hand.loc["BATF"] += 1
    assert np.allclose(ss.score(twice), ss.score(by_hand))


def test_two_missing_genes_pass_and_three_are_refused(matrix):
    assert ss.score(matrix.drop(["BATF", "TGFBI"])).notna().all()
    with pytest.raises(ss.LowCoverage, match=r"8 of 11.*BATF"):
        ss.score(matrix.drop(["BATF", "TGFBI", "MTCH1"]))
    with pytest.raises(ss.LowCoverage):
        ss.score(matrix.drop("PLA2G7"), "plac8_pla2g7")


def test_a_gene_with_gaps_counts_as_missing(matrix):
    matrix.loc["BATF", "s0"] = np.nan
    assert ss.check(matrix)["missing"] == ["BATF"]


def test_raw_counts_and_bad_input_are_refused(matrix):
    with pytest.raises(ss.NotLog2):
        ss.score(2**matrix)
    with pytest.raises(TypeError):
        ss.score(matrix.assign(note="a"))
    with pytest.raises(TypeError):
        ss.score(pd.DataFrame())
    with pytest.raises(KeyError):
        ss.score(matrix, "nope")
    with pytest.raises(ValueError, match="infinite"):
        ss.score(matrix.replace(matrix.iloc[-1, 0], np.inf))


def test_signatures_are_locked():
    with pytest.raises(TypeError):
        ss.SIGNATURES["metascore"] = None
    with pytest.raises(AttributeError):
        M.up = ()


def test_auc_known_values():
    r = ss.auc([1, 2, 3, 4], [0, 0, 1, 1])
    assert r["auc"] == 1 and r["low"] is None
    assert ss.auc([1, 1, 1, 1], [0, 0, 1, 1])["auc"] == 0.5
    with pytest.raises(ValueError):
        ss.auc([1, 2, 3], [0, 0, 1])


def test_auc_interval_covers_the_truth():
    # Two normals one SD apart have a true AUC of 0.7602.
    rng = np.random.default_rng(7)
    y = np.r_[np.ones(60), np.zeros(40)]
    hits = [r["low"] <= 0.7602 <= r["high"] for r in (ss.auc(rng.normal(size=100) + y, y) for _ in range(600))]
    assert 0.925 <= np.mean(hits) <= 0.975


def test_cli(matrix, tmp_path, capsys):
    f = tmp_path / "m.csv.gz"
    matrix.to_csv(f)
    assert main(["score", str(f), "--json"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["scores"]["s3"] == pytest.approx(ss.score(matrix)["s3"])
    assert main(["check", str(f)]) == 0
    t = tmp_path / "m.tsv"
    matrix.drop(["BATF", "TGFBI", "MTCH1"]).to_csv(t, sep="\t")
    assert main(["check", str(t)]) == 1
    assert main(["score", str(t)]) == 2
    assert "8 of 11" in capsys.readouterr().err
    assert main(["genes", "--json"]) == 0
    assert main(["score", str(tmp_path / "none.csv")]) == 2
