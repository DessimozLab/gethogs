"""Unit tests of the dynamic merge threshold (-d) propagation."""
import io

import pytest
from Bio import Phylo

from gethogs import lib
from gethogs.settings import Settings


@pytest.fixture
def thresholds(monkeypatch):
    """Return a function computing the thresholds of the named internal nodes of a newick tree."""

    def compute(newick, leaf_score, root_score):
        monkeypatch.setattr(Settings, "parameter_1", str(leaf_score))
        monkeypatch.setattr(Settings, "dynamic_treshold", str(root_score))
        tree = Phylo.read(io.StringIO(newick), "newick")
        lib.propagate_dynamic_threshold(tree.root, 0)
        return {clade.name: clade.threshold for clade in tree.get_nonterminals()}

    return compute


def test_balanced_tree(thresholds):
    # root (depth 0) gets the root score, the parents of the leaves (depth 2) the leaf score
    t = thresholds("(((A,B)AB,(C,D)CD)ABCD,((E,F)EF,(G,H)GH)EFGH)Root;", 80, 30)
    assert t["Root"] == pytest.approx(30)
    assert t["ABCD"] == t["EFGH"] == pytest.approx(55)
    assert t["AB"] == t["CD"] == t["EF"] == t["GH"] == pytest.approx(80)


def test_unbalanced_tree_averages_over_leaves(thresholds):
    t = thresholds("(((A,B)AB,C)ABC,D)Root;", 90, 30)
    assert t["AB"] == pytest.approx(90)
    # A, B: depth 3 -> 30 + 1*(90-30)/2 = 60; C: depth 2 -> its parent, 90
    assert t["ABC"] == pytest.approx((60 + 60 + 90) / 3)
    # used to raise ZeroDivisionError: D is directly below the root
    assert t["Root"] == pytest.approx(30)


def test_star_tree(thresholds):
    t = thresholds("(A,B,C)Root;", 70, 40)
    assert t == {"Root": pytest.approx(40)}


def test_root_always_gets_root_score(thresholds):
    newick = "((A,(B,(C,D)CD)BCD)ABCD,E,(F,G)FG)Root;"
    for leaf_score, root_score in ((80, 30), (50, 90), (65, 65)):
        assert thresholds(newick, leaf_score, root_score)["Root"] == pytest.approx(root_score)
