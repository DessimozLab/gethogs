"""End-to-end regression tests: run the CLI and compare against reference results.

* ``oma_standalone_archaea.tar.xz`` contains input and output of an OMA
  standalone 2.8.0 run (16 archaea) which bundles gethogs 1.1.1 (commit
  00f3a94). Its HOGs must be reproduced exactly.
* ``golden/<case>.json.gz`` hold the canonical form of the HOGs of further
  parameter combinations. Those of the pair method were created with 1.1.1,
  those of the update method after making it deterministic.
* ``golden/<case>.ids.json.gz`` pin the LOFT ids of the --loft runs. They
  differ from 1.1.1 (whose LOFT ids were not reproducible) only in the
  paralogous sub-HOG suffixes.

All golden files are created with ``tests/regenerate_golden.py``.
"""

import pytest

import orthoxml_utils as ou

ALL_CASES = ou.CASES + [ou.OMA_REFERENCE_CASE]
LOFT_CASES = [c for c in ou.CASES + [ou.OMA_REFERENCE_CASE] if "--loft" in c.args]


def _ids(cases):
    return [c.name for c in cases]


def test_reproduces_oma_standalone_reference(run_case, archaea_dir):
    out = run_case(ou.OMA_REFERENCE_CASE)
    expected = ou.canonical(archaea_dir / "HierarchicalGroups.orthoxml")
    observed = ou.canonical(out)
    assert len(observed["groups"]) == len(expected["groups"]) == 4423
    assert observed == expected


@pytest.mark.parametrize("case", ou.CASES, ids=_ids(ou.CASES))
def test_matches_golden(run_case, case):
    observed = ou.canonical(run_case(case))
    expected = ou.read_golden(ou.golden_path(case))
    assert len(observed["groups"]) == len(expected["groups"])
    assert observed == expected


@pytest.mark.parametrize("case", ALL_CASES, ids=_ids(ALL_CASES))
def test_output_invariants(run_case, case):
    assert ou.invariant_violations(run_case(case)) == []


@pytest.mark.parametrize("case", ALL_CASES, ids=_ids(ALL_CASES))
def test_output_is_valid_orthoxml(run_case, case):
    # LOFT and og attributes (--loft) are not part of the schema and stripped beforehand
    assert ou.schema_errors(run_case(case)) == []


@pytest.mark.parametrize("case", LOFT_CASES, ids=_ids(LOFT_CASES))
def test_loft_ids_consistent(run_case, case):
    assert ou.loft_violations(run_case(case)) == []


@pytest.mark.parametrize("case", LOFT_CASES, ids=_ids(LOFT_CASES))
def test_loft_ids_match_golden(run_case, case):
    observed = ou.loft_ids(run_case(case))
    expected = ou.read_golden(ou.ids_golden_path(case))
    assert observed["toplevel"] == expected["toplevel"]
    assert observed["groups"] == expected["groups"]
    assert observed["genes"] == expected["genes"]


def test_toplevel_hog_ids_as_in_oma_reference(run_case, archaea_dir):
    """Making the output deterministic must not renumber the HOGs of existing OMA runs."""
    observed = ou.loft_ids(run_case(ou.OMA_REFERENCE_CASE))
    reference = ou.loft_ids(archaea_dir / "HierarchicalGroups.orthoxml")
    assert observed["toplevel"] == reference["toplevel"]
    top = {gene: loft.split(".")[0] for gene, loft in reference["genes"]}
    assert all(top[gene] == loft.split(".")[0] for gene, loft in observed["genes"])


REPRODUCIBILITY_CASES = [ou.OMA_REFERENCE_CASE] + [c for c in ou.CASES if c.name.startswith("toy_update_p50")]


@pytest.mark.parametrize("case", REPRODUCIBILITY_CASES, ids=_ids(REPRODUCIBILITY_CASES))
def test_output_is_byte_identical_between_runs(datasets, run_case, case, tmp_path):
    reference = run_case(case).read_bytes()
    for seed in ("1", "12345"):
        out = tmp_path / f"run{seed}.orthoxml"
        proc = ou.run_gethogs(case.argv(datasets[case.dataset], out), cwd=tmp_path,
                              env={"PYTHONHASHSEED": seed})
        assert proc.returncode == 0, proc.stderr
        assert out.read_bytes() == reference


def test_oma_production_format_matches_standalone(oma_production_dir, run_case, tmp_path, archaea_dir):
    out = tmp_path / "production.orthoxml"
    proc = ou.run_gethogs(
        ["-i", str(oma_production_dir / "PairwiseOrthologs"), "-t", "oma",
         "-g", str(oma_production_dir / "genome_info.txt"),
         "-s", str(oma_production_dir / "LineageSpeciesTree.nwk"),
         "-m", "pair", "-p", "65", "-o", str(out)],
        cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    observed = ou.canonical(out)
    expected = ou.canonical(archaea_dir / "HierarchicalGroups.orthoxml")
    assert observed["groups"] == expected["groups"]
    assert observed["taxonomy"] == expected["taxonomy"]
    assert ou.invariant_violations(out) == []
    assert ou.schema_errors(out) == []
    names = sorted(sp[0] for sp in observed["species"])
    assert names == sorted(f"Species {sp[0]}" for sp in expected["species"])


@pytest.mark.parametrize("method", ["pair", "update"])
def test_paralogs_count_against_merging(toy_dir, tmp_path, method):
    """-k subtracts paralogous from orthologous relations in both merge methods,
    so fewer pairs of genes end up in the same HOG."""
    cogrouped = {}
    for label, extra in (("without", ()), ("with", ou.TOY_PARALOGS)):
        out = tmp_path / f"{label}.orthoxml"
        case = ou.Case(f"toy_{method}_{label}", "toy", ou.TOY_BASE + extra + ("-m", method, "-p", "50"))
        proc = ou.run_gethogs(case.argv(toy_dir, out), cwd=tmp_path)
        assert proc.returncode == 0, proc.stderr
        cogrouped[label] = ou.nr_cogrouped_gene_pairs(out)
    assert cogrouped["with"] < cogrouped["without"]
