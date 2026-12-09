"""End-to-end regression tests: run the CLI and compare against reference results.

The reference results were produced with gethogs 1.1.1 (commit 00f3a94):

* ``oma_standalone_archaea.tar.xz`` contains input and output of an OMA
  standalone 2.8.0 run (16 archaea) which bundles that exact commit.
* ``golden/*.json.gz`` hold the canonical form of further parameter
  combinations, created with ``tests/regenerate_golden.py``.
"""

import pytest

import orthoxml_utils as ou

DETERMINISTIC = [c for c in ou.CASES if c.deterministic]
LOFT_CASES = [c for c in ou.CASES + [ou.OMA_REFERENCE_CASE] if "--loft" in c.args]


def _ids(cases):
    return [c.name for c in cases]


def test_reproduces_oma_standalone_reference(run_case, archaea_dir):
    out = run_case(ou.OMA_REFERENCE_CASE)
    expected = ou.canonical(archaea_dir / "HierarchicalGroups.orthoxml")
    observed = ou.canonical(out)
    assert len(observed["groups"]) == len(expected["groups"]) == 4423
    assert observed == expected


@pytest.mark.parametrize("case", DETERMINISTIC, ids=_ids(DETERMINISTIC))
def test_matches_golden(run_case, case):
    observed = ou.canonical(run_case(case))
    expected = ou.read_golden(ou.golden_path(case))
    assert len(observed["groups"]) == len(expected["groups"])
    assert observed == expected


@pytest.mark.parametrize("case", ou.CASES + [ou.OMA_REFERENCE_CASE],
                         ids=_ids(ou.CASES + [ou.OMA_REFERENCE_CASE]))
def test_output_invariants(run_case, case):
    assert ou.invariant_violations(run_case(case)) == []


@pytest.mark.parametrize("case", ou.CASES + [ou.OMA_REFERENCE_CASE],
                         ids=_ids(ou.CASES + [ou.OMA_REFERENCE_CASE]))
def test_output_is_valid_orthoxml(run_case, case):
    # LOFT and og attributes (--loft) are not part of the schema and stripped beforehand
    assert ou.schema_errors(run_case(case)) == []


@pytest.mark.parametrize("case", LOFT_CASES, ids=_ids(LOFT_CASES))
def test_loft_ids_consistent(run_case, case):
    assert ou.loft_violations(run_case(case)) == []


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


# ---------------------------------------------------------------------------
# known defects of 1.1.1, documented so that fixing them is noticed
# ---------------------------------------------------------------------------

@pytest.mark.xfail(reason="dynamic threshold divides by zero for a leaf directly below the root "
                          "(NANEQ in the archaea tree)", strict=True)
def test_dynamic_threshold_with_leaf_below_root(archaea_dir, tmp_path):
    out = tmp_path / "dyn.orthoxml"
    case = ou.Case("archaea_dynamic", "archaea", ou.ARCHAEA_BASE + ("-m", "pair", "-p", "65", "-d", "30"))
    proc = ou.run_gethogs(case.argv(archaea_dir, out), cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr


@pytest.mark.xfail(reason="update method breaks score ties in set iteration order (memory addresses)",
                   strict=False)
def test_update_method_is_reproducible(archaea_dir, tmp_path):
    case = next(c for c in ou.CASES if c.name == "archaea_update_p65")
    results = []
    for i in range(2):
        out = tmp_path / f"update{i}.orthoxml"
        proc = ou.run_gethogs(case.argv(archaea_dir, out), cwd=tmp_path)
        assert proc.returncode == 0, proc.stderr
        results.append(ou.canonical(out))
    assert results[0] == results[1]


@pytest.mark.xfail(reason="members of paralogGroups are written in set iteration order", strict=False)
def test_output_is_byte_identical_between_runs(archaea_dir, tmp_path):
    contents = []
    for i in range(2):
        out = tmp_path / f"run{i}.orthoxml"
        proc = ou.run_gethogs(ou.OMA_REFERENCE_CASE.argv(archaea_dir, out), cwd=tmp_path)
        assert proc.returncode == 0, proc.stderr
        contents.append(out.read_bytes())
    assert contents[0] == contents[1]
