import gethogs
import orthoxml_utils as ou


def test_version(tmp_path):
    proc = ou.run_gethogs(["--version"], cwd=tmp_path)
    assert proc.returncode == 0
    assert proc.stdout.strip() == gethogs.__version__


def test_missing_required_arguments(tmp_path):
    proc = ou.run_gethogs(["-i", "somewhere"], cwd=tmp_path)
    assert proc.returncode == 2
    assert "required" in proc.stderr


def test_invalid_merge_method(tmp_path):
    proc = ou.run_gethogs(["-i", "x", "-p", "50", "-o", "o.xml", "-s", "t.nwk", "-m", "bogus"], cwd=tmp_path)
    assert proc.returncode == 2


def test_species_tree_inconsistent_with_input(toy_dir, tmp_path):
    tree = tmp_path / "tree.nwk"
    tree.write_text("((ALPHA,BETA),UNKNOWN);\n")
    proc = ou.run_gethogs(["-i", str(toy_dir / "PairwiseOrthologs"), "-s", str(tree),
                           "-p", "50", "-o", str(tmp_path / "out.xml")], cwd=tmp_path)
    assert proc.returncode == 1
    assert "Inconsistency between species" in proc.stdout + proc.stderr
    assert not (tmp_path / "out.xml").exists()
