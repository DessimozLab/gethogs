import csv
import gzip
import pathlib
import shutil

import pytest

import orthoxml_utils as ou


@pytest.fixture(scope="session")
def archaea_dir(tmp_path_factory) -> pathlib.Path:
    return ou.extract_archaea(tmp_path_factory.mktemp("archaea"))


@pytest.fixture(scope="session")
def toy_dir(tmp_path_factory) -> pathlib.Path:
    dest = tmp_path_factory.mktemp("toy") / "toy"
    shutil.copytree(ou.TOY_DIR, dest)
    return dest


@pytest.fixture(scope="session")
def datasets(archaea_dir, toy_dir) -> dict:
    return {"archaea": archaea_dir, "toy": toy_dir}


@pytest.fixture(scope="session")
def run_case(datasets, tmp_path_factory):
    """Run a :class:`orthoxml_utils.Case` (once per session) and return the output file."""
    cache = {}
    outdir = tmp_path_factory.mktemp("results")

    def run(case: ou.Case) -> pathlib.Path:
        if case.name not in cache:
            out = outdir / f"{case.name}.orthoxml"
            proc = ou.run_gethogs(case.argv(datasets[case.dataset], out), cwd=outdir)
            assert proc.returncode == 0, f"gethogs failed for {case.name}:\n{proc.stderr}"
            cache[case.name] = out
        return cache[case.name]

    return run


@pytest.fixture(scope="session")
def oma_production_dir(archaea_dir, tmp_path_factory) -> pathlib.Path:
    """The archaea data converted to the layout of the OMA production pipeline (``-t oma``).

    ``genome_info.txt`` lists the genomes with the same gene offsets as
    Map-SeqNum-ID.txt, so the internal gene ids match the standalone run.
    Relations are stored as ``<root>/<g1>/<g2>.orth.txt.gz`` with g1 being the
    genome with the smaller offset and its genes in the first column.
    """
    dest = tmp_path_factory.mktemp("oma_production")
    counts = {}
    with open(archaea_dir / "Map-SeqNum-ID.txt") as fh:
        for row in csv.reader((line for line in fh if not line.startswith("#")), delimiter="\t"):
            counts[row[0]] = counts.get(row[0], 0) + 1
    offsets, off = {}, 0
    with open(dest / "genome_info.txt", "w") as fh:
        fh.write(f"Archaea\t{len(counts)}\t{sum(counts.values())}\n")
        for taxid, (genome, cnt) in enumerate(counts.items(), start=1000):
            offsets[genome] = off
            fh.write(f"{genome}\t{off}\t1\t{taxid}\tSpecies {genome}\tTestDB\t1\t2024-01-01\n")
            off += cnt

    root = dest / "PairwiseOrthologs"
    for f in (archaea_dir / "PairwiseOrthologs").glob("*.txt"):
        a, b = f.stem.split("-")
        rows = [line.split("\t")[:2] for line in f.read_text().splitlines() if not line.startswith("#")]
        if offsets[a] > offsets[b]:
            a, b = b, a
            rows = [r[::-1] for r in rows]
        (root / a).mkdir(parents=True, exist_ok=True)
        with gzip.open(root / a / f"{b}.orth.txt.gz", "wt") as out:
            out.writelines(f"{x}\t{y}\n" for x, y in rows)
    shutil.copy(archaea_dir / "LineageSpeciesTree.nwk", dest)
    return dest
