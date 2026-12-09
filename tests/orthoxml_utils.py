"""Helpers shared by the regression tests and ``regenerate_golden.py``.

The HOGs are compared in a *canonical* form of the orthoXML, in which sibling
order, numeric taxon ids and group ids are removed, so that a change of the
grouping shows up independently of a change of the ids. The ids written with
--loft are compared separately (see :func:`loft_ids`). Up to version 1.1.1 the
output was not reproducible: members of paralogGroups (and hence the LOFT ids)
were ordered by memory address, and the update method broke ties likewise.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import pathlib
import subprocess
import sys
import tarfile
from dataclasses import dataclass

from lxml import etree

DATA_DIR = pathlib.Path(__file__).parent / "data"
GOLDEN_DIR = DATA_DIR / "golden"
ARCHAEA_TARBALL = DATA_DIR / "oma_standalone_archaea.tar.xz"
TOY_DIR = DATA_DIR / "toy"
# orthoxml-0.5.xsd from https://github.com/qfo/orthoxml (commit e7e5a0c)
ORTHOXML_XSD = DATA_DIR / "orthoxml-0.5.xsd"

NS = "{http://orthoXML.org/2011/}"
# --loft adds attributes that are not part of the orthoXML 0.5 schema
LOFT_ATTRIBUTES = ("LOFT", "og")


@dataclass(frozen=True)
class Case:
    """A gethogs invocation on one of the test datasets.

    Paths in ``args`` use the placeholders ``{data}`` (dataset root) and
    ``{out}`` (output file).
    """

    name: str
    dataset: str  # "archaea" or "toy"
    args: tuple[str, ...]

    def argv(self, data_dir: pathlib.Path, out: pathlib.Path) -> list[str]:
        return [a.format(data=data_dir, out=out) for a in self.args]


ARCHAEA_BASE = ("-i", "{data}/PairwiseOrthologs", "-t", "standalone",
                "-s", "{data}/LineageSpeciesTree.nwk", "-o", "{out}")
TOY_BASE = ("-i", "{data}/PairwiseOrthologs", "-t", "standalone",
            "-s", "{data}/species_tree.nwk", "-o", "{out}")
TOY_PARALOGS = ("-k", "{data}/PairwiseParalogs")

# The command OMA standalone 2.8.0 runs (its output is the reference file in the tarball).
OMA_REFERENCE_CASE = Case("archaea_oma_reference", "archaea",
                          ARCHAEA_BASE + ("-m", "pair", "--loft", "-p", "65"))

CASES = [
    Case("archaea_pair_p50", "archaea", ARCHAEA_BASE + ("-m", "pair", "-p", "50")),
    Case("archaea_pair_p65_unmerged2", "archaea", ARCHAEA_BASE + ("-m", "pair", "-p", "65", "-u", "2")),
    # NANEQ is a leaf directly below the root (raised ZeroDivisionError up to 1.1.1)
    Case("archaea_pair_p80_dynamic30", "archaea", ARCHAEA_BASE + ("-m", "pair", "-p", "80", "-d", "30")),
    Case("toy_pair_p65", "toy", TOY_BASE + ("-m", "pair", "-p", "65")),
    Case("toy_pair_p50_paralogs", "toy", TOY_BASE + TOY_PARALOGS + ("-m", "pair", "-p", "50")),
    Case("toy_pair_p80_dynamic30", "toy", TOY_BASE + ("-m", "pair", "-p", "80", "-d", "30")),
    Case("toy_pair_p65_unmerged1_loft", "toy", TOY_BASE + ("-m", "pair", "-p", "65", "-u", "1", "--loft")),
    Case("archaea_update_p65", "archaea", ARCHAEA_BASE + ("-m", "update", "-p", "65")),
    Case("toy_update_p65", "toy", TOY_BASE + ("-m", "update", "-p", "65")),
    Case("toy_update_p50_paralogs", "toy", TOY_BASE + TOY_PARALOGS + ("-m", "update", "-p", "50")),
]


def extract_archaea(dest: pathlib.Path) -> pathlib.Path:
    """Extract the archaea OMA standalone run; returns the folder that mimics ``Output/``."""
    with tarfile.open(ARCHAEA_TARBALL) as tar:
        if sys.version_info >= (3, 12):
            tar.extractall(dest, filter="data")
        else:
            tar.extractall(dest)
    return dest


def default_command() -> list[str]:
    """Command prefix used to run gethogs; override with $GETHOGS_CMD (space separated)."""
    if os.environ.get("GETHOGS_CMD"):
        return os.environ["GETHOGS_CMD"].split()
    return [sys.executable, "-m", "gethogs"]


def run_gethogs(argv: list[str], cwd: pathlib.Path, command: list[str] | None = None,
                env: dict | None = None) -> subprocess.CompletedProcess:
    # gethogs keeps its state in class attributes, so every run needs a fresh process.
    cmd = (command or default_command()) + argv
    full_env = dict(os.environ, **(env or {}))
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=full_env)


# ---------------------------------------------------------------------------
# canonical form
# ---------------------------------------------------------------------------

def _tag(el) -> str:
    return el.tag.replace(NS, "")


def _children(el):
    return [c for c in el if isinstance(c.tag, str)]


def taxon_names(root) -> dict[str, str]:
    """map taxonomy ``id`` -> taxon ``name``"""
    return {t.get("id"): t.get("name") for t in root.iter(NS + "taxon")}


def _canon_group(el, taxa):
    tag = _tag(el)
    if tag == "geneRef":
        return ["geneRef", el.get("id")]
    if tag == "property":
        return ["property", el.get("name"), el.get("value")]
    kids = sorted(_canon_group(c, taxa) for c in _children(el))
    if tag == "orthologGroup":
        return ["orthologGroup", taxa[el.get("taxonId")], kids]
    return [tag, kids]


def _canon_taxonomy(el):
    return [el.get("name"), sorted(_canon_taxonomy(c) for c in _children(el))]


def canonical(path: pathlib.Path) -> dict:
    """Order- and id-independent representation of an orthoXML file."""
    root = etree.parse(str(path)).getroot()
    taxa = taxon_names(root)
    species = []
    for sp in root.iterfind(NS + "species"):
        db = sp.find(NS + "database")
        genes = sorted([g.get("id"), g.get("protId")] for g in db.iter(NS + "gene"))
        # the protIds can be long; a digest keeps the golden files small
        digest = hashlib.sha256(json.dumps(genes).encode()).hexdigest()
        species.append([sp.get("name"), sp.get("NCBITaxId"), taxa.get(sp.get("taxonId")),
                        db.get("name"), db.get("version"), len(genes), digest])
    taxonomy = [_canon_taxonomy(t) for t in _children(root.find(NS + "taxonomy"))]
    groups = sorted(_canon_group(g, taxa) for g in _children(root.find(NS + "groups")))
    return {
        "header": {k: root.get(k) for k in ("origin", "version")},
        "species": sorted(species),
        "taxonomy": taxonomy,
        "groups": groups,
    }


def write_golden(data: dict, path: pathlib.Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = (json.dumps(data, separators=(",", ":")) + "\n").encode("utf-8")
    # mtime=0: identical content gives an identical file, i.e. no spurious git diffs
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as fh:
        fh.write(payload)


def read_golden(path: pathlib.Path) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return json.load(fh)


def golden_path(case: Case) -> pathlib.Path:
    return GOLDEN_DIR / f"{case.name}.json.gz"


def ids_golden_path(case: Case) -> pathlib.Path:
    return GOLDEN_DIR / f"{case.name}.ids.json.gz"


def loft_ids(path: pathlib.Path) -> dict:
    """The ids written by --loft: LOFT label per gene and the set of group ids."""
    root = etree.parse(str(path)).getroot()
    groups = root.find(NS + "groups")
    return {
        "toplevel": [g.get("og") for g in _children(groups)],
        "genes": sorted([g.get("id"), g.get("LOFT")] for g in groups.iter(NS + "geneRef")),
        "groups": sorted(g.get("id") for g in groups.iter(NS + "orthologGroup")),
    }


# ---------------------------------------------------------------------------
# structural checks
# ---------------------------------------------------------------------------

_schema = None


def schema_errors(path: pathlib.Path) -> list[str]:
    """Validate against orthoXML 0.5, ignoring the (non-standard) LOFT attributes."""
    global _schema
    if _schema is None:
        _schema = etree.XMLSchema(etree.parse(str(ORTHOXML_XSD)))
    doc = etree.parse(str(path))
    for el in doc.iter():
        for attr in LOFT_ATTRIBUTES:
            el.attrib.pop(attr, None)
    if _schema.validate(doc):
        return []
    return [f"{e.line}: {e.message}" for e in _schema.error_log]


def invariant_violations(path: pathlib.Path) -> list[str]:
    """Properties every gethogs output must satisfy, independent of the parameters."""
    root = etree.parse(str(path)).getroot()
    problems = []
    gene_ids = {g.get("id") for g in root.iter(NS + "gene")}

    all_taxa = set()
    parent_of = {}
    for t in root.iter(NS + "taxon"):
        all_taxa.add(t.get("id"))
        for c in _children(t):
            parent_of[c.get("id")] = t.get("id")

    def is_descendant(tax, anc):
        while tax in parent_of:
            tax = parent_of[tax]
            if tax == anc:
                return True
        return False

    seen = set()
    for ref in root.find(NS + "groups").iter(NS + "geneRef"):
        gid = ref.get("id")
        if gid not in gene_ids:
            problems.append(f"geneRef {gid} not declared in a <species> element")
        if gid in seen:
            problems.append(f"gene {gid} occurs in more than one place in <groups>")
        seen.add(gid)

    def check(el, enclosing_taxon):
        tag = _tag(el)
        if tag == "orthologGroup":
            tax = el.get("taxonId")
            if tax not in all_taxa:
                problems.append(f"orthologGroup with unknown taxonId {tax}")
            if enclosing_taxon is not None and not is_descendant(tax, enclosing_taxon):
                problems.append(f"orthologGroup at taxon {tax} nested in group at non-ancestral taxon {enclosing_taxon}")
            members = [c for c in _children(el) if _tag(c) != "property"]
            if len(members) < 2:
                problems.append(f"orthologGroup at taxon {tax} with fewer than two members")
            enclosing_taxon = tax
        elif tag == "paralogGroup" and len(_children(el)) < 2:
            problems.append("paralogGroup with fewer than two members")
        for c in _children(el):
            check(c, enclosing_taxon)

    for grp in _children(root.find(NS + "groups")):
        if _tag(grp) != "orthologGroup":
            problems.append(f"unexpected top-level element <{_tag(grp)}> in <groups>")
        check(grp, None)
    return problems


def nr_cogrouped_gene_pairs(path: pathlib.Path) -> int:
    """number of pairs of genes that are members of the same top-level HOG"""
    root = etree.parse(str(path)).getroot()
    sizes = [sum(1 for _ in g.iter(NS + "geneRef")) for g in _children(root.find(NS + "groups"))]
    return sum(n * (n - 1) // 2 for n in sizes)


def loft_violations(path: pathlib.Path) -> list[str]:
    """Consistency of the ids written by --loft."""
    root = etree.parse(str(path)).getroot()
    problems = []
    group_ids = set()
    for top in _children(root.find(NS + "groups")):
        og = top.get("og")
        if og is None:
            problems.append("top-level orthologGroup without og attribute")
            continue
        for el in top.iter(NS + "orthologGroup", NS + "geneRef"):
            label = el.get("og") if _tag(el) == "orthologGroup" else el.get("LOFT")
            if label is None or not label.startswith(og):
                problems.append(f"{_tag(el)} label {label!r} not within {og!r}")
            if _tag(el) == "orthologGroup":
                if el.get("id") in group_ids:
                    problems.append(f"duplicated orthologGroup id {el.get('id')}")
                group_ids.add(el.get("id"))
    return problems
