"""Generate the small synthetic OMA-standalone-style dataset in ``tests/data/toy``.

The data is random (but seeded) and not biologically meaningful. It exists to
exercise code paths that the archaea reference run does not cover: pairwise
paralogs (``-k``), the dynamic threshold (``-d``; every leaf is at depth >= 2)
and a multifurcating ancestor.

Re-running this script overwrites the dataset; the golden files then need to be
regenerated with ``tests/regenerate_golden.py``.
"""

import itertools
import pathlib
import random

SPECIES_TREE = "(((ALPHA,BETA)AB,GAMMA)ABG,(DELTA,EPSIL,ZETA)DEZ)Root;"
SPECIES = ["ALPHA", "BETA", "GAMMA", "DELTA", "EPSIL", "ZETA"]
NR_FAMILIES = 40


def main(outdir: pathlib.Path) -> None:
    rng = random.Random(4242)
    # genes[species] -> list of family ids, index+1 is the sequence number
    genes = {sp: [] for sp in SPECIES}
    for fam in range(NR_FAMILIES):
        for sp in SPECIES:
            r = rng.random()
            copies = 0 if r < 0.1 else (1 if r < 0.75 else rng.choice((2, 3)))
            genes[sp].extend([fam] * copies)
    for sp in SPECIES:
        rng.shuffle(genes[sp])

    orth_dir = outdir / "PairwiseOrthologs"
    para_dir = outdir / "PairwiseParalogs"
    orth_dir.mkdir(parents=True, exist_ok=True)
    para_dir.mkdir(parents=True, exist_ok=True)

    with open(outdir / "Map-SeqNum-ID.txt", "w") as fh:
        fh.write("#Format: genome<tab>sequence number<tab>id<tab>is_main_isoform\n")
        for sp in SPECIES:
            for nr, fam in enumerate(genes[sp], start=1):
                fh.write(f"{sp}\t{nr}\t{sp}{nr:05d} | fam{fam}\tTrue\n")

    header = "# Format: Protein 1<tab>Protein 2<tab>Protein ID1<tab>ProteinID2<tab>Orthology type<tab>OMA group (if any)\n"
    for sp1, sp2 in itertools.combinations(SPECIES, 2):
        orth, para = [], []
        for i, f1 in enumerate(genes[sp1], start=1):
            for j, f2 in enumerate(genes[sp2], start=1):
                if f1 == f2:
                    if rng.random() < 0.85:
                        orth.append((i, j))
                    elif rng.random() < 0.5:
                        para.append((i, j))
                elif rng.random() < 0.003:
                    orth.append((i, j))  # spurious relation
        for folder, rels in ((orth_dir, orth), (para_dir, para)):
            with open(folder / f"{sp1}-{sp2}.txt", "w") as fh:
                fh.write(header)
                for i, j in rels:
                    fh.write(f"{i}\t{j}\t{sp1}{i:05d}\t{sp2}{j:05d}\tn:m\t0\n")

    (outdir / "species_tree.nwk").write_text(SPECIES_TREE + "\n")


if __name__ == "__main__":
    main(pathlib.Path(__file__).parent / "toy")
