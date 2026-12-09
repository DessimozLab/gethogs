GETHOGs: A Tool to Infer Hierarchical Orthologous Groups (HOGs)
===============================================================

GETHOGs infers hierarchical orthologous groups (HOGs) from pairwise orthology
relations and a reference species tree. The tree is traversed bottom-up; at
every ancestral level the HOGs of the child levels are merged where they are
sufficiently supported by orthology relations. The result is written as
`orthoXML <https://orthoxml.org>`_.

GETHOGs is the bottom-up HOG inference used by `OMA standalone
<https://omabrowser.org/standalone/>`_.

If you use GETHOGs, please cite:

    Clément-Marie Train, Natasha M. Glover, Gaston H. Gonnet, Adrian M. Altenhoff,
    Christophe Dessimoz. *Orthologous Matrix (OMA) algorithm 2.0: more robust to
    asymmetric evolutionary rates and more scalable hierarchical orthologous group
    inference.* Bioinformatics 33(14):i75–i82 (2017).
    https://doi.org/10.1093/bioinformatics/btx229


Installation
------------

GETHOGs requires Python 3.9 or newer.

.. code-block:: sh

   pip install gethogs

This installs the command line tool ``warthogs`` (also available as
``warthogs.py`` and ``python -m gethogs``).


Usage
-----

Typical invocation on the output of an OMA standalone run:

.. code-block:: sh

   warthogs -t standalone \
            -i Output/PairwiseOrthologs \
            -s Output/LineageSpeciesTree.nwk \
            -m pair -p 65 --loft \
            -o Output/HierarchicalGroups.orthoxml

Main options (see ``warthogs --help`` for all of them):

``-i/--input``
    Folder with the pairwise orthologs.
``-t/--type``
    Layout of the input folder:

    * ``standalone`` (default): files ``<GENOME1>-<GENOME2>.txt`` in the input
      folder, and ``Map-SeqNum-ID.txt`` in its parent folder (as produced by
      OMA standalone). Genome names must not contain ``-``.
    * ``oma``: files ``<GENOME1>/<GENOME2>.orth.txt.gz`` as produced by the OMA
      production pipeline; requires ``-g/--genome_info``.

    In both cases the first two tab-separated columns of a relation file hold
    the sequence numbers (starting at 1) of the two orthologous genes; lines
    starting with ``#`` are ignored.
``-s/--species_tree``
    Species tree in newick format; its leaves must match the genome names.
``-m/--merge_method`` and ``-p/--parameter``
    ``pair`` merges two HOGs if at least ``p`` percent of all possible
    orthologous relations between them are present. ``update`` merges the best
    supported pair first and re-evaluates the scores after every merge.
``-k/--paralogs``
    Optional folder with pairwise paralogs (same layout as ``-i``); with
    ``-m pair`` they count as evidence against merging.
``--loft``
    Annotate every group with a LOFT/HOG id (``id`` and ``og`` attributes on
    ``orthologGroup``, ``LOFT`` on ``geneRef``). Note that these attributes are
    not part of the orthoXML 0.5 schema.
``-o/--output``
    Output orthoXML file.


Development
-----------

.. code-block:: sh

   git clone https://github.com/DessimozLab/gethogs.git && cd gethogs
   python -m venv .venv && . .venv/bin/activate
   pip install -e . --group dev      # requires pip >= 25.1; or: uv sync
   pre-commit install
   pytest

The test suite runs the command line tool end-to-end on

* the output of an OMA standalone 2.8.0 run on 16 archaea
  (``tests/data/oma_standalone_archaea.tar.xz``), whose HOGs must be reproduced
  exactly, and
* a small synthetic dataset (``tests/data/toy``) exercising paralogs, the
  dynamic threshold and multifurcations,

and compares the results with golden files in ``tests/data/golden``. The
comparison uses a canonical form of the orthoXML that ignores element order and
ids, so that changes of the grouping are reported separately from changes of the
LOFT ids, which are pinned by their own golden files. The output is required to
be byte-identical between runs. If a change of the results is intended,
regenerate the golden files with ``python tests/regenerate_golden.py`` and
review the difference.

Releases are made by bumping the version with ``bump-my-version bump
<major|minor|patch>`` and pushing the resulting ``v*`` tag; GitHub Actions
runs the tests and publishes the package to PyPI.


License
-------

MIT, see ``LICENSE.txt``.
