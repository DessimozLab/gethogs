"""(Re)create the golden files in ``tests/data/golden``.

Only do this when a change of the results is intended, and review the effect
(e.g. number of groups, changed LOFT ids) before committing the new files.
Each case is run several times with different hash seeds; the outputs must be
byte-identical.

    python tests/regenerate_golden.py [case-name ...]

Set $GETHOGS_CMD to run a different gethogs installation, e.g. an old release:
    GETHOGS_CMD="/path/to/venv/bin/python -m gethogs" python tests/regenerate_golden.py
"""

import os
import pathlib
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).parent))
import orthoxml_utils as ou  # noqa: E402

REPEATS = 3


def main(selected):
    with tempfile.TemporaryDirectory() as tmp:
        tmp = pathlib.Path(tmp)
        datasets = {"archaea": ou.extract_archaea(tmp / "archaea"), "toy": ou.TOY_DIR}
        for case in ou.CASES + [ou.OMA_REFERENCE_CASE]:
            if selected and case.name not in selected:
                continue
            contents = []
            for i in range(REPEATS):
                out = tmp / f"{case.name}.{i}.orthoxml"
                os.environ["PYTHONHASHSEED"] = str(i)  # inherited by the subprocess
                proc = ou.run_gethogs(case.argv(datasets[case.dataset], out), cwd=tmp)
                if proc.returncode != 0:
                    sys.exit(f"{case.name} failed:\n{proc.stderr}")
                problems = ou.invariant_violations(out) + ou.schema_errors(out)
                if problems:
                    sys.exit(f"{case.name} violates invariants:\n" + "\n".join(problems[:20]))
                contents.append(out.read_bytes())
            if any(c != contents[0] for c in contents[1:]):
                sys.exit(f"{case.name} is not reproducible")
            msg = case.name
            if case is not ou.OMA_REFERENCE_CASE:
                # the HOGs of the reference case are checked against the OMA output itself
                canonical = ou.canonical(out)
                ou.write_golden(canonical, ou.golden_path(case))
                msg += f": {len(canonical['groups'])} top-level groups"
            if "--loft" in case.args:
                ou.write_golden(ou.loft_ids(out), ou.ids_golden_path(case))
                msg += " (+ LOFT ids)"
            print(msg)


if __name__ == "__main__":
    main(set(sys.argv[1:]))
