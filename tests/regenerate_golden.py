"""(Re)create the golden files in ``tests/data/golden``.

Only do this when a change of the results is intended, and review the effect
(e.g. number of groups) before committing the new files. Each case is run
several times to make sure its canonical form is reproducible.

    python tests/regenerate_golden.py [case-name ...]

Set $GETHOGS_CMD to run a different gethogs installation, e.g. an old release:
    GETHOGS_CMD="/path/to/venv/bin/python /path/to/venv/bin/warthogs.py" python tests/regenerate_golden.py
"""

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
        for case in ou.CASES:
            if not case.deterministic or (selected and case.name not in selected):
                continue
            results = []
            for i in range(REPEATS):
                out = tmp / f"{case.name}.{i}.orthoxml"
                proc = ou.run_gethogs(case.argv(datasets[case.dataset], out), cwd=tmp)
                if proc.returncode != 0:
                    sys.exit(f"{case.name} failed:\n{proc.stderr}")
                problems = ou.invariant_violations(out) + ou.schema_errors(out)
                if problems:
                    sys.exit(f"{case.name} violates invariants:\n" + "\n".join(problems[:20]))
                results.append(ou.canonical(out))
            if any(r != results[0] for r in results[1:]):
                sys.exit(f"{case.name} is not reproducible; mark it deterministic=False")
            ou.write_golden(results[0], ou.golden_path(case))
            print(f"{case.name}: {len(results[0]['groups'])} top-level groups")


if __name__ == "__main__":
    main(set(sys.argv[1:]))
