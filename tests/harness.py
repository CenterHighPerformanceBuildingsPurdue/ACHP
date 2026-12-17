"""Run ACHP example scripts / sample-system functions and harvest their outputs.

Every object left in the example's namespace that has an ``OutputList()`` method
(and every such object one attribute deep, e.g. ``Cycle.Evaporator``) is flattened
into ``{"<object>:<output name>": float}``.  These dictionaries are what the
golden-value regression tests compare.
"""

from __future__ import annotations

import contextlib
import io
import json
import math
import os
import runpy
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

REPO_ROOT = Path(__file__).resolve().parent.parent
GOLDEN_DIR = Path(__file__).resolve().parent / "golden"

# "path/to/script.py" runs the script as __main__;
# "path/to/module.py::func" calls func() and harvests the object it returns as "Cycle".
CASES = [
    "ComponentTests/CompressorTest.py",
    "ComponentTests/CondenserTest.py",
    "ComponentTests/CoolingCoilTest.py",
    "ComponentTests/EvaporatorTest.py",
    "ComponentTests/MCETest.py",
    "ComponentTests/MC_Cond_validation.py",
    "CycleTests/ACTest.py",
    "CycleTests/HPTest.py",
    "CycleTests/PHECycle.py",
    "CycleTests/SLACTest.py",
    "CycleTests/SLHPTest.py",
    "CycleTests/VariableSpeedHP.py",
    "CycleTests/VariableSpeedHP_ChargeTest.py",
    "CycleTests/SampleCycles.py::SampleDXACSystem",
    "CycleTests/SampleCycles.py::SampleDXHPSystem",
    "CycleTests/SampleCycles.py::SampleSecondaryLoopSystem",
    "CycleTests/SampleCycles.py::SampleSecondaryLoopHPSystem",
]


def case_id(case: str) -> str:
    return case.replace("/", "__").replace("::", "__").replace(".py", "")


def golden_path(case: str) -> Path:
    return GOLDEN_DIR / f"{case_id(case)}.json"


def _flatten(namespace: dict) -> dict:
    out: dict = {}

    def add(prefix, obj):
        try:
            rows = obj.OutputList()
        except Exception:  # noqa: BLE001 - e.g. an unused, never-configured component
            return
        for row in rows:
            name, _units, val = row[0], row[1], row[2]
            try:
                v = float(val)
            except (TypeError, ValueError):
                continue
            out[f"{prefix}:{name}"] = v if math.isfinite(v) else str(v)

    for key, obj in sorted(namespace.items()):
        if key.startswith("_") or isinstance(obj, type) or not hasattr(obj, "OutputList"):
            continue
        add(key, obj)
        for attr, sub in sorted(vars(obj).items()):
            if not isinstance(sub, type) and callable(getattr(sub, "OutputList", None)):
                add(f"{key}.{attr}", sub)
    return out


def run_case(case: str, workdir: Path | None = None) -> dict:
    """Run one case and return its flattened outputs."""
    script, _, func = case.partition("::")
    path = REPO_ROOT / script
    if str(REPO_ROOT) not in sys.path:
        sys.path.insert(0, str(REPO_ROOT))
    old_cwd = os.getcwd()
    if workdir is not None:
        os.chdir(workdir)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            if func:
                module_ns = runpy.run_path(str(path), run_name="achp_example")
                namespace = {"Cycle": module_ns[func]()}
            else:
                namespace = runpy.run_path(str(path), run_name="__main__")
    finally:
        os.chdir(old_cwd)
        import matplotlib.pyplot as plt

        plt.close("all")
    return _flatten(namespace)


def main(argv: list[str] | None = None) -> int:
    """Regenerate golden files: ``python -m tests.harness [case ...]``."""
    import tempfile

    cases = (argv if argv is not None else sys.argv[1:]) or CASES
    GOLDEN_DIR.mkdir(exist_ok=True)
    status = 0
    for case in cases:
        with tempfile.TemporaryDirectory() as tmp:
            try:
                outputs = run_case(case, Path(tmp))
            except Exception as exc:  # noqa: BLE001 - report and keep going
                print(f"FAIL {case}: {type(exc).__name__}: {exc}")
                status = 1
                continue
        golden_path(case).write_text(json.dumps(outputs, indent=1, sort_keys=True) + "\n")
        print(f"ok   {case}: {len(outputs)} outputs")
    return status


if __name__ == "__main__":
    raise SystemExit(main())
