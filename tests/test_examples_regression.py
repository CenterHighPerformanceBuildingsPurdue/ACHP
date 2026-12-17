"""Golden-value regression tests for the example components and cycles.

Golden files in tests/golden/ were produced by ``python -m tests.harness``.
Regenerate them only when a change in results is intended, and say why in the
commit message.
"""

from __future__ import annotations

import json
import math

import pytest

from tests.harness import CASES, case_id, golden_path, run_case

# Golden values come from the original code on the pre-upgrade stack (CoolProp 6.6).
# CoolProp 8.1 moves a handful of outputs by up to 2.6e-5 relative: its iterative
# solves converge to slightly different last digits, which ACHP amplifies through
# small finite differences (e.g. cp_da from h(T+dT)-h(T)). Cycle solutions themselves
# converge to ~1e-9. 1e-4 covers that and still catches any real modelling change.
REL_TOL = 1e-4
ABS_TOL = 1e-8

# Examples that were already broken at the last upstream commit (3b276c6).
KNOWN_BROKEN = {
    "CycleTests/PHECycle.py": "imports DiscreteHEX, which is not in the repository",
    "CycleTests/SLHPTest.py": "secondary-loop HP solve leaves the saturation range",
    "CycleTests/VariableSpeedHP_ChargeTest.py": "charge-imposed solve reaches RH > 1 in HAPropsSI",
    "CycleTests/SampleCycles.py::SampleDXACSystem": "example passes the removed 'Ref' kwarg",
    "CycleTests/SampleCycles.py::SampleDXHPSystem": "example uses removed LineSetSupply",
    "CycleTests/SampleCycles.py::SampleSecondaryLoopSystem": "example passes the removed 'Ref' kwarg",
    "CycleTests/SampleCycles.py::SampleSecondaryLoopHPSystem": "secondary-loop HP solve leaves the saturation range",
}


def _params():
    for case in CASES:
        marks = []
        if case in KNOWN_BROKEN:
            marks.append(pytest.mark.xfail(reason=KNOWN_BROKEN[case], strict=True))
        if case.startswith("CycleTests/"):
            marks.append(pytest.mark.slow)
        yield pytest.param(case, id=case_id(case), marks=marks)


@pytest.mark.parametrize("case", list(_params()))
def test_example_matches_golden(case, tmp_path):
    outputs = run_case(case, tmp_path)
    golden = json.loads(golden_path(case).read_text())

    assert set(outputs) == set(golden), (
        f"output keys changed: missing={sorted(set(golden) - set(outputs))[:10]} "
        f"new={sorted(set(outputs) - set(golden))[:10]}"
    )
    mismatches = []
    for key, expected in golden.items():
        actual = outputs[key]
        if isinstance(expected, str) or isinstance(actual, str):  # nan / inf
            if str(actual) != str(expected):
                mismatches.append((key, expected, actual))
        elif not math.isclose(actual, expected, rel_tol=REL_TOL, abs_tol=ABS_TOL):
            mismatches.append((key, expected, actual))
    assert not mismatches, "\n".join(
        f"{k}: expected {e!r}, got {a!r}" for k, e, a in mismatches[:25]
    ) + f"\n({len(mismatches)} of {len(golden)} outputs differ)"
