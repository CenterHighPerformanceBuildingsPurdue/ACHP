"""Tests for the wxPython GUI in GUI/.

Skipped when wxPython is not installed (``pip install -e .[gui]``). They build the
main window without starting the event loop, so no interaction is needed, but
wxPython still needs a display (on Linux, run under xvfb).
"""

from __future__ import annotations

import contextlib
import io
import math
import os
import sys

import pytest

wx = pytest.importorskip("wx")

from ACHP.Cycle import DXCycleClass  # noqa: E402
from tests.harness import REPO_ROOT  # noqa: E402

GUI_DIR = REPO_ROOT / "GUI"
DEFAULT_CFG = GUI_DIR / "configs" / "Default.cfg"


@pytest.fixture(scope="module")
def _frame(tmp_path_factory):
    old_cwd = os.getcwd()
    for p in (str(REPO_ROOT), str(GUI_DIR)):
        if p not in sys.path:
            sys.path.insert(0, p)
    # Run from an unrelated folder: the GUI must find its resources by itself
    os.chdir(tmp_path_factory.mktemp("cwd"))
    app = wx.App(False)
    import ACHPMainFrame

    with contextlib.redirect_stdout(io.StringIO()):
        frame = ACHPMainFrame.ACHPMainFrame(None, -1)
    yield frame
    for w in wx.GetTopLevelWindows():
        w.Destroy()
    wx.SafeYield()  # let pending destroys run while the App still exists
    del app
    os.chdir(old_cwd)


@pytest.fixture
def gui(_frame):
    """The main window, reset to configs/Default.cfg; errors are recorded, not shown."""
    with contextlib.redirect_stdout(io.StringIO()):
        _frame.ReadConfigFile(file=str(DEFAULT_CFG))
    _frame.run_errors = []
    _frame.ShowRunError = _frame.run_errors.append
    if hasattr(_frame, "Cycle"):
        del _frame.Cycle
    return _frame


def run(frame):
    with contextlib.redirect_stdout(io.StringIO()):
        frame.RunCode()
    assert frame.run_errors == []


def read_cfg(path=DEFAULT_CFG):
    cfg = {}
    for line in path.read_text().splitlines():
        name, _, value = line.partition(":")
        cfg[name.strip()] = value.strip()
    return cfg


def hand_built_dx_cycle(mode):
    """The Default.cfg system, written out the way the example scripts build cycles."""
    c = {k: v for k, v in read_cfg().items()}
    num = lambda k: float(c[k])  # noqa: E731

    Cycle = DXCycleClass()
    Cycle.Verbosity = 0
    Cycle.Mode = mode
    Cycle.ImposedVariable = "Subcooling"
    Cycle.DT_sc_target = num("txtCycleSubcooling")
    Cycle.Charge_target = num("txtCycleCharge")
    Cycle.Ref = c["cmbRefrigerant"]
    Cycle.Backend = "HEOS"
    Cycle.Oil = "POE32"
    Cycle.shell_pressure = "low-pressure"
    Cycle.EvapSolver = Cycle.CondSolver = "Moving-Boundary"
    Cycle.EvapType = Cycle.CondType = "Fin-tube"
    Cycle.CycleType = "DX"
    Cycle.Update()
    Cycle.ChargeMethod, Cycle.C, Cycle.K, Cycle.w_ref = "One-point", 0, 0, 0

    Cycle.Compressor.Update(
        M=[num(f"txtCompM{i}") for i in range(1, 11)],
        P=[num(f"txtCompP{i}") for i in range(1, 11)],
        Ref=Cycle.Ref, Oil=Cycle.Oil, shell_pressure=Cycle.shell_pressure,
        fp=num("txtCompfp"), Vdot_ratio=num("txtCompVdot_ratio"), V_oil_sump=0, Verbosity=0,
    )

    def coil(HX, prefix):
        HX.Fins.Air.Vdot_ha = num(f"txt{prefix}AirVdot")
        HX.Fins.Air.Tdb = HX.Fins.Air.Tmean = num(f"txt{prefix}AirTdb")
        HX.Fins.Air.p = 1000 * num(f"txt{prefix}Airp")  # GUI field is kPa
        HX.Fins.Air.RH = HX.Fins.Air.RHmean = num(f"txt{prefix}AirRH")
        HX.Fins.Air.FanPower = num(f"txt{prefix}Power")
        HX.Fins.Tubes.NTubes_per_bank = int(num(f"txt{prefix}TubesNtubes"))
        HX.Fins.Tubes.Nbank = int(num(f"txt{prefix}TubesNbank"))
        HX.Fins.Tubes.Ncircuits = int(num(f"txt{prefix}TubesNcircuit"))
        HX.Fins.Tubes.Ltube = num(f"txt{prefix}TubesL")
        HX.Fins.Tubes.OD = num(f"txt{prefix}TubesOD")
        HX.Fins.Tubes.ID = num(f"txt{prefix}TubesID")
        HX.Fins.Tubes.Pl = num(f"txt{prefix}TubesPl")
        HX.Fins.Tubes.Pt = num(f"txt{prefix}TubesPt")
        HX.Fins.Tubes.kw = 237
        HX.Fins.Fins.FPI = num(f"txt{prefix}FinFPI")
        HX.Fins.Fins.Pd = num(f"txt{prefix}Finpd")
        HX.Fins.Fins.xf = num(f"txt{prefix}Finxf")
        HX.Fins.Fins.t = num(f"txt{prefix}Fint")
        HX.Fins.Fins.k_fin = num(f"txt{prefix}Fink")
        HX.FinsType = "WavyLouveredFins"
        HX.Verbosity = 0

    outdoor, indoor = (Cycle.Condenser, Cycle.Evaporator) if mode == "AC" else (Cycle.Evaporator, Cycle.Condenser)
    coil(outdoor, "Condenser")
    coil(indoor, "CoolingCoil")
    Cycle.Evaporator.DT_sh = num("txtCycleDTsh")
    Cycle.ExpDev.Update(ExpType="Ideal")

    line = dict(L=num("txtLineSetL"), k_tube=num("txtLineSetTubek"), t_insul=num("txtLineSetInsult"),
                k_insul=num("txtLineSetInsulk"), T_air=num("txtLineSetT_air"), h_air=num("txtLineSeth_air"),
                LineSetOption="On")
    Cycle.LineSetLiquid.Update(**line)
    Cycle.LineSetLiquid.OD, Cycle.LineSetLiquid.ID = num("txtLineSetOD_supply"), num("txtLineSetID_supply")
    Cycle.LineSetSuction.Update(**line)
    Cycle.LineSetSuction.OD, Cycle.LineSetSuction.ID = num("txtLineSetOD_return"), num("txtLineSetID_return")
    Cycle.LineSetDischarge.Update(L=0.3, k_tube=0.19, t_insul=0, k_insul=0.036, T_air=297, h_air=1e-10,
                                  LineSetOption="Off")
    Cycle.LineSetDischarge.OD, Cycle.LineSetDischarge.ID = 0.009525, 0.007986

    with contextlib.redirect_stdout(io.StringIO()):
        Cycle.PreconditionedSolve()
    return Cycle


@pytest.mark.parametrize("mode, selection", [("AC", "Cooling Mode"), ("HP", "Heating Mode")])
def test_dx_cycle_matches_hand_built_cycle(gui, mode, selection):
    gui.radCycleMode.SetStringSelection(selection)
    run(gui)
    expected = hand_built_dx_cycle(mode)
    for attr in ("COP", "COSP", "Capacity", "Charge", "Tdew_evap", "Tdew_cond"):
        assert math.isclose(getattr(gui.Cycle, attr), getattr(expected, attr), rel_tol=1e-9), attr
    assert float(gui.txtCycleCOP.GetValue()) == pytest.approx(gui.Cycle.COP, abs=1e-3)


def test_secondary_loop_cooling_plate_ihx_solves(gui):
    gui.optSecFluid.SetValue(True)
    gui.cmbSecFluid.SetValue("EG-20%")
    gui.optIHXUsePHE.SetValue(True)
    gui.ChangeSystemType()
    run(gui)
    assert gui.Cycle.CycleType == "Secondary"
    assert 1 < gui.Cycle.COP < 10
    assert gui.txtCycleMainFreezeProtection.GetValue().startswith("265.")  # MEG-20% freezes near -8 C


def test_solver_failure_shows_error_instead_of_raising(gui, monkeypatch):
    def fail(self):
        raise ValueError("solver exploded")

    monkeypatch.setattr(DXCycleClass, "PreconditionedSolve", fail)
    with contextlib.redirect_stdout(io.StringIO()):
        gui.RunCode()
    assert len(gui.run_errors) == 1 and "solver exploded" in gui.run_errors[0]


def test_parametric_study_writes_one_row_per_point(gui, tmp_path):
    out = tmp_path / "para.csv"
    gui.radSolverSelect.SetStringSelection("Parametric Study")
    for i in range(1, 5):
        getattr(gui, f"chkParaVariable{i}").SetValue(i == 1)
    gui.cmbParaVariable1.SetValue("Cond. air inlet temp")
    gui.txtParaVariable1Min.SetValue("305")
    gui.txtParaVariable1Max.SetValue("310")
    gui.txtParaVariable1N.SetValue("2")
    gui.txtParaPath.SetValue(str(out))
    gui.ChangeSolverMethod()
    run(gui)
    lines = out.read_text().splitlines()
    assert len(lines) == 5  # title, names, units, then one row per point
    assert [float(row.split(",")[0]) for row in lines[3:]] == [305.0, 310.0]


def test_ph_plot_uses_consistent_pressure_units(gui):
    run(gui)
    ys = [y for line in gui.pltPh.axes.get_lines() for y in line.get_ydata()]
    # Everything is in kPa: the R410A dome tops out near 4900 kPa. The pre-port
    # plot mixed the dome in kPa with cycle pressures in Pa (~1e6).
    assert 100 < min(ys) and max(ys) < 5000


def test_config_file_round_trip(gui, tmp_path):
    cfg = tmp_path / "saved.cfg"
    gui.txtCycleDTsh.SetValue("7.5")
    gui.txtParaPath.SetValue(r"C:\runs\para.csv")  # values may contain ':'
    gui.WriteConfigFile(fName=str(cfg), OverWrite=True)
    gui.txtCycleDTsh.SetValue("1")
    with contextlib.redirect_stdout(io.StringIO()):
        gui.ReadConfigFile(file=str(cfg))
    assert gui.txtCycleDTsh.GetValue() == "7.5"
    assert gui.txtParaPath.GetValue() == r"C:\runs\para.csv"


@pytest.mark.parametrize("handler", [
    "SelectLineSetSupplyTube", "SelectLineSetReturnTube", "SelectCoolingCoilTube",
    "ShowCoolingCoilCircuits", "ShowCondenserCircuits", "ARIMapInfo", "openSchematic",
])
def test_auxiliary_windows_open(gui, handler):
    if handler == "openSchematic":
        run(gui)  # the schematic draws the last solved cycle
    before = {w.GetId() for w in wx.GetTopLevelWindows()}
    getattr(gui, handler)(None)
    opened = [w for w in wx.GetTopLevelWindows() if w.GetId() not in before]
    assert opened
    for w in opened:
        w.Destroy()
