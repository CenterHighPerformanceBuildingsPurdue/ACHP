# PyInstaller spec for the ACHP GUI: one-folder build, plus a .app bundle on macOS.
#   pip install -e ".[gui,package]"
#   pyinstaller packaging/ACHP.spec
# Output: dist/ACHP/ (Windows, Linux) or dist/ACHP.app (macOS).
import os
import sys
import tomllib

from PyInstaller.utils.hooks import collect_all, collect_submodules

ROOT = os.path.abspath(os.path.join(SPECPATH, ".."))  # noqa: F821 - defined by PyInstaller
GUI = os.path.join(ROOT, "GUI")
with open(os.path.join(ROOT, "pyproject.toml"), "rb") as f:
    VERSION = tomllib.load(f)["project"]["version"]

# The GUI finds these through GUI/guipaths.py (sys._MEIPASS/GUI/... when frozen)
datas = [(os.path.join(GUI, d), os.path.join("GUI", d)) for d in ("imgs", "configs", "comps", "parametric", "help")]

# CoolProp is a compiled extension with its own data; take all of it
cp_datas, cp_binaries, cp_hidden = collect_all("CoolProp")

a = Analysis(  # noqa: F821
    [os.path.join(GUI, "ACHPGUI.py")],
    pathex=[GUI, ROOT],
    datas=datas + cp_datas,
    binaries=cp_binaries,
    hiddenimports=cp_hidden + collect_submodules("ACHP"),
    excludes=["tkinter", "PyQt5", "PyQt6", "PySide2", "PySide6", "IPython", "pytest"],
)
pyz = PYZ(a.pure)  # noqa: F821

icon = os.path.join(GUI, "imgs", "sc.ico")
exe = EXE(  # noqa: F821
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="ACHP",
    console=False,
    icon=icon,
)
coll = COLLECT(exe, a.binaries, a.datas, name="ACHP")  # noqa: F821

if sys.platform == "darwin":
    app = BUNDLE(  # noqa: F821
        coll,
        name="ACHP.app",
        icon=icon,
        version=VERSION,
        info_plist={"NSHighResolutionCapable": True},
    )
