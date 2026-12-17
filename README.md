# ACHP
A python-based air conditioning and heat pump system model v1.5

This version uses CoolProp v6.x

The documention is available on ReadTheDocs: [![Go to the docs](https://img.shields.io/badge/docs-latest-brightgreen.svg?style=flat)](http://achp.readthedocs.io/en/latest/)

Please help us improve ACHP model by submiting any issues [here](https://github.com/TSTK/ACHP/issues)

## Development

```bash
pip install -e ".[dev]"
pytest                 # golden-value regression tests for the example components and cycles
pytest -m "not slow"   # components only
ruff check .
```

The wxPython GUI:

```bash
pip install -e ".[gui]"
cd GUI && python ACHPGUI.py
```

Standalone apps for Windows, macOS and Linux are built with PyInstaller by the
`Build GUI apps` workflow (on demand, and attached to a draft release for `v*` tags).
To build one locally:

```bash
pip install -e ".[gui,package]"
pyinstaller packaging/ACHP.spec       # dist/ACHP.app on macOS, dist/ACHP/ elsewhere
dist/ACHP.app/Contents/MacOS/ACHP --selftest
```

The apps are not code-signed, so macOS Gatekeeper and Windows SmartScreen warn on first launch.

`tests/golden/` holds outputs of the example scripts. Regenerate them with `python -m tests.harness` only when a change in results is intended, and say why in the commit message.
