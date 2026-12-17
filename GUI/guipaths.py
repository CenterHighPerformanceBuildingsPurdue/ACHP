"""Locations of the GUI's bundled resources, from source or from a frozen build.

Resources (images, configs, compressor maps, parametric variables, help) live next
to this file; PyInstaller puts them under ``sys._MEIPASS``.
"""

import os
import subprocess
import sys

FROZEN = getattr(sys, "frozen", False)

if FROZEN:
    RESOURCE_DIR = os.path.join(sys._MEIPASS, "GUI")
else:
    RESOURCE_DIR = os.path.dirname(os.path.abspath(__file__))


def resource(*parts):
    """Absolute path of a bundled resource, e.g. resource('imgs', 'Fins.png')"""
    return os.path.join(RESOURCE_DIR, *parts)


def user_dir(*parts):
    """
    Default folder for files the user saves. From source this is the folder in the
    GUI (as before); a frozen build's bundle may be read-only or temporary, so there
    it is the user's home folder.
    """
    if FROZEN:
        return os.path.expanduser("~")
    return resource(*parts)


def open_with_default_app(path):
    """Open a file (e.g. the help PDF) with the platform's default application"""
    if sys.platform.startswith("win"):
        os.startfile(path)
    elif sys.platform == "darwin":
        subprocess.Popen(["open", path])
    else:
        subprocess.Popen(["xdg-open", path])
