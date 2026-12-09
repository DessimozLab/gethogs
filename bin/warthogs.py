#!/usr/bin/env python
"""Backwards compatible launcher for running GETHOGs from a source checkout.

Installing the package provides the ``warthogs`` / ``warthogs.py`` commands;
``python -m gethogs`` works as well.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from gethogs.cli import main  # noqa: E402

if __name__ == "__main__":
    main()
