#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module execution entry point (`python -m pydiffexp`).

Features:
    - Delegates `python -m pydiffexp` invocations directly to `pydiffexp.cli.main`.

Configuration:
    - Standard Python package `__main__` hook.

Dependencies:
    - sys, pydiffexp.cli.

Classes / Functions / Exceptions:
    - Module script entry point.

:Created: March 26, 2026
:Updated: October 15, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import sys

from .cli import main

__author__ = "Naveen Duhan"

if __name__ == "__main__":
    sys.exit(main())
