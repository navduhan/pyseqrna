#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SLURM Array Worker Entry Point for ``python -m pyseqrna.modules.quantification.pyfeatcount``.

:Created: January 27, 2026
:Updated: October 18, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from .quantifier import main

__author__ = "Naveen Duhan"

if __name__ == "__main__":
    raise SystemExit(main())
