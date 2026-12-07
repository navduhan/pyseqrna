#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyMMG`` Custom Exceptions Module.

Defines ``PyMMGError`` for errors encountered during Multimapped Gene Group (MMG)
annotation indexing, BAM streaming, subgroup collapsing, or sequence export.

:Created: May 20, 2021
:Updated: March 19, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""


class PyMMGError(Exception):
    """Exception raised for errors during ``PyMMG`` multimapped gene group analysis."""


__author__ = "Naveen Duhan"
