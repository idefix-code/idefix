#!/usr/bin/env python3
######################################################################################
# Idefix MHD astrophysical code
#
# Source file test/MHD/OrszagTang/testme.py
#
# Last modified : 12/2026
#
# Copyright(C) by :
# - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
# - Clément Robert <clement.robert@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2026)
# and other code contributors
#
# Licensed under CeCILL 2.1 License, see COPYING for more information
######################################################################################

"""

@author: glesur
"""

import os
import sys

sys.path.append(os.getenv("IDEFIX_DIR"))

import pytools.idfx_test as tst

tolerance = 1e-12

# Order/ini matrix (mirrors testme.json): the base inis are plm, the *-limo3.ini /
# *-ppm.ini ones limo3 / ppm ([Grid] reconstruction, ADR 0004).
base_inis = [
    "idefix.ini",
    "idefix-hll.ini",
    "idefix-hlld-arithmetic.ini",
    "idefix-hlld-hll.ini",
    "idefix-hlld-hlld.ini",
    "idefix-hlld-uct0.ini",
    "idefix-hlld.ini",
    "idefix-tvdlf.ini",
]
order_inis = [
    ini.replace(".ini", f"-{rec}.ini") for ini in base_inis for rec in ("limo3", "ppm")
]


def testMe(test, inifiles):
    test.configure()
    test.compile()
    for ini in inifiles:
        mytol = tolerance
        test.run(inputFile=ini)
        if test.init and not test.mpi:
            test.makeReference(filename="dump.0001.dmp")
        if test.single:
            mytol = 1e-5
        test.nonRegressionTest(filename="dump.0001.dmp", tolerance=mytol)


test = tst.idfxTest(__file__)
if not test.dec:
    test.dec = ["2", "2"]
if not test.all:
    if test.check:
        test.checkOnly(filename="dump.0001.dmp", tolerance=tolerance)
    else:
        testMe(test, base_inis + order_inis)
else:
    test.noplot = True
    # plm and limo3/ppm inis (one binary runs every order now), serial and mpi
    for inis in (base_inis, order_inis):
        test.vectPot = False
        test.single = False
        test.mpi = False
        testMe(test, inis)
        test.mpi = True
        testMe(test, inis)
    # single precision validation (plm inis only)
    test.mpi = False
    test.single = True
    testMe(test, base_inis)
    # Vector potential validation (plm inis only)
    test.single = False
    test.vectPot = True
    testMe(test, base_inis)
