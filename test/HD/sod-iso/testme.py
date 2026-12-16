#!/usr/bin/env python3
######################################################################################
# Idefix MHD astrophysical code
#
# Source file test/HD/sod-iso/testme.py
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

name = "dump.0001.dmp"

# Order/ini matrix (mirrors testme.json): the base inis are plm, the *-limo3.ini
# ones limo3, and the *-ppm.ini ones ppm ([Grid] reconstruction, ADR 0004).
base_inis = ["idefix.ini", "idefix-hll.ini", "idefix-hllc.ini", "idefix-tvdlf.ini"]
plm_limo3_inis = base_inis + [
    "idefix-limo3.ini",
    "idefix-hll-limo3.ini",
    "idefix-hllc-limo3.ini",
    "idefix-tvdlf-limo3.ini",
]
ppm_inis = ["idefix-rk3-ppm.ini", "idefix-hllc-rk3-ppm.ini"]


def testMe(test, inifiles):
    test.configure()
    test.compile()
    # loop on all the ini files for this test (one binary runs every order now)
    for ini in inifiles:
        test.run(inputFile=ini)
        if test.init:
            test.makeReference(filename=name)
        test.standardTest()
        test.nonRegressionTest(filename=name)


test = tst.idfxTest(__file__)

if not test.all:
    if test.check:
        test.checkOnly(filename=name)
    else:
        testMe(test, plm_limo3_inis + ppm_inis)
else:
    test.noplot = True
    test.vectPot = False
    test.mpi = False
    test.single = False
    testMe(test, plm_limo3_inis + ppm_inis)

    # test in single precision (plm inis only)
    test.single = True
    testMe(test, base_inis)
