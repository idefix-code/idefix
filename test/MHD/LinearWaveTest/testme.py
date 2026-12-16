#!/usr/bin/env python3
######################################################################################
# Idefix MHD astrophysical code
#
# Source file test/MHD/LinearWaveTest/testme.py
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

tolerance = 2e-13

# Order/ini matrix (mirrors testme.json): the base inis are plm, the *-limo3.ini /
# *-ppm.ini ones limo3 / ppm ([Grid] reconstruction, ADR 0004).
plm_inis = [
    "idefix-fast.ini",
    "idefix-slow.ini",
    "idefix-alfven.ini",
    "idefix-entropy.ini",
]
order_inis = [
    f"idefix-{wave}-{rec}.ini"
    for wave in ("fast", "slow", "alfven", "entropy")
    for rec in ("limo3", "ppm")
]


def testMe(test, inifiles):
    test.configure()
    test.compile()
    for ini in inifiles:
        mytol = tolerance
        test.run(inputFile=ini)
        if test.init and not test.mpi:
            test.makeReference(filename="dump.0001.dmp")
        test.standardTest()
        test.nonRegressionTest(filename="dump.0001.dmp", tolerance=mytol)


test = tst.idfxTest(__file__)
if not test.dec:
    test.dec = ["2", "2", "2"]
if not test.all:
    if test.check:
        test.checkOnly(filename="dump.0001.dmp", tolerance=tolerance)
    else:
        testMe(test, plm_inis + order_inis)
else:
    test.noplot = True
    test.single = False
    test.mpi = False
    testMe(test, plm_inis)
    test.mpi = True
    testMe(test, plm_inis)
    # limo3 and ppm (one binary runs every order now)
    test.mpi = False
    testMe(test, order_inis)
