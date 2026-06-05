""" Active Pressure Regulator Proof of Concept Wire Sizing """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import numpy as np

dU_max = 0.1 # V
P = 100 # W
U = 8.4 # V
I = P / U # A
R = dU_max / I # ohm
resistivity = 1.68e-8 # ohm * m
l = 1 # m
A = resistivity * l / R
d = 1000 * np.sqrt(A * 4 / np.pi)


