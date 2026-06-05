# -*- coding: utf-8 -*-
# PEP8 Naming Convention:
# Module Name = lower_case
# Class Name = CapWords
# Function Name = lower_case
# Variable Name = lower_case
# mixedCase is depreciated by convention!

""" Active Pressure Regulator System Stiffness Calculation
 - Calculates tank pressure change rate from given flight system parameters
 - Dimensions proof of concept system that displays same dynamics
 """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import math
import CoolProp.CoolProp as CP

import numpy as np
import matplotlib.pyplot as plt

# Config
# shared parameters
pressurant = 'Nitrogen'
dmdt_p = 0.15 # kg/s
T_amb = 300 # K
# flight parameters
p_hp_tank_max = 300 # bar
p_hp_tank_min = 100 # bar
p_prop_tank = 60 # bar
V_hp_tank = 12 # L
V_prop_tank = 18 # L
V_ratio_prop_ullage = 0.1
# proof of concept parameters
p_hp_tank_poc = 9 # bar
p_lp_tank_poc = 3 # bar


### calc
## full scale system
# hp tank
rho_hp_tank = CP.PropsSI('D', 'T', T_amb, 'P', p_hp_tank_max*1e5, pressurant)
c_p_p = CP.PropsSI('C', 'T', T_amb, 'P', p_hp_tank_max*1e5, pressurant)
c_v_p = CP.PropsSI('O', 'T', T_amb, 'P', p_hp_tank_max*1e5, pressurant)
gamma_hp_tank = c_p_p / c_v_p
bulk_modulus_hp_tank = p_hp_tank_max * 1e5 * gamma_hp_tank
dpdt_hp_tank = 1e-5 * dmdt_p * bulk_modulus_hp_tank /(V_hp_tank * 1e-3 * rho_hp_tank) # bar/s

# lp tank
rho_prop_tank = CP.PropsSI('D', 'T', T_amb, 'P', p_prop_tank*1e5, pressurant)
c_p_p = CP.PropsSI('C', 'T', T_amb, 'P', p_prop_tank*1e5, pressurant)
c_v_p = CP.PropsSI('O', 'T', T_amb, 'P', p_prop_tank*1e5, pressurant)
gamma_prop_tank = c_p_p / c_v_p
bulk_modulus_prop_tank = p_prop_tank * 1e5 * gamma_prop_tank
dpdt_lp_tank = 1e-5 * dmdt_p * bulk_modulus_prop_tank /(V_prop_tank * V_ratio_prop_ullage * 1e-3 * rho_prop_tank) # bar/s

## proof of concept system ideal
# hp tank
rho_hp_tank_poc = CP.PropsSI('D', 'T', T_amb, 'P', p_hp_tank_poc*1e5, pressurant)
c_p_p = CP.PropsSI('C', 'T', T_amb, 'P', p_hp_tank_poc*1e5, pressurant)
c_v_p = CP.PropsSI('O', 'T', T_amb, 'P', p_hp_tank_poc*1e5, pressurant)
gamma_hp_tank_poc = c_p_p / c_v_p
bulk_modulus_hp_tank_poc = p_hp_tank_poc * 1e5 * gamma_hp_tank_poc
V_hp_tank_poc = 1e-5 * dmdt_p * bulk_modulus_hp_tank_poc / (dpdt_hp_tank * 1e-3 * rho_hp_tank_poc) # L
# lp tank
rho_lp_tank_poc = CP.PropsSI('D', 'T', T_amb, 'P', p_lp_tank_poc*1e5, pressurant)
c_p_p = CP.PropsSI('C', 'T', T_amb, 'P', p_lp_tank_poc*1e5, pressurant)
c_v_p = CP.PropsSI('O', 'T', T_amb, 'P', p_lp_tank_poc*1e5, pressurant)
gamma_lp_tank_poc = c_p_p / c_v_p
bulk_modulus_lp_tank_poc = p_lp_tank_poc * 1e5 * gamma_lp_tank_poc
V_lp_tank_poc = 1e-5 * dmdt_p * bulk_modulus_lp_tank_poc / (dpdt_lp_tank * 1e-3 * rho_lp_tank_poc) # L

## proof of concept system real
# hp tank
V_hp_tank_poc = 2.5
rho_hp_tank_poc = CP.PropsSI('D', 'T', T_amb, 'P', p_hp_tank_poc*1e5, pressurant)
c_p_p = CP.PropsSI('C', 'T', T_amb, 'P', p_hp_tank_poc*1e5, pressurant)
c_v_p = CP.PropsSI('O', 'T', T_amb, 'P', p_hp_tank_poc*1e5, pressurant)
gamma_hp_tank_poc = c_p_p / c_v_p
bulk_modulus_hp_tank_poc = p_hp_tank_poc * 1e5 * gamma_hp_tank_poc
dmdt_hp_poc = 0.007 #V_hp_tank_poc * dpdt_hp_tank * 1e-3 * rho_hp_tank_poc / (1e-5  * bulk_modulus_hp_tank_poc)
dpdt_hp_tank = dmdt_hp_poc * 1e-5 * bulk_modulus_hp_tank_poc / (V_hp_tank_poc * 1e-3 * rho_hp_tank_poc)
# lp tank
V_lp_tank_poc = 0.08
rho_lp_tank_poc = CP.PropsSI('D', 'T', T_amb, 'P', p_lp_tank_poc*1e5, pressurant)
c_p_p = CP.PropsSI('C', 'T', T_amb, 'P', p_lp_tank_poc*1e5, pressurant)
c_v_p = CP.PropsSI('O', 'T', T_amb, 'P', p_lp_tank_poc*1e5, pressurant)
gamma_lp_tank_poc = c_p_p / c_v_p
bulk_modulus_lp_tank_poc = p_lp_tank_poc * 1e5 * gamma_lp_tank_poc
dmdt_lp_poc = V_lp_tank_poc * dpdt_lp_tank * 1e-3 * rho_lp_tank_poc / (1e-5 * bulk_modulus_lp_tank_poc)
dpdt_lp_tank = dmdt_lp_poc * 1e-5 * bulk_modulus_lp_tank_poc / (V_lp_tank_poc * 1e-3 * rho_lp_tank_poc)
