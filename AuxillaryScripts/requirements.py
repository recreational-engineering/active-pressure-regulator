# -*- coding: utf-8 -*-
# PEP8 Naming Convention:
# Module Name = lower_case
# Class Name = CapWords
# Function Name = lower_case
# Variable Name = lower_case
# mixedCase is depreciated by convention!

""" Active Pressure Regulator Requirements Calculation """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import math
import CoolProp.CoolProp as CP

import numpy as np
import matplotlib.pyplot as plt

# Config
pressurant = 'Nitrogen'
oxidizer = 'Oxygen'
fuel = 'Ethanol'
Cd_p = 1
dmdt_ox = 1 # kg/s
dmdt_f = 0.72 # kg/s
p_hp_tank_max = 350 # bar
p_hp_tank_min = 150 # bar
p_prop_tank = 50 # bar
T_amb = 300 # K
T_ox = 150 # K
R = 8.314

## structure
# dmdt_propellant & density(T, p) -> dVdt_propellant (if LOX is warm dVdt is a lot higher for same dmdt requirement)
# dVdt_propellant = dVdt_pressurant (for each propellant tank individually)
# dVdt_pressurant & T and p of the nitrogen -> dmdt_pressurant for each propellant tank
# T and p of the nitrogen -> start at high pressure tank with ambient temperature and 300bar let coolprop calculate enthalpy inside high pressure tank
# -> from high pressure enthalpy and propellant tank pressure we can get nitrogen expansion temperature with cool prop


# Pressurant properties
rho_p_hp = CP.PropsSI('D', 'T', T_amb, 'P', p_hp_tank_min*1e5, pressurant)
h_p_hp = CP.PropsSI('H', 'T', T_amb, 'P', p_hp_tank_min*1e5, pressurant) # pressurant enthalpy in high pressure tank
c_p_p = CP.PropsSI('C', 'T', T_amb, 'P', p_prop_tank*1e5, pressurant)
c_v_p = CP.PropsSI('O', 'T', T_amb, 'P', p_prop_tank*1e5, pressurant)
gamma_p = c_p_p / c_v_p
M_p = CP.PropsSI(pressurant, 'molemass')
R = CP.PropsSI(pressurant, 'gas_constant') # gives universal gas constant not specific
R_p = R / M_p
dp = p_hp_tank_min - p_prop_tank
SG = CP.PropsSI('D', 'T', 273+16, 'P', p_hp_tank_max*1e5, pressurant) / CP.PropsSI('D', 'T', 273+16, 'P', 1e5, 'Water')

# LOX flow
rho_ox = CP.PropsSI('D', 'T', T_ox, 'P', p_prop_tank*1e5, oxidizer)
T_p_ox = CP.PropsSI('T', 'H', h_p_hp, 'P', p_prop_tank*1e5, pressurant) # pressurant temperature after expansion to propellant tank temperature
rho_p_ox = CP.PropsSI('D', 'T', (T_p_ox + T_ox) / 2, 'P', p_prop_tank*1e5, pressurant)
dVdt_ox = dmdt_ox / rho_ox # m^3/s
dVdt_p_ox_m3h = dVdt_ox * 3600 # m^3/h
dmdt_p_ox = dVdt_ox * rho_p_ox
A_p_ox_min = dmdt_p_ox /(Cd_p * math.sqrt(gamma_p * rho_p_hp * p_hp_tank_min*1e5 * (2/(gamma_p + 1))**((gamma_p + 1)/(gamma_p - 1)) )) # https://en.wikipedia.org/wiki/Choked_flow
d_p_ox_min = math.sqrt(A_p_ox_min * 4 / math.pi)
Kv_ox = dVdt_ox * 3600 * math.sqrt(1e5 * rho_p_hp / (dp*1e5 * 1000))

# Fuel flow
rho_f = CP.PropsSI('D', 'T', T_amb, 'P', p_prop_tank*1e5, fuel)
rho_p_f = CP.PropsSI('D', 'H', h_p_hp, 'P', p_prop_tank*1e5, pressurant)
dVdt_f = dmdt_f / rho_f # m^3/s
dmdt_p_f = dVdt_f * rho_p_f
A_p_f_min = dmdt_p_f /(Cd_p * math.sqrt(gamma_p * rho_p_hp * p_hp_tank_min*1e5 * (2/(gamma_p + 1))**((gamma_p + 1)/(gamma_p - 1)) ))
d_p_f_min = math.sqrt(A_p_f_min * 4 / math.pi)
Kv_f = dVdt_f * 3600 * math.sqrt(1e5 * rho_p_hp / (dp*1e5 * 1000))

# Total pressurant flow
dmdt_p_tot = dmdt_p_ox + dmdt_p_f
A_p_tot_min = dmdt_p_tot /(Cd_p * math.sqrt(gamma_p * rho_p_hp * p_hp_tank_min*1e5 * (2/(gamma_p + 1))**((gamma_p + 1)/(gamma_p - 1)) ))
d_p_tot_min = math.sqrt(A_p_tot_min * 4 / math.pi)

# limit flow
d_max = 0.0044 # 6mm pipe
A_max = math.pi * d_max**2 / 4
rho_p_hp_max = CP.PropsSI('D', 'T', T_amb, 'P', p_hp_tank_max*1e5, pressurant)
dmdt_max = A_max * Cd_p * math.sqrt(gamma_p * rho_p_hp_max * p_hp_tank_max*1e5 * (2/(gamma_p + 1))**((gamma_p + 1)/(gamma_p - 1)) )
SF = dmdt_max / max(dmdt_p_f, dmdt_p_ox)

# safety vent Kv
dmdt_safety = 1.16 # based on max 6mm pipe flow
p_safety = 50*1e5 * 1.25
dp_safety = p_safety - 1e5
h_p_hp_max = CP.PropsSI('H', 'T', T_amb, 'P', p_hp_tank_max*1e5, pressurant)
rho_safety = CP.PropsSI('D', 'H', h_p_hp_max, 'P', p_safety, pressurant)
dVdt_safety = dmdt_safety / rho_safety # m^3 / s
dVdt_safety_m3h = dVdt_safety * 3600
SG_safety = CP.PropsSI('D', 'T', 293, 'P', p_safety, pressurant) / CP.PropsSI('D', 'T', 293, 'P', 1e5, 'Water')
c_p_safety = CP.PropsSI('C', 'H', h_p_hp_max, 'P', p_safety, pressurant)
c_v_safety = CP.PropsSI('O', 'H', h_p_hp_max, 'P', p_safety, pressurant)
gamma_safety = c_p_safety / c_v_safety
Kv_safety = dVdt_safety_m3h * math.sqrt(1e5 * rho_safety / (dp_safety * 1000))
Cd_safety = 0.6
A_safety = dmdt_safety /( Cd_safety * math.sqrt(gamma_p * rho_safety * p_safety * (2/(gamma_p + 1))**((gamma_p + 1)/(gamma_p - 1)) ))
d_safety = math.sqrt(A_safety * 4 / math.pi)

# dynamic pressure ratio
dmdt_max = 0.15
d = 0.010
A = math.pi * d**2 / 4
dVdt = dmdt_max / rho_p_f
v = dVdt / A
p_dyn = 0.5 * rho_p_f * v**2

# nasa method (lower results) https://www.grc.nasa.gov/www/k-12/airplane/mflchk.html
