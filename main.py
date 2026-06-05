# -*- coding: utf-8 -*-
# PEP8 Naming Convention:
# Module Name = lower_case
# Class Name = CapWords
# Function Name = lower_case
# Variable Name = lower_case
# mixedCase is depreciated by convention!

""" Active Pressure Regulator main file for executing code """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import SystemModel.WARR_EX4 as EX4
import SystemModel.ProofOfConcept as PoC
from Solver import Solver
import matplotlib.pyplot as plt
import numpy as np
import control as ct

#scenario = 'analyze'
#scenario = 'open_loop'
#scenario = 'tune_fill'
#scenario = 'tune'
#scenario = 'test'
scenario = 'pressurization'
#scenario = 'prechill'
#scenario = 'supply_drop'
#scenario = 'startup'
#scenario = 'startup_overshoot'
#scenario = 'sensor_failure'
#scenario = 'over_pressure'
variation = 'default'
#variation = 'prop_tank_volume'
#variation = 'valve_time_constant'
#variation = 'valve_cd'
controller = 'expert'
system = PoC.PoC(scenario=scenario, variation=variation, controller=controller)

#system.object_update()
#olio = system.plant.input_output_analysis()
#olss = system.plant.state_space()
#a = system.controller.margin()
#a = system.plant.natural_frequency()
#b = system.plant.margin()

solver = Solver(system=system, time_step=0.003, solver_ivp='Radau')
solver.solve()
system.evaluation.plot()


