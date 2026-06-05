# -*- coding: utf-8 -*-
# PEP8 Naming Convention:
# Module Name = lower_case
# Class Name = CapWords
# Function Name = lower_case
# Variable Name = lower_case
# mixedCase is depreciated by convention!

""" Active Pressure Regulator State Space Model Synthesis """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import math
import CoolProp.CoolProp as CP
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
import control as ct


# transfer
# x = state = [p1, m_dot1, p2, m_dot2]
# y = output = [p1, m_dot1, p2, m_dot2]
# u = input / control = [A_1]
# A, B, C, D = parameters
# x_dot = A * x + B * u = [p_dot_1, m_dot_1, ...]
# y = C * x + D * u

# x_vect = [p_tank_hp, m_dot_pipe_hp, p_pipe_hp, p_tank_lp]
# x_dot_vect = [p_dot_tank_hp, m_2dot_pipe_hp, p_dot_pipe_hp, p_dot_tank_lp]
# u_vect = [A_valve]
# y_vect = [p_tank_hp, m_dot_pipe_hp, p_pipe_hp, p_tank_lp]
# A_vect = []







# params
coeff_heat_capacity_ratio =[1, 1, 1] # p, h, offset
coeff_density = [1, 1, 1] # p, h, offset
coeff_viscosity_dyn = [1, 1, 1] # p, h, offset
enthalpy = 1
V_tank_hp = 1
V_tank_lp = 1
l_pipe_hp = 1
r_pipe_hp = 1
l_pipe_lp = 1
r_pipe_lp = 1
r_bore = 1
r_port = 1
m_dot_fill = 1
m_dot_main_valve = 1

# daes
def area_circle(r):
    return np.pi * r ** 2
def heat_capacity_ratio(p, enthalpy):
    return p * coeff_heat_capacity_ratio[0] + enthalpy * coeff_heat_capacity_ratio[1] + coeff_heat_capacity_ratio[2]
def bulk_modulus(p, enthalpy):
    return p * heat_capacity_ratio(p, enthalpy)
def density(p, enthalpy):
    return p * coeff_density[0] + enthalpy * coeff_density[1] + coeff_density[2]
def viscosity_dyn(p, enthalpy):
    return p * coeff_viscosity_dyn[0] + enthalpy * coeff_viscosity_dyn[1] + coeff_viscosity_dyn[2]
def velocity(m_dot, p, enthalpy):
    return m_dot / density(p, enthalpy)
def reynolds(m_dot, p, enthalpy, r):
    return density(p, enthalpy) * velocity(m_dot, p, enthalpy) * r * 2 / viscosity_dyn(p, enthalpy)
def friction(l, r, m_dot, p, enthalpy):
    return 0.316 * l / (2 * r * reynolds(m_dot, p, enthalpy, r) ** 0.25)
def inertia_factor(A, l):
    return A / l
def sign(x):
    return x / sp.sqrt(x ** 2)
def m_dot_ball_valve_choked(p_in, enthalpy, angle_valve, r_bore, r_port):
    # area equation source: https://de.mathworks.com/help/hydro/ref/ballvalveil.html?searchHighlight=E&s_tid=doc_srchtitle
    lambda_bore = (r_bore ** 2 - r_port ** 2) / (2 * r_bore)
    lambda_port = (r_port ** 2 - r_bore ** 2) / (2 * r_port)
    A_valve = sp.sin(angle_valve) * r_bore ** 2 * (sp.acos(lambda_bore) - lambda_bore * sp.sqrt(1 - lambda_bore) + r_port ** 2 * (sp.acos(lambda_port) - lambda_port * sp.sqrt(1 - lambda_port)))
    # mass flow equation source: https://en.wikipedia.org/wiki/Choked_flow
    Cd = 0.64 # discharge coefficient ball valve
    gamma = heat_capacity_ratio(p_in, enthalpy)
    rho = density(p_in, enthalpy)
    m_dot = Cd * A_valve * sp.sqrt(gamma * rho * p_in * (2 /(gamma +1)) ** ((gamma + 1)/(gamma - 1)))
    return m_dot

# states
p_tank_hp, m_dot_pipe_hp, p_pipe_hp, p_pipe_lp, p_tank_lp = sp.symbols('p_tank_hp m_dot_pipe_hp p_pipe_hp p_pipe_lp p_tank_lp')
# inputs
angle_valve = sp.symbols('angle_valve')

# state odes (choked mode)
# tank high pressure
p_dot_tank_hp = bulk_modulus(sp.Symbol('p_tank_hp'), enthalpy) / density(sp.Symbol('p_tank_hp'), enthalpy) * V_tank_hp * (m_dot_fill - m_dot_pipe_hp)
# pipe high pressure
m_2dot_pipe_hp = (p_tank_hp - p_pipe_hp - friction(l_pipe_hp, r_pipe_hp, sp.Symbol('m_dot_pipe_hp'), sp.Symbol('p_pipe_hp'), enthalpy) / (2 * density(sp.Symbol('p_pipe_hp'), enthalpy) * area_circle(r_pipe_hp) ** 2) * m_dot_pipe_hp ** 2 * sign(sp.Symbol('m_dot_pipe_hp'))) * inertia_factor(area_circle(r_pipe_hp), l_pipe_hp)
p_dot_pipe_hp = bulk_modulus(sp.Symbol('p_pipe_hp'), enthalpy) / density(sp.Symbol('p_pipe_hp'), enthalpy) / inertia_factor(area_circle(r_pipe_lp), l_pipe_hp) * (m_dot_pipe_hp - m_dot_ball_valve_choked(sp.Symbol('p_pipe_hp'), enthalpy, sp.Symbol('angle_valve'), r_bore, r_port))
# pipe low pressure
#m_2dot_pipe_lp = (p_pipe_hp - p_pipe_lp - friction(l_pipe_lp, r_pipe_lp, sp.Symbol('m_dot_pipe_lp'), sp.Symbol('p_pipe_lp'), enthalpy) / (2 * density(sp.Symbol('p_pipe_lp'), enthalpy) * area_circle(r_pipe_lp) ** 2) * m_dot_pipe_lp ** 2 * sign(sp.Symbol('m_dot_pipe_lp'))) * inertia_factor(area_circle(r_pipe_lp), l_pipe_lp)
p_dot_pipe_lp = bulk_modulus(sp.Symbol('p_pipe_lp'), enthalpy) / density(sp.Symbol('p_pipe_lp'), enthalpy) / inertia_factor(area_circle(r_pipe_lp), l_pipe_lp) * (m_dot_ball_valve_choked(sp.Symbol('p_pipe_hp'), enthalpy, sp.Symbol('angle_valve'), r_bore, r_port) - m_dot_main_valve)
# tank low pressure
p_dot_tank_lp = - bulk_modulus(sp.Symbol('p_tank_lp'), enthalpy) / density(sp.Symbol('p_tank_lp'), enthalpy) / V_tank_lp * (m_dot_ball_valve_choked(sp.Symbol('p_pipe_hp'), enthalpy, sp.Symbol('angle_valve'), r_bore, r_port) - m_dot_main_valve)


# linearization location
p_tank_hp_linpoint = 1
m_dot_pipe_hp_linpoint = 1e-3
p_pipe_hp_linpoint = 1
p_pipe_lp_linpoint = 1
p_tank_lp_linpoint = 1
angle_valve_linpoint = 0

# system of equations setup
states = sp.Matrix([p_tank_hp, m_dot_pipe_hp, p_pipe_hp, p_pipe_lp, p_tank_lp])
inputs = sp.Matrix([angle_valve])
states_dot = sp.Matrix([p_dot_tank_hp, m_2dot_pipe_hp, p_dot_pipe_hp, p_dot_pipe_lp, p_dot_tank_lp])
#states_linpoint = np.array([[p_tank_hp_linpoint], [m_dot_pipe_hp_linpoint], [p_pipe_hp_linpoint], [p_pipe_lp_linpoint], [p_tank_lp_linpoint]])
#states_linpoint2 = np.array([p_tank_hp_linpoint, m_dot_pipe_hp_linpoint, p_pipe_hp_linpoint, p_pipe_lp_linpoint, p_tank_lp_linpoint])
# linearization
states_jacobian = states_dot.jacobian(states)
inputs_jacobian = states_dot.jacobian(inputs)
A_matrix_function = sp.lambdify(states, states_jacobian)
B_matrix_function = sp.lambdify(inputs, inputs_jacobian)
# state space matrix translation
#states_linpoint = np.array([p_tank_hp_linpoint, m_dot_pipe_hp_linpoint, p_pipe_hp_linpoint, p_pipe_lp_linpoint, p_tank_lp_linpoint])
A_matrix = A_matrix_function(p_tank_hp_linpoint, m_dot_pipe_hp_linpoint, p_pipe_hp_linpoint, p_pipe_lp_linpoint, p_tank_lp_linpoint)
B_matrix = B_matrix_function(angle_valve_linpoint)
C_matrix = sp.zeros(1, 5)
D_matrix = [0]
# state space model
ss = ct.StateSpace(A_matrix, B_matrix, C_matrix, D_matrix)
# tf = ct.ss2tf(ss)
nat_freq = ct.damp(ss, doprint=True)



# state odes (unchoked mode) TODO: mass flow terms
# tank high pressure
p_dot_tank_hp = - bulk_modulus(sp.Symbol('p_tank_hp'), enthalpy) / density(sp.Symbol('p_tank_hp'), enthalpy) * V_tank_hp * (m_dot_pipe_hp + m_dot_fill)
# pipe high pressure
m_2dot_pipe_hp = (p_tank_hp - p_pipe_hp - friction(l_pipe_hp, r_pipe_hp, sp.Symbol('m_dot_pipe_hp'), sp.Symbol('p_pipe_hp'), enthalpy) / (2 * density(sp.Symbol('p_pipe_hp'), enthalpy) * area_circle(r_pipe_hp) ** 2) * m_dot_pipe_hp ** 2 * sign(sp.Symbol('m_dot_pipe_hp'))) * inertia_factor(area_circle(r_pipe_hp), l_pipe_hp)
p_dot_pipe_hp = bulk_modulus(sp.Symbol('p_pipe_hp'), enthalpy) / density(sp.Symbol('p_pipe_hp'), enthalpy) / inertia_factor(area_circle(r_pipe_lp), l_pipe_hp) * (m_dot_pipe_hp - m_dot_ball_valve_choked(sp.Symbol('p_pipe_hp'), enthalpy, sp.Symbol('angle_valve'), r_bore, r_port))
# pipe low pressure
m_2dot_pipe_lp = (p_pipe_hp - p_pipe_lp - friction(l_pipe_lp, r_pipe_lp, sp.Symbol('m_dot_pipe_lp'), sp.Symbol('p_pipe_lp'), enthalpy) / (2 * density(sp.Symbol('p_pipe_lp'), enthalpy) * area_circle(r_pipe_lp) ** 2) * m_dot_pipe_lp ** 2 * sign(sp.Symbol('m_dot_pipe_lp'))) * inertia_factor(area_circle(r_pipe_lp), l_pipe_lp)
p_dot_pipe_lp = bulk_modulus(sp.Symbol('p_pipe_lp'), enthalpy) / density(sp.Symbol('p_pipe_lp'), enthalpy) / inertia_factor(area_circle(r_pipe_lp), l_pipe_lp) * (m_dot_pipe_lp)
# tank low pressure
p_dot_tank_lp = - bulk_modulus(sp.Symbol('p_tank_lp'), enthalpy) / density(sp.Symbol('p_tank_lp'), enthalpy) / V_tank_lp * (m_dot_pipe_lp + m_dot_main_valve)

# resistance -> dmdt = (p_n-1 - p_n) * v * A / (rho * friction)
# capacitance -> dpdt = v_son * (dmdt_n - dmdt_n+1) / V -> v_son = sqrt(bulk_modulus / rho)
# inductance -> dmdtdt = A / l * (p_n-1 - p_n) - friction * (dmdt_n / rho)

# fluid flow chart
# tank hp outlet dpdt
p_dot_tank_hp_out = (m_dot_fill - m_dot_pipe_hp) * sqrt(bulk_modulus(p_tank_hp_out) / density(p_tank_hp_out)) / V_tank_hp # capacitor
# pipe hp dmdt
m_2dot_pipe_hp = A / l_pipe_hp * (p_tank_hp_out - p_pipe_hp_out) - friction * (m_dot_pipe_hp / density(p_tank_hp_out)) # inductor
# pipe hp outlet dpdt
p_dot_pipe_hp_out = (m_dot_pipe_hp - m_dot_valve) * sqrt(bulk_modulus(p_pipe_hp_out) / density(p_pipe_hp_out)) / (A * l_pipe_hp) # capacitor
# valve dmdt
m_2dot_valve = A / l_valve * (p_pipe_hp - p_valve_out) - friction * (m_dot_valve / density(p_pipe_hp_out)) # inductor  m_dot_valve = (p_pipe_hp - p_pipe_lp) * v * A / (density(p_pipe_hp) * friction) # resistor
# valve outlet dpdt # inductor,
p_dot_valve_out = (m_dot_valve - m_dot_pipe_lp) * sqrt(bulk_modulus(p_valve_out) / density(p_valve_out)) / (A * l_pipe_hp) # capacitor
# pipe lp dmdt
m_2dot_pipe_lp = A / l_pipe_lp * (p_valve_out - p_pipe_lp_out) - friction * (m_dot_pipe_lp / density(p_valve_out))
# tank lp inlet dpdt
p_dot_pipe_lp_out = (m_dot_pipe_lp - m_dot_main_valve) * sqrt(bulk_modulus(p_pipe_hp_out) / density(p_pipe_hp_out)) / (A * l_pipe_hp) # capacitor

# expansion
pipe_cooling
cavity_dome
chamber

# state space varianles
x1 = p_tank_hp
x2 = p_dot_tank_hp




# # tank high pressure
# p_dot_tank_hp = bulk_modulus(p_tank_hp) / density(p_tank_hp) * V_tank_hp * (m_dot_fill - m_dot_pipe_hp)
# # pipe high pressure
# m_2dot_pipe_hp = (p_tank_hp - p_pipe_hp - friction(l_pipe_hp, r_pipe_hp, m_dot_pipe_hp, p_pipe_hp) / (2 * density(p_pipe_hp) * area_circle(r_pipe_hp) ** 2) * m_dot_pipe_hp ** 2 * sign(m_dot_pipe_hp)) * inertia_factor(area_circle(r_pipe_hp), l_pipe_hp)
# p_dot_pipe_hp = bulk_modulus(p_pipe_hp) / density(p_pipe_hp) / inertia_factor(area_circle(r_pipe_lp), l_pipe_hp) * (m_dot_pipe_hp - m_dot_ball_valve_choked(p_pipe_hp, p_pipe_lp, angle_valve, r_bore, r_port))
# # pipe low pressure
# p_dot_pipe_lp = bulk_modulus(p_pipe_lp) / density(p_pipe_lp) / inertia_factor(area_circle(r_pipe_lp), l_pipe_lp) * (m_dot_ball_valve_choked(p_pipe_hp, p_pipe_lp, angle_valve, r_bore, r_port) - m_dot_main_valve)
# # tank low pressure
# p_dot_tank_lp = - bulk_modulus(p_tank_lp) / density(p_tank_lp) / V_tank_lp * (m_dot_ball_valve_choked(p_pipe_hp, p_pipe_lp, angle_valve, r_bore, r_port) - m_dot_main_valve)