import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
import control as ct

""" Active Pressure Regulator State Space Model Synthesis """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

## state space model overview
# x_dot = A * x + B * u     = ODE_system function
# y     = C * x + D * u     = output function
# x     = state     = [p_tank_hp, m_dot_pipe_hp, p_pipe_hp, p_pipe_lp, p_tank_lp]
# y     = output    = [p_tank_hp, m_dot_pipe_hp, p_pipe_hp, p_pipe_lp, p_tank_lp]
# u     = input     = [angle_valve]

def ODE_system(t, x, u, params):
    ## kwargs unpacking
    coeff_heat_capacity_ratio = [1.0085887e-08, 1.4763687e+00]
    coeff_density = [1.00529005e-05, 1.70181587e+01]
    coeff_viscosity_dyn = [3.79978150e-13, 1.54452761e-05]
    V_tank_hp = 1 * 1e-3
    V_tank_lp = 1 * 0.1 * 1e-3
    l_pipe_hp = 1
    r_pipe_hp = 0.0022
    l_pipe_lp = 0.1
    r_pipe_lp = 0.0022
    l_valve = 0.004
    r_bore = 0.002
    r_port = 0.002
    m_dot_fill = 0
    m_dot_main_valve = 0

    ## DAE
    def area_circle(r):
        return np.pi * r ** 2

    def heat_capacity_ratio(p):
        return p * coeff_heat_capacity_ratio[0] + coeff_heat_capacity_ratio[1]

    def bulk_modulus(p):
        return p * heat_capacity_ratio(p)

    def density(p):
        return p * coeff_density[0] + coeff_density[1]

    def viscosity_dyn(p):
        return p * coeff_viscosity_dyn[0] + coeff_viscosity_dyn[1]

    def velocity(m_dot, p):
        return np.sqrt(m_dot ** 2) / density(p)

    def reynolds(m_dot, p, r):
        return density(p) * (velocity(m_dot, p) + 1e-6) * r * 2 / viscosity_dyn(p)

    def friction(l, r, m_dot, p):
        return (0.316 * l / (2 * r * reynolds(m_dot, p, r) ** 0.25))/ (2 * area_circle(r) ** 2)

    def inertia_factor(A, l):
        return A / l

    def sign(x):
        return x / np.sqrt(x ** 2)

    def m_dot_ball_valve_choked(p_in, p_out, angle_valve, r_bore, r_port):
        # area equation source: https://de.mathworks.com/help/hydro/ref/ballvalveil.html?searchHighlight=E&s_tid=doc_srchtitle
        lambda_bore = (r_bore ** 2 - r_port ** 2) / (2 * r_bore)
        lambda_port = (r_port ** 2 - r_bore ** 2) / (2 * r_port)
        A_valve = np.sin(angle_valve) * r_bore ** 2 * (np.arccos(lambda_bore) - lambda_bore * np.sqrt(1 - lambda_bore) + r_port ** 2 * (np.arccos(lambda_port) - lambda_port * np.sqrt(1 - lambda_port)))
        # mass flow calculation
        Cd = 0.64  # discharge coefficient ball valve
        gamma = heat_capacity_ratio(p_in)
        rho = density(p_in)
        visc = viscosity_dyn(p_in)
        p_ratio = p_out / p_in
        p_ratio_choke = (2/(gamma + 1)) ** (gamma/(gamma - 1))
        if p_ratio < p_ratio_choke:
            print('choke')
            # mass flow equation source: https://en.wikipedia.org/wiki/Choked_flow
            m_dot = Cd * A_valve * np.sqrt(gamma * rho * p_in * (2 / (gamma + 1)) ** ((gamma + 1) / (gamma - 1)))
        else:
            print('no choke')
            # mass flow equation source: https://de.mathworks.com/help/hydro/ref/ballvalveil.html?searchHighlight=E&s_tid=doc_srchtitle
            Reynolds_crit = 150
            dp = p_out - p_in
            dp_crit = np.pi * rho /(8 * A_valve) * (visc * Reynolds_crit/Cd) ** 2
            m_dot = Cd * A_valve * np.sqrt(2 * rho) * dp /(dp ** 2 + dp_crit ** 2) ** 0.25
        return m_dot

    ## ODE (choked mode)
    p_tank_hp_out = np.clip(x[0], 0, 500e5)
    m_dot_pipe_hp = x[1] # np.clip(x[1], 0, 1)
    p_pipe_hp_out = np.clip(x[2], 0, 500e5)
    m_dot_valve = x[3] # np.clip(x[3], 0, 1)
    p_valve_out = np.clip(x[4], 0, 500e5)
    m_dot_pipe_lp = x[5] # np.clip(x[5], 0, 1)
    p_pipe_lp_out = np.clip(x[6], 0, 500e5)
    p_tank_lp_out = np.clip(x[7], 0, 500e5)
    angle_valve = u[0]
    m_dot_fill = u[1]
    m_dot_main_valve = u[2]
    # tank hp outlet dpdt
    p_dot_tank_hp_out = (m_dot_fill - m_dot_pipe_hp) * bulk_modulus(p_tank_hp_out) / (density(p_tank_hp_out) * V_tank_hp)  # capacitor
    # pipe hp dmdt
    m_2dot_pipe_hp = area_circle(r_pipe_hp) / l_pipe_hp * (p_tank_hp_out - p_pipe_hp_out - (m_dot_pipe_hp * np.sqrt(m_dot_pipe_hp ** 2)) * friction(l_pipe_hp, r_pipe_hp, m_dot_pipe_hp, p_tank_hp_out) / density(p_tank_hp_out)) # inductor
    # pipe hp outlet dpdt
    p_dot_pipe_hp_out = (m_dot_pipe_hp - m_dot_valve) * np.sqrt(bulk_modulus(p_pipe_hp_out) / density(p_pipe_hp_out)) ** 2 / (area_circle(r_pipe_hp) * l_pipe_hp)  # capacitor
    # valve dmdt
    m_2dot_valve = area_circle(r_bore) / l_valve * (p_pipe_hp_out - p_valve_out - (m_dot_valve * np.sqrt(m_dot_valve ** 2)) * (friction(l_valve, r_bore, m_dot_valve, p_pipe_hp_out)*100) / density(p_pipe_hp_out)) #density(p_pipe_hp_out))  # inductor  m_dot_valve = (p_pipe_hp - p_pipe_lp) * v * A / (density(p_pipe_hp) * friction) # resistor
    # valve outlet dpdt # inductor,
    p_dot_valve_out = (m_dot_valve - m_dot_pipe_lp) * np.sqrt(bulk_modulus(p_valve_out) / density(p_valve_out)) ** 2 / (area_circle(r_bore) * l_valve)  # capacitor
    # pipe lp dmdt
    m_2dot_pipe_lp = area_circle(r_pipe_lp) / l_pipe_lp * (p_valve_out - p_pipe_lp_out - (m_dot_pipe_lp * np.sqrt(m_dot_pipe_lp ** 2)) * friction(l_pipe_lp, r_pipe_lp, m_dot_pipe_lp, p_valve_out) / density(p_valve_out))#density(p_valve_out)) # inductor
    # pipe lp out dpdt
    p_dot_pipe_lp_out = (m_dot_pipe_lp - m_dot_main_valve) * np.sqrt(bulk_modulus(p_pipe_lp_out) / density(p_pipe_lp_out)) ** 2 / (area_circle(r_pipe_lp) * l_pipe_hp)  # capacitor
    # tank lp out dpdt
    p_dot_tank_lp_out = (m_dot_pipe_lp - m_dot_main_valve) * np.sqrt(bulk_modulus(p_tank_lp_out) / density(p_tank_lp_out)) ** 2 / V_tank_lp  # capacitor

    # # tank high pressure
    # p_dot_tank_hp = bulk_modulus(p_tank_hp) / density(p_tank_hp) * V_tank_hp * (m_dot_fill - m_dot_pipe_hp)
    # # pipe high pressure
    # m_2dot_pipe_hp = (p_tank_hp - p_pipe_hp - friction(l_pipe_hp, r_pipe_hp, m_dot_pipe_hp, p_pipe_hp) / (2 * density(p_pipe_hp) * area_circle(r_pipe_hp) ** 2) * m_dot_pipe_hp ** 2 * sign(m_dot_pipe_hp)) * inertia_factor(area_circle(r_pipe_hp), l_pipe_hp)
    # p_dot_pipe_hp = bulk_modulus(p_pipe_hp) / density(p_pipe_hp) / inertia_factor(area_circle(r_pipe_lp), l_pipe_hp) * (m_dot_pipe_hp - m_dot_ball_valve_choked(p_pipe_hp, p_pipe_lp, angle_valve, r_bore, r_port))
    # # pipe low pressure
    # m_2dot_pipe_lp = (p_pipe_hp - p_pipe_lp - friction(l_pipe_lp, r_pipe_lp, m_dot_pipe_lp, p_pipe_lp) / (2 * density(p_pipe_lp) * area_circle(r_pipe_lp) ** 2) * m_dot_pipe_lp ** 2 * sign(m_dot_pipe_lp)) * inertia_factor(area_circle(r_pipe_lp), l_pipe_lp)
    # p_dot_pipe_lp = bulk_modulus(p_pipe_lp) / density(p_pipe_lp) / inertia_factor(area_circle(r_pipe_lp), l_pipe_lp) * m_dot_pipe_lp # (m_dot_ball_valve_choked(p_pipe_hp, p_pipe_lp, angle_valve, r_bore, r_port) - m_dot_main_valve)
    # # tank low pressure
    # p_dot_tank_lp = bulk_modulus(p_tank_lp) / density(p_tank_lp) / V_tank_lp * m_dot_pipe_lp - m_dot_main_valve #(m_dot_ball_valve_choked(p_pipe_hp, p_pipe_lp, angle_valve, r_bore, r_port) - m_dot_main_valve)

    x_dot = np.array([p_dot_tank_hp_out, m_2dot_pipe_hp, p_dot_pipe_hp_out, m_2dot_valve, p_dot_valve_out, m_2dot_pipe_lp, p_dot_pipe_lp_out, p_dot_tank_lp_out])
    print(x)
    return x_dot

def output(t, x, u, params):
    # y = x
    # y[0] = 1
    # y[1] = 1
    # y[2] = 1
    # y[3] = 1
    # y[4] = 1
    # y[5] = 1
    # y[6] = 1
    # y[7] = 1
    return x

params = {
    'coeff_heat_capacity_ratio': [1, 1, 1], # p, h, offset
    'coeff_density': [1, 1, 1], # p, h, offset
    'coeff_viscosity_dyn': [1, 1, 1], # p, h, offset
    'enthalpy': 1,
    'V_tank_hp': 1,
    'V_tank_lp': 1,
    'l_pipe_hp': 1,
    'r_pipe_hp': 1,
    'l_pipe_lp': 1,
    'r_pipe_lp': 1,
    'r_bore': 1,
    'r_port': 1,
    'm_dot_fill': 1,
    'm_dot_main_valve': 1
}

non_lin_sys = ct.NonlinearIOSystem(ODE_system, output, states=8, inputs=['angle_valve', 'm_dot_fill', 'm_dot_main_valve'], outputs=8, params=params, name='non_lin_sys')

## open loop sim
# p_tank_hp_out = np.clip(x[0], 0, 500e5)
# m_dot_pipe_hp = np.clip(x[1], 0, 1)
# p_pipe_hp_out = np.clip(x[2], 0, 500e5)
# m_dot_valve = np.clip(x[3], 0, 1)
# p_valve_out = np.clip(x[4], 0, 500e5)
# m_dot_pipe_lp = np.clip(x[5], 0, 1)
# p_pipe_lp_out = np.clip(x[6], 0, 500e5)
# p_tank_lp_out = np.clip(x[7], 0, 500e5)
T = np.arange(0, 0.1, 0.001)
U = [[1 * np.ones_like(T)], [0 * np.ones_like(T)], [0 * np.ones_like(T)]]
X0 = [2e5, 0, 1e5, 0, 1e5, 0, 1e5, 1e5]
time, outputs = ct.input_output_response(non_lin_sys, T, U, X0)

plt.figure(figsize=(10, 5))
plt.plot(time, outputs[0]*1e-5, label='p_tank_hp')
plt.plot(time, outputs[2]*1e-5, label='p_pipe_hp_out')
plt.plot(time, outputs[4]*1e-5, label='p_valve_out')
plt.plot(time, outputs[6]*1e-5, label='p_pipe_lp_out')
plt.plot(time, outputs[7]*1e-5, label='p_tank_lp')
plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))
plt.xlabel('Time [s]')
plt.ylabel('Pressure [bar]')
plt.grid()
plt.tight_layout()
plt.show()

#implement all paramters and so on in right units!!!!!!!!!!!!!!!!
a