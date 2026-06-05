import numpy as np
import matplotlib.pyplot as plt

def rk4_e(f, y, h, t, *args):  # runge kutta 4th order explicit
    # runge kutte 4th order explicit
    tk_05 = t + 0.5 * h
    yk_025 = y + 0.5 * h * f(t, y, *args)
    yk_05 = y + 0.5 * h * f(tk_05, yk_025, *args)
    yk_075 = y + h * f(tk_05, yk_05, *args)

    return y + h / 6 * (f(t, y, *args) + 2 * f(tk_05, yk_025, *args) + 2 * f(tk_05, yk_05, *args) + f(t + h, yk_075, *args))

def ode(t, y, *args):
    def get_K(p, gamma=1.4):
        return p * gamma

    # tank hp params
    V_tank_hp = args[0]  # m^3
    rho_tank_hp = args[1]  # kg/m^3
    p_tank_hp = y[0]  # Pa
    k_tank_hp = get_K(p_tank_hp)

    # pipe hp params
    rho_pipe_hp = args[2]  # kg/m^3
    dmdt_pipe_hp = y[1]  # kg/s
    p_pipe_hp = y[2]  # Pa
    k_pipe_hp = get_K(p_pipe_hp)

    # valve hp params
    rho_valve_hp = args[6]  # kg/m^3
    dmdt_valve_hp = args[9]  # kg/s

    # pipe lp params
    rho_pipe_lp = args[3]  # kg/m^3
    dmdt_pipe_lp = y[3]  # kg/s
    p_pipe_lp = y[4]  # Pa
    k_pipe_lp = get_K(p_pipe_lp)

    # tank lp params
    V_tank_lp = args[5]  # m^3
    rho_tank_lp = args[4]  # kg/m^3
    p_tank_lp = y[7]  # Pa
    k_tank_lp = get_K(p_tank_lp)


    l = args[7]  # m
    A = args[8]  # m^2

    md3 = y[5]  # kg/s
    p4 = y[6]  # Pa


    # high pressure tank
    dpdt_tank_hp = - k_tank_hp / rho_tank_hp / V_tank_hp * dmdt_pipe_hp
    # high pressure pipe
    dmdt_pipe_hp = (p_tank_hp - p_pipe_hp - lam / (2 * rho_tank_hp * A ** 2) * dmdt_pipe_hp ** 2 * np.sign(dmdt_pipe_hp)) * A / l
    dpdt_pipe_hp = k_pipe_hp / rho_pipe_hp / (A * l) * (dmdt_pipe_hp - dmdt_valve_hp)
    # valve
    dmdt_valve_hp = np.sqrt(abs(p_pipe_hp - p_pipe_lp) * 2 * rho_pipe_hp * A ** 2 / lam / 100) * np.sign(p_pipe_hp - p_pipe_lp)
    # low pressure pipe
    dmdt_pipe_lp = (p_pipe_hp - p_pipe_lp - lam / (2 * rho_pipe_hp * A ** 2) * dmdt_valve_hp ** 2 * np.sign(dmdt_valve_hp)) * A / l
    dpdt_valve_lp = k_pipe_lp / rho_pipe_lp / (A * l) * (dmdt_pipe_lp - dmdt_pipe_lp)
    # low pressure tank
    dpdt5 = k5 / rho_5 / V_5 * md4



    p3_dot = k3 / rho_3 / (A * l) * (md2 - md3)
    md3_dot = (p3 - p4 - lam / (2 * rho_3 * A ** 2) * md3 ** 2 * np.sign(md3)) * A / l
    p4_dot = k4 / rho_4 / (A * l) * (md3 - md4)

    p1_dot = - k1 / rho_1 / V_1 * md1

    md1_dot = (p1 - p2 - lam / (2 * rho_1 * A ** 2) * md1 ** 2 * np.sign(md1)) * A / l
    p2_dot = k2 / rho_2 / (A * l) * (md1 - md2)

    md2_dot = (p2 - p3 - lam / (2 * rho_2 * A ** 2) * md2 ** 2 * np.sign(md2)) * A / l
    p3_dot = k3 / rho_3 / (A * l) * (md2 - md3)

    md3_dot = (p3 - p4 - lam / (2 * rho_3 * A ** 2) * md3 ** 2 * np.sign(md3)) * A / l
    p4_dot = k4 / rho_4 / (A * l) * (md3 - md4)

    p5_dot = k5 / rho_5 / V_5 * md4


    return np.array([p1_dot, md1_dot, p2_dot, md2_dot, p3_dot, md3_dot, p4_dot, p5_dot])

def algeb(y_ode_k0, y_ode_k1, y_algeb_k0, A, lam):
    def get_rho(p_k0, p_k1, rho_k0, gamma=1.4):
        return rho_k0 * (p_k1 / p_k0) ** gamma

    rho_1 = get_rho(y_ode_k0[0], y_ode_k1[0], y_algeb_k0[0])
    rho_2 = get_rho(y_ode_k0[2], y_ode_k1[2], y_algeb_k0[1])
    rho_3 = get_rho(y_ode_k0[4], y_ode_k1[4], y_algeb_k0[2])
    rho_4 = get_rho(y_ode_k0[6], y_ode_k1[6], y_algeb_k0[3])
    rho_5 = get_rho(y_ode_k0[7], y_ode_k1[7], y_algeb_k0[4])

    p4 = y_ode_k1[6]
    p5 = y_ode_k1[7]

    md4 = np.sqrt(abs(p4 - p5) * 2 * rho_4 * A ** 2 / lam / 100) * np.sign(
        p4 - p5)  # lam/100 --> friction factor across valve is 100 times bigger than for the pipe
    return np.array([rho_1, rho_2, rho_3, rho_4, rho_5, md4])

lam = 3

for ii in range(len(time) - 1):
    states_ode[:, ii] = y_ode

    states_algeb[:, ii] = y_algeb

    t = time[ii]

    args = [V_1, states_algeb[0, ii], states_algeb[1, ii], states_algeb[2, ii],
            states_algeb[3, ii], V_5, states_algeb[4, ii], l, A, states_algeb[5, ii]]

    y_ode = rk4_e(ode, y_ode, h, t, *args)  # runge kutta 4 integrator


### natural frequency

dpdt_tank_hp = - k_tank_hp / rho_tank_hp / V_tank_hp * dmdt_pipe_hp
dmdt_valve_hp = np.sqrt(abs(p_pipe_hp - p_pipe_lp) * 2 * rho_pipe_hp * A ** 2 / lam / 100) * np.sign(p_pipe_hp - p_pipe_lp)
dpdt_tank_hp = - k_tank_lp / rho_tank_lp / V_tank_lp * dmdt_pipe_lp
