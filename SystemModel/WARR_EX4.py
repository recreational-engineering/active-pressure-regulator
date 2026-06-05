""" Active Pressure Regulator WARR EX4 System """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import numpy as np
import matplotlib.pyplot as plt
import control as ct
from SystemModel.FluidSystem import *
from SystemModel.SystemModel import SystemModel
import types

class EX4_old(SystemModel):
    """
    EX4 baseline class
    """
    def __init__(self):
        super().__init__()
        self.nitrogen_system = FluidSystem(fluid='Nitrogen')
        self.tank_high_pressure = Tank(name='Tank High Pressure', system=self.nitrogen_system, fluid='Nitrogen', volume=12 * 1e-3)
        #self.tank_high_pressure.pressure = 300e5
        #self.tank_high_pressure.enthalpy()
        self.pipe_high_pressure = Pipe(name='Pipe High Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.tank_high_pressure, radius=0.0022, length=1) # 0.0036
        self.valve = Valve(name='Valve', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.pipe_high_pressure, radius_bore=0.002, radius_port=0.002, pt1_time_constant=0.1)
        self.pipe_low_pressure = Pipe(name='Pipe Low Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.valve, radius=0.0022, length=0.1)
        self.tank_low_pressure = PropellantTank(name='Tank Low Pressure', system=self.nitrogen_system, fluid='Nitrogen', propellant='Ethanol', upstream=self.pipe_low_pressure, volume=18 * 1e-3, fill_ratio=0.65)
        self.valve_main = Valve(name='Valve Main', system=self.nitrogen_system, fluid='Ethanol', upstream=self.tank_low_pressure, radius_bore=0.0029, radius_port=0.0029)
        self.tank_engine = Tank(name='Tank Engine', system=self.nitrogen_system, fluid='Ethanol', upstream=self.valve_main, volume=100)

    def ode(self, t, x, u, params=None, **kwargs):
        ## Inputs
        # if x[6] < 50e5:
        #     u[0] = 5 / 360 * 2 * np.pi
        self.valve.angle_command = u[0]

        if t > 3:
            self.valve_main.angle_command = 90 / 360 * 2 * np.pi

        if t > 12:
            self.valve_main.angle_command = 0

        ## States
        self.tank_high_pressure.pressure = x[0]
        self.pipe_high_pressure.m_dot = x[1]
        self.pipe_high_pressure.outlet.pressure = x[2]
        #self.valve.m_dot = x[3]
        self.valve.angle = x[3]
        self.valve.outlet.pressure = x[4]
        self.pipe_low_pressure.m_dot = x[5]
        self.pipe_low_pressure.outlet.pressure = x[6]
        self.tank_low_pressure.outlet.pressure = x[6]
        self.valve_main.angle = x[7]
        self.valve_main.outlet.pressure = x[8]
        self.tank_low_pressure.propellant.volume = x[9]


        ## DAE
        self.valve.m_dot_update()
        self.valve_main.m_dot_update()
        #self.pipe_low_pressure.outlet.pressure = self.tank_low_pressure.pressure_update(x[9])
        #self.tank_low_pressure.outlet.pressure = self.pipe_low_pressure.outlet.pressure

        ## ODE
        # tank
        ode0 = self.tank_high_pressure.p_dot()
        # pipe
        ode1 = self.pipe_high_pressure.m_2dot()
        ode2 = self.pipe_high_pressure.p_dot_out()
        # valve
        ode3 = self.valve.angle_dot()
        # pipe
        ode4 = self.pipe_low_pressure.p_dot_in()
        ode5 = self.pipe_low_pressure.m_2dot()
        # tank
        ode6 = self.tank_low_pressure.p_dot()
        # valve main
        ode7 = self.valve_main.angle_dot()
        ode8 = self.tank_engine.p_dot()
        ode9 = self.tank_low_pressure.v_dot()


        x_dot = np.array([ode0, ode1, ode2, ode3, ode4, ode5, ode6, ode7, ode8, ode9])
        print(t, 'time')
        dae_step = np.array([t, self.valve.m_dot, self.valve_main.m_dot, self.tank_low_pressure.fill_ratio])
        self.dae_out = np.hstack((self.dae_out, dae_step.reshape(-1, 1)))

        return x_dot

    # def output(self, t, x, u, params=None, **kwargs):
    #     return x

    def natural_frequency(self):
        non_lin_sys = ct.NonlinearIOSystem(self.ode, self.output, states=7, outputs=7)
        X0 = self.state_initial
        U0 = self.control_initial
        # eqpt = ct.find_eqpt(non_lin_sys, X0, 0)
        # xeq = eqpt[0]                         # choose the nonzero equilibrium point
        lin_ss = ct.linearize(non_lin_sys, X0, U0)
        ct.damp(lin_ss, doprint=True)
        return

    def lqr(self, linsys):
        w_x = np.diag([0, 0, 0, 0,
                       0, 0, 1, 0,
                       0, 0]) # state weight matrix
        w_u = np.diag([1]) # input weight matrix
        k, s, e = ct.lqr(linsys, w_x, w_u)
        return k

    def lqr_output(self, t, x, z, params):
        k = params.get('k', np.zeros((2, 3)))
        x_t_vec = z[0:10] #z[6]  # desired state ('p_tank_lp_trajectory')
        x_vec = z[11:] #z[16]  # current state ('p_tank_lp')
        u_t_vec = z[10]  # nominal input ('command_angle_valve')
        return np.clip(u_t_vec - k @ (x_vec - x_t_vec), 0, 90 / 360 * 2 * np.pi)

    def hinf(self, linsys):
        ct.hinfsyn(linsys, 1, 1)

    def control_solve(self):
        self.dae_out = np.array([0, 0, 0, 0]).reshape(-1, 1)
        trajectory = ['p_tank_hp_t', 'm_dot_pipe_hp_t', 'p_pipe_hp_out_t', 'angle_valve_t',
                    'p_valve_out_t', 'm_dot_pipe_lp_t', 'p_tank_lp_t', 'angle_valve_main_t',
                    'p_tank_engine_t', 'v_prop_t']
        outputs = ['p_tank_hp', 'm_dot_pipe_hp', 'p_pipe_hp_out', 'angle_valve',
                     'p_valve_out', 'm_dot_pipe_lp', 'p_tank_lp', 'angle_valve_main',
                     'p_tank_engine', 'v_prop']
        expected_controls = ['command_angle_valve_t']
        controls = ['command_angle_valve']

        system_open = ct.NonlinearIOSystem(self.ode,
            states=10,
            outputs=outputs,
            inputs=controls)

        # linearization:
        t = np.arange(0, 13, 0.01)
        u_l = [20 / 360 * 2 * np.pi]
        x_l = [300e5, 0.1, 300e5, 20 / 360 * 2 * np.pi,
              60e5, 0.8, 60e5, 45 / 360 * 2 * np.pi,
              1e5, 0.65 * 18 * 1e-3]
        system_open_linearized = system_open.linearize(x_l, u_l)

        # controller gain:
        k = self.lqr(system_open_linearized)
        control = ct.NonlinearIOSystem(
            None, self.lqr_output, name='control',
            inputs=trajectory + expected_controls + outputs,
            outputs=controls, params={'k': k})

        system_closed = ct.interconnect(
            (system_open, control),
            inputs=trajectory + expected_controls,
            outputs=outputs)

        x_0 = [300e5, 0, 300e5, 0,
              1e5, 0, 1e5, 0,
              1e5, 0.65 * 18 * 1e-3]
        blank = np.zeros_like(t)
        x_trajectory = np.array([blank, blank, blank, blank,
                                 blank, blank, 60e5 * np.ones_like(t), blank,
                                 blank, blank])
        u_trajectory = np.array([0 * np.ones_like(t)])

        # Simulate the system dynamics, starting from the origin
        self.dae_out = np.array([0, 0, 0, 0]).reshape(-1, 1)
        time, output = ct.input_output_response(system_closed, t, np.vstack((x_trajectory, u_trajectory)), x_0,
                                                solve_ivp_method='Radau', solve_ivp_kwargs={'max_step': 0.05})
        return time, output, self.dae_out

    def open_solve(self):
        self.dae_out = np.array([0, 0, 0]).reshape(-1, 1)
        non_lin_sys = ct.NonlinearIOSystem(self.ode,
                                           states=9,
                                           outputs=['p_tank_hp', 'm_dot_pipe_hp', 'p_pipe_hp_out', 'angle_valve',
                                                   'p_valve_out', 'm_dot_pipe_lp', 'p_tank_lp', 'angle_valve_main',
                                                    'p_tank_engine'],
                                           inputs=['command_angle_valve'])
        t = np.arange(0, 5, 0.01)
        valve_size_array = np.zeros_like(t)
        valve_size_array[250:] = 15 / 360 * 2 * np.pi
        u = [[np.zeros_like(t)], [valve_size_array]]
        x0 = [300e5, 0, 300e5, 0,
              1e5, 0, 1e5, 0,
              1e5]

        time, output = ct.input_output_response(non_lin_sys, t, u, x0,
                                                solve_ivp_method='Radau', solve_ivp_kwargs={'max_step': 0.05})#, solve_ivp_kwargs={'rtol': rtol, 'atol': atol})
        return time, output, self.dae_out

    def plot_pressure(self, time, output):
        plt.figure(figsize=(10, 5))
        plt.plot(time, output[0] * 1e-5, label='p_tank_hp')
        plt.plot(time, output[2] * 1e-5, label='p_pipe_hp_out')
        plt.plot(time, output[3] * 1e-5, label='p_valve_out')
        plt.plot(time, output[5] * 1e-5, label='p_tank_lp')
        plt.plot(time, np.rad2deg(output[6]), label='valve angle [deg]')
        plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))
        plt.xlabel('Time [s]')
        plt.ylabel('Pressure [bar]')
        plt.grid()
        plt.tight_layout()
        plt.show()
        pass

    def plot_all(self, time, output, dae_out):
        plt.figure(figsize=(10, 5))
        plt.subplot(211)
        plt.plot(time, output[0] * 1e-5, label='p_tank_press')
        plt.plot(time, output[2] * 1e-5, label='p_pipe_1_out')
        plt.plot(time, output[4] * 1e-5, label='p_valve_press_out')
        plt.plot(time, output[6] * 1e-5, label='p_tank_prop')
        plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))
        #plt.xlim(0, 2)
        plt.ylim(0, 70)
        plt.xlabel('Time [s]')
        plt.ylabel('Pressure [bar]')
        plt.grid()
        plt.title('APC LQR Ethanol+Nitrogen: size_tank_press [L] = ' + str(int(self.tank_high_pressure.volume*1e3)) + ', size_tank_prop [L] = ' + str(int(self.tank_low_pressure.volume*1e3)))

        plt.subplot(212)
        plt.plot(time, output[1], label='m_dot_pipe_1')
        plt.plot(dae_out[0], dae_out[1], label='m_dot_valve_press')
        plt.plot(time, output[5], label='m_dot_pipe_2')
        plt.plot(dae_out[0], dae_out[2], label='m_dot_valve_prop')
        plt.plot(time, np.clip(np.rad2deg(output[3]), 0, 90) * 1e-2, label='angle_valve_press [deg*1e-2]')
        plt.plot(time, np.clip(np.rad2deg(output[7]), 0, 90) * 1e-2, label='angle_valve_prop [deg*1e-2]')
        plt.plot(dae_out[0], dae_out[3], label='tank_prop_fill_ratio [-]')
        plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))
        #plt.xlim(0,2)
        plt.xlabel('Time [s]')
        plt.ylabel('Mass flow [kg/s]')
        plt.grid()

        plt.tight_layout()
        plt.show()
        pass

class EX4_ethanol(SystemModel):
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        # System labels
        self.state_label = ['p_bundle', 'angle_valve_bundle',
                            'p_tank_hp',
                            'm_dot_pipe_hp', 'p_pipe_hp_out',
                            'angle_valve', 'p_valve_out',
                            'm_dot_pipe_lp', 'p_tank_lp',
                            'angle_valve_main',
                             'p_tank_engine', 'v_prop']
        self.state_command_label = ['command_angle_valve']
        self.state_observe_label = ['p_tank_lp']
        self.state_dae_label = ['m_dot_valve_press', 'm_dot_valve_main', 'p_tank_lp_fill_ratio', 'command_angle_valve_saturated']
        pass

    class Plant(SystemModel.Plant):
        def topo(self):
            self.nitrogen_system = FluidSystem(fluid='Nitrogen')
            self.bundle = Tank(name='Bundle', system=self.nitrogen_system, fluid='Nitrogen', volume=100)
            self.valve_bundle = Valve(name='Valve Bundle', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.bundle, radius_bore=0.002, radius_port=0.002, pt1_time_constant_opening=0.3)
            self.tank_high_pressure = Tank(name='Tank High Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.valve_bundle, volume=9 * 1e-3)
            self.pipe_high_pressure = Pipe(name='Pipe High Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.tank_high_pressure, radius=0.0022, length=1)  # 0.0036
            self.valve = Valve(name='Valve', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.pipe_high_pressure, radius_bore=0.002, radius_port=0.002, pt1_time_constant_opening=0.1, pt1_time_constant_closing=0.1)
            self.pipe_low_pressure = Pipe(name='Pipe Low Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.valve, radius=0.0022, length=0.1)
            self.tank_low_pressure = PropellantTank(name='Tank Low Pressure', system=self.nitrogen_system, fluid='Nitrogen', propellant='Ethanol', upstream=self.pipe_low_pressure, volume=18 * 1e-3, fill_ratio=0.65)
            self.valve_main = Valve(name='Valve Main', system=self.nitrogen_system, fluid='Ethanol', upstream=self.tank_low_pressure, radius_bore=0.0029, radius_port=0.0029, pt1_time_constant_opening=0.1)
            self.tank_engine = Tank(name='Tank Engine', system=self.nitrogen_system, fluid='Ethanol', upstream=self.valve_main, volume=100)
            print('Plant topology created')
            pass

        def ode(self, t, x, u, params=None, **kwargs):
            ## Inputs
            self.valve.angle_command = u[0]

            ## States
            self.bundle.pressure = x[0] ###
            self.valve_bundle.angle = x[1] ###
            self.valve_bundle.outlet.pressure = x[2] ###
            self.tank_high_pressure.pressure = x[2]
            self.pipe_high_pressure.m_dot = x[3]
            self.pipe_high_pressure.outlet.pressure = x[4]
            self.valve.angle = x[5]
            self.valve.outlet.pressure = x[6]
            self.pipe_low_pressure.m_dot = x[7]
            self.pipe_low_pressure.outlet.pressure = x[8]
            self.tank_low_pressure.outlet.pressure = x[8]
            self.valve_main.angle = x[9]
            self.valve_main.outlet.pressure = x[10]
            self.tank_low_pressure.propellant.volume = x[11]

            ## DAE
            self.valve_bundle.m_dot_update()
            self.valve.m_dot_update()
            self.valve_main.m_dot_update()

            ## ODE
            # bundle
            ode0 = self.bundle.p_dot()
            ode1 = self.valve_bundle.angle_dot()
            # tank
            ode2 = self.tank_high_pressure.p_dot()
            # pipe
            ode3 = self.pipe_high_pressure.m_2dot()
            ode4 = self.pipe_high_pressure.p_dot_out()
            # valve
            ode5 = self.valve.angle_dot()
            # pipe
            ode6 = self.pipe_low_pressure.p_dot_in()
            ode7 = self.pipe_low_pressure.m_2dot()
            # tank
            ode8 = self.tank_low_pressure.p_dot()
            # valve main
            ode9 = self.valve_main.angle_dot()
            ode10 = self.tank_engine.p_dot()
            ode11 = self.tank_low_pressure.v_dot()

            x_dot = np.array([ode0, ode1, ode2, ode3, ode4, ode5, ode6, ode7, ode8, ode9, ode10, ode11])
            return x_dot

        def observe(self, t, x, u, params=None):
            return x[6] / self.system.scenario.state_observe_trajectory

    class Scenario(SystemModel.Scenario):
        def default(self):
            self.prechill()
            pass

        def test(self):
            target_pressure = 60e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [300e5, 0, # 'p_bundle', 'angle_valve_bundle',
                               300e5, # 'p_tank_hp',
                               0, 300e5, # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, target_pressure, # 'angle_valve', 'p_valve_out',
                               0, target_pressure, # 'm_dot_pipe_lp', 'p_tank_lp',
                               0, # 'angle_valve_main',
                               1e5, 0.65 * 18 * 1e-3] # 'p_tank_engine', 'v_prop'
            self.state_command_init = [0]
            self.system.solver.time_end = 1

            def sequence(t):
                if t > 0.1:
                    self.system.plant.valve_main.angle_command = 90 / 90
                if t > 0.5:
                    self.system.plant.valve_main.angle_command = 0
                pass

            self.sequence = sequence
            pass

        def pressurization(self):
            target_pressure = 60e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [300e5, 0,  # 'p_bundle', 'angle_valve_bundle',
                               1e5,  # 'p_tank_hp',
                               0, 1e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, target_pressure,  # 'angle_valve', 'p_valve_out',
                               0, target_pressure,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5, 0.65 * 18 * 1e-3]  # 'p_tank_engine', 'v_prop'
            self.state_command_init = [0]
            self.system.solver.time_end = 10
            def sequence(t):
                if t > 1:
                    self.system.plant.valve_bundle.angle_command = 90 / 90
                if t > 9:
                    self.system.plant.valve_bundle.angle_command = 0
                pass
            self.sequence = sequence
            pass

        def prechill(self):
            target_pressure = 60e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [300e5, 0,  # 'p_bundle', 'angle_valve_bundle',
                               300e5,  # 'p_tank_hp',
                               0, 300e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, target_pressure,  # 'angle_valve', 'p_valve_out',
                               0, target_pressure,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5, 0.65 * 18 * 1e-3]  # 'p_tank_engine', 'v_prop'
            self.state_command_init = [0]
            self.system.solver.time_end = 4
            def sequence(t):
                if t > 0.5:
                    self.system.plant.valve_main.angle_command = 90 / 90
                if t > 2.5:
                    self.system.plant.valve_main.angle_command = 0
                pass
            self.sequence = sequence
            pass

        def startup(self):
            target_pressure = 60e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [300e5, 0,  # 'p_bundle', 'angle_valve_bundle',
                               300e5,  # 'p_tank_hp',
                               0, 300e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, target_pressure,  # 'angle_valve', 'p_valve_out',
                               0, target_pressure,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5, 0.65 * 18 * 1e-3]  # 'p_tank_engine', 'v_prop'
            self.state_command_init = [0]
            # sequence
            self.system.solver.time_end = 2
            def sequence(t):
                if t > 0.5:
                    self.system.plant.valve_main.angle_command = 90 / 90
                pass
            self.sequence = sequence
            pass

        def startup_droop(self):
            target_pressure = 60e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [300e5, 0,  # 'p_bundle', 'angle_valve_bundle',
                               300e5,  # 'p_tank_hp',
                               0, 300e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, target_pressure + 5e5,  # 'angle_valve', 'p_valve_out',
                               0, target_pressure + 5e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5, 0.65 * 18 * 1e-3]  # 'p_tank_engine', 'v_prop'
            self.system.state_command_init = [0]
            # sequence
            self.system.solver.time_end = 2
            def sequence(t):
                if t > 0.5:
                    self.system.plant.valve_main.angle_command = 90 / 90
                pass
            self.sequence = sequence
            pass

        def shutdown_choke(self):
            """shut down with choked regulator"""
            pass

        def flight(self):
            target_pressure = 60e5
            self.state_init = [300e5, 0,  # 'p_bundle', 'angle_valve_bundle',
                               300e5,  # 'p_tank_hp',
                               0, 300e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, target_pressure,  # 'angle_valve', 'p_valve_out',
                               0, target_pressure,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5, 0.65 * 18 * 1e-3]  # 'p_tank_engine', 'v_prop'
            self.system.state_command_init = [0]
            self.system.controller.state_observe_trajectory = target_pressure / 100e5
            # sequence
            self.system.solver.time_end = 17
            def sequence(t):
                if t < 3:
                    self.system.plant.tank_high_pressure.pressure = 300e5
                if t > 5:
                    self.system.plant.valve_main.angle_command = 90 / 90
                if t > 16:
                    self.system.plant.valve_main.angle_command = 0
                pass
            self.sequence = sequence
            pass

        def over_pressure(self):
            target_pressure = 60e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [300e5, 0,  # 'p_bundle', 'angle_valve_bundle',
                               300e5,  # 'p_tank_hp',
                               0, 300e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, target_pressure,  # 'angle_valve', 'p_valve_out',
                               0, target_pressure,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5, 0.65 * 18 * 1e-3]  # 'p_tank_engine', 'v_prop'
            self.state_command_init = [0]
            self.system.solver.time_end = 5
            def sequence(t):
                if t > 0.5:
                    self.system.plant.valve_main.angle_command = 90 / 90
                if t > 2 and t < 2.5:
                    self.system.plant.tank_low_pressure.pressure = target_pressure * 1.2
                pass

            self.sequence = sequence
            pass

        def sensor_failure(self):
            target_pressure = 60e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [300e5, 0,  # 'p_bundle', 'angle_valve_bundle',
                               300e5,  # 'p_tank_hp',
                               0, 300e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, target_pressure,  # 'angle_valve', 'p_valve_out',
                               0, target_pressure,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5, 0.65 * 18 * 1e-3]  # 'p_tank_engine', 'v_prop'
            self.state_command_init = [0]
            self.system.solver.time_end = 5
            def sequence(t):
                if t > 0.5:
                    self.system.plant.valve_main.angle_command = 90 / 90
                if t > 2 and t < 2.5:
                    self.system.plant.tank_low_pressure.pressure = 0.5e5
                pass
            self.sequence = sequence
            pass

    class Variation(SystemModel.Variation):
        def prop_tank_volume(self):
            self.factor_list = [0.8, 1, 1.2]
            self.step_max = len(self.factor_list) - 1
            if hasattr(self, 'reference_value') is False:
                self.reference_value = self.system.plant.tank_low_pressure.volume
            try:
                self.system.plant.tank_low_pressure.volume = self.reference_value * self.factor_list[self.step]
            except:
                pass

        def valve_time_constant(self):
            self.factor_list = [0.5, 1, 1.5]
            self.step_max = len(self.factor_list) - 1
            if hasattr(self, 'reference_value') is False:
                self.reference_value = self.system.plant.valve.pt1_time_constant
            try:
                self.system.plant.valve.pt1_time_constant = self.reference_value * self.factor_list[self.step]
            except:
                pass

        def valve_size(self):
            self.factor_list = [0.5, 0.75, 1]
            self.step_max = len(self.factor_list) - 1
            if hasattr(self, 'reference_value') is False:
                self.reference_value1 = self.system.plant.valve.radius_bore
                self.reference_value2 = self.system.plant.valve.radius_port
            try:
                self.system.plant.valve.radius_bore = self.reference_value1 * self.factor_list[self.step]
                self.system.plant.valve.radius_port = self.reference_value2 * self.factor_list[self.step]
            except:
                pass

        def main_valve_time_constant(self):
            self.factor_list = [0.5, 1, 1.5]
            self.step_max = len(self.factor_list) - 1
            if hasattr(self, 'reference_value') is False:
                self.reference_value = self.system.plant.valve_main.pt1_time_constant
            try:
                self.system.plant.valve_main.pt1_time_constant = self.reference_value * self.factor_list[self.step]
            except:
                pass

        def main_valve_size(self):
            self.factor_list = [1, 1.25, 1.5]
            self.step_max = len(self.factor_list) - 1
            if hasattr(self, 'reference_value') is False:
                self.reference_value1 = self.system.plant.valve_main.radius_bore
                self.reference_value2 = self.system.plant.valve_main.radius_port
            try:
                self.system.plant.valve_main.radius_bore = self.reference_value1 * self.factor_list[self.step]
                self.system.plant.valve_main.radius_port = self.reference_value2 * self.factor_list[self.step]
            except:
                pass

    class Evaluation(SystemModel.Evaluation):
        def read_dae(self):
            return np.array([self.system.plant.valve.m_dot, self.system.plant.valve_main.m_dot, self.system.plant.tank_low_pressure.fill_ratio, self.system.controller.state_command_windup])

        def plot_controller(self, recording):
            fig, ax1 = plt.subplots(figsize=(10, 5))
            ax2 = ax1.twinx()
            plt1 = ax1.plot(recording['Time [s]'], recording['p_tank_lp'] * 1e-5, label='p_tank_prop')
            plt2 = ax2.plot(recording['Time [s]'], recording['command_angle_valve'] * 100, 'r', linewidth=1, label='angle_command_valve_press')
            plt3 = ax2.plot(recording['Time [s]'], recording['angle_valve'] / 90 * 100, 'r--', linewidth=1, label='angle_valve_press')
            plt4 = ax2.plot(recording['Time [s]'], recording['angle_valve_main'] / 90 * 100, 'k--', linewidth=1, label='angle_valve_prop')
            plt5 = ax2.plot(recording['Time [s]'], recording['m_dot_valve_main'] / 0.8 * 100, 'g--', linewidth=1, label='m_dot_prop')
            plts = plt1 + plt2 + plt3 + plt4 + plt5
            labs = [p.get_label() for p in plts]
            plt.legend(plts, labs, loc='center left', bbox_to_anchor=(1.1, 0.5))
            ax1.set_xlabel('Time [s]')
            ax1.set_ylabel('Pressure [bar]')
            ax2.set_ylabel('Ratio [%]')
            plt.title('Scenario: ' + self.system.scenario.name)
            ax1.grid()
            plt.tight_layout()
            plt.show()
            pass

        def plot_variation(self):
            fig, ax1 = plt.subplots(figsize=(10, 5))
            recording = self.load(self.csv_string_list[0])
            self.recording_parse(recording)
            plt1 = ax1.plot(self.recording_time, self.recording_state[:, 6] * 1e-5,'r--', label='p_tank @ small ' + self.system.variation.name)
            recording = self.load(self.csv_string_list[1])
            self.recording_parse(recording)
            plt2 = ax1.plot(self.recording_time, self.recording_state[:, 6] * 1e-5,'g', label='p_tank @ medium ' + self.system.variation.name)
            recording = self.load(self.csv_string_list[2])
            self.recording_parse(recording)
            plt3 = ax1.plot(self.recording_time, self.recording_state[:, 6] * 1e-5,'b--', label='p_tank @ large ' + self.system.variation.name)
            plts = plt1 + plt2 + plt3
            labs = [p.get_label() for p in plts]
            plt.legend(plts, labs, loc='center left', bbox_to_anchor=(1.1, 0.5))
            ax1.set_xlabel('Time [s]')
            ax1.set_ylabel('Pressure [bar]')
            plt.title('Scenario: ' + self.system.scenario.name + ', Variation: ' + self.system.variation.name)
            ax1.grid()
            plt.tight_layout()
            plt.show()
            pass

        def plot_all(self):
            recording_time = self.recording_time
            recording_state = self.recording_state
            recording_state_command = self.recording_state_command
            recording_state_dae = self.recording_state_dae

            plt.figure(figsize=(10, 5))
            plt.subplot(211)
            plt.plot(recording_time, recording_state[:,0] * 1e-5, label='p_tank_press')
            plt.plot(recording_time, recording_state[:,2] * 1e-5, label='p_pipe_1_out')
            plt.plot(recording_time, recording_state[:,4] * 1e-5, label='p_valve_press_out')
            plt.plot(recording_time, recording_state[:,6] * 1e-5, label='p_tank_prop')
            plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))
            # plt.xlim(0, 2)
            plt.ylim(1, 100)
            plt.xlabel('Time [s]')
            plt.ylabel('Pressure [bar]')
            plt.grid()
            plt.title('APC LQR Ethanol+Nitrogen: size_tank_press [L] = ' + str(int(self.plant.tank_high_pressure.volume * 1e3)) + ', size_tank_prop [L] = ' + str(int(self.plant.tank_low_pressure.volume * 1e3)))

            plt.subplot(212)
            plt.plot(recording_time, recording_state[:,1], label='m_dot_pipe_1')
            plt.plot(recording_time, recording_state_dae[:,0], label='m_dot_valve_press')
            plt.plot(recording_time, recording_state[:,5], label='m_dot_pipe_2')
            plt.plot(recording_time, recording_state_dae[:,1], label='m_dot_valve_prop')
            plt.plot(recording_time, recording_state[:,3] * 1e-2, label='angle_valve_press [deg*1e-2]')
            plt.plot(recording_time, recording_state_command * 90 * 1e-2, label='angle_command_valve_press [deg*1e-2]')
            plt.plot(recording_time, recording_state[:,7] * 1e-2, label='angle_valve_prop [deg*1e-2]')
            plt.plot(recording_time, recording_state_dae[:,2], label='tank_prop_fill_ratio [-]')
            plt.legend(loc='center left', bbox_to_anchor=(1, 0.5))
            # plt.xlim(0,2)
            plt.xlabel('Time [s]')
            plt.ylabel('Mass flow [kg/s]')
            plt.grid()

            plt.tight_layout()
            plt.show()
            pass






### state space model overview
# x_dot = A * x + B * u     = ODE_system function
# y     = C * x + D * u     = output function
# x     = state     = [p_tank_hp, m_dot_pipe_hp, p_pipe_hp, p_pipe_lp, p_tank_lp]
# y     = output    = [p_tank_hp, m_dot_pipe_hp, p_pipe_hp, p_pipe_lp, p_tank_lp]
# u     = input     = [angle_valve]
### General lumped equations
# resistance -> m_dot = (p_n-1 - p_n) * v * A / (rho * friction)
# capacitance -> p_dot = (dmdt_n-1 - dmdt_n+1) * sqrt(bulk_modulus / rho)**2 / V
# inductance -> m_2dot = A / l * (p_in - p_out - friction * m_dot * abs(m_dot) / rho)
### Fluid components
## Tank equation -> capacitance
# inputs: m_dot_up, m_dot_down
# outputs: p
# p_dot = (m_dot_up - m_dot_down) * sqrt(bulk_modulus / rho)**2 / V
## Pipe equations -> inductance & capacitance
# inputs: p_in, m_dot_down
# outputs: m_dot, p_out
# m_2dot = A / l * (p_in - p_out - friction * m_dot * abs(m_dot) / rho)
# p_dot_out = (m_dot - m_dot_down) * sqrt(bulk_modulus / rho)**2 / V
## Valve = Pipe with changing cross section