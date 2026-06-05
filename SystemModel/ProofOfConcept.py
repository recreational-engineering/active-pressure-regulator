""" Active Pressure Regulator Proof of Concept System """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import numpy as np
import matplotlib.pyplot as plt
from SystemModel.FluidSystem import *
from SystemModel.SystemModel import SystemModel

class PoC(SystemModel):
    """
    Proof of Concept System
    used to store all parameters for the proof of concept system in the system model skeleton class
    """
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        # System labels
        self.state_label = ['p_bundle', 'angle_valve_bundle',
                            'p_tank_hp',
                            'm_dot_hose_hp', 'p_hose_hp_out',
                            'm_dot_pipe_hp', 'p_pipe_hp_out',
                            'angle_valve', 'p_valve_out',
                            'm_dot_pipe_lp', 'p_tank_lp_solver',
                            'angle_valve_main',
                             'p_tank_engine']# , 'v_prop']
        self.state_command_label = ['command_angle_valve']
        self.state_observe_label = ['p_tank_lp']
        self.state_dae_label = ['m_dot_valve_press', 'm_dot_valve_main', 'command_angle_valve_saturated', 'p_tank_lp_raw']
        pass

    class Plant(SystemModel.Plant):
        def topo(self):
            self.nitrogen_system = FluidSystem(fluid='Nitrogen')
            self.bundle = Tank(name='Bundle', system=self.nitrogen_system, fluid='Nitrogen', volume=100)
            self.valve_bundle = Valve(name='Valve Bundle', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.bundle, radius_bore=0.005, radius_port=0.001, pt1_time_constant_opening=0.3)
            self.tank_high_pressure = Tank(name='Tank High Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.valve_bundle, volume=2.5 * 1e-3)
            self.hose_high_pressure = Pipe(name='Hose High Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.tank_high_pressure, radius=0.005, length=0.01)  # 0.00175, 0.2pt1 # -> 0.002 l=5
            self.pipe_high_pressure = Pipe(name='Pipe High Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.hose_high_pressure, radius=0.005, length=0.01)  # 0.0018
            self.valve = Valve(name='Valve', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.pipe_high_pressure, radius_bore=0.005, radius_port=0.005, pt1_time_constant_opening=0.3, pt1_time_constant_closing=0.05, Cd=0.75) # 0.04, 0.03, 0.1 ## 0.3open 0.075, 0.05, ##1open 0.3, 0.75
            self.pipe_low_pressure = Pipe(name='Pipe Low Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.valve, radius=0.005, length=0.01)
            self.tank_low_pressure = Tank(name='Tank Low Pressure', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.pipe_low_pressure, volume=np.pi * 0.005**2 * 1.5)
            self.valve_main = Valve(name='Valve Main', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.tank_low_pressure, radius_bore=0.005, radius_port=0.005, pt1_time_constant_opening=0.1, Cd=0.75)
            self.tank_engine = Tank(name='Tank Engine', system=self.nitrogen_system, fluid='Nitrogen', upstream=self.valve_main, volume=100)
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
            self.hose_high_pressure.m_dot = x[3]
            self.hose_high_pressure.outlet.pressure = x[4]
            self.pipe_high_pressure.m_dot = x[5]
            self.pipe_high_pressure.outlet.pressure = x[6]
            self.valve.angle = x[7]
            self.valve.outlet.pressure = x[8]
            self.pipe_low_pressure.m_dot = x[9]
            self.pipe_low_pressure.outlet.pressure = x[10]
            self.tank_low_pressure.outlet.pressure = x[10]
            self.valve_main.angle = x[11]
            self.valve_main.outlet.pressure = x[12]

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
            # hose
            ode3 = self.hose_high_pressure.m_2dot()
            ode4 = self.hose_high_pressure.p_dot_out()
            # pipe
            ode5 = self.pipe_high_pressure.m_2dot()
            ode6 = self.pipe_high_pressure.p_dot_out()
            # valve
            ode7 = self.valve.angle_dot()
            # pipe
            ode8 = self.pipe_low_pressure.p_dot_in()
            ode9 = self.pipe_low_pressure.m_2dot()
            # tank
            ode10 = self.tank_low_pressure.p_dot()
            # valve main
            ode11 = self.valve_main.angle_dot()
            ode12 = self.tank_engine.p_dot()

            x_dot = np.array([ode0, ode1, ode2, ode3, ode4, ode5, ode6, ode7, ode8, ode9, ode10, ode11, ode12])
            return x_dot

        def ode_controller_synth(self, t, x, u, params=None, **kwargs):
            """
            reduced ODE system for controller synthesis
            """
            ## Inputs
            self.valve.angle_command = u[0]

            ## States
            self.tank_high_pressure.pressure = x[0]
            self.hose_high_pressure.m_dot = x[1]
            self.hose_high_pressure.outlet.pressure = x[2]
            self.pipe_high_pressure.m_dot = x[3]
            self.pipe_high_pressure.outlet.pressure = x[4]
            self.valve.angle = x[5]
            self.valve.outlet.pressure = x[6]
            self.pipe_low_pressure.m_dot = x[7]
            self.pipe_low_pressure.outlet.pressure = x[8]
            self.tank_low_pressure.outlet.pressure = x[8]
            self.valve_main.angle = x[9]
            self.valve_main.outlet.pressure = x[10]

            ## DAE
            self.valve_bundle.m_dot_update()
            self.valve.m_dot_update()
            self.valve_main.m_dot_update()

            ## ODE
            # tank
            ode2 = self.tank_high_pressure.p_dot()
            # hose
            ode3 = self.hose_high_pressure.m_2dot()
            ode4 = self.hose_high_pressure.p_dot_out()
            # pipe
            ode5 = self.pipe_high_pressure.m_2dot()
            ode6 = self.pipe_high_pressure.p_dot_out()
            # valve
            ode7 = self.valve.angle_dot()
            # pipe
            ode8 = self.pipe_low_pressure.p_dot_in()
            ode9 = self.pipe_low_pressure.m_2dot()
            # tank
            ode10 = self.tank_low_pressure.p_dot()
            # valve main
            ode11 = self.valve_main.angle_dot()
            ode12 = self.tank_engine.p_dot()

            x_dot = np.array([ode2, ode3, ode4, ode5, ode6, ode7, ode8, ode9, ode10, ode11, ode12])
            return x_dot

        def observe(self, t, x, u, params=None):
            p_sensor = x[10]
            noise = np.random.normal(1, 0.01, 1)
            p_sensor_noisy = noise[0] * p_sensor
            return p_sensor_noisy / self.system.scenario.state_observe_trajectory #self.low_pass_2nd_y[0] / self.system.scenario.state_observe_trajectory

    class Scenario(SystemModel.Scenario):
        def default(self):
            self.prechill()
            pass

        def linearize(self):
            self.state_observe_trajectory = [3e5]
            self.state_init = [9e5,  # 'p_tank_hp',
                               0.007, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0.007, 9e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               10, 3e5,  # 'angle_valve', 'p_valve_out',
                               0.007, 3e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               20,  # 'angle_valve_main',
                               1e5]  # 'p_tank_engine'
            self.state_command_init = [0.3]

        def analyze(self):
            self.state_observe_trajectory = [3e5]
            self.state_init = [9e5, 90,  # 'p_bundle', 'angle_valve_bundle',
                               9e5,  # 'p_tank_hp',
                               0.007, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0.007, 9e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               23, 3e5,  # 'angle_valve', 'p_valve_out',
                               0.007, 3e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               20,  # 'angle_valve_main',
                               1e5]  # 'p_tank_engine'
            self.state_command_init = [0]
            pass

        def tune(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 90, # 'p_bundle', 'angle_valve_bundle',
                               9e5, # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5, # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 3e5, # 'angle_valve', 'p_valve_out',
                               0, 3e5, # 'm_dot_pipe_lp', 'p_tank_lp',
                               0, # 'angle_valve_main',
                               1e5] # 'p_tank_engine'
            self.state_command_init = 0
            self.system.solver.time_end = 0.01

            def sequence(t):
                if t > 0:
                    self.system.state[1] = 90
                if t > 0.1:

                    self.system.plant.valve_main.angle_command = 0.2
                if t > 1.5:
                    self.system.plant.valve_main.angle_command = 0
                pass

            self.sequence = sequence
            pass

        def tune_fill(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 90, # 'p_bundle', 'angle_valve_bundle',
                               9e5, # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5, # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 1e5, # 'angle_valve', 'p_valve_out',
                               0, 1e5, # 'm_dot_pipe_lp', 'p_tank_lp',
                               0, # 'angle_valve_main',
                               1e5] # 'p_tank_engine'
            self.state_command_init = [0]
            self.system.solver.time_end = 2

            def sequence(t):
                if t > 0:
                    self.system.state[1] = 90
                pass

            self.sequence = sequence
            pass

        def comparison(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 90, # 'p_bundle', 'angle_valve_bundle',
                               9e5, # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5, # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 1e5, # 'angle_valve', 'p_valve_out',
                               0, 1e5, # 'm_dot_pipe_lp', 'p_tank_lp',
                               0, # 'angle_valve_main',
                               1e5] # 'p_tank_engine'
            self.state_command_init = [0]
            self.system.solver.time_end = 4

            def sequence(t):
                if t < 2.1:
                    self.system.state[11] = 1
                    pass
                if t < 0.1:
                    self.system.state_command = 0
                    self.system.controller.error_integral_past = 0
                    pass
                if t > 2.1:
                    self.system.plant.valve_main.angle_command = 0.22
                    pass
                if t > 3.1:
                    self.system.plant.valve_main.angle_command = 0
                    pass

            self.sequence = sequence
            pass

        def open_loop(self):
            p_in = 6.6e5 # 6.6
            target_pressure = 0.1e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [p_in, 0, # 'p_bundle', 'angle_valve_bundle',
                               p_in, # 'p_tank_hp',
                               0, p_in,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, p_in, # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 1e5, # 'angle_valve', 'p_valve_out',
                               0, 1e5, # 'm_dot_pipe_lp', 'p_tank_lp',
                               0, # 'angle_valve_main',
                               1e5] # 'p_tank_engine'
            self.state_command_init = 0
            self.system.solver.time_end = 0.4

            def sequence(t):
                self.system.state_command = 0.3
                if t > 1:
                    self.system.state_command = 0.3
                pass

            self.sequence = sequence
            pass

        def pressurization(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 90,  # 'p_bundle', 'angle_valve_bundle',
                               9e5,  # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 1e5,  # 'angle_valve', 'p_valve_out',
                               0, 1e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5]  # 'p_tank_engine'
            self.state_command_init = [0]
            self.system.solver.time_end = 8

            def sequence(t):
                if t > 0.1:
                    self.system.state[1] = 90
                pass

            self.sequence = sequence
            pass

        def drain(self):
            self.state_observe_trajectory = 0.5e5
            self.state_init = [10e5, 0,  # 'p_bundle', 'angle_valve_bundle',
                               8.7e5,  # 'p_tank_hp',
                               0, 8.7e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 8.7e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 1e5,  # 'angle_valve', 'p_valve_out',
                               0, 1e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               90,  # 'angle_valve_main',
                               1e5]#, 0 * 2.5 * 1e-3]  # 'p_tank_engine', 'v_prop'
            self.state_command_init = [0]
            self.system.solver.time_end = 3
            def sequence(t):
                if t > 1:
                    self.system.state_command = 1
                pass
            self.sequence = sequence
            pass

        def prechill(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 90,  # 'p_bundle', 'angle_valve_bundle',
                               9e5,  # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 3e5,  # 'angle_valve', 'p_valve_out',
                               0, 3e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5]  # 'p_tank_engine'
            self.state_command_init = 0
            self.system.solver.time_end = 2

            def sequence(t):
                if t > 0:
                    self.system.state[1] = 90
                if t > 0.1:
                    self.system.plant.valve_main.angle_command = 0.2
                if t > 1.5:
                    self.system.plant.valve_main.angle_command = 0
                pass

            self.sequence = sequence
            pass

        def startup(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 90,  # 'p_bundle', 'angle_valve_bundle',
                               9e5,  # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 3e5,  # 'angle_valve', 'p_valve_out',
                               0, 3e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5]  # 'p_tank_engine'
            self.state_command_init = 0
            self.system.solver.time_end = 1

            def sequence(t):
                if t > 0:
                    self.system.state[1] = 90
                if t > 0.1:
                    self.system.plant.valve_main.angle_command = 0.2
                pass

            self.sequence = sequence
            pass

        def startup_overshoot(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 90,  # 'p_bundle', 'angle_valve_bundle',
                               9e5,  # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 3.2e5,  # 'angle_valve', 'p_valve_out',
                               0, 3.2e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5]  # 'p_tank_engine'
            self.state_command_init = 0
            self.system.solver.time_end = 1

            def sequence(t):
                if t > 0:
                    self.system.state[1] = 90
                if t > 0.1:
                    self.system.plant.valve_main.angle_command = 0.2
                pass

            self.sequence = sequence
            pass

        def supply_drop(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 0,  # 'p_bundle', 'angle_valve_bundle',
                               9e5,  # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 3e5,  # 'angle_valve', 'p_valve_out',
                               0, 3e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5]  # 'p_tank_engine'
            self.state_command_init = 0
            self.system.solver.time_end = 2

            def sequence(t):
                if t > 0.1:
                    self.system.plant.valve_main.angle_command = 0.2
                pass

            self.sequence = sequence
            pass

        def over_pressure(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 90,  # 'p_bundle', 'angle_valve_bundle',
                               9e5,  # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 3e5,  # 'angle_valve', 'p_valve_out',
                               0, 3e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5]  # 'p_tank_engine'
            self.state_command_init = 0
            self.system.solver.time_end = 1

            def sequence(t):
                if t > 0:
                    self.system.state[1] = 90
                if t > 0.1:
                    self.system.plant.valve_main.angle_command = 0.2
                if t > 0.6:
                    self.system.state_observe = self.system.state_observe * 2
                pass

            self.sequence = sequence
            pass

        def sensor_failure(self):
            target_pressure = 3e5
            self.state_observe_trajectory = target_pressure
            self.state_init = [9e5, 90,  # 'p_bundle', 'angle_valve_bundle',
                               9e5,  # 'p_tank_hp',
                               0, 9e5,  # 'm_dot_hose_hp', 'p_hose_hp_out',
                               0, 9e5,  # 'm_dot_pipe_hp', 'p_pipe_hp_out',
                               0, 3e5,  # 'angle_valve', 'p_valve_out',
                               0, 3e5,  # 'm_dot_pipe_lp', 'p_tank_lp',
                               0,  # 'angle_valve_main',
                               1e5]  # 'p_tank_engine'
            self.state_command_init = 0
            self.system.solver.time_end = 1

            def sequence(t):
                if t > 0:
                    self.system.state[1] = 90
                if t > 0.1:
                    self.system.plant.valve_main.angle_command = 0.2
                if t > 0.6:
                    self.system.state_observe = self.system.state_observe * -1
                pass

            self.sequence = sequence
            pass

    class Variation(SystemModel.Variation):

        def prop_tank_volume(self):
            self.factor_list = [0.5, 1, 1.5]
            self.step_max = len(self.factor_list) - 1
            if hasattr(self, 'reference_value') is False:
                self.reference_value = self.system.plant.tank_low_pressure.volume
            try:
                self.system.plant.valve_main.angle_command = 0
                self.system.plant.tank_low_pressure.volume = self.reference_value * self.factor_list[self.step]
            except:
                pass

        def valve_time_constant(self):
            self.factor_list = [0.5, 1, 1.5]
            self.step_max = len(self.factor_list) - 1
            if hasattr(self, 'reference_value') is False:
                self.reference_value = self.system.plant.valve.pt1_time_constant_opening
            try:
                self.system.plant.valve_main.angle_command = 0
                self.system.plant.valve.pt1_time_constant_opening = self.reference_value * self.factor_list[self.step]
            except:
                pass

        def valve_cd(self):
            self.factor_list = [0.8, 1, 1.2]
            self.step_max = len(self.factor_list) - 1
            if hasattr(self, 'reference_value') is False:
                self.reference_value = self.system.plant.valve.Cd
            try:
                self.system.plant.valve_main.angle_command = 0
                self.system.plant.valve.Cd = self.reference_value * self.factor_list[self.step]
            except:
                pass

        def main_valve_time_constant(self):
            self.factor_list = [0.5, 1, 1.5]
            self.step_max = len(self.factor_list) - 1
            if hasattr(self, 'reference_value') is False:
                self.reference_value = self.system.plant.valve_main.pt1_time_constant_opening
            try:
                self.system.plant.valve_main.angle_command = 0
                self.system.plant.valve_main.pt1_time_constant_opening = self.reference_value * self.factor_list[self.step]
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
            noise = np.random.normal(1, 0.01, 1)
            return np.array([self.system.plant.valve.m_dot, self.system.plant.valve_main.m_dot, self.system.controller.state_command_windup, self.system.plant.tank_low_pressure.outlet.pressure * noise[0]])

        def plot_controller(self, recording):
            fig, ax1 = plt.subplots(figsize=(8, 4), layout='constrained')
            ax2 = ax1.twinx()
            plt1 = ax1.plot(recording['Time [s]'], np.ones_like(recording['Time [s]']) * self.system.scenario.state_observe_trajectory / 1e5, 'b--', linewidth=2, alpha=0.25, label='pressure target')
            plt2 = ax1.plot(recording['Time [s]'], recording['p_tank_lp'] * self.system.scenario.state_observe_trajectory / 1e5, 'b', linewidth=0.5, label='pressure observed')
            plt3 = ax2.plot(recording['Time [s]'], recording['command_angle_valve'] * 100 - 20, 'r', linewidth=0.5, label='press valve command ratio')
            plt4 = ax2.plot(recording['Time [s]'], recording['angle_valve'] / 90 * 100, 'r--', linewidth=0.5, label='press valve opening ratio')
            plt5 = ax2.plot(recording['Time [s]'], recording['angle_valve_main'] / 90 * 100, 'k--', linewidth=0.5, label='prop valve opening ratio')
            plt6 = ax2.plot(recording['Time [s]'], recording['m_dot_valve_press'] / 0.0059 * 100, 'g--', linewidth=0.5, label='mass flow target ratio')
            plts = plt1 + plt2 + plt3 + plt4 + plt5 + plt6 #+ plt7
            labs = [p.get_label() for p in plts]
            plt.legend(plts, labs, loc='center left', bbox_to_anchor=(1.2, 0.5))
            ax1.set_xlabel('Time [s]')
            ax1.set_ylabel('Pressure [bar]')
            ax2.set_ylabel('Ratio [%]')
            plt.title('Scenario: ' + self.system.scenario.name)
            ax1.grid()
            plt.tight_layout()
            plt.savefig(self.plot_string, bbox_inches='tight')
            plt.show()
            pass

        def plot_variation(self):
            fig, ax1 = plt.subplots(figsize=(8, 4))
            simulation = self.load(self.csv_string_list[0])
            plt1 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp'] * self.system.scenario.state_observe_trajectory / 1e5,'r--', label='p_out [0]')
            simulation = self.load(self.csv_string_list[1])
            plt2 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp'] * self.system.scenario.state_observe_trajectory / 1e5,'g', label='p_out [1]')
            simulation = self.load(self.csv_string_list[2])
            plt3 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp'] * self.system.scenario.state_observe_trajectory / 1e5,'b--', label='p_out [2]')
            plts = plt1 + plt2 + plt3
            labs = [p.get_label() for p in plts]
            plt.legend(plts, labs, loc='center left', bbox_to_anchor=(1.2, 0.5))
            ax1.set_xlabel('Time [s]')
            ax1.set_ylabel('Pressure [bar]')
            plt.title('Scenario: ' + self.system.scenario.name + ', Variation: ' + self.system.variation.name + ', Variation Factors: ' + str(self.system.variation.factor_list))
            ax1.grid()
            plt.tight_layout()
            plt.savefig(self.plot_string, bbox_inches='tight')
            plt.show()
            pass
