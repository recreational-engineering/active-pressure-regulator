""" Active Pressure Regulator System Model """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.3"

import control as ct
import numpy as np
import csv
from datetime import datetime
import pandas as pd

class SystemModel:
    """
    General System Model Class
    used for storing a fluid system, controller, scenarios, variations and evaluations
    """
    def __init__(self, controller_type: str = None,
                 state_label: list = None, state_command_label: list = None, state_observe_label: list = None, state_dae_label: list = None,
                 state_init: list = None, state_command_init: list = None, **kwargs):
        # labels
        self.state_label = state_label
        self.state_command_label = state_command_label
        self.state_observe_label = state_observe_label
        self.state_dae_label = state_dae_label
        # solver
        self.evaluation = self.Evaluation(system=self, **kwargs)
        self.plant = self.Plant(system=self, **kwargs)
        self.scenario = self.Scenario(system=self, **kwargs)
        self.variation = self.Variation(system=self, **kwargs)
        self.controller = self.Controller(system=self, **kwargs)
        # dead time simulation parameters
        self.delay = 0.01
        self.index_queue = 0
        self.queue = np.zeros(int(np.around(self.delay / 0.01)))

    def object_update(self):
        """
        setting initial states and variations
        """
        self.scenario.update()
        self.variation.update()
        self.state = self.scenario.state_init
        self.state_command = self.scenario.state_command_init
        self.controller.error_integral_past = 0
        self.state_command = self.scenario.state_command_init
        self.evaluation.recording_start()
        print('System object updated')
        pass

    def response(self, time, time_span_ivp, solver_ivp):
        """
        used by the solver class to solve the system during every solving step
        """
        self.time = time
        plant = self.plant.input_output()
        controller = self.controller.function

        # delay
        # self.queue[self.index_queue] = self.state_command
        # self.index_queue = self.index_queue + 1
        # if self.index_queue >= len(self.queue):
        #     self.index_queue = 0
        # self.state_command = self.queue[self.index_queue]

        time_ivp, output_ivp = ct.input_output_response(plant, T=time_span_ivp,
                                                        U=self.state_command, X0=self.state,
                                                        solve_ivp_method=solver_ivp, solve_ivp_kwargs={'max_step': 0.05})
        self.state = output_ivp[:, -1]
        self.state_observe = self.plant.observe(time, self.state, self.state_command)
        self.scenario.sequence(time)
        self.state_command = controller().tolist()
        self.evaluation.save()

        print(np.around(time, 3), 'time')
        print(np.around(self.state_observe, 3), 'observe')
        print(np.around(self.state_command, 3), 'control')
        print(np.around(self.state[9]/0.007, 3), 'flow')

        # valve dead band
        if self.state_command <= 0.2:
            self.state_command = 0
        else:
            self.state_command = (self.state_command - 0.2) / 0.8

    class Plant:
        """
        General Plant Class
        storing the system topology
        """
        def __init__(self, system: object = None, **kwargs):
            self.system = system
            self.topo()

        def topo(self):
            """contains all components of the plant and initializes them"""
            pass

        def ode(self, t, x, u, **kwargs):
            """gives the ordinary differential equation system of the plant"""
            pass

        def observe(self, t, x, u, **kwargs):
            """gives system outputs"""
            return x

        def state_dae(self):
            """gives direct algebraic equation outputs of the plant"""
            pass

        def input_output(self):
            """gives input output system"""
            return ct.NonlinearIOSystem(self.ode, states=self.system.state_label,
                                        inputs=self.system.state_command_label,
                                        name='plant')

        def input_output_analysis(self):
            """gives input output system"""
            return ct.NonlinearIOSystem(self.ode, self.observe, states=self.system.state_label,
                                 inputs=self.system.state_command_label, outputs=self.system.state_observe_label,
                                 name='plant')

        def state_space(self):
            """gives state space system"""
            io = self.input_output()
            self.system.scenario.linearize()
            ss = io.linearize(self.system.scenario.state_init, self.system.scenario.state_command_init)
            return ss


        def linearized(self):
            self.system.scenario.linearize()
            lin_state_space = ct.linearize(self.input_output(), self.system.scenario.state_init, self.system.scenario.state_command_init)
            return lin_state_space

        def linearized_controller_synth(self):
            self.system.scenario.linearize()
            sys = ct.NonlinearIOSystem(self.ode_controller_synth,
                                        name='plant')
            lin_state_space = ct.linearize(sys, self.system.scenario.state_init, self.system.scenario.state_command_init)
            return lin_state_space

        def natural_frequency(self):
            ct.damp(self.linearized(), doprint=True)
            pass

        def margin(self):
            a = ct.margin(self.linearized()) # gm, pm
            return a

        def sequence(self, t):
            """contains control sequence of plant"""
            pass

    class Controller:
        """
        General Controller Class
        """
        def __init__(self, system: object = None, controller: str = None, **kwargs):
            self.system = system
            if controller is not None:
                self.name = controller
            else:
                self.name = 'default'

        @property
        def name(self):
            return self.__name

        @name.setter
        def name(self, value):
            self.__name = value
            try:
                self.set = getattr(self, self.__name)
            except:
                'controller ' + self.name + ' is not implemented. Using default'
                self.__name = 'default'
                self.set = getattr(self, self.__name)
            self.function = self.set()

        def default(self):
            self.pid()
            pass

        def expert(self):
            # parameters
            self.unpressed_limit = 0.001
            self.unpressed_open_time = 0.5
            self.unpressed_close_time = 1
            self.unpressed_opening = 0.1
            self.fill_limit = 0.999
            self.fill_reset_limit = 0.35
            self.overpressure_cooldown = 1
            self.sensor_failure_cooldown = 1
            # init
            self.pid_function = self.pid()
            self.lqr_function = self.lqr()
            self.press_deflag_time = 0
            self.press_flag = False
            self.press_flag_time = 0
            self.pressurization_flag = False
            self.safety_flag = False
            self.overpressure_flag = False
            self.sensor_failure_flag = False
            self.control_past = 0
            self.storage1 = 0
            self.storage2 = 0

            def function():
                pressure = self.system.state_observe * self.system.scenario.state_observe_trajectory
                # check safety conditions
                if self.system.state_observe > 1.25:
                    self.safety_flag = True
                    self.overpressure_flag = True
                    self.overpressure_time = self.system.time
                if pressure < 0.8e5 or pressure > 100e5:
                    self.safety_flag = True
                    self.sensor_failure_flag = True
                    self.sensor_failure_time = self.system.time

                #self.safety_flag = False

                # expert control mode switching
                if self.safety_flag is True: # safety modes
                    print('entering safety mode')
                    if self.overpressure_flag is True:
                        control = 0
                        print('overpressure mode')
                        #if self.system.time - self.overpressure_time >= self.overpressure_cooldown:
                        #    self.overpressure_flag = False
                    elif self.sensor_failure_flag is True:
                        control = 0
                        print('sensor failure mode')
                        #if self.system.time - self.sensor_failure_time >= self.sensor_failure_cooldown:
                        #    self.sensor_failure_flag = False
                    else:
                        print('leaving safety mode')
                        self.safety_flag = False

                else: # main operation modes
                    if self.system.state_observe < self.fill_reset_limit:
                        self.pressurization_flag = True

                    if self.system.state_observe < self.unpressed_limit: # unpressurized mode
                        print('unpressurized mode')
                        control = 0.0
                        # if self.press_flag is False:
                        #     control = 0.0
                        #     if self.system.time - self.press_deflag_time > self.unpressed_close_time:
                        #         self.press_flag = True
                        #         self.press_flag_time = self.system.time
                        # if self.press_flag is True:
                        #     control = self.unpressed_opening
                        #     if self.system.time - self.press_flag_time > self.unpressed_open_time:
                        #         self.press_flag = False
                        #         self.press_deflag_time = self.system.time

                    elif self.pressurization_flag is True:
                        if self.system.state_observe < self.fill_limit:
                            print('pressurization mode')
                            #self.mode = 'fill'
                            #control = self.pid_function(self.system.state_observe)
                            self.storage1 = self.gain_lqr
                            self.storage2 = self.gain_integral
                            self.gain_lqr = 0.01
                            self.gain_integral = 0.01
                            control = self.lqr_function(self.system.state_observe)
                        else:
                            self.pressurization_flag = False
                            #self.mode = 'PI'
                            self.error_integral_past = 0
                            self.gain_lqr = self.storage1
                            self.gain_integral = self.storage2
                            #control = self.pid_function(self.system.state_observe)
                            control = self.lqr_function(self.system.state_observe)

                    else: # standard pid mode
                        print('standard mode')
                        #control = self.pid_function(self.system.state_observe)
                        control = self.lqr_function(self.system.state_observe)




                # output
                control = np.clip(control, self.state_command_min, self.state_command_max)
                self.control_past = control
                return control

            return function

        def pid(self):
            self.state_command_min = 0
            self.state_command_max = 1
            self.error_integral_past = 0
            self.error_proportional_past = 0
            self.state_command_windup = 0
            self.time = 0
            self.time_past = self.time
            self.mode = 'PI'
            # self.delay = 0.075 # 0.075
            # self.index_queue = 0
            # self.queue = np.zeros(int(np.around(self.delay / 0.005)))

            def function(state_observe):
                self.time = self.system.time
                # gain definition
                Ku = 0.5 # fullscale = 50, 5, 10, 20, 40, 100
                Tu = 0.05 # fullscale = 0.5, 0.4, 0.3, 0.3, 0.3, 0.3

                td = 0.075 # todzeit
                tau = 0.2# 63% rise time
                gp = 2.86 / 0.1 # process gain = impulse observe change % / impulse control change %

                mode = self.mode
                if mode == 'PID':
                    a, b, c = 0.6, 1.2, 0.075
                elif mode == 'no_overshoot':
                    a, b, c = 0.2, 0.4, 0.066
                elif mode == 'fill':
                    a, b, c = 0.45 * 0.01, 0.54 * 0.001, 0
                elif mode == 'tune':
                    a, b, c = 1, 0, 0
                elif mode == 'PI':
                    a, b, c = 0.45, 0.54, 0
                gain_proportional = a * Ku # ziegler nichols
                gain_integral = b * Ku / Tu # ziegler nichols
                gain_derivative = c * Ku * Tu
                #gain_proportional = 0.9 / gp * (tau / td + 0.092) # cohen-coon
                #gain_integral = 1 / (3.33 * td * (tau + 0.092 * td) / (tau + 2.22 * td)) # cohen-coon
                # error calc
                time_step = (self.time - self.time_past)
                error_proportional = 1 - state_observe
                error_integral = self.error_integral_past + error_proportional * time_step
                error_derivative = (error_proportional - self.error_proportional_past) / time_step

                control = gain_proportional * error_proportional + gain_integral * error_integral + gain_derivative * error_derivative
                self.state_command_windup = control
                if control > self.state_command_max:
                    print('saturated')
                    error_integral = 0
                    control = gain_proportional * error_proportional + gain_integral * error_integral + gain_derivative * error_derivative
                if control < self.state_command_min:
                    print('saturated')
                    error_integral = 0
                    control = gain_proportional * error_proportional + gain_integral * error_integral + gain_derivative * error_derivative
                # control output
                self.time_past = self.time
                self.error_integral_past = error_integral
                self.error_proportional_past = error_proportional
                #print(error_proportional, 'error_proportional')
                #print(control, 'control_pid')


                if control > 0.001:
                   control = control * (1 - 0.2) + 0.2
                elif control <= 0.001:
                   control = 0.2

                # signal delay
                # self.queue[self.index_queue] = np.clip(control, self.state_command_min, self.state_command_max)
                # self.index_queue = self.index_queue + 1
                # if self.index_queue > len(self.queue)-1:
                #     self.index_queue = 0
                return np.clip(control, self.state_command_min, self.state_command_max)#self.queue[self.index_queue]

            return function

        def lqr(self):
            self.lqr_gain = 0
            self.weight_state = np.diag([0,0,
                                         0,0,0,0,
                                         0,0,1,0,
                                         0])
            self.weight_control = np.diag([4]) # 0.1 without delay, 50 with delay
            self.linsys = self.system.plant.linearized_controller_synth()
            #self.linsys_discretized = ct.sample_system(self.linsys, 0.001)
            #pole = ct.damp(self.linsys)
            gain, s, e = ct.lqr(self.linsys, self.weight_state, self.weight_control)
            self.gain_lqr = gain[0,8]
            self.gain_integral = 2.5 # 25 without delay, 1 with delay
            self.time = 0
            self.time_past = self.time
            self.error_integral_past = 0
            self.control_ff = 0
            self.ff_flag = False
            self.control_past = 0

            self.delay = 0.03 # 0.075
            self.index_queue = 0
            self.queue = np.ones(int(np.around(self.delay / 0.005)))
            self.queue_control = np.zeros(int(np.around(self.delay / 0.005)))

            def function(state_observe):

                # lqr
                error_proportional = 1 - state_observe

                control_lqr = self.gain_lqr * error_proportional

                # i
                self.time = self.system.time
                time_step = (self.time - self.time_past)
                error_integral = self.error_integral_past + error_proportional * time_step
                control_integral = error_integral * self.gain_integral

                #if error_proportional > 0.033:
                #    self.control_ff = 0.0625

                control = control_lqr + control_integral + self.control_ff

                if control > 0.001:
                   control = control * (1 - 0.2) + 0.2
                elif control <= 0.001:
                   control = 0.2

                if control >= 1:
                    print('saturated')
                    error_integral = self.error_integral_past
                if control <= 0.2:
                    print('saturated')
                    error_integral = self.error_integral_past
                control_integral = error_integral * self.gain_integral
                control = control_lqr + control_integral + self.control_ff

                self.time_past = self.time
                self.error_integral_past = error_integral
                self.control_past = control
                # self.queue_control[self.index_queue] = control


                if control > 0.001:
                   control = control * (1 - 0.2) + 0.2
                elif control <= 0.001:
                   control = 0.2

                return np.clip(control, self.state_command_min, self.state_command_max)
            return function

        def input_output(self):
            """gives input output system"""
            function = self.pid()
            return ct.NonlinearIOSystem(None, function,
                                 outputs=self.system.state_command_label, inputs=['p_tank_lp', 'trajectory'],
                                 name='controller')

        def input_output_closed_loop(self):
            plant = self.system.plant.input_output_analysis()
            controller = self.input_output()
            closed_loop = ct.interconnect((plant, controller), states=self.system.state_label, inputs=['trajectory'], outputs=self.system.state_observe_label)
            return closed_loop

        def linearized(self):
            lin_state_space = ct.linearize(self.input_output_closed_loop(), self.system.scenario.state_init, self.system.scenario.state_observe_trajectory)
            return lin_state_space

        def margin(self):
            a = ct.margin(self.linearized())
            return a

        # def lqr(self):
        #     control = self.system.scenario.state_command_trajectory - self.gain_lqr() @ (self.system.state - self.system.scenario.state_trajectory)
        #     return np.clip(control, self.state_command_min, self.state_command_max)
        #
        # def gain_lqr(self):
        #     if self.gain is None:
        #         k, s, e = ct.lqr(self.system.plant.state_space(), self.system.scenario.state_weight, self.system.scenario.state_command_weight)
        #         self.gain = k
        #     return self.gain

        def hinf(self):
            control = 0
            return np.clip(control, self.state_command_min, self.state_command_max)

        def gain_hinf(self):
            if self.gain is None:
                self.gain = 0#ct.mixsyn(self.system.plant.ss, self.weight_hinf_optimal, self.weight_hinf_effort, self.weight_hinf_robust
            return self.gain

    class Scenario:
        """
        system scenario library
        """
        def __init__(self, system: object = None, scenario: str = None, **kwargs):
            self.system = system
            if scenario is not None:
                self.name = scenario
            else:
                self.name = 'default'

        @property
        def name(self):
            return self.__name

        @name.setter
        def name(self, value):
            self.__name = value
            self.set = getattr(self, self.__name)
            pass

        def update(self):
            try:
                self.set()
            except:
                print('Scenario ' + self.name + ' is not implemented. Using default')
                self.__name = 'default'
                self.set()
            print('Scenario used: ' + self.__name)
            pass

        def default(self):
            pass

    class Variation:
        """
        system variation library
        """
        def __init__(self, system: object = None, variation: str = None, **kwargs):
            self.system = system
            if variation is not None:
                self.name = variation
            else:
                self.name = 'default'

        @property
        def name(self):
            return self.__name

        @name.setter
        def name(self, value):
            self.__name = value
            self.step = 0
            #try:
            self.next_variation = getattr(self, self.__name)
            self.next_variation()
            # except:
            #     print('Variation ' + self.__name + ' is not implemented. Using default')
            #     self.__name = 'default'
            #     self.next_variation = getattr(self, self.__name)
            #     self.next_variation()
            print('Variation used: ' + self.__name)


        def update(self):
            if self.step >= self.step_max:
                try:
                    self.system.solver.finished = True
                except:
                    print('no solver connected')
            else:
                pass
            self.next_variation()
            self.step = self.step + 1
            pass

        def default(self):
            self.step_max = 0
            pass

    class Evaluation:
        """
        system evaluation library and utility functions
        """
        def __init__(self, system: object = None, **kwargs):
            self.system = system
            self.csv_string_list = []
            self.log_directory = 'Simulations/'
            self.plot_directory = 'Plots/'

        def read_dae(self):
            pass

        def recording_start(self):
            self.log_name = datetime.today().strftime('%Y%m%d_%H%M%S_') + self.system.scenario.name + '_' + self.system.variation.name
            self.plot_string = self.plot_directory + self.log_name + '.jpg'
            self.csv_string = self.log_directory + self.log_name + '.csv'
            self.csv_string_list.append(self.csv_string)
            self.save_header()
            pass

        def save_header(self):
            time = ['Time [s]']
            vector = np.hstack((time, self.system.state_label, self.system.state_observe_label, self.system.state_command_label, self.system.state_dae_label))
            with open(self.csv_string, 'a') as f:
                writer = csv.writer(f)
                writer.writerow(vector)
            return

        def save(self):
            vector = np.hstack((self.system.time, self.system.state, self.system.state_observe, self.system.state_command, self.read_dae()))
            with open(self.csv_string, 'a') as f:
                writer = csv.writer(f)
                writer.writerow(vector)
            return

        def load(self, csv_string):
            simulation = pd.read_csv(csv_string)
            #recording = np.loadtxt(csv_string, delimiter=",", dtype=str)
            #recording = np.delete(recording, (0), axis=0).astype(float)
            return simulation

        def plot(self):
            if self.system.variation.name == 'default':
                simulation = self.load(self.csv_string)
                self.plot_controller(simulation)
            else:
                self.plot_variation()
            pass



