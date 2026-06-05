""" Active Pressure Regulator System Solver """
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import numpy as np

class Solver:
    """
    System solver class. Hnadling solver type and time stepping.
    """
    def __init__(self, system: object,
                 time_start: float = 0,
                 time_step: float = 1e-3,
                 solver_ivp: str = 'RK45',
                 scenario: str = None, variation: str = None):
        self.system = system
        self.time_start = time_start
        self.time_step = time_step
        self.solver_ivp = solver_ivp

    def solve(self):
        # configuration
        self.system.solver = self
        self.finished = False
        while self.finished == False:
            print('Starting solver')
            # initialize new object
            self.system.object_update()
            # time discretized loop
            self.time = self.time_start
            while self.time < self.time_end:
                self.time = np.around(self.time + self.time_step, 3)
                time_span_ivp = np.array([np.around(self.time-self.time_step,3), self.time])
                self.system.response(self.time, time_span_ivp, self.solver_ivp)
        pass
