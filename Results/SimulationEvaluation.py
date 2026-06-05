""" Active Pressure Regulator Sim Evaluation"""
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import matplotlib.pyplot as plt
import pandas as pd
import scipy as sp

sim_path = 'Simulations/20240623_134241_tune_default.csv'

simulation = pd.read_csv(sim_path)

# recording time
recording_offset = 0


# simulation time
simulation_offset = 0

fig, ax1 = plt.subplots(figsize=(10, 5))
ax2 = ax1.twinx()
plt1 = ax1.plot(simulation['Time [s]'], simulation['p_pipe_hp_out'] / 1e5, 'y--', label='[sim] p_in')
plt2 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp_raw'] / 1e5, 'b--', linewidth=0.25, label='[sim] p_out_raw')
#plt6 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp'] * 3e5 / 1e5, 'g--', label='[sim] p_out_filter')
plt3 = ax2.plot(simulation['Time [s]'], simulation['command_angle_valve'], 'k--', label='[sim] valve_command')
#plt8 = ax2.plot(simulation['Time [s]'], simulation['m_dot_valve_main'] / 0.15, 'g--', label='m_dot')
#plt8 = ax2.plot(simulation['Time [s]'], simulation['angle_valve'] / 90, 'r--', label='[sim] valve_actual')
plts = plt1 + plt2 + plt3
labs = [p.get_label() for p in plts]
plt.legend(plts, labs, loc='center left', bbox_to_anchor=(1.1, 0.5))
ax1.set_xlabel('Time [s]')
ax1.set_ylabel('Pressure [bar]')
ax2.set_ylabel('Ratio [%]')
plt.title('Test')
#plt.xlim([60, 65])
#ax1.set_ylim([0.5, 3.5])
ax1.grid()
plt.tight_layout()
plt.show()
a