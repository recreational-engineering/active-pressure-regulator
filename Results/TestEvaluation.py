""" Active Pressure Regulator Test Evaluation"""
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import matplotlib.pyplot as plt
import pandas as pd
import scipy as sp

test_path = 'Recordings/20240623_211802_lqr05_i1.csv'

recording = pd.read_csv(test_path)

# recording time
recording_offset = 0
recording['Time [s]'] = recording['Time [s]'] / 1000
recording['Time [s]'] = recording['Time [s]'] - recording['Time [s]'].iloc[0] + recording_offset
# smooth pressures
#recording['p_high_pressure [bar]'] = sp.signal.savgol_filter(recording['p_high_pressure [bar]'], 51, 3)
#recording['p_low_pressure [bar]'] = sp.signal.savgol_filter(recording['p_low_pressure [bar]'], 51, 3)

# simulation time
simulation_offset = 0

fig, ax1 = plt.subplots(figsize=(10, 5))
ax2 = ax1.twinx()
plt1 = ax1.plot(recording['Time [s]'], recording['p_target [bar]'], 'r-', label='target pressure')
plt2 = ax1.plot(recording['Time [s]'], recording['p_low_pressure [bar]'], 'b-', linewidth=0.25, label='observed pressure')
#plt3 = ax1.plot(recording['Time [s]'], recording['low_pass_2nd'], 'g-', label='p_out_filter')
#plt4 = ax1.plot(recording['Time [s]'], recording['p_high_pressure [bar]'], 'y-', linewidth=0.5, label='p_in_raw')
plt5 = ax2.plot(recording['Time [s]'], recording['Servo [deg]'], 'k-', label='valve command ratio')
plts = plt1 + plt2 + plt5
labs = [p.get_label() for p in plts]
plt.legend(plts, labs, loc='center left', bbox_to_anchor=(1.1, 0.5))
ax1.set_xlabel('Time [s]')
ax1.set_ylabel('Pressure [bar]')
ax2.set_ylabel('Ratio [%]')
plt.title('Test pre-chill')
plt.xlim([19, 29])
ax1.set_ylim([0.9, 3.5])
ax1.grid()
plt.tight_layout()

plt_string = 'test_fill'
plt.savefig('Plots/' + plt_string + '.jpg', bbox_inches='tight')
plt.show()
#a