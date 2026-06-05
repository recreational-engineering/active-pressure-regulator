""" Active Pressure Regulator Test Comparison"""
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import matplotlib.pyplot as plt
import pandas as pd
import scipy as sp
import numpy as np





#simulation_path = 'Simulations/20240523_095056_pressurization_default.csv' # bore0.004
simulation_path = 'Simulations/20240523_095908_pressurization_default.csv' # bore0.002
test_path = 'Recordings/20240516_225438_press05.csv'

#simulation_path = 'Simulations/20240523_104115_test_default.csv' # PT1O=0.04, PT1C=0.03
#simulation_path = 'Simulations/20240523_113151_test_default.csv' # PT1O=0.1, PT1C=0.06 Tu05
#simulation_path = 'Simulations/20240523_123506_test_default.csv' # PT1O=0.08, PT1C=0.06
#simulation_path = 'Simulations/20240523_130915_test_default.csv' # PT1O=0.02, PT1C=0.015
#simulation_path = 'Simulations/20240523_132547_test_default.csv' # PT1O=0.1, PT1C=0.06
#simulation_path = 'Simulations/20240523_134240_test_default.csv' # PT1O=0.04, PT1C=0.03 dt=0.003
#simulation_path = 'Simulations/20240523_141725_test_default.csv' # PT1O=0.01, PT1C=0.0075 dt=0.003
#simulation_path = 'Simulations/20240523_143647_test_default.csv' # PT1O=0.1, PT1C=0.06 dt=0.003
#simulation_path = 'Simulations/20240523_144924_test_default.csv' # PT1O=0.002, PT1C=0.0015 dt=0.003
#simulation_path = 'Simulations/20240523_145920_test_default.csv' # PT1O=0.2, PT1C=0.15 dt=0.003
#simulation_path = 'Simulations/20240523_150542_test_default.csv' # PT1O=0.4, PT1C=0.3 dt=0.003
#simulation_path = 'Simulations/20240523_151323_test_default.csv' # PT1O=0.8, PT1C=0.6 dt=0.003 okisch
# simulation_path = 'Simulations/20240523_151917_test_default.csv' # PT1O=0.04, PT1C=0.03 dt=0.003 okisch
# test_path = 'Recordings/20240522_230623_4bar_Ku5_Tu02.csv'
# recording_offset = -11.95 #-11.58
#
# simulation_path = 'Simulations/20240523_151917_test_default.csv' # PT1O=0.04, PT1C=0.03 dt=0.003 okisch
# test_path = 'Recordings/20240522_233427_3bar_Ku1_Tu02.csv'
# recording_offset = -10
#
# simulation_path = 'Simulations/20240523_170945_open_loop_default.csv'
# test_path = 'Recordings/20240523_161506_fill_05.csv'
# recording_offset = -11.41
#
# simulation_path = 'Simulations/20240523_171435_open_loop_default.csv'
# test_path = 'Recordings/20240523_161806_fill_1.csv'
# recording_offset = -15.95
#
# simulation_path = 'Simulations/20240523_191254_test_default_dt0003_valve025.csv'
# test_path = 'Recordings/20240523_162343_3bar_Ku5_Tu02.csv'
# recording_offset = -12.8

# simulation_path = 'Simulations/20240528_225302_test_default.csv'
# test_path = 'Recordings/20240526_151824_3bar_Ku5_Tu02_Kd0_LP3_S0.csv'
# recording_offset = -13.05





# hose system fill 03
simulation_path = 'Simulations/20240623_130015_open_loop_default.csv' #'Simulations/20240529_202203_open_loop_default.csv'
test_path = 'Recordings/20240529_182306_fill_03.csv'
recording_offset = -13.5-0.8
simulation_offset = 1-0.8 + 0.02

# hose system fill 1
simulation_path = 'Simulations/20240623_123537_open_loop_default.csv' #'Simulations/20240529_202624_open_loop_default.csv'
test_path = 'Recordings/20240529_182054_fill_1.csv'
recording_offset = -11.55-0.8
simulation_offset = 1-0.8 + 0.02 #+0.01

# pressurization
simulation_path = 'Simulations/20240629_002620_pressurization_default.csv'
test_path = 'Recordings/20240623_211802_lqr05_i1.csv'
recording_offset = -20.5
simulation_offset = 0

# prechill
simulation_path = 'Simulations/20240629_002940_prechill_default.csv'
test_path = 'Recordings/20240623_211802_lqr05_i1.csv'
recording_offset = -20 -15 - 0.5
simulation_offset = - 1

# startup
simulation_path = 'Simulations/20240629_002940_prechill_default.csv'
test_path = 'Recordings/20240623_211802_lqr05_i1.csv'
recording_offset = -20 -15 +4 - 0.2 + 0.75
simulation_offset = 0

# startup overshoot
# simulation_path = 'Simulations/20240630_211443_startup_overshoot_default.csv'
# test_path = 'Recordings/20240623_211802_lqr05_i1.csv'
# recording_offset = -20 -15 -2 -0.45
# simulation_offset = 0

#simulation_path = 'Simulations/20240526_230524_test_default.csv'
#test_path = 'Recordings/20240526_154437_3bar_Ku5_Tu02_Kd0_LP3_S0.csv'
#recording_offset = -4.15

simulation = pd.read_csv(simulation_path)
recording = pd.read_csv(test_path)
recording['Time [s]'] = recording['Time [s]'] / 1000
recording['Time [s]'] = recording['Time [s]'] - recording['Time [s]'].iloc[0] + recording_offset
simulation['Time [s]'] = simulation['Time [s]'] + simulation_offset
# smooth pressures
#recording['p_high_pressure [bar]'] = sp.signal.savgol_filter(recording['p_high_pressure [bar]'], 51, 3)
#recording['p_low_pressure [bar]'] = sp.signal.savgol_filter(recording['p_low_pressure [bar]'], 51, 3)

# simulation time
simulation_offset = 0

fig, ax1 = plt.subplots(figsize=(8, 4))
ax2 = ax1.twinx()

plt0 = ax1.plot(recording['Time [s]'], np.ones_like(recording['Time [s]']) * 3,'C3--', label='target pressure')
ax1.axhspan(3*1.04, 3*0.96, alpha=0.2, color='C3')
plt1 = ax1.plot(recording['Time [s]'], recording['p_low_pressure [bar]'], 'C3-', linewidth=1, label='observed pressure')
#plt2 = ax2.plot(recording['Time [s]'], (recording['Servo [deg]'] - 0.2) * 100, 'k-', linewidth=0.5, label='valve command ratio')
#plt3 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp'] * 3, 'C1-', linewidth=0.5, label='simulated pressure')
#plt4 = ax2.plot(simulation['Time [s]'], (simulation['command_angle_valve'] - 0.2) * 100, 'C0-', linewidth=0.5, label='simulated command ratio')
#plt5 = ax2.plot(simulation['Time [s]'], simulation['m_dot_valve_press'] / 0.007 * 100, 'C2-', linewidth=0.5, label='simulated mass flow')


# plt4 = ax1.plot(simulation['Time [s]'], simulation['p_pipe_hp_out'] / 1e5, 'g--', linewidth=2, label='[sim] pressurant pressure')
# plt5 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp_raw'] / 1e5, 'b--', linewidth=2, label='[sim] propellant pressure')
# #plt6 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp'] * 3e5 / 1e5, 'g--', label='[sim] p_out_filter')
# plt6 = ax2.plot(simulation['Time [s]'], simulation['command_angle_valve'], 'k--', linewidth=2, label='[sim] valve command ratio')
# #plt8 = ax2.plot(simulation['Time [s]'], simulation['m_dot_valve_main'] / 0.15, 'g--', label='m_dot')
# plt8 = ax2.plot(simulation['Time [s]'], simulation['angle_valve'] / 90, 'r--', label='[sim] valve opening ratio')
#
# #plt0 = ax1.plot(recording['Time [s]'], recording['p_target [bar]'], 'r-', label='p_out_target')
# plt1 = ax1.plot(recording['Time [s]'], recording['p_high_pressure [bar]'], 'g-', linewidth=0.5, label='pressurant pressure')
# plt2 = ax1.plot(recording['Time [s]'], recording['p_low_pressure [bar]'], 'b-', linewidth=0.5, label='ppropellant pressure')
# #plt3 = ax1.plot(recording['Time [s]'], recording['low_pass_2nd'], 'g-', label='p_out_filter')
# plt3 = ax2.plot(recording['Time [s]'], recording['Servo [deg]'], 'k-', label='valve command ratio')

plts = plt0 + plt1 #+ plt2 + plt3 + plt4
labs = [p.get_label() for p in plts]
leg = plt.legend(plts, labs, loc='center left', bbox_to_anchor=(1.2, 0.5))
ax1.set_xlabel('Time [s]')
ax1.set_ylabel('Pressure [bar]')
ax2.set_ylabel('Ratio [%]')
plt.title('Startup_overshoot')
plt.xlim([0, 4])
ax1.set_ylim([2.4, 3.5])
ax2.set_ylim([-1, 20])
ax1.grid()
plt.tight_layout()

for legobj in leg.legendHandles:
    legobj.set_linewidth(2.0)

plt_string = 'comb_req'
plt.savefig('Plots/' + plt_string + '.jpg', bbox_inches='tight')
plt.show()

a