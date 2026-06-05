import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

#plt_string = 'var_lqr'
#csv_string = ['20240630_120922_startup_default.csv', '20240630_121223_startup_default.csv', '20240630_121439_startup_default.csv']
#csv_string = ['20240628_194156_startup_default.csv', '20240628_194638_startup_default.csv', '20240628_194952_startup_default.csv']

#plt_string = 'var_int'
#csv_string = ['20240628_192753_startup_default.csv', '20240628_191619_startup_default.csv', '20240628_193145_startup_default.csv']

#plt_string = 'var_freq'
#csv_string = ['20240628_195702_startup_default.csv', '20240628_194638_startup_default.csv', '20240628_201847_startup_default.csv']

#plt_string = 'var_cd'
#csv_string = ['20240628_235409_startup_valve_cd.csv', '20240628_235700_startup_valve_cd.csv', '20240629_000030_startup_valve_cd.csv']

#plt_string = 'var_pt1'
#csv_string = ['20240628_234458_startup_valve_time_constant.csv', '20240628_234748_startup_valve_time_constant.csv', '20240628_235042_startup_valve_time_constant.csv']

#plt_string = 'var_tank'
#csv_string = ['20240629_173516_startup_prop_tank_volume.csv', '20240629_173730_startup_prop_tank_volume.csv', '20240629_173937_startup_prop_tank_volume.csv']

plt_string = 'var_test_int'
csv_string = ['20240623_211516_lqr05_without_i.csv', '20240623_211802_lqr05_i1.csv', '20240623_212009_lqr05_i10.csv']



target = 3

csv_dir = 'Simulations/'
fig, ax1 = plt.subplots(figsize=(8, 4))
ax2 = ax1.twinx()
simulation = pd.read_csv(csv_dir + csv_string[0])
plt0 = ax1.plot(simulation['Time [s]'], np.ones_like(simulation['Time [s]']) * target,'g--', label='target')
plt4 = ax2.plot(simulation['Time [s]'], simulation['angle_valve_main'] / 90 * 100,'k', linewidth=0.5, label='prop valve opening ratio')
plt1 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp'] * target,'r', linewidth=0.5, label='observed, weight*0.5')
simulation = pd.read_csv(csv_dir +csv_string[1])
plt2 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp'] * target,'g', linewidth=0.5, label='observed, weight*1')
simulation = pd.read_csv(csv_dir+csv_string[2])
plt3 = ax1.plot(simulation['Time [s]'], simulation['p_tank_lp'] * target,'b', linewidth=0.5, label='observed, weight*1.5')
plts = plt0  + plt1 + plt2 + plt3 + plt4
labs = [p.get_label() for p in plts]
plt.legend(plts, labs, loc='center left', bbox_to_anchor=(1.2, 0.5))

ax1.set_xlabel('Time [s]')
ax1.set_ylabel('Pressure [bar]')
ax2.set_ylabel('Ratio [%]')
plt.title('Scenario: ' + 'startup' + ', Variation: ' + 'LQR actuator weight')# + ', Variation Factors: ' + str(self.system.variation.factor_list))
ax1.grid()
plt.tight_layout()
plt.savefig('Plots/' + plt_string + '.jpg', bbox_inches='tight')
plt.show()
a