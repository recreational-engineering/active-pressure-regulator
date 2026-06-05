import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

plt_string = 'var_test_int'
csv_string = ['20240623_211516_lqr05_without_i.csv', '20240623_211802_lqr05_i1.csv', '20240623_212009_lqr05_i10.csv']

#plt_string = 'var_test_lqr'
#csv_string = ['20240623_212227_lqr01_i5.csv', '20240623_211802_lqr05_i1.csv', '20240623_210833_lqr.csv']


target = 3


csv_dir = 'Recordings/'
fig, ax1 = plt.subplots(figsize=(8, 4))
recording = pd.read_csv(csv_dir + csv_string[0])
recording_offset = -2.4
recording['Time [s]'] = recording['Time [s]'] / 1000
recording['Time [s]'] = recording['Time [s]'] - recording['Time [s]'].iloc[0] + recording_offset
plt0 = ax1.plot(recording['Time [s]'], np.ones_like(recording['Time [s]']) * target,'g--', label='target')
plt1 = ax1.plot(recording['Time [s]'], recording['p_low_pressure [bar]'], 'r-', linewidth=0.25, label='observed pressure, gain=0')
recording = pd.read_csv(csv_dir +csv_string[1])
recording_offset = 0
recording['Time [s]'] = recording['Time [s]'] / 1000
recording['Time [s]'] = recording['Time [s]'] - recording['Time [s]'].iloc[0] + recording_offset
plt2 = ax1.plot(recording['Time [s]'], recording['p_low_pressure [bar]'], 'g-', linewidth=0.25, label='observed pressure, gain=2.5')
recording = pd.read_csv(csv_dir+csv_string[2])
recording_offset = -4.75
recording['Time [s]'] = recording['Time [s]'] / 1000
recording['Time [s]'] = recording['Time [s]'] - recording['Time [s]'].iloc[0] + recording_offset
plt3 = ax1.plot(recording['Time [s]'], recording['p_low_pressure [bar]'], 'b-', linewidth=0.25, label='observed pressure, gain=10')
plts = plt0  + plt1 + plt2 + plt3
labs = [p.get_label() for p in plts]
plt.legend(plts, labs, loc='center left', bbox_to_anchor=(1.2, 0.5))

plt.xlim([37, 40])
ax1.set_ylim([1.9, 3.5])
ax1.set_xlabel('Time [s]')
ax1.set_ylabel('Pressure [bar]')
plt.title('Test integration gain variation')# + ', Variation Factors: ' + str(self.system.variation.factor_list))
ax1.grid()
plt.tight_layout()
plt.savefig('Plots/' + plt_string + '.jpg', bbox_inches='tight')
plt.show()