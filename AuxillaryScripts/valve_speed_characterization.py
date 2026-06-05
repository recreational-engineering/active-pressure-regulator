import matplotlib.pyplot as plt
import numpy as np

time_opening = np.array([0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.19, 0.20, 0.21])
time_opening = time_opening - time_opening[0]
position_opening = [0, 17.5, 47.5, 65, 80, 85, 88, 89.5, 90]

intersection_opening = 0.04
plt.plot(time_opening, position_opening)
plt.plot([0, intersection_opening], [0, 90])
plt.plot([0, time_opening[-1]], [90, 90])
plt.plot([intersection_opening, intersection_opening], [0, 90])
plt.title('Valve Opening Characterization')
plt.xlabel('Time [s]')
plt.ylabel('Angle [deg]')
plt.show()

time_closing = [0, 0.01, 0.02, 0.03, 0.04]
position_closing = [-90, -65, -32.5, -1, 0]
plt.plot(time_closing, position_closing)
intersection_closing = 0.03
plt.plot([0, intersection_closing], [-90, 0])
plt.plot([intersection_closing, intersection_closing], [-90, 0])
plt.title('Valve Closing Characterization')
plt.xlabel('Time [s]')
plt.ylabel('Angle [deg]')
plt.show()


pt1_time_constant_closing = intersection_closing - time_closing[0]
pt1_time_constant_opening = intersection_opening - time_opening[0]
print('closing: ', pt1_time_constant_closing)
print('opening: ', pt1_time_constant_opening)