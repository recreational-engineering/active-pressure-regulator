import numpy as np
from scipy.optimize import curve_fit
import CoolProp.CoolProp as CP
import matplotlib.pyplot as plt
import matplotlib
import pandas as pd

m_dot_measured = 0.052
dp_measured = 5.05 - 1.58
rho_water = CP.PropsSI('D', 'T', 293, 'P', 1*1e5, 'Water')
rho_eth = CP.PropsSI('D', 'T', 293, 'P', 1*1e5, 'Ethanol')
A = 1
Cd = m_dot_measured / (A * np.sqrt(2 * rho_water * dp_measured))
dp_eth = (m_dot_measured / (Cd * A)) ** 2 / (2 * rho_eth)

#matplotlib.use('Qt5Agg')
#
# T = np.arange(450, 500, 0.5)
# pr1 = CP.PropsSI('PRANDTL', 'T', T, 'P', 35*1e5, 'Ethanol')
# pr2 = CP.PropsSI('PRANDTL', 'T', T, 'P', 40*1e5, 'Ethanol')
# pr3 = CP.PropsSI('PRANDTL', 'T', T, 'P', 45*1e5, 'Ethanol')
# plt.plot(T, pr1, label='35bar')
# plt.plot(T, pr2, label='40bar')
# plt.plot(T, pr3, label='45bar')
# plt.xlabel('T [K]')
# plt.ylabel('Prandtl number')
# plt.legend()
# plt.show()

filename = ['Liner_Hot_Gas.txt', 'Liner_Fluid.txt', 'Jacket_Fluid.txt', 'Jacket_Ambient.txt']
linerhg = np.delete(np.loadtxt(filename[1], delimiter=' ', dtype='str'), 2, 1)
linerfluid = np.delete(np.loadtxt(filename[0], delimiter=' ', dtype='str'), 2, 1)
jacketfluid = np.delete(np.loadtxt(filename[2], delimiter=' ', dtype='str'), 2, 1)
jacketamb = np.delete(np.loadtxt(filename[3], delimiter=' ', dtype='str'), 2, 1)

linerhg = np.char.strip(linerhg, chars='mm')
linerfluid = np.char.strip(linerfluid, chars='mm')
jacketfluid = np.char.strip(jacketfluid, chars='mm')
jacketamb = np.char.strip(jacketamb, chars='mm')

linerhg = linerhg.astype(float)
linerfluid = linerfluid.astype(float)
jacketfluid = jacketfluid.astype(float)
jacketamb = jacketamb.astype(float)


liner_t = linerfluid[:,1] - linerhg[:,1]
channel = jacketfluid[:,1] - linerfluid[:,1]

# plt.plot(liner_t)
# plt.plot(channel)
# plt.xlabel('x [mm]')
# plt.ylabel('thickness [mm]')
# plt.show()

# linerhg = np.around(linerhg[::10], 3)
# linerfluid = linerfluid[::10]
# jacketfluid = jacketfluid[::10]
# jacketamb = jacketamb[::10]

# plt.plot(linerhg[:,1])
# plt.plot(linerfluid[:,1])
# plt.plot(jacketfluid[:,1])
# plt.plot(jacketamb[:,1])
# plt.show()

df_liner_hot_gas = pd.DataFrame(linerhg, columns=['x', 'y'])
df_liner_fluid = pd.DataFrame(linerfluid, columns=['x', 'y'])
df_jacket_fluid = pd.DataFrame(jacketfluid, columns=['x', 'y'])
df_jacket_ambient = pd.DataFrame(jacketamb, columns=['x', 'y'])

df_liner_hot_gas.to_csv('2023_Testprint_liner_hot_gas.csv', index=False, header=True, sep=',')
df_liner_fluid.to_csv('2023_Testprint_liner_fluid.csv', index=False, header=True, sep=',')
df_jacket_fluid.to_csv('2023_Testprint_jacket_fluid.csv', index=False, header=True, sep=',')
df_jacket_ambient.to_csv('2023_Testprint_jacket_ambient.csv', index=False, header=True, sep=',')

pr = CP.PropsSI('PRANDTL', 'T', 400, 'P', 40*1e5, 'Ethanol')

x = np.arange(1, 300, 1) * 1e5
h = CP.PropsSI('H', 'T', 293, 'P', 300*1e5, 'Nitrogen')
y_density = np.zeros_like(x)
y_viscosity = np.zeros_like(x)
y_gamma = np.zeros_like(x)
for idp, p in enumerate(x):
    y_density[idp] = CP.PropsSI('D', 'H', h, 'P', p, 'Nitrogen')
    y_viscosity[idp] = CP.PropsSI('V', 'H', h, 'P', p, 'Nitrogen')
    cp = CP.PropsSI('C', 'H', h, 'P', p, 'Nitrogen')
    cv = CP.PropsSI('O', 'H', h, 'P', p, 'Nitrogen')
    y_gamma[idp] = cp / cv

def order_1(x, a, b):
    return a * x + b

coeff_density, _ = curve_fit(order_1, x, y_density)
coeff_viscosity, _ = curve_fit(order_1, x, y_viscosity)
coeff_gamma, _ = curve_fit(order_1, x, y_gamma)


a
