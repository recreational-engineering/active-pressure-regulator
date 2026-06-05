import pandas as pd
import matplotlib.pyplot as plt

filename = '20240509_212111_test_default.csv'
df = pd.read_csv(filename)
plt.plot(df['Time [s]'], df['angle_valve'])
plt.show()

a