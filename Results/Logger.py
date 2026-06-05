""" Active Pressure Regulator Data Logger"""
__author__ = "Max Finkl"
__email__ = "max.finkl@warr.de"
__version__ = "0.1"

import serial
import numpy as np
import csv
from datetime import datetime

port = '/dev/cu.usbmodemF412FA636B882'
arduino = serial.Serial(port=port,  baudrate=115200, timeout=1)
arduino.flushInput()
arduino.flushOutput()

description = 'default'
log_name = datetime.today().strftime('%Y%m%d_%H%M%S_') + description
log_directory = 'Recordings/'
csv_string = log_directory + log_name + '.csv'
header = np.hstack(('Time [s]', 'Servo [deg]', 'p_high_pressure [bar]', 'p_low_pressure [bar]', 'low_pass_1st', 'low_pass_2nd', 'p_target [bar]'))
with open(csv_string, 'a') as f:
    writer = csv.writer(f)
    writer.writerow(header)

while True:
    try:
        bits = arduino.readline().decode().strip()
    except:
        print('buffer error')
        arduino.flushInput()
        arduino.flushOutput()
        bits = arduino.readline().decode().strip()
    if bits:
        parts = bits.split(',')
        time = float(parts[0])
        servo = float(parts[1])
        p_high_pressure = float(parts[2])
        p_low_pressure = float(parts[3])
        low_pass_1st = float(parts[4])
        low_pass_2nd = float(parts[5])
        p_target = float(parts[6])
        print(time, servo, p_high_pressure, p_low_pressure, low_pass_2nd, p_target)

        row = np.hstack((time, servo, p_high_pressure, p_low_pressure, low_pass_1st, low_pass_2nd, p_target))
        with open(csv_string, 'a') as f:
            writer = csv.writer(f)
            writer.writerow(row)

