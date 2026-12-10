# import snappy
# from PIL import Image #Python Imaging Library
from math import *
# from time import *   #only used to check running times
from sage.all_cmdline import * 


import matplotlib.pyplot as plt
import numpy as np

# x = np.linspace(0, 2 * np.pi, 200)
# y = np.sin(x)
# fig, ax = plt.subplots()
# ax.plot(x, y)
# 

# x = np.linspace(0, 2, 100)  # Sample data.

# plt.figure(figsize=(5, 2.7), layout='constrained')
# plt.plot(x, x, label='linear')  # Plot some data on the (implicit) Axes.
# plt.plot(x, x**2, label='quadratic')  # etc.
# plt.plot(x, x**3, label='cubic')
# plt.xlabel('x label')
# plt.ylabel('y label')
# plt.title("Simple Plot")
# plt.legend()
# plt.show()

x = np.linspace(2,4,100)
plt.figure(figsize=(5, 2.7), layout='constrained')

steps = 500
r = 2

for i in range(steps):
    r = r + (i)/steps
    theta_m = 2*pi/r
    C = 3+2*cos(2*pi/r) - 3*cos(4*pi/r)-2*cos(6*pi/r)+cos(8*pi/r)
    if r > 2.547:
        theta_l = arccos(C)
    else:
        theta_l = 2*pi - arccos(C)
    plt.plot(x, (x*theta_m - 2*pi)/(theta_l.n(100)))  #, label = '(' + str(theta_m) + ',' + str(theta_l) + ')')


# r = 2.9
# steps = 75
# for i in range(steps):
#     r = r + (i)/(steps)
#     theta_m = 2*pi/r
#     C = 3+2*cos(2*pi/r) - 3*cos(4*pi/r)-2*cos(6*pi/r)+cos(8*pi/r)
#     theta_l = arccos(C)
#     plt.plot(x, (x*theta_m - 2*pi)/(theta_l.n(100)))

plt.axvline(x=3)

# theta_m = 2*pi/r
# C = 3+2*cos(2*pi/r) - 3*cos(4*pi/r)-2*cos(6*pi/r)+cos(8*pi/r)
# theta_l = 2*pi - arccos(C)
# plt.plot(x, (x*theta_m - 2*pi)/(theta_l))

# m = 1 - steps * m_step
# l = -2 + steps * l_step
# # plt.plot(x, (2 - x*m)/l)
# plt.plot(x, 3)

plt.xlabel('p')
plt.ylabel('q')
plt.title("Envelope of lines")
# plt.legend()
plt.show()