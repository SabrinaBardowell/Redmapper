#make up random distributions and associated probabilities

import math
import numpy as np
import astropy
from astropy.io import ascii
from astropy.table import vstack
from astropy.table import QTable, Table, Column
from matplotlib.pyplot import figure
import matplotlib.pyplot as plt
import mpld3
import time
from scipy.interpolate import interp1d, CubicSpline

A = [2.0, 5.0]
B = [2.0, 5.0]
C = [2.0, 5.0]
D = [2.0, 5.0]
PTable = QTable([A,B,C,D], names=('SAT_NUM', '90', '95', '99'))

idk_array = []
#for m in range(20, 350):
for m in [20,30,100,200,300]:
    print(m)
    MRL_array = [0]*(m*1000)

    for i in range(0,(m*1000)):
        #make random arrays of angles
        #n = 20 #this is the number of satellites in a cluster
        angles = 2 *np.pi* np.random.rand(m)

        #calculate the MRLs
        C_sum = sum(np.cos(np.array(angles)))
        S_sum = sum(np.sin(np.array(angles)))
        R_avg = ((C_sum**2 + S_sum**2)**(0.5))/(np.shape(angles)[0])
        MRL_array[i] = R_avg
    print(np.mean(MRL_array))
    n, bins, patches = plt.hist(MRL_array, bins = 10, density=True)
    x_points = []
    for x in range(len(bins)-1):
        mid = 0.5*(bins[x] + bins[x+1])
        x_points.append(mid)

    prob_line = CubicSpline(x_points, n)

    even_axis = np.linspace(min(x_points), max(x_points), 500)
    idk_array.append([prob_line, even_axis])

    ninety = np.percentile(MRL_array, 90.0)
    ninetyfive = np.percentile(MRL_array, 95.0)
    ninetynine = np.percentile(MRL_array, 99.0)
    PTable.add_row([m, ninety, ninetyfive, ninetynine])

PTable.remove_rows([0, 1])
print(PTable)

#astropy.io.ascii.write(PTable, 'data_files/Percentiles.csv', format='csv', overwrite=False)

fig = figure()
ax = fig.gca()
ax.set_xlim(0,1)
#ax.set_ylim(0,1)
ax.hist(MRL_array, bins = 10, density=True)#, weights=weights)
#ax.plot(even_axis, prob_line(even_axis))
ax.plot(idk_array[0][1], idk_array[0][0](idk_array[0][1]), label = '20')
ax.plot(idk_array[1][1], idk_array[1][0](idk_array[1][1]), label = '30')
ax.plot(idk_array[2][1], idk_array[2][0](idk_array[2][1]), label = '100')
ax.plot(idk_array[3][1], idk_array[3][0](idk_array[3][1]), label = '200')
ax.plot(idk_array[4][1], idk_array[4][0](idk_array[4][1]), label = '300')
ax.legend()
ax.set_xlabel("MRL")
ax.set_ylabel("Multiplicity")
#ax.set_title("")

mpld3.show(fig)

