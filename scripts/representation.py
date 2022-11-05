#data analysis???
# -*- coding: utf-8 -*-

import math
import numpy as np
import astropy
from astropy.io import ascii
from astropy.table import vstack
from astropy.table import QTable, Table, Column
from astropy.cosmology import WMAP9 as cosmo
from matplotlib.pyplot import figure
from mpl_toolkits import mplot3d
import matplotlib.pyplot as plt
import mpld3

data = ascii.read('data_files/complete_MRL_table.csv', format = 'csv')

'''
#Sat number plot
line = np.polyfit(data['SAT_NUM'], data['MRL'], 3)
errline = np.polyfit((data['SAT_NUM']+data['ERROR'])*1.2,  data['MRL'], 5)
nerrline = np.polyfit((data['SAT_NUM']-data['ERROR'])*1.2,  data['MRL'], 2)

plt.rc('font', family='serif')
plt.rc('xtick', labelsize='x-small')
plt.rc('ytick', labelsize='x-small')

fig = figure()
ax = fig.gca()
ax.hist2d(data['SAT_NUM'], data['MRL'], label = 'Data Points', zorder=1, bins=100, cmin=1)
trendpoly = np.poly1d(line)
errpoly= np.poly1d(errline)
nerrpoly = np.poly1d(nerrline)
x = range(int(min(data['SAT_NUM'])), int(max(data['SAT_NUM'])))
#ax.plot(x,trendpoly(x), color = 'darksalmon', label = 'Trendline', zorder=3, linewidth = 2)
#ax.errorbar(data['SAT_NUM'], data['MRL'], yerr=data['ERROR'], fmt='o', color = 'cadetblue', ecolor='cadetblue', capsize =5, label= 'Bootstrap Error', zorder=2)
#ax.fill_between(x, errpoly(x), trendpoly(x), linewidth = 3)
#ax.fill_between(x, trendpoly(x), nerrpoly(x), linewidth = 3)
ax.axhline(0.3, color='red', xmin = -0.15, xmax=.85)
ax.set_xlabel("Satellite Galaxy Count")
ax.set_ylabel("Mean Resultant Length")
ax.set_title("Mean Resultant Length as a Function of Cluster Size")
ax.legend()

mpld3.show(fig)

#Redshift plot

linegon = np.polyfit(data['REDSHIFT'], data['MRL'], 3)

plt.rc('font', family='serif')
plt.rc('xtick', labelsize='x-small')
plt.rc('ytick', labelsize='x-small')

fig = figure()
ax = fig.gca()
ax.hist2d(data['REDSHIFT'], data['MRL'], label = 'Data Points', zorder=1, bins=100, cmin=1) #, alpha = 0.65)
trendpolygon = np.poly1d(linegon)
print(data[6681:6682].columns['REDSHIFT'])
xxx = np.linspace(data[6681:6682].columns['REDSHIFT'], data[3816:3817].columns['REDSHIFT'], 1000)#np.linspace(0, 0.4, 1000)
#ax.plot(xxx, trendpolygon(xxx), color = 'darksalmon', label = 'Trendline', zorder=2, linewidth=2)

ax.set_ylim([0, 1])
ax.set_xlabel("Redshift")
ax.set_ylabel("Mean Resultant Length")
ax.set_title("Mean Resultant Length as a Function of Redshift")
ax.legend()

mpld3.show(fig)
'''

#hist of sat num
fig = figure()
ax = fig.gca()
ax.hist(data['SAT_NUM'])

ax.set_xlabel("Satellite Number")
ax.set_ylabel("Counts")
ax.set_title("Satellite Number Histogram")

mpld3.show(fig)

#sat num vs redshift

fig = figure()
ax = fig.gca()
ax.scatter(data['REDSHIFT'], data['SAT_NUM'])

ax.set_xlabel("Redshift")
ax.set_ylabel("Satellite Number")
ax.set_title("Satellites vs redshift")

mpld3.show(fig)

# Sat num, redshift, and mrl

'''fig = figure()
ax = plt.axes(projection='3d')
ax.scatter(data['REDSHIFT'], data['MRL'], data['SAT_NUM'], cmap='viridis', edgecolor='none')

mpld3.show(fig)
'''

