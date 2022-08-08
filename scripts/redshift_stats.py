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
import matplotlib.pyplot as plt
import mpld3

data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})

full_set, numerator, denominator = [], [], []
for tbl in data:
    condition = tbl['Z_SPEC'] != -1 
    no_redshift = tbl['Z_SPEC'] == -1
    if np.count_nonzero(condition):
        full_set.append(tbl[condition])
    #numerator.append(np.count_nonzero(condition))
    #denominator.append(np.count_nonzero(no_redshift) + np.count_nonzero(condition))
#ratio = np.sum(numerator)/ np.sum(denominator)
full_set_z = vstack(full_set)

#distance_array = cosmo.comoving_distance(np.array([full_set_z['Z_SPEC']]))


cat_data = ascii.read('data_files/redmapper_catalog_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})

cat_set, num, den = [], [], []
for tbl in cat_data:
    red_exists = tbl['Z_LAMBDA'] != 0
    condition = tbl['Z_SPEC'] != -1
    no_redshift = tbl['Z_SPEC'] == -1
    if np.count_nonzero(red_exists):
        cat_set.append(tbl[red_exists])
    num.append(np.count_nonzero(condition))
    den.append(np.count_nonzero(no_redshift) + np.count_nonzero(condition))
percent = 100* np.sum(num)/ np.sum(den)
cat_set_z = vstack(cat_set)

spec = []
for s in cat_set_z['Z_SPEC']:
    if s > 0:
        spec.append(s)
    else:
        continue
counts, bin_edges = np.histogram(cat_set_z['Z_LAMBDA'], 20)

plt.rc('font', family='serif')
plt.rc('xtick', labelsize='x-small')
plt.rc('ytick', labelsize='x-small')

fig = figure()
ax = fig.gca()
print(percent)
labels = ['Host Galaxy', ("Spectroscopic")]
ax.hist([cat_set_z['Z_LAMBDA'], spec], bins= bin_edges, stacked=True, label = labels, color=['cadetblue', 'darksalmon'], edgecolor='black', histtype = 'stepfilled')
#ax.hist(cat_set_z['Z_LAMBDA'],  bins=20, stacked=True, label = labels[0])
#ax.hist(spec,  bins=20, stacked=True, label = labels[1])
#ax.legend(loc='upper left')

#ax2 = ax.twiny()
#new_tick_locations = np.linspace(np.argmin(distance_array), np.argmax(distance_array), num = 10)
#ax2.set_xlim(ax.get_xlim())
#ax2.set_xticks(new_tick_locations)
#ax2.set_xticklabels(new_tick_locations)
#ax2.set_xlabel("Mpc")

#counts, bin_edges = np.histogram(spec, 20)
#counts_photo, bin_edges_photo = np.histogram(cat_set_z['Z_LAMBDA'], 20)

mid_point = []
for i in range(0, 20):
    mid_point.append((bin_edges[i] + bin_edges[i+1])/2)

error_array = [0] * 20 

for num in range(len(cat_set_z['Z_LAMBDA'])):
    for enum, i in enumerate(bin_edges):
        if cat_set_z['Z_LAMBDA'][num] > i and cat_set_z['Z_LAMBDA'][num] < (i + (bin_edges[1] - bin_edges[0])):
            error_array[enum] = error_array[enum] + cat_set_z[num]['Z_LAMBDA_ERR']
        else:
            continue

ax.errorbar(mid_point, counts, yerr= (error_array), fmt="none", color="red", capsize = 5, label = "Error")
ax.legend(loc='upper left')

ax.set_xlabel("Redshift (300-3600 Mpc)")
ax.set_ylabel("Cluster Counts")
ax.set_title("Red Shift Distribution of redMaPPer Catalogs")

mpld3.show(fig)

