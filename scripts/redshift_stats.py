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
import mpld3

data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})

full_set, numerator, denominator = [], [], []
for tbl in data:
    condition = tbl['Z_SPEC'] != -1 
    no_redshift = tbl['Z_SPEC'] == -1
    if np.count_nonzero(condition):
        full_set.append(tbl[condition])
    numerator.append(np.count_nonzero(condition))
    denominator.append(np.count_nonzero(no_redshift) + np.count_nonzero(condition))
ratio = np.sum(numerator)/ np.sum(denominator)
full_set_z = vstack(full_set)

'''my_var = []
for ind_clus in range(1, 20214):
    print(ind_clus)
    one_cluster = full_set_z.group_by("ID")
    print((one_cluster.groups[ind_clus][0])['Z_SPEC'])
    my_var.append((one_cluster.groups[ind_clus][0])['Z_SPEC'])
print(my_var)'''

#distance_array = cosmo.comoving_distance(np.array([full_set_z['Z_SPEC']]))


cat_data = ascii.read('data_files/redmapper_catalog_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})

cat_set, num, den = [], [], []
for tbl in cat_data:
    condition = tbl['Z_LAMBDA'] != -1
    if np.count_nonzero(condition):
        cat_set.append(tbl[condition])
cat_set_z = vstack(cat_set)


weight1 = np.array([1]*len(cat_set_z['Z_LAMBDA']))
weight2 = np.array([ratio]*len(full_set_z['Z_SPEC']))

fig = figure()
ax = fig.gca()
labels = ['Cluster Photo', 'Spectroscopic']
ax.hist([cat_set_z['Z_LAMBDA'], full_set_z['Z_SPEC']], bins=20, weights = (weight1, weight2), stacked=True, label = labels)
#ax.legend()
#ax2 = ax.twiny()
#new_tick_locations = np.linspace(np.argmin(distance_array), np.argmax(distance_array), num = 10)
#ax2.set_xlim(ax.get_xlim())
#ax2.set_xticks(new_tick_locations)
#ax2.set_xticklabels(new_tick_locations)
#ax2.set_xlabel("Mpc")
ax.set_xlabel("red shift")
ax.set_ylabel("multiplicity")
ax.set_title("Red Shift Distribution")

mpld3.show(fig)

