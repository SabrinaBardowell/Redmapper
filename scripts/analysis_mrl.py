#data analysis???
# -*- coding: utf-8 -*-

import math
import numpy as np
import astropy
from astropy.io import ascii
from astropy.table import vstack
from astropy.table import QTable, Table, Column
from matplotlib.pyplot import figure
import mpld3

data = ascii.read('data_files/MRL_table.csv', format='csv', guess=False)

fig = figure()
ax = fig.gca()
ax.scatter(data["SAT_NUM"], data["MRL"])
ax.set_xlabel("Number of Satellites")
ax.set_ylabel("Mean Resultant Length")
ax.set_title("First 40 Clusters")

mpld3.show(fig)

