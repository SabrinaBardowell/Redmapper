import math
import numpy as np
import astropy
from astropy.io import ascii
from astropy.table import vstack
from astropy.table import QTable, Table, Column
from matplotlib.pyplot import figure
import mpld3
import time

data = ascii.read('data_files/MRL_table.csv', format='csv')
prediction = ascii.read('data_files/Percentiles.csv')
print(prediction)
over90, over95, over99 = [],[],[]
under90, under95,under99 = [],[],[]

for gal in data:
    sat = gal['SAT_NUM']
    sim = list(prediction['col1']).index(str(sat))
    #90%
    if gal['MRL'] < prediction[sim]['col2']:
        under90.append(1)
    elif gal['MRL'] >= prediction[sim]['col2']:
        over90.append(1)
        #print(gal['MRL'], prediction[sim]['col2'])
for gal in data:
    sat = gal['SAT_NUM']
    sim = list(prediction['col1']).index(str(sat))
    #95%
    if gal['MRL'] < prediction[sim]['col3']:
        under95.append(1)
    elif gal['MRL'] >= prediction[sim]['col3']:
        over95.append(1)
for gal in data:
    sat = gal['SAT_NUM']
    sim = list(prediction['col1']).index(str(sat))
    #99%
    if gal['MRL'] < prediction[sim]['col4']:
        under99.append(1)
    elif gal['MRL'] >= prediction[sim]['col4']:
        over99.append(1)
    #print(gal['MRL'], prediction[sim]['col3'])

ninny = sum(over90)/sum(under90)
ninnyfive = sum(over95)/sum(under95)
ninnynin = sum(over99)/sum(under99)

print(len(over90), len(under90), len(over95), len(under95), len(over99), len(under99))

print([ninny, ninnyfive, ninnynin])
