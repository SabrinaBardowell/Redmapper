import math
import numpy as np
import astropy
from astropy.io import ascii
from astropy.table import vstack
from astropy.table import QTable, Table, Column
from matplotlib.pyplot import figure
import mpld3
import time

data = ascii.read('data_files/complete_MRL_table.csv', format='csv')
prediction = ascii.read('data_files/Percentiles.csv')#, format='csv')

over90, over95, over99 = [],[],[]
graph90, graph95, graph99 = [], [],[]
#under90, under95,under99 = [],[],[]
under = len(data['MRL'])
print(under)

for gal in data:
    sat = gal['SAT_NUM']
    sim = list(prediction['col1']).index(str(sat))
    #90%
    if gal['MRL'] < prediction[sim]['col2']:
        continue #under90.append(1)
    elif gal['MRL'] >= prediction[sim]['col2']:
        over90.append(1)
        graph90.append(sat)
        #print(gal['MRL'], prediction[sim]['col2'])
for gal in data:
    sat = gal['SAT_NUM']
    sim = list(prediction['col1']).index(str(sat))
    #95%
    if gal['MRL'] < prediction[sim]['col3']:
        continue #under95.append(1)
    elif gal['MRL'] >= prediction[sim]['col3']:
        over95.append(1)
        graph95.append(sat)
for gal in data:
    sat = gal['SAT_NUM']
    sim = list(prediction['col1']).index(str(sat))
    #99%
    if gal['MRL'] < prediction[sim]['col4']:
        continue #under99.append(1)
    elif gal['MRL'] >= prediction[sim]['col4']:
        over99.append(1)
        graph99.append(sat)
    #print(gal['MRL'], prediction[sim]['col3'])

ninny = sum(over90)/under #sum(under90)
ninnyfive = sum(over95)/under #sum(under95)
ninnynin = sum(over99)/under #sum(under99)

#print(len(over90), len(under90), len(over95), len(under95), len(over99), len(under99))

print('90% = ', ninny,'95% = ', ninnyfive, '99% = ', ninnynin)

#make 95% confidence graph vs sat num
fig = figure()
ax = fig.gca()
ax.hist(graph95) #over95

ax.set_xlabel("Satellite Number")
ax.set_ylabel("Counts Over 95%")
ax.set_title("Satellite Number by Percentile")

mpld3.show(fig)

