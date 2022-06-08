#This file is for the sole purpose of reading out the redmapper catalog data into a table

import numpy as np
import astropy
from astropy.io import fits
from astropy.table import Table
from astropy.table import Column

redmapper_data = fits.open("data_files/redmapper_catalog.fits")
redmapper_table = Table(redmapper_data[1].data)
#print(redmapper_table)
#print(redmapper_data[0].header)

names = []
actual_columns = []
table = Table(data=np.zeros([26111,2]), names = ('dummy', 'dummer'))

for i in redmapper_table.columns:
    #print(i)
    if redmapper_table[i].ndim > 1:
        #print(len(redmapper_table[i][2,:]))
        for num in range(len(redmapper_table[i][2,:])):
            #print(redmapper_table[i][:,num])
            #names.append(str(i) + str(num))
            name = (str(i) + str(num))
            #actual_columns.append()
            table.add_column(redmapper_table[i][:,num], name=name)
    else:
        table.add_column(redmapper_table[i])
        #actual_columns.append(redmapper_table[i])

#print(len(names))
#print(redmapper_table['RA_CEN'][:,1])
table.remove_columns(['dummy', 'dummer'])
print(table.colnames)

astropy.io.ascii.write(table, 'data_files/redmapper_catalog_table.csv', format='csv', overwrite=True)

