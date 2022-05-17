#This file is for the sole purpose of reading out the redmapper catalog data into a table

import astropy
from astropy.io import fits
from astropy.table import Table

redmapper_data = fits.open("redmapper/redmapper_members.fits")
redmapper_table = Table(redmapper_data[1].data)
#print(redmapper_table[2])

astropy.io.ascii.write(redmapper_table, 'redmapper/redmapper_table.csv', format='csv', overwrite=True)

