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

#=======================================================================================================================================================================
#DEFINE FUNCTIONS
#=======================================================================================================================================================================

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Define Adam's function to flatten coordinates
# Given a “center” with coordinates (ra0, dec0) and an object with coordinates (ra1, dec1),
# this function returns the flattened displacement in x and y of the object at (ra1, dec1) from the center at (ra0, dec0).
# It also gives the position angle (N to E) of the object at (ra1, dec1) about the center at (ra0, dec0).

def flatten(ra0,dec0,ra1,dec1):

    ra0 = math.radians(ra0)
    dec0 = math.radians(dec0)
    ra1 = math.radians(ra1)
    dec1 = math.radians(dec1)

    div = (np.sin(dec1)*np.sin(dec0)+np.cos(dec1)*np.cos(dec0)*np.cos(ra1-ra0))
    x = -(np.cos(dec1)*np.sin(ra1-ra0))/div
    y = (np.sin(dec1)*np.cos(dec0)-np.cos(dec1)*np.sin(dec0)*np.cos(ra1-ra0))/div
    #if x or y ==0:
    #    print("x and y", x, y)
    theta = math.degrees(np.arctan(y/x))

    if x>0 and y>0:
        angle=270+theta
    elif x>0 and y<0:
        angle=270+theta
    elif x<0 and y>0:
        angle=90+theta
    elif x<0 and y<0:
        angle=90+theta
    #------------------------------------------------------------------
    # I am adding this to Adam's code
    #------------------------------------------------------------------
    elif x==0:
        angle = 0
    #    print("x", x, ra0,dec0,ra1,dec1)
    #elif y==0:
    #    angle = 90
    #    print("y", y, ra0,dec0,ra1,dec1)
    #------------------------------------------------------------------

    #print(f'x = {x:.20f}')
    #print(f'y = {y:.20f}')
    #print(f'position angle = {angle:.2f}\N{degree sign}')

    return (x,y,angle)

#flatten(10.566133, 0.845493, 10.58121, 0.8550556)

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

def choose_cluster(id):
    #give this function the cluster ID and it will return a data table with all rows of data for the satellites within the cluster
    #Read in data table in csv format
    #Use function to choose which cluster to access
    data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
    data_table = []
    for tbl in data:
        IDV = tbl['ID'] == id       
        if np.count_nonzero(IDV) > 0:
            data_table.append(tbl[IDV])

    if bool(data_table)==True:
        data_tables = vstack(data_table)
        return data_tables

    else:
        print("What, no cluster?")

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

def find_host(id):
    #Find an R=0 in each cluster
    #Define function to identify host of a given cluster
    #returns the row of data belonging to the host
    for i, dummy in enumerate(data_tables['ID']==id):
        if data_tables['R'][i] == 0.0:
            host_list = (data_tables[i])
            return host_list

def choose_second_host(id):
    #given the cluster id find the second most likely host galaxy
    #'RA_CEN0', 'RA_CEN1', 'RA_CEN2', 'RA_CEN3', 'RA_CEN4', 'DEC_CEN0', 'DEC_CEN1', 'DEC_CEN2', 'DEC_CEN3', 'DEC_CEN4'
    data = ascii.read('data_files/redmapper_catalog_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
    data_table = []
    for tbl in data:
        IDV = tbl['ID'] == id
        if np.count_nonzero(IDV) > 0:
            data_table.append(tbl[IDV])
    return data_table

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

def small_cluster(satellite_num):
    #search the data for a cluster with less satellites than satellite_num
    #returns cluster id
    data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
    data_table = []
    for tbl in data:
        tbl_next = next(data, None) #The None option still doesnt run smoothly
        for id in range(26111):
            IDV_next = tbl_next['ID'] == id
            IDV = tbl['ID'] == id
            if (np.count_nonzero(IDV)+np.count_nonzero(IDV_next)) < satellite_num and np.count_nonzero(IDV) != 0:
                return id
                break
            else:
                continue
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#=======================================================================================================================================================================
#SANITY CHECKS
#=======================================================================================================================================================================

#Choose a small cluster and call for the host and the satellite data
small_id = small_cluster(40)
data_tables = choose_cluster(small_id)
host_list = find_host(small_id)
host_two = choose_second_host(small_id)

#Now create flat arrays of x and y coordinates by running the flatten function
#Also create arrays of un-flattened RA and DEC to compare
ra, dec, angle = [], [], []
ra_curved, dec_curved = [], []
for k, dummy in enumerate(data_tables):
    if data_tables[k:k+1].columns["R"]==0:
        continue
    else:
        flatten_coord = flatten(host_list[1], host_list[2], data_tables[k:k+1].columns["RA"], data_tables[k:k+1].columns["DEC"])
        ra.append(flatten_coord[0])
        ra_curved.append(data_tables[k:k+1].columns["RA"])
        dec.append(flatten_coord[1])
        dec_curved.append( data_tables[k:k+1].columns["DEC"])
        angle.append(flatten_coord[2])

"""#Then plot them as data points on an ra vs dec graph
fig = figure()
ax = fig.gca()
#ax.scatter(ra, dec)
ax.scatter(ra_curved, dec_curved)
#ax.scatter(0,0)
ax.set_xlabel("RA")
ax.set_ylabel("DEC")
ax.grid(True, axis='both', linewidth=0.5)
ax.scatter(host_list[1], host_list[2], color = 'red')
#ax.scatter(host_two[0].columns["RA_CEN0"], host_two[0].columns["DEC_CEN0"], color = 'green')
ax.set_title("galaxy id: " + str(small_id)+" "+ str(host_list[1])+" "+ str(host_list[2]))
ax.annotate("host", (host_list[1], host_list[2]))
#ax.annotate("host 2", ((host_two[0].columns["RA_CEN0"]+1), host_two[0].columns["DEC_CEN0"]))

mpld3.show(fig)"""

#=======================================================================================================================================================================
#CALCULATE MEAN RESULTANT LENGTH (MRL)
#=======================================================================================================================================================================

def MRL(phi):
    #given an array of polar angles, with n entries, return the MRL
    C_sum = sum(np.cos(np.radians(phi)))
    S_sum = sum(np.sin(np.radians(phi)))
    R_avg = ((C_sum**2 + S_sum**2)**(0.5))/(np.shape(phi)[0])
    return R_avg

mrl = MRL(angle)
print("mrl value ", mrl)

#=======================================================================================================================================================================
#Find MRL using 2nd most likely galaxy
#=======================================================================================================================================================================

'''print("probability of second most likely host galaxy", str(host_two[0].columns['P_CEN0']))

#Now create flat arrays of x and y coordinates by running the flatten function
#Also create arrays of un-flattened RA and DEC to compare
ra, dec, angle = [], [], []
for k, dummy in enumerate(data_tables):
    if host_two[0].columns["RA_CEN0"] == data_tables[k:k+1].columns["RA"]:
        continue
    else:
        flatten_coord = flatten(host_two[0].columns["RA_CEN0"], host_two[0].columns["DEC_CEN0"], data_tables[k:k+1].columns["RA"], data_tables[k:k+1].columns["DEC"])
        ra.append(flatten_coord[0])
        dec.append(flatten_coord[1])
        angle.append(flatten_coord[2])

mrl = MRL(angle)
print("Second most likely mrl ", str(mrl))'''

#=======================================================================================================================================================================
# Bootstrap
#=======================================================================================================================================================================
'''#Make an array of the satellite RA and DECs
small_id = small_cluster(40)
data_tables = choose_cluster(small_id)
host_list = find_host(small_id)

for n in range(len(data_tables)):
    if data_tables[n:n+1].columns["R"] == 0:
        data_tables.remove_rows([n,n+1])

print(data_tables.columns['R'])

RA_bs = np.array(data_tables.columns["RA"])
DEC_bs = np.array(data_tables.columns["DEC"])

coordinates_bs = np.array(list(zip(RA_bs, DEC_bs)))

#x=0
mrl_array = []
#Repeat the following ~1000X
for x in range(5000):
    resample = np.random.choice(len(coordinates_bs), size = len(coordinates_bs))
    sample = []
    for i in resample:
        sample.append(coordinates_bs[i])
    #flatten and find MRL
    angle_stuff = []
    for k, dummy in enumerate(data_tables):
        #if host_list[1] == sample[k][0]:
        #    continue
        #else:
        flatten_coord = flatten(host_list[1], host_list[2], sample[k][0], sample[k][1])
        angle_stuff.append(flatten_coord[2])

    mrl_array.append(MRL(angle_stuff))

#find the standard deviation of your 1000 resamples
stan_dev = np.std(mrl_array)
print("error in the mrl value", stan_dev)

fig = figure()
ax = fig.gca()
ax.hist(mrl_array, bins = 15)
ax.set_xlabel("R-bar value")
ax.set_title("MRL from bootstrap samples")

impld3.show(fig)'''

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#Choose a small cluster and call for the host and the satellite data
small_id = small_cluster(40)
data_tables = choose_cluster(small_id)
host_list = find_host(small_id)

#print(np.array(data_tables.columns["RA"]))
#print(np.array(data_tables.columns["DEC"]))
#print(np.array(data_tables.columns["R"]))

zipped_coords = np.array(list(zip(np.array(data_tables.columns["RA"]), np.array(data_tables.columns["DEC"]), np.array(data_tables.columns["R"]))))
zipped_coords = np.delete(zipped_coords, np.where(zipped_coords[:,2]==0), axis=0)
bootstrap_rbar_values = []

z=0
mrl_array = []
#loop 1000 times
while z <=10000:
    random_integers = np.random.choice(range(len(zipped_coords)), size = len(zipped_coords))

    sample = []
    for i in random_integers:
        sample.append(zipped_coords[i])
    #Now create flat arrays of x and y coordinates by running the flatten function
    #Also create arrays of un-flattened RA and DEC to compare
    angle = []
    for k, dummy in enumerate(sample):
        flatten_coord = flatten(host_list[1], host_list[2], sample[k][0], sample[k][1])
        angle.append(flatten_coord[2])
    mrl = MRL(angle)
    mrl_array.append(mrl)
    bootstrap_rbar_values.append(mrl)
    z+=1

error = np.std(bootstrap_rbar_values)
print("bootstrap error ", error)

fig = figure()
ax = fig.gca()
ax.hist(mrl_array, bins = 15)
ax.set_xlabel("R-bar value")
ax.set_title("MRL from bootstrap samples")

mpld3.show(fig)

