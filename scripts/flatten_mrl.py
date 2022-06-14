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

#----------------------------------------------------------------------------------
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

    theta = math.degrees(np.arctan(y/x))

    if x>0 and y>0:
        angle=270+theta
    elif x>0 and y<0:
        angle=270+theta
    elif x<0 and y>0:
        angle=90+theta
    elif x<0 and y<0:
        angle=90+theta

    print(f'x = {x:.20f}')
    print(f'y = {y:.20f}')
    print(f'position angle = {angle:.2f}\N{degree sign}')

    return (x,y,angle)

flatten(10.566133, 0.845493, 10.58121, 0.8550556)
#----------------------------------------------------------------------------------
#Read in data table in csv format
#Use function to choose which cluster to access

#data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})

'''data_table = []
for tbl in data:
    #print(tbl)
    ID1 = tbl['ID'] == 1
    if np.count_nonzero(ID1):
        data_table.append(tbl[ID1])

data_tables = vstack(data_table)

print(data_tables.colnames)
print(data_tables[0:2])'''

def choose_cluster(id):
    data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
    data_table = []
    for tbl in data:
        #print(id)
        IDV = tbl['ID'] == id
        
        if np.count_nonzero(IDV) > 0:
            data_table.append(tbl[IDV])

    if bool(data_table)==True:
        data_tables = vstack(data_table)
        #print(data_tables[0:2])
        return data_tables
    else:
        print("What, no cluster?")
    
#Indent these
#print(data_tables.colnames)
#print(data_tables[0:2])
#return data_tables

#data_tables = choose_cluster(5)

#----------------------------------------------------------------------------------
#Find an R=0 in each cluster
#Define function to identify host of a given cluster

#host_list = Table()
'''def find_host(id):
    for i, dummy in enumerate(data_tables['ID']):
        if data_tables['R'][i] == 0.0:
            print(data_tables[i])
            host_list.append(data_tables[i])'''

def find_host(id):
    #print(data_tables['ID']==id)
    for i, dummy in enumerate(data_tables['ID']==id):
        #print(i, dummy)
        #print(data_tables['R'][i])
        if data_tables['R'][i] == 0.0:
            #print(data_tables[i])
            host_list = (data_tables[i])
            #print("within function", host_list)
            return host_list


#----------------------------------------------------------------------------------
#Sanity Check
'''
for clusterid in range(1,26111):
    #print(clusterid)
    data_tables = choose_cluster(clusterid)
    if bool(data_tables) != False:
        if find_host(clusterid) != True:
            print(clusterid, "no host found")
    else:
        print(clusterid, "no clster found")
        continue
'''
#-----------------------------------------------------------------------------------
#flatten a cluster

#First find cluster with small number of satellites
def small_cluster(satellite_num):
    data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
    print(np.shape(data))
    data_table = []
    for tbl in data:
        for id in range(1, 26111):
            #print(id)
            IDV = tbl['ID'] == id
            #print(np.count_nonzero(IDV))
            if np.count_nonzero(IDV) < satellite_num and np.count_nonzero(IDV) != 0:
                #data_table.append(tbl[IDV])
                #data_tables = vstack(data_table)
                return id
                break
            else:
                continue
small_id = small_cluster(20)
#Then find the host galaxy
data_tables = choose_cluster(small_id)
host_list = find_host(small_id)

print(host_list)
#now create data point by running the flatten function
ra, dec, angle = [], [], []
for k, dummy in enumerate(data_tables):
    if host_list[1] == data_tables[k:k+1].columns["RA"]:
        continue
    else:
        flatten_coord = flatten(host_list[1], host_list[2], data_tables[k:k+1].columns["RA"], data_tables[k:k+1].columns["DEC"])
        ra.append(flatten_coord[0])
        dec.append(flatten_coord[1])
        angle.append(flatten_coord[2])

#print(flatten_coord)
#Then plot them as data point on an ra vs dec graph

fig = figure()
ax = fig.gca()
ax.scatter(ra, dec)
ax.set_title("num 4012, name RMJ214907.9+042547.8")
ax.set_xlabel("RA")
ax.set_ylabel("DEC")
ax.annotate("host", (0,0))

mpld3.show(fig)
