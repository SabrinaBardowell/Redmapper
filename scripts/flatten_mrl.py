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

    theta = math.degrees(np.arctan(y/x))

    if x>0 and y>0:
        angle=270+theta
    elif x>0 and y<0:
        angle=270+theta
    elif x<0 and y>0:
        angle=90+theta
    elif x<0 and y<0:
        angle=90+theta

    #print(f'x = {x:.20f}')
    #print(f'y = {y:.20f}')
    print(f'position angle = {angle:.2f}\N{degree sign}')

    return (x,y,angle)

flatten(10.566133, 0.845493, 10.58121, 0.8550556)

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

#Reading in the data this way only gives me access to one iterator object at a time?
#Try this block in new script except dont use if statement - just vstack all the data
'''data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})

data_table = []
for tbl in data:
    #print(tbl)
    ID1 = tbl['ID'] == 1
    if np.count_nonzero(ID1):
        data_table.append(tbl[ID1])

data_tables = vstack(data_table)

print(data_tables.colnames)
print(data_tables[0:2])'''

def choose_cluster(id):
    #give this function the cluster ID and it will return a data table with all rows of data for the satellites within the cluster
    #Read in data table in csv format
    #Use function to choose which cluster to access
    data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
    data_table = []
    for tbl in data:
        if tbl == False:
            return 0
        else:
            continue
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
'''
def choose_cluster(id):
        IDV = data[0]['ID'] == id
            data_table = [dummy for dummy in data[0][IDV] if np.count_nonzero(IDV) > 0]
                satellite_num = (np.count_nonzero(IDV))
                    if bool(data_table)==True:
                                return data_table, satellite_num

                                for tbl in data:
                                            IDV = tbl['ID'] == id
                                                    #tbl_next = next(data, 0) #The None option still doesnt run smoothly #try zero
                                                            #IDV_next = tbl_next['ID'] == id
                                                                    data_table = [dummy for dummy in tbl[IDV] if np.count_nonzero(IDV) > 0]
                                                                            satellite_num = (np.count_nonzero(IDV))
                                                                                    if bool(data_table)==True:
                                                                                                    data_tables = vstack(data_table)
                                                                                                                return data_tables, satellite_num
                                                                                                                    else:
                                                                       continue'''

def small_cluster(satellite_num):
    #search the data for a cluster with less satellites than satellite_num
    #returns cluster id
    data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
    data_table = []
    for tbl in data:
        tbl_next = next(data, 0) #The None option still doesnt run smoothly
        if tbl_next == 0:
            return 0
            break
        print(type(tbl_next))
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
small_id = small_cluster(20)
data_tables = choose_cluster(small_id)
print(type(data_tables))
print(data_tables == None)
if data_tables == None:
    print('lol')
else:
    host_list = find_host(small_id)
    host_two = choose_second_host(small_id)

#Now create flat arrays of x and y coordinates by running the flatten function
#Also create arrays of un-flattened RA and DEC to compare
ra, dec, angle = [], [], []
ra_curved, dec_curved = [], []
if data_tables == None:
    print('give up')
else:
    for k, dummy in enumerate(data_tables):
        if host_list[1] == data_tables[k:k+1].columns["RA"]:
            continue
        else:
            flatten_coord = flatten(host_list[1], host_list[2], data_tables[k:k+1].columns["RA"], data_tables[k:k+1].columns["DEC"])
            ra.append(flatten_coord[0])
            ra_curved.append(data_tables[k:k+1].columns["RA"])
            dec.append(flatten_coord[1])
            dec_curved.append( data_tables[k:k+1].columns["DEC"])
            angle.append(flatten_coord[2])

    #Then plot them as data points on an ra vs dec graph
    fig = figure()
    ax = fig.gca()
    #ax.scatter(ra, dec)
    ax.scatter(ra_curved, dec_curved)
    #ax.scatter(0,0)
    ax.set_xlabel("RA")
    ax.set_ylabel("DEC")
    ax.grid(True, axis='both', linewidth=0.5)
    ax.scatter(host_list[1], host_list[2], color = 'red')
    ax.scatter(host_two[0].columns["RA_CEN0"], host_two[0].columns["DEC_CEN0"], color = 'green')
    ax.set_title("galaxy id: " + str(small_id)+" "+ str(host_list[1])+" "+ str(host_list[2]))
    ax.annotate("host", (host_list[1], host_list[2]))
    ax.annotate("host 2", ((host_two[0].columns["RA_CEN0"]+1), host_two[0].columns["DEC_CEN0"]))

    mpld3.show(fig)

#=======================================================================================================================================================================
#CALCULATE MEAN RESULTANT LENGTH (MRL)
#=======================================================================================================================================================================

R_avg = []
def MRL(phi):
    #given an array of polar angles, with n entries, return the MRL
    C_sum = sum(np.cos(np.radians(phi)))
    S_sum = sum(np.sin(np.radians(phi)))
    R_avg = ((C_sum**2 + S_sum**2)**(0.5))/(np.shape(phi)[0])
    return R_avg

#mrl = MRL(angle)
#print(mrl)

'''
# <><><><><><><><> Find R_bar per system:
    
nsaid, ang = np.loadtxt('nsaid_ang.txt', usecols=(0,1), unpack=True, dtype=float)

OUTPUT = np.empty(shape=[0,1])

unique_nsaids = np.unique(nsaid)

for unique_nsaid in np.nditer(unique_nsaids):
    theta_values = []
    cos_theta_values = []
    sin_theta_values = []
    n=0
                            
    for nsa_id in np.nditer(nsaid):
        if nsa_id == unique_nsaid:
            theta_values.append(ang[n])
            n += 1    
                                                                                
    for theta in theta_values:
        cos_theta = np.cos(np.radians(theta))
        cos_theta_values.append(cos_theta)
        sin_theta = np.sin(np.radians(theta))    
        sin_theta_values.append(sin_theta)
                                                                                                              
    R_bar = (np.sqrt(sum(cos_theta_values)**2 + sum(sin_theta_values)**2))/len(theta_values)
    OUTPUT = np.append(OUTPUT, [R_bar], axis=0)
np.savetxt('Rbar_values.txt', OUTPUT, fmt='%f')

'''
#=======================================================================================================================================================================
#Find MRL using 2nd most likely galaxy
#=======================================================================================================================================================================

print("probability of second most likely host galaxy", str(host_two[0].columns['P_CEN0']))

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
print("Second most likely mrl ", str(mrl))

#=======================================================================================================================================================================
#search the data for largest cluster
#=======================================================================================================================================================================
"""data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
satellite_num_array = []
for tbl in data:
    tbl_next = next(data, None) #The None option still doesnt run smoothly
    print(tbl)
    for id in range(26111):
        IDV_next = tbl_next['ID'] == id
        IDV = tbl['ID'] == id
        satellite_num_array.append(np.count_nonzero(IDV) + np.count_nonzero(IDV_next))
print(max(satellite_num_array))"""
    
