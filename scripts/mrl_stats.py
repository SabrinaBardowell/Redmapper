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
    #------------------------------------------------------------------
    # I am adding this to Adam's code
    #------------------------------------------------------------------
    elif x==0:
        angle = 0
    elif y==0:
        angle = 90
    #------------------------------------------------------------------

    return (x,y,angle)

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
#Chooses the cluster based on the ID you specify

#data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
#satellite_num, data_table = [], []

def choose_cluster(id):
    #give this function the cluster ID and it will return a data table with all rows of data for the satellites within the cluster
    #Read in data table in csv format
    #Use function to choose which cluster to access
    data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
    satellite_num, data_table = [], []

    for tbl in data:
        IDV = tbl['ID'] == id
        tbl_next = next(data, 0) #The None option still doesnt run smoothly #try zero
        IDV_next = tbl_next['ID'] == id
        satellite_num.append(np.count_nonzero(IDV) + np.count_nonzero(IDV_next))
        
        if np.count_nonzero(IDV) > 0:
            data_table.append(tbl[IDV])

    if bool(data_table)==True:
        data_tables = vstack(data_table)
        return data_tables, sum(satellite_num)

    else:
        print("What, no cluster?")

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

def find_host(id):
    #Find an R=0 in each cluster
    #Define function to identify host of a given cluster
    #returns the row of data belonging to the host
    for i, dummy in enumerate(data_rows['ID']==id):
        if data_rows['R'][i] == 0.0:
            host_list = (data_rows[i])
            return host_list

#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------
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
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

#=======================================================================================================================================================================
#Find MRL of Every Cluster
#=======================================================================================================================================================================
#make a table containing the following columns: ID, number of satellites, MRL value, bootstrap error
#Initialize table with dummy variables

ID = [2, 5]
SAT_NUM = [2.0, 5.0]
MRL = [2.0, 5.0]
ERROR = [2.0, 5.0] 
MRL_table = QTable([ID, SAT_NUM, MRL, ERROR], names=('ID', 'SAT_NUM', 'MRL', 'ERROR'))

#Calculate MRL and append to table

#angle = []

for id_num in range(1, 10):
    print(id_num)
    angle = []
    cluster = choose_cluster(id_num)
    #sat_num = cluster[1]
    #data_rows = cluster[0]
    if bool(cluster) == False:
        continue
    else:
        data_rows = cluster[0]
        sat_num = cluster[1]
        host = find_host(id_num)
        for k, dummy in enumerate(data_rows):
            if host[1] == data_rows[k:k+1].columns["RA"]:
                continue
            else:
                flatten_coord = flatten(host[1], host[2], data_rows[k:k+1].columns["RA"], data_rows[k:k+1].columns["DEC"])
                angle.append(flatten_coord[2])
        C_sum = sum(np.cos(np.radians(np.array(angle))))
        S_sum = sum(np.sin(np.radians(np.array(angle))))
        R_avg = ((C_sum**2 + S_sum**2)**(0.5))/(np.shape(angle)[0])

        #bootstrap
        for n in range(len(data_rows)):
            if data_rows[n:n+1].columns["R"] == 0:
                data_rows.remove_rows([n,n+1])

                RA_bs = np.array(data_rows.columns["RA"])
                DEC_bs = np.array(data_rows.columns["DEC"])
                coordinates_bs = np.array(list(zip(RA_bs, DEC_bs)))

                mrl_array = []
                #Repeat the following ~1000X
                for x in range(5000):
                    resample = np.random.choice(len(coordinates_bs), size = len(coordinates_bs))
                    sample = []
                    for i in resample:
                        sample.append(coordinates_bs[i])
                        #flatten and find MRL
                        angle_stuff = []
                    for k, dummy in enumerate(data_rows):
                        flatten_coord = flatten(host[1], host[2], sample[k][0], sample[k][1])
                        angle_stuff.append(flatten_coord[2])
                    print(angle_stuff)
                    mrl_array.append(MRL(angle_stuff))
                    stan_dev = np.std(mrl_array)

        MRL_table.add_row([id_num, sat_num, R_avg, stan_dev])

#Remove the dummy rows
MRL_table.remove_rows([0, 1])
print(MRL_table)
astropy.io.ascii.write(MRL_table, 'data_files/MRL_table.csv', format='csv', overwrite=True)

