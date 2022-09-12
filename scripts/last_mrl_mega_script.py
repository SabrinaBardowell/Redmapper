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
import time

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
data = list(ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True}))

def choose_cluster(id):
    '''IDV = data[0]['ID'] == id
    data_table = [dummy for dummy in data[0][IDV] if np.count_nonzero(IDV) > 0]
    satellite_num = (np.count_nonzero(IDV))
    if bool(data_table)==True:
        return data_table, satellite_num'''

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
            continue

cat_data = list(ascii.read('data_files/redmapper_catalog_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True}))
def choose_cat_set(id):
    for tbl in cat_data:
        red_exists = tbl['Z_LAMBDA'] != 0
        IDV = tbl['ID'] == id
        cat_set = [trash for trash in tbl[IDV] if np.count_nonzero(red_exists)>0 and np.count_nonzero(IDV) > 0]
        if bool(cat_set) == True:
            cat_set_z = vstack(cat_set)
            return cat_set_z
        else:
            continue

'''
for tbl in cat_data:
    red_exists = tbl['Z_LAMBDA'] != 0
    if np.count_nonzero(red_exists):
        cat_set.append(tbl[red_exists])
    cat_set_z = vstack(cat_set)
'''
#-----------------------------------------------------------------------------------------------------------------------------------------------------------------------

def find_host(id):
    #Find an R=0 in each cluster
    #Define function to identify host of a given cluster
    #returns the row of data belonging to the host
    for i, dummy in enumerate(data_rows['ID']==id):
        if data_rows['R'][i] == 0.0:
            host_list = (data_rows[i])
            return host_list

#=======================================================================================================================================================================
#Find MRL of Every Cluster
#=======================================================================================================================================================================
#make a table containing the following columns: ID, number of satellites, MRL value, bootstrap error
#Initialize table with dummy variables

start = time.time()

ID = [2, 5]
SAT_NUM = [2.0, 5.0]
MRL = [2.0, 5.0]
ERROR = [2.0, 5.0] 
Z = [2.0, 5.0]
MRL_table = QTable([ID, SAT_NUM, MRL, ERROR, Z], names=('ID', 'SAT_NUM', 'MRL', 'ERROR', 'REDSHIFT'))

#Calculate MRL and append to table

for id_num in range(1, 215682):
    try:
        print(id_num)
        angle = []
        cluster = choose_cluster(id_num)
    
        if bool(cluster) == False:
            continue
        else:
            data_rows = cluster[0]
            sat_num = cluster[1]
            host = find_host(id_num)
            red = choose_cat_set(id_num)[0].columns['Z_LAMBDA'] 
    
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
            zipped_coords = np.array(list(zip(np.array(data_rows.columns["RA"]), np.array(data_rows.columns["DEC"]), np.array(data_rows.columns["R"]))))
            zipped_coords = np.delete(zipped_coords, np.where(zipped_coords[:,2]==0), axis=0)
            bootstrap_rbar_values = []

            z=0
            mrl_array = []
            while z <=1000:
                random_integers = np.random.choice(range(len(zipped_coords)), size = len(zipped_coords))
                sample = []
                for i in random_integers:
                    sample.append(zipped_coords[i])
                angles = []
                for k, dummy in enumerate(sample):
                    flatten_coordinate = flatten(host[1], host[2], sample[k][0], sample[k][1])
                    angles.append(flatten_coordinate[2])

                c_sum = sum(np.cos(np.radians(np.array(angles))))
                s_sum = sum(np.sin(np.radians(np.array(angles))))
                r_avg = ((c_sum**2 + s_sum**2)**(0.5))/(np.shape(angles)[0])
                bootstrap_rbar_values.append(r_avg)
                z+=1
    
            error = np.std(bootstrap_rbar_values)

        MRL_table.add_row([id_num, sat_num, R_avg, error, red])
    except TypeError:
        continue

end = time.time()
print("The time of execution of above program is :", end-start)
    
#Remove the dummy rows
MRL_table.remove_rows([0, 1])
print(MRL_table)
astropy.io.ascii.write(MRL_table, 'data_files/MRL_mega_table.csv', format='csv', overwrite=True)

