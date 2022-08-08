#data analysis???
# -*- coding: utf-8 -*-

import math
import numpy as np
import astropy
from astropy.io import ascii
from itertools import islice
from astropy.table import vstack
from astropy.table import QTable, Table, Column
from matplotlib.pyplot import figure
import mpld3

import multiprocessing as mp
import time

data = ascii.read('data_files/redmapper_table.csv', format='csv', guess=False, fast_reader={'chunk_size': 100 * 1000000, 'chunk_generator': True})
print('finished reading data')

def choose_cluster(chunk_num):
        print(chunk_num)
        chunks = islice(data, chunk_num, (chunk_num+1))
        for chunk in chunks:
            print(chunk)
            #for tbl in data:
            IDV = chunk['ID'] == 1 #id
            data_table = [dummy for dummy in chunk[IDV] if np.count_nonzero(IDV) > 0]
            if bool(data_table)==True:
                data_tables = vstack(data_table)
                return data_tables
            else:
                continue

print(choose_cluster(0))
'''

if __name__ == '__main__':
    process = mp.Pool()
    process = mp.Pool(processes=6)
    inputs = [0,1,2,3,4,5]
    outputs = pool.map(choose_cluster, inputs)
    print("Input: {}".format(inputs))
    print("Output: {}".format(outputs))
    '''
'''
from multiprocessing import Process

if __name__ == '__main__':
    inputs = [0,1,2,3,4,5]
    procs = []
    #proc = Process(target=choose_cluster)
    #procs.append(proc)
    #proc.start()
    for num in inputs:
        proc = Process(target=choose_cluster, args=(num,))
        procs.append(proc)
        proc.start()
        print('processes have started')

    for proc in procs:
        proc.join()'''


