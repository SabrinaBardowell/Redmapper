#data analysis???

import math
import numpy as np

# Define Adam's function to flatten coordinates

def flatten(ra0,dec0,ra1,dec1):
    # Given a “center” with coordinates (ra0, dec0) and an object with coordinates (ra1, dec1),
    # this function returns the flattened displacement in x and y of the object at (ra1, dec1) from the center at (ra0, dec0).
    # It also gives the position angle (N to E) of the object at (ra1, dec1) about the center at (ra0, dec0).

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

