"""
Current version: Dec 10, 2021

Module for Ray class

Author: Leo Thom
Created in 2nd-year physics computing lab at Imperial College London
"""

import numpy as np
import matplotlib.pyplot as plt
import extra_functions as func #own functions


class Ray:
    """
    A class representing the light rays.
    It stores positions p and directions k of the ray in a list.
    p0 and k0 can be 3-element lists or NumPy arrays.
    
    Each element has self.terminated attribute that indicates whether or not the ray has terminated.
    
    Method append() adds a new point and direction to the the ray.
    Method p() returns the current point.
    Method k() returns the current direction.
    Method vertices() returns all the points of the ray
    Method plot_x_z_points() plots path of the ray in the zx-plane.
    """
    
    #initialise the lists to store positions and directions of the ray
    def __init__(self, p0, k0):
        
        #check if we have 3-element lists/arrays
        if len(p0) != 3 or len(k0) != 3:
            raise Exception("Position and direction must have 3 elements each!")
        
        self.p0 = np.array(p0) #make numpy arrays out of lists (or already numpy arrays)
        k0 = np.array(k0)
        
        self.k0 = func.normalise(k0) #normalise k0

        self.list_pos = [self.p0] #position list
        self.list_dir = [self.k0] #direction list

        self.terminated = False #To check if the ray has terminated
        

    #new point and direction
    def append(self, p, k):
        
    #check if we have 3-element lists/arrays 
        if len(p) != 3 or len(k) != 3:
            raise Exception("Position and direction must have 3 elements each!")        
        
        p = np.array(p) #make numpy arrays out of lists (or already numpy arrays)
        k = np.array(k)  
        
        k = func.normalise(k) # normalise k

        self.list_pos.append(p)
        self.list_dir.append(k)


    def p(self): #return the current point
        return self.list_pos[-1]
 
    
    def k(self): #return the current direction
        return self.list_dir[-1]       


    def vertices(self): #return all points of the ray as a list
        return self.list_pos  
    
    
    #Method to plot a 2D graph of the z,x-coordinates of points of a ray
    #z-coordinate is on x-axis and x-coordinate is on the y-axis of the plot
    def plot_x_z_points(self, colour='blue'):
        points = np.array(self.vertices()).T #transpose the matrix in order to access the coordinates as follows
        x = points[0]
        z = points[2]
    
        plt.plot(z,x, c=colour) #plot the ray using the specified colour
        plt.xlabel("z-coordinate in mm")
        plt.ylabel("x-coordinate in mm")
        
        
    
            
