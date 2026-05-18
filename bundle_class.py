"""
Current version: Dec 10, 2021

Module for Bundle class

Author: Leo Thom
Created in 2nd-year physics computing lab at Imperial College London
"""

import numpy as np
import matplotlib.pyplot as plt
import ray_class as rc
import itertools #for Cartesian product


class Bundle:
    """
    A class representing an initially uniform collimated beam of light rays
    Bundle = circular collimated beam of uniform density
    
    TThis class uses composition. A beam consist of many rays (Ray class).
    
    p0_centre is the initial centre of the beam
    k0 is the initial direction
    radius0 is the initial radius
    density0_1d is the initial 1D density of rays, i.e. how many rays per unit length
    => initial number of rays would be density0_1d**2 * area_of_circle
    
    Method plot_x_z_rays() plots path of the bundle in the zx-plane.
    Method spot_diagram_input() plots the spot diagram at the input plane.
    Method spot_diagram_output() plots the spot diagram at the output plane.
    Method spot_diagram_output_rms() computes the RMS distance from (x=0,y=0) in the output plane.
    """
        
    def __init__(self, p0_centre, k0, radius0, density0_1d):
        
        #get coordinates of centre of the beam
        x0_centre = p0_centre[0]
        y0_centre= p0_centre[1]
        self.z0 = p0_centre[2]
        
        #The "beam" <=> list that stores the single rays
        self.list_rays = []
        
        #1D distributions of rays
        x0_array = np.linspace(x0_centre-radius0, x0_centre+radius0, density0_1d)
        y0_array = np.linspace(y0_centre-radius0, y0_centre+radius0, density0_1d)
        
        #Create beam from light rays
        for x0,y0 in itertools.product(x0_array, y0_array): #Cartesian product of 1D distributions
            if (x0**2) + (y0**2) > radius0**2: #Use Pythagorean Theorem. If we are outside the circle => Don't consider this point
                continue
            else: #Inside the circle
                p0_ray = [x0, y0, self.z0] #initial position of ray
                k0_ray = k0 #initial k of ray is the same initial k of bundle
                ray = rc.Ray(p0_ray, k0_ray) #create the ray
                
                self.list_rays.append(ray) #append it to the list of all rays


    #Method to plot a 2D graph of the z,x-coordinates of the points of the rays in the bundle
    #z-coordinate is on x-axis and x-coordinate is on the y-axis of the plot
    def plot_x_z_rays(self, colour='blue'):
        
        for ray in self.list_rays: #Go through all the rays
            ray.plot_x_z_points(colour) #Plot the ray in the specified colour
            
            
    #Method to plot spot diagram at the input plane
    #Spot diagram <=> x,y-plane ray interceptions
    def spot_diagram_input(self, colour='blue'):
        
        p0_list=[] #list to store initial coordinates of the rays

        for ray in self.list_rays: #go through all the rays
            
            p0 = ray.p0 #start point
            
            p0_list.append(p0)
            
        coor0_array = np.array(p0_list).T #transposed array of initial coordinates
        x0 = coor0_array[0]
        y0 = coor0_array[1]
        
        plt.plot(x0,y0,'o',c=colour) #plot the initial spot diagram
        plt.xlabel("x-coordinate in mm")
        plt.ylabel("y-coordinate in mm")
        
        
    #Method to plot spot diagram at the output plane
    #Spot diagram <=> x,y-plane ray interceptions
    #If no_plotting is True, then there are no plots and x_final, y_final are returned (used for RMS calculation)
    def spot_diagram_output(self, colour='blue', no_plotting = False):
        
        p_final_list=[] #list storing all the points where rays intercept the output plane
        ray_len_list=[] #list storing the number of points/interactions each ray consists of
        
        #Only plot rays that went through every optical element of the system
        for ray in self.list_rays: #go through all rays
            ray_len_list.append(len(ray.vertices())) #append length (number of points/interactions) of each ray to the list
         
        ray_len_list_max = max(ray_len_list) #Get the maximum number of points 
        
        for ray in self.list_rays: #go through all rays again
            #If the ray has actually reached the output plane
            #<=> If its number of points/interactions is the same as the maximum
            if len(ray.vertices()) == ray_len_list_max:
                p_final_list.append(ray.p()) #append point of interception with output plane
            
        coor_final_array = np.array(p_final_list).T #transposed array of final coordinates
        x_final = coor_final_array[0]
        y_final = coor_final_array[1]
        
        if no_plotting == True: #If we don't want plots
            return x_final, y_final #Return the data
        
        else: #If we do want plots
            plt.plot(x_final,y_final,'o',c=colour) #plot the final spot diagram
            plt.xlabel("x-coordinate in mm")
            plt.ylabel("y-coordinate in mm")
                

    #Method to calculate the RMS distance from the x=0,y=0 point in the output plane
    #Can be used to calculate RMS distance from the focal point (if it lies in the output plane and at x=0, y=0)
    #Only works if the beam is parallel to z-axis
    def spot_diagram_output_rms(self):

        x_final, y_final = self.spot_diagram_output(no_plotting = True) #Get data from output spot diagram but no plots
        
        sum_of_squares = 0 #sum of squared distances from (0,0)
        for x, y in zip(x_final, y_final):
            sum_of_squares+= x**2 + y**2 #Sum the squared distances
        
        RMS_distance = np.sqrt(sum_of_squares/len(x_final)) #RMS = sqrt(sum/n)
        
        return RMS_distance
    
            