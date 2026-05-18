"""
Current version: Dec 10, 2021

Implementations of tasks 9, 10, 11, 12, 13

Setup I: The single spherical surface given in task 9

Author: Leo Thom
Created in 2nd-year physics computing lab at Imperial College London
"""

import numpy as np
import matplotlib.pyplot as plt
import ray_class as rc
import optical_element_class as oec
import bundle_class as bc


"""
Task 9: Trace rays from the input plane z=0 through the following system:
single spherical refracting surface at z=100 mm with curvature 0.03mm^-1
n1=1.0 and n2=1.5
output plane at z=250mm
choose an aperture radius that is big enough (100)
Let's call this setup I
"""
surface_A = oec.SphericalRefraction(100,1,1.5,0.03,100)
output_plane_B = oec.OutputPlane(250,1.5,100)

plt.figure("Task 9: Single spherical refracting surface (setup I)")
plt.title("Task 9: Single spherical refracting surface (setup I)")

#Sending 10 parallel rays into this system, all starting at y=0, z=0
for n in np.linspace(-10,10,10):
    p0_ray = [n,0,0]
    k0_ray = [0,0,1] #parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_B.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='deepskyblue') #plot the current ray

#Sending 10 more parallel rays into this system, but with a different angle
for n in np.linspace(-10,10,10):
    p0_ray = [n,0,0]
    k0_ray = [0.05,0,1] #Not parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_B.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='darkslategrey') #plot the current ray

#Sending 10 more parallel rays into this system, but with aother different angle
for n in np.linspace(-10,10,10):
    p0_ray = [n,0,0]
    k0_ray = [-0.1,0,1] #Not parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_B.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='saddlebrown') #plot the current ray


#The figure for task 9 looks like expected. One can clearly see spherical aberration.


"""
Task 10: For the surface from task 9 (setup I), find the position of the focal point in the paraxial limit
=> Use rays close to the optical axis (z-axis) (up to 0.1mm)
"""
plt.figure("Task 10: Find paraxial focal point (setup I)")
plt.title("Task 10: Find paraxial focal point (setup I)")

#Sending 10 parallel rays into this system
for n in np.linspace(-0.1,0.1,10):
    p0_ray = [n,0,0]
    k0_ray = [0,0,1] #parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_B.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='blue') #plot the current ray

"""
From the plot: The focal point is at x=0mm, y=0mm, and z=(200.000 +- 0.001) mm
Uncertainty in z stems from spherical aberration/how well we can measure it in the plot, but it is negligible
Other effects such as diffraction limit (or even colour aberration) will creat emore uncertainty
The surface is at z=100mm, thus we get a focal length f of 100mm
f=100mm is exactly what the theoretical formula for the paraxial focal length for spherical surfaces gives
"""
#Let's adjust the position of the output plane to the focal point position f + z0(surface) = 200mm
output_plane_C = oec.OutputPlane(200,1.5,100)


"""
Task 11: Trying other simple test cases for the single spherical surface setup given in task 9 (setup I)
Let's try parallel rays off-centre and also parallel rays at a different angle (not parallel to z-axis)
"""
#Task 11a: First small offsets and small angles (Still close to the paraxial limit)
plt.figure("Task 11a: Other simple test cases (setup I) (paraxial)")
plt.title("Task 11a: Other simple test cases (setup I) (paraxial)")

#Sending 10 parallel rays into this system (like in task 10, for comparison)
for n in np.linspace(-0.5,0.5,10):
    p0_ray = [n,0,0]
    k0_ray = [0,0,1] #parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_C.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='navy') #plot the current ray

#Sending 10 parallel rays into this system (slightly off-centre)
for n in np.linspace(1,2,10):
    p0_ray = [n,0,0]
    k0_ray = [0,0,1] #parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_C.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='orange') #plot the current ray

#Sending 10 parallel rays into this system (slightly different angle)
for n in np.linspace(-0.5,0.5,10):
    p0_ray = [n,0,0]
    k0_ray = [-0.01,0,1] #Not parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_C.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='brown') #plot the current ray
    

#Task 11b: Now let's do the same as in 11a but not close to the paraxial limit
plt.figure("Task 11b: Other simple test cases (setup I) (not paraxial)")
plt.title("Task 11b: Other simple test cases (setup I) (not paraxial)")

#Sending 10 parallel rays into this system (like in task 10, for comparison)
for n in np.linspace(-5,5,10):
    p0_ray = [n,0,0]
    k0_ray = [0,0,1] #parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_C.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='navy') #plot the current ray

#Sending 10 parallel rays into this system (off-centre)
for n in np.linspace(20,30,10):
    p0_ray = [n,0,0]
    k0_ray = [0,0,1] #parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_C.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='orange') #plot the current ray

#Sending 10 parallel rays into this system (different angle)
for n in np.linspace(-5,5,10):
    p0_ray = [n,0,0]
    k0_ray = [-0.2,0,1] #Not parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    surface_A.propagate_ray(ray)
    output_plane_C.end_ray(ray) #output plane
    ray.plot_x_z_points(colour='brown') #plot the current ray
    
"""
Task 11a shows that a slight deviation from the paraxial limit has almost no effect on the focal length (f=100mm still)
Task 11b shows that a significant deviation from the paraxial limit changes the focal length and creates more aberration
11b: Rough values: blue ray: f=100mm; orange ray: f=65mm; brown ray: f=60mm
Works as expected
"""


"""
Task 12: Tracing a bundle of rays through setup I
Diameter = 5mm => radius = 2.5mm
"""
plt.figure("Task 12: Tracing a uniform collimated beam (setup I)")
plt.title("Task 12: Tracing a uniform collimated beam (setup I)")

p0_beam12 = [0,0,0] #initial position of centre
k0_beam12 = [0,0,1] #initial direction
r_beam12 = 2.5 #initial radius
dens_beam12 = 20 #initial 1D density

beam12=bc.Bundle(p0_beam12, k0_beam12, r_beam12, dens_beam12) #create beam
surface_A.propagate_bundle(beam12) #propagate it
output_plane_C.end_bundle(beam12) #output plane
beam12.plot_x_z_rays(colour='purple') #plot the beam


"""
Task 13: Plot the spot diagrams of the input and output plane
"""
#Task 13a: Plot the spot diagram of the input plane
plt.figure("Task 13a: z=0mm spot diagram (setup I)")
plt.title("Task 13a: z=0mm spot diagram (setup I)")
beam12.spot_diagram_input(colour='purple') #plot the input spot diagram (z=0 in this case)

#Task 13b: Plot the spot diagram of the focal plane
plt.figure("Task 13b: Focal plane spot diagram (setup I)")
beam12.spot_diagram_output(colour='purple')  #plot the focal plane spot diagram
RMS_distance13b = beam12.spot_diagram_output_rms() #Calculate RMS distance of spot diagram points from focal point x=0,y=0
plt.title("Task 13b: Focal plane spot diagram. (setup I)\nbeam diameter = 5 mm\n=>RMS distance = %.1e mm" % (RMS_distance13b))
print("Task 13b: RMS distance from focal point: %e mm" % (RMS_distance13b))


plt.show() #Show all the figures