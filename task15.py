"""
Current version: Dec 10, 2021

Implementation of task 15

Setup II: The plano-convex lens given in task 15 with the planar side facing the input
Setup III: The same plano-convex lens but with the curved side facing the input

Author: Leo Thom
Created in 2nd-year physics computing lab at Imperial College London
"""

import numpy as np
import matplotlib.pyplot as plt
import ray_class as rc
import optical_element_class as oec
import bundle_class as bc


"""
Task 15: Plano-convex lens
Convex surface has curvature of 0.02 mm^-1
separation of the surfaces on the optical axis is 5 mm
the refractive index of the glass is n2=1.5168 (wavelength = 588 nm)
choose aperture big enough (because there is no aperture radius). 100 mm should be enough since beam has 10 mm diameter
Propagate collimated beam with diamater = 10 mm
"""
#Task 15a: First the plane, then the convex surface
#Let's call this setup II
surface_D = oec.PlanarRefraction(100,1,1.5168,100)
surface_E = oec.SphericalRefraction(105,1.5168,1,-0.02,100)
output_plane_F = oec.OutputPlane(250,1,100)

plt.figure("Task pre-15a: Finding focal point (setup II)")
plt.title("Task pre-15a: Finding focal point (setup II)")
#Creating a ray close to the optical axis to find the paraxial focal point
p0_ray15_pre = [0.1,0,0] #initial position
k0_ray15_pre = [0,0,1] #initial direction

ray_15_pre = rc.Ray(p0_ray15_pre,k0_ray15_pre)
surface_D.propagate_ray(ray_15_pre) #propagate it
surface_E.propagate_ray(ray_15_pre) #propagate it
output_plane_F.end_ray(ray_15_pre) #output plane
ray_15_pre.plot_x_z_points(colour='tab:blue')

#Zooming into the plot shows that the paraxial focal point is at x=0mm, y=0mm, and z=(201.749 +- 0.001) mm
#Uncertainty in z stems from spherical aberration/how well we can measure it, but is negligible
#The lens starts at z=100mm, thus we get a focal length f of roughly 101.749 mm

#update the output plane to the paraxial focal point
output_plane_G = oec.OutputPlane(201.749,1,100)

plt.figure("Task 15a: Tracing a uniform collimated beam (setup II)\nbeam diameter = 10 mm")
plt.title("Task 15a: Tracing a uniform collimated beam (setup II)\nbeam diameter = 10 mm")

p0_beam15 = [0,0,0] #initial position of centre
k0_beam15 = [0,0,1] #initial direction
r_beam15 = 5 #initial radius
dens_beam15 = 20 #initial 1D density

beam15=bc.Bundle(p0_beam15, k0_beam15, r_beam15, dens_beam15) #create beam
surface_D.propagate_bundle(beam15) #propagate it
surface_E.propagate_bundle(beam15) #propagate it
output_plane_G.end_bundle(beam15) #output plane
beam15.plot_x_z_rays(colour='tab:blue') #plot the beam

#The plot seems to suggest that the output plane is not perfectly situated on the focal point
#This is because the paraxial focal point is not the same as the actual focal point
#But it is a good and CONSISTENT approximation
#It lets us compare performances of different setups

#Spot diagrams for this beam and setup
plt.figure("Task 15a: z=0mm spot diagram (setup II)")
plt.title("Task 15a: z=0mm spot diagram (setup II)")
beam15.spot_diagram_input(colour='tab:blue') #plot the input spot diagram (z=0 in this case)

#Plot the spot diagram of the focal plane
plt.figure("Task 15a: Focal plane spot diagram (setup II)")
beam15.spot_diagram_output(colour='tab:blue')  #plot the focal plane spot diagram
RMS_distance15a = beam15.spot_diagram_output_rms() #Calculate RMS distance of spot diagram points from focal point x=0,y=0
plt.title("Task 15a: Focal plane spot diagram. (setup II)\nbeam diameter = 10 mm\n=>RMS distance = %.1e mm" % (RMS_distance15a))
print("Task 15a: RMS distance from focal point: %e mm" % (RMS_distance15a))

#Thus we have: Task 15a: RMS distance from focal point: 2.789591e-02 mm


#Task 15b: Doing the same but now with the convex side first and then the plane surface
#Let's call this setup III
surface_H = oec.SphericalRefraction(100,1,1.5168,0.02,100)
surface_I = oec.PlanarRefraction(105,1.5168,1,100)
output_plane_J = oec.OutputPlane(250,1,100)

plt.figure("Task pre-15b: Finding focal point (setup III)")
plt.title("Task pre-15b: Finding focal point (setup III)")
#Recreating a ray close to the optical axis to find the paraxialfocal point
ray_15_pre = rc.Ray(p0_ray15_pre,k0_ray15_pre)
surface_H.propagate_ray(ray_15_pre) #propagate it
surface_I.propagate_ray(ray_15_pre) #propagate it
output_plane_J.end_ray(ray_15_pre) #output plane
ray_15_pre.plot_x_z_points(colour='red')

#Zooming into the plot shows that the paraxial focal point is at x=0mm, y=0mm, and z=(198.453 +- 0.001) mm
#The lens is starts at z=100mm, thus we get a focal length f of roughly 198.453 mm

#update the output plane to the paraxial focal point
output_plane_K = oec.OutputPlane(198.453,1,100)

plt.figure("Task 15b: Tracing a uniform collimated (setup III)\nbeam diameter = 10 mm")
plt.title("Task 15b: Tracing a uniform collimated (setup III)\nbeam diameter = 10 mm")

#Recreating beam15 and propagating it
beam15=bc.Bundle(p0_beam15, k0_beam15, r_beam15, dens_beam15)
surface_H.propagate_bundle(beam15) 
surface_I.propagate_bundle(beam15)
output_plane_K.end_bundle(beam15) #output plane
beam15.plot_x_z_rays(colour='red') #plot the beam

#Spot diagrams for this beam and setup
plt.figure("Task 15b: z=0mm spot diagram (setup III)")
plt.title("Task 15b: z=0mm spot diagram (setup III)")
beam15.spot_diagram_input(colour='red') #plot the input spot diagram (z=0 in this case)

#Plot the spot diagram of the focal plane
plt.figure("Task 15b: Focal plane spot diagram (setup III)")
beam15.spot_diagram_output(colour='red')  #plot the focal plane spot diagram
RMS_distance15b = beam15.spot_diagram_output_rms() #Calculate RMS distance of spot diagram points from focal point x=0,y=0
plt.title("Task 15b: Focal plane spot diagram. (setup III)\nbeam diameter = 10 mm\n=>RMS distance = %.1e mm" % (RMS_distance15b))
print("Task 15b: RMS distance from focal point: %e mm" % (RMS_distance15b))

#Thus we have: Task 15b: RMS distance from focal point: 7.014757e-03 mm


#Now let's do task 15a and 15b again but with varying beam radii
diam_beam15_array = np.linspace(1, 14, 20) #range of initial diameters up to 14 mm

r_beam15_array = diam_beam15_array/2. #range of initial radii
RMS_distance15a_list=[] #list to store the values of the RMS distance
RMS_distance15b_list=[] #list to store the values of the RMS distance

for r_beam15 in r_beam15_array: #go through all the radii, find the RMS_distance and append it to the list
    
    #Task 15a redone:
    beam15=bc.Bundle(p0_beam15, k0_beam15, r_beam15, dens_beam15) #create beam
    
    surface_D.propagate_bundle(beam15) #propagate it
    surface_E.propagate_bundle(beam15) #propagate it
    output_plane_G.end_bundle(beam15) #output plane
    
    RMS_distance15a = beam15.spot_diagram_output_rms() #Calculate RMS distance of spot diagram points from focal point x=0,y=0
    RMS_distance15a_list.append(RMS_distance15a) #Store value in list
    
    
    #Task 15b redone:
    beam15=bc.Bundle(p0_beam15, k0_beam15, r_beam15, dens_beam15) #recreate beam
    
    surface_H.propagate_bundle(beam15) #propagate it
    surface_I.propagate_bundle(beam15) #propagate it
    output_plane_K.end_bundle(beam15) #output plane
    
    
    RMS_distance15b = beam15.spot_diagram_output_rms() #Calculate RMS distance of spot diagram points from focal point x=0,y=0
    RMS_distance15b_list.append(RMS_distance15b) #Store value in list
    
    
RMS_distance15a_array = np.array(RMS_distance15a_list) #convert list into array
RMS_distance15b_array = np.array(RMS_distance15b_list) #convert list into array


#Plot RMS distance versus beam diameter
plt.figure("Task 15a/b redone: Performance of plano-convex lens (setup II/III)")
plt.title("Task 15a/b redone: Performance of plano-convex lens (setup II/III)")

plt.plot(diam_beam15_array,RMS_distance15a_array, 'x-', label="15a: setup II", c='tab:blue')
plt.plot(diam_beam15_array,RMS_distance15b_array, 'x-', label="15b: setup III", c='red')
plt.xlabel("Collimated beam diameter D in mm")
plt.ylabel("Estimated spot size in mm (at the paraxial focus)")

#Also plot the diffraction limit = 1.22 * lambda * focal_length / D (Rayleigh criterion)
#lambda = 588 nm = 588e-6 mm
#focal length is roughly 100 mm for both setups (Small deviation is negligible since the diffraction limit is not a strict boundary)
#D is given by diam_beam15_array
#=> diffraction limit in mm
diam_beam15_array = np.linspace(1, 14, 200) #make diam_beam_array more continuous for diffraction limit plot (Possible because of easy calcultation)
diff_limit = 1.22 * 588e-6 * 100 / diam_beam15_array
plt.plot(diam_beam15_array, diff_limit, '-', label="Diffraction limit", c='green')

#Add grid and legend
plt.grid()
plt.legend()

plt.show() #Show results
"""
As can be seen on the plot, the geometrical spot size increases with the initial beam diameter
Setup III (First convex then planar) performs much better since the spot size is always less
The diffraction limit drops with increasing initial beam diameter
We need to be above the diffraction limit to properly do geometrical optics
=>At the two intersection points we have the best performance (least spherical aberration) while still having a realistic model
=> The best system in this case would be the convex->planar (setup III) lens and a beam with a diameter of roughly 10.1 mm
=>RMS distance there is about (7.1 +- 0.5)e-3 mm
=>Uncertainty comes from the fact that the diffraction limit is not a clear boundary

Note also that a higher 1D density would give a slightly higher RMS distance
This effect does not exist in theory but only in practice (computing simulation)
This is because in the simulation we create less rays than intended at the edges of the circular beams
=>but this becomes negligible at high densities
The final effect is way less strong than the relationship between RMS distance and beam diameter
"""