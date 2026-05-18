"""
Current version: Dec 10, 2021

Implementation of (task 16:) lens optimisation

Setup IV: A single lens with two spherical surfaces

Author: Leo Thom
Created in 2nd-year physics computing lab at Imperial College London

Function get_rms_spherical_lens() gives the geometrical spot size in the output plane given the curvatures of the two surfaces
"""

import numpy as np
import ray_class as rc
import optical_element_class as oec
import bundle_class as bc
import scipy.optimize as opt #for minise function
import matplotlib.pyplot as plt


"""
Let's define a function that returns the RMS distance from (x=0,y=0) in the paraxial focal plane
For a system consisting of a lens (n_lens) in air (n_air = 1) with two convex surfaces
We will minimise this function with scipy.optimize.fmin()

Inputs of the function are:
Two curvatures, curvatures=[curv_A, curv_B] (list is needed for optimisation function later)
Refractive index of the lens material, n_lens
Diameter of the collimated beam
1D density of light rays in the beam, beam_1Ddens (1D density squared gives number of rays per mm^2)
z-coordinate of the paraxial focal point, focus_pos, standard is None (Not given)
Difference of the surfaces's z0 (interception with z-axis) values, dist_z0A_z0B, standard is 5 mm
"""
def get_rms_spherical_lens(curvatures, n_lens, beam_diam, beam_1Ddens, focus_pos = None, dist_z0A_z0B = 5):
    
    #Get the curvatures from the list
    curv_A=curvatures[0]
    curv_B=curvatures[1]
    
    #Create the two surfaces
    surface_A = oec.SphericalRefraction(100,1,n_lens,curv_A, 1000) #first surface at 100 mm
    surface_B = oec.SphericalRefraction(100 + dist_z0A_z0B,n_lens,1,curv_B,1000) #second surface at 100 + dist_z0A_z0B mm
    output_plane_C = oec.OutputPlane(250,1,1000) #output plane at 250 mm. Simply has to be bigger than z0 of surface B

    #If the focal plane position is fixed
    if focus_pos != None:
        focus_z = focus_pos
        
    else: #If it is not fixed, => We calculate it
        #Create a ray close to the z-axis to find the paraxial focal plane
        p0_ray = [0.1, 0, 0]
        k0_ray = [0,0,1] #parallel to z-axis
        ray = rc.Ray(p0_ray,k0_ray)
    
        #Propagate ray through system
        surface_A.propagate_ray(ray)
        surface_B.propagate_ray(ray)
        output_plane_C.end_ray(ray)
    
        #Check that the ray has reached the output plane
        if len(ray.vertices()) != 4: #If the ray doesn't have 4 points (input plane, A, B, output plane) => Error
            raise Exception("Ray needed to set output plane to focal point did not reached output plane.")
    
        #Get last two points of interaction of ray
        penultimate_p_ray = ray.vertices()[-2]
        final_p_ray = ray.p()
        
        #Use equation of a line m=(x-x_penultimate)/(z-z_penultimate) in z-x plane to find intersection with z-axis (x=0)
        m = (final_p_ray[0] - penultimate_p_ray[0]) / (final_p_ray[2] - penultimate_p_ray[2]) #slope of the line
        focus_z = (-penultimate_p_ray[0]/m) + penultimate_p_ray[2] #set x=0 to get this equation for z-coordinate of focus

        #Check that focal point is further away than z0 of surface B
        if focus_z <= 100 + dist_z0A_z0B:
            #return large number (10000) so that minimisation will take a different path
            #Don't raise an Exception because we don't want the optimisation to stop
            return 10000
    
    #Set new output plane to paraxial focus
    output_plane_D = oec.OutputPlane(focus_z,1,1000) #output plane at 250 mm. Simply has to be bigger than z0 of surface B

    #create the uniform colliminated light beam
    p0_beam = [0,0,0]
    k0_beam = [0,0,1]
    beam=bc.Bundle(p0_beam, k0_beam, beam_diam/2, beam_1Ddens)
    
    #propagate beam through the system
    surface_A.propagate_bundle(beam)
    surface_B.propagate_bundle(beam)
    output_plane_D.end_bundle(beam)
    
    #Compute RMS distance of rays at paraxial focal point (x=0, y=0)
    RMS_distance = beam.spot_diagram_output_rms()
    
    #print the current values (to keep track of optimisation)
    print("curv_A: %.2e mm^-1; curv_B: %.2e mm^-1; focus_z: %.2e mm; RMS_distance: %.2e mm" % (curv_A,curv_B,focus_z,RMS_distance))
    
    #Return the geometrical spot size (RMS distance)
    return RMS_distance


"""
Testing the newly defined function
Apply it to plano-convex lens

Same values as in task 15b:
n_lens = 1.5168 (wavelength = 588 nm)
beam_diam = 10 mm
dist_z0A_z0B = 5 mm
curv_A = 0.02 mm^-1
curv_B = 0 mm^-1
beam_1Ddens = 20 rays / mm
focal length of roughly 100 mm => Focal point roughly at z = 200 mm
dist_z0A_z0B of 5 mm
"""

n_lens = 1.5168
beam_diam = 10
dist_z0A_z0B = 5
curv_A = 0.02
curv_B = 0
beam_1Ddens = 20
focus_pos = 200
dist_z0A_z0B = 5
beam_p0 = [0,0,0] #intial position
beam_k0 = [0,0,1] #initial direction

RMS_test1 = get_rms_spherical_lens([curv_A,curv_B],n_lens,beam_diam,beam_1Ddens)

print("RMS_test1 %.1e mm \n" % (RMS_test1))
#This result is very close to what we got in 15b (2 significant figures)
#The slight difference comes from the fact that the 15b output plane is not exactly at z=200
#Therefore, the function seems to work


"""
Now let's numerically minimise get_rms_spherical_lens()
=>find the best possible shape of the lens
"""
init_guess = [0.01,-0.01] #initial guess of curvatures; two convex surfaces each with curvature 0.01 mm^-1
other_args = (n_lens,beam_diam,beam_1Ddens,focus_pos,dist_z0A_z0B) #more arguments needed for function
result=opt.fmin(get_rms_spherical_lens, init_guess, args=other_args) #optimisation
print("Result of optimisation:", result)

#Used different initial guesses to make sure that we don't end up in a local minimum of optimisation
#Not both surfaces had to be convex. Only at least one of them so that the focal point is at z=200
#Optimal result occurs when surfaces A and B are convex and the performance is better than the one of the plano-convex lens
#Details for optimal result (beam diameter = 10): curv_A = 0.01725972, curv_B = -0.00254987
#=> RMS distance = (2.1 +-0.1)e-03 (better than in task 15b (setup III): 7.014757e-03)

#Update curvatures according to optimisation
#Let's call this setup IV
curv_A = result[0]
curv_B = result[1]

#Create the new surfaces
surface_X = oec.SphericalRefraction(100,1,n_lens,curv_A,1000) #first surface at 100 mm
surface_Y = oec.SphericalRefraction(100 + dist_z0A_z0B,n_lens,1,curv_B,1000) #second surface at 100 + dist_z0A_z0B mm
output_plane_Z = oec.OutputPlane(200,1.5168,1000) #output plane at 250 mm. Simply has to be bigger than z0 of surface B

#recreate beam
beam=bc.Bundle(beam_p0,beam_k0,beam_diam/2,beam_1Ddens)

#propagate beam
surface_X.propagate_bundle(beam)
surface_Y.propagate_bundle(beam)
output_plane_Z.end_bundle(beam)

#Create ray tracing plot
plt.figure("Task 16: Ray tracing for optimised spherical lens (setup IV)")
plt.title("Task 16: Ray tracing for optimised spherical lens (setup IV)")
beam.plot_x_z_rays(colour='black')

#Plot spot diagram at focus
plt.figure("Task 16: Focal plane spot diagram for optimised spherical lens (setup IV)")
beam.spot_diagram_output(colour='black')
RMS_distance16 = beam.spot_diagram_output_rms() #Get the RMS distance of the system again
plt.title("Task 16: Focal plane spot diagram for optimised spherical lens (setup IV)\nbeam diameter = %.1f mm\n=>RMS distance = %.1e mm" % (beam_diam, RMS_distance16))
#Also print out RMS distance value
print("Task 16: RMS distance from focal point for optimised lens: %e mm" % (RMS_distance16))


"""
Now let's analyse the obtained optimised lens (for a beam diameter = 10 mm) at different beam diameters
And compare it to task 15b (setup III)
"""
#surfaces from task 15b (setup III)
surface_H = oec.SphericalRefraction(100,1,n_lens,0.02,1000)
surface_I = oec.PlanarRefraction(105,n_lens,1,1000)
output_plane_K = oec.OutputPlane(198.453,1,1000)

diam_beam_array = np.linspace(2, 18, 25) #range of initial diameters up to 18 mm

r_beam_array = diam_beam_array/2. #range of initial radii
RMS_distance15b_list=[] #list to store the values of the RMS distance
RMS_distance16_list=[] #list to store the values of the RMS distance

for r_beam in r_beam_array: #go through all the radii, find the RMS_distance and append it to the list
    
    #Task 15b redone:
    beam=bc.Bundle(beam_p0,beam_k0,r_beam,beam_1Ddens)
    
    surface_H.propagate_bundle(beam) #propagate it
    surface_I.propagate_bundle(beam) #propagate it
    output_plane_K.end_bundle(beam) #output plane
    
    RMS_distance15b = beam.spot_diagram_output_rms() #Calculate RMS distance of spot diagram points from focal point x=0,y=0
    RMS_distance15b_list.append(RMS_distance15b) #Store value in list
    
    #Task 16 redone:
    beam=bc.Bundle(beam_p0,beam_k0,r_beam,beam_1Ddens)
    
    surface_X.propagate_bundle(beam) #propagate it
    surface_Y.propagate_bundle(beam) #propagate it
    output_plane_Z.end_bundle(beam) #output plane
    
    RMS_distance16 = beam.spot_diagram_output_rms() #Calculate RMS distance of spot diagram points from focal point x=0,y=0
    RMS_distance16_list.append(RMS_distance16) #Store value in list
    

RMS_distance15b_array = np.array(RMS_distance15b_list) #convert list into array
RMS_distance16_array = np.array(RMS_distance16_list) #convert list into array

#Plot RMS distance versus beam diameter
plt.figure("Task 15b/16 redone: Performance of plano-convex (spherical) lens vs. optimised two-side spherical lens (setup III/IV)")
plt.title("Task 15b/16 redone: Performance of plano-convex (spherical) lens\nvs. optimised two-side spherical lens (setup III/IV)")

plt.plot(diam_beam_array,RMS_distance15b_array, 'x-', label="15b: setup III", c='red')
plt.plot(diam_beam_array,RMS_distance16_array, 'x-', label="16: setup IV", c='black')
plt.xlabel("Collimated beam diameter D in mm")
plt.ylabel("Estimated spot size in mm (at the paraxial focus)")

#Also plot the diffraction limit = 1.22 * lambda * focal_length / D (Rayleigh criterion))
#lambda = 588 nm = 588e-6 mm
#focal length is roughly 100 mm for both setups (Small deviation is negligible since the diffraction limit is not a strict boundary)
#D is given by diam_beam_array
#=> diffraction limit in mm
diam_beam_array = np.linspace(2, 18, 250) #make diam_beam_array more continuous for diffraction limit plot (Possible because of easy calcultation)
diff_limit = 1.22 * 588e-6 * 100 / diam_beam_array
plt.plot(diam_beam_array, diff_limit, '-', label="Diffraction limit", c='green')

#Add grid and legend
plt.grid()
plt.legend()

#Show the figures
plt.show()


"""
As can be seen on the last plot, for small beam diameters the RMS distance for setup IV does not increase monotonically with beam diameter
Also, the plano-convex lens performs better than the optimised lens at a beam diameter of around 4mm. But this is below the diffraction limit so physically not meaningful
Setup IV is clearly better than setup III
The best performance while staying above the diffraction limit is reached at the interception point with the green curve
=> the best performance for setup IV (realistically <=> above diff. limit) is reached at a beam diameter of about 12.4 mm
=>RMS distance there is about (5.8 +- 0.5)e-3 mm
=>Uncertainty comes from the fact that the diffraction limit is not a clear boundary
One could now repeat the optimisation for a beam diameter of 12.4 mm and so on. But this would not bring a large improvement. 
"""    