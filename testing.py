"""
Current version: Dec 10, 2021

Tests for the class methods and the additional functions.

Author: Leo Thom
Created in 2nd-year physics computing lab at Imperial College London
"""

import numpy as np
import matplotlib.pyplot as plt
import ray_class as rc
import optical_element_class as oec
import bundle_class as bc
import extra_functions as func #own functions


#Testing the ray class
print("Test for ray_class:")
#create ray1 with p0 and k0 specified
p0_ray1 = [0,3.53,1]
k0_ray1 = [1,-4.0,9]
ray1 = rc.Ray(p0_ray1, k0_ray1)

#add some more points to ray1, use a list once and a numpy array once to see if it works
p1_ray1 = [-6,13.2,451]
k1_ray1 = np.array([10,4,-9.32453])
ray1.append(p1_ray1, k1_ray1)

#get the position and direction at current point
print("\nCurrent position of ray1 =", ray1.p())
print("Current direction of ray1 =", ray1.k())


#get all points of ray1
print("All points of ray1:", ray1.vertices())

#Everything works so far as expected and we get the desired outputs



#Testing the intercept() method
print("\n\nTest for intercept() method of optical_element_class:")

#Spherical surface A with curvature +1, intercepting the z-axis at z0=3 => its center of curvature is at z=4
opt_elem_A = oec.SphericalRefraction(3,None,None,1,1)

#Spherical surface B with curvature -1, intercepting the z-axis at z0=3 => its center of curvature is at z=2
opt_elem_B = oec.SphericalRefraction(3,None,None,-1,1)

#Spherical surface C with curvature -1, intercepting the z-axis at z0=-3 => its center of curvature is at z=-4
opt_elem_C = oec.SphericalRefraction(-3,None,None,-1,1)

#Planar surface D at z0=3 parallel to x-y plane, with an aperture radius of 0.4
opt_elem_D = oec.SphericalRefraction(3,None,None,1,0.4)

#ray 2 which is sent towards the centre of a spherical refraction surface
p0_ray2 = [0,0,0]
k0_ray2 = [0,0,1]
ray2 = rc.Ray(p0_ray2, k0_ray2)

#intercepting ray 2 and optical element A
print("\npoint of interception of ray2 and opt_elem_A =", opt_elem_A.intercept(ray2))

#intercepting ray 2 and optical element B
print("point of interception of ray2 and opt_elem_B =", opt_elem_B.intercept(ray2))

#intercepting ray 2 and optical element C
print("point of interception of ray2 and opt_elem_C =", opt_elem_C.intercept(ray2))

#intercepting ray 2 and optical element D
print("point of interception of ray2 and opt_elem_D =", opt_elem_D.intercept(ray2))

#ray 3, which is sent towards a spherical refraction surface off-centre
p0_ray3 = [0.5,0.5,0]
k0_ray3 = [0,0,1]
ray3 = rc.Ray(p0_ray3, k0_ray3)

#intercepting ray 3 and optical element A
print("\npoint of interception of ray3 and opt_elem_A =", opt_elem_A.intercept(ray3))

#intercepting ray 3 and optical element B
print("point of interception of ray3 and opt_elem_B =", opt_elem_B.intercept(ray3))

#intercepting ray 3 and optical element C
print("point of interception of ray3 and opt_elem_C =", opt_elem_C.intercept(ray3))

#intercepting ray 3 and optical element D
print("point of interception of ray3 and opt_elem_D =", opt_elem_D.intercept(ray3))

#ray 4, which is sent towards a spherical refraction surface off-centre with a -z-direction
p0_ray4 = [0,0,0]
k0_ray4 = [0.5,1,-5]
ray4 = rc.Ray(p0_ray4, k0_ray4)

#intercepting ray 4 and optical element A
print("\npoint of interception of ray4 and opt_elem_A =", opt_elem_A.intercept(ray4))

#intercepting ray 4 and optical element B
print("point of interception of ray4 and opt_elem_B =", opt_elem_B.intercept(ray4))

#intercepting ray 4 and optical element C
print("point of interception of ray4 and opt_elem_C =", opt_elem_C.intercept(ray4))

#intercepting ray 4 and optical element D
print("point of interception of ray4 and opt_elem_D =", opt_elem_D.intercept(ray4))


#These tests demonstrate that the method intercept() works as expected



#Testing the Snell's Law function of extra_functions.py
print("\n\nTests for snells_law() function:\n")

#Define more ray directions
k1_ray5 = [0,0,1]
k1_ray6 = [0,0,-1]
k1_ray7 = [1,1,1]
k1_ray8 = [1,0,0]
k1_ray9 = [0,0.5,1]

#Test 1: Ray travels from less dense to more dense material
n_surf = np.array([0,0,1]) #normal vector in z-direction
n1=1
n2=2

for index, k1 in enumerate([k1_ray5,k1_ray6,k1_ray7,k1_ray8,k1_ray9]):
    index += 5 #number of ray
    k1 = np.array(k1) #input direction
    k2 = func.snells_law(n_surf,k1,n1,n2) #output direction
    print("For n_surf = [0,0,1], n1=1, n2=2: Ray",index,"gives an output ray direction:",k2)
    
print("\n")   
 
#Test 2: Ray travels from more dense to less dense material
n_surf = np.array([0,0,-1]) #normal vector in -z-direction (to check that multiplying the normal vetcor by -1 has no effect)
n1=2
n2=1

for index, k1 in enumerate([k1_ray5,k1_ray6,k1_ray7,k1_ray8,k1_ray9]):
    index += 5
    k1 = np.array(k1)
    k2 = func.snells_law(n_surf,k1,n1,n2)
    print("For n_surf = [0,0,-1], n1=2, n2=1: Ray",index,"gives an output ray direction:",k2) 
       
print("\n") 

#Test 3: surface is a different plane. Ray travels from less dense to more dense material
n_surf = np.array([1,1,1]) #normal vector in z-direction
n1=1
n2=2

for index, k1 in enumerate([k1_ray5,k1_ray6,k1_ray7,k1_ray8,k1_ray9]):
    index += 5
    k1 = np.array(k1)
    k2 = func.snells_law(n_surf,k1,n1,n2)
    print("For n_surf = [1,1,1], n1=1, n2=2: Ray",index,"gives an output ray direction:",k2)

    
#These tests for the  Snell's Law function return expected results. Thus these tests were successful.



#Tests for putting it all together in propagate_ray(), and also for the subclasses PlanarRefraction and OutputPlane:

#Planar refraction surfaces, intercepting the z-axis at z0=3, z0=4
#Going from n=1 -> n=2 -> n=1
opt_elem_E = oec.PlanarRefraction(3,1,2,10)
opt_elem_F = oec.PlanarRefraction(4,2,1,10)
#Output plane at z0=5
opt_elem_G = oec.OutputPlane(5,1,10)

#ray 10 
p0_ray10 = [0,0,0]
k0_ray10 = [1,0,1]
ray10 = rc.Ray(p0_ray10, k0_ray10)

#Propagate ray through the system
opt_elem_E.propagate_ray(ray10)
opt_elem_F.propagate_ray(ray10)
opt_elem_G.end_ray(ray10)

plt.figure("Planar Refraction Example 1")
plt.title("Planar Refraction Example 1")
ray10.plot_x_z_points() #plot it

#Now a test with spherical surfaces
#First a convex surface (curvature=1) at z=3, then a concave surface (curvature=2) at z=3.5
# n=1 -> n=1.5 -> n=1
#aperture radius of 0.5 for both surfaces
opt_elem_H = oec.SphericalRefraction(3,1,1.5,1,0.5)
opt_elem_I = oec.SphericalRefraction(3.5,1.5,1,2,0.5)
opt_elem_J = oec.OutputPlane(5,1,100)

plt.figure("Spherical Refraction Example 1")
plt.title("Spherical Refraction Example 1")

#Sending 20 parallel rays into this system. 10 should get through (aperture radius -0.5 to +0.5)
for n in np.linspace(-1,1,20):
    p0_ray = [n,0,0]
    k0_ray = [0,0,1] #parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    opt_elem_H.propagate_ray(ray)
    opt_elem_I.propagate_ray(ray)
    opt_elem_J.end_ray(ray) #output plane
    ray.plot_x_z_points() #plot the current ray
    
#Now a test with the rays going from right to left
#First a convex surface (curvature=-1) at z=0, then another convex surface (curvature=1) at z=-2
# n=1 -> n=1.5 -> n=1
#aperture radius of 0.5 for both surfaces
opt_elem_K = oec.SphericalRefraction(0,1,1.5,-1,0.5)
opt_elem_L = oec.SphericalRefraction(-2,1.5,1,1,0.5)
opt_elem_M = oec.OutputPlane(-4,1,100) #output plane at z = -4

plt.figure("Spherical Refraction Example 2")
plt.title("Spherical Refraction Example 2")

#Sending 20 parallel rays into this system.
for n in np.linspace(-1,1,20): #Some will not get through because of the aperture radius
    p0_ray = [n,0,4]
    k0_ray = [.05,0,-1] #Not parallel to z-axis
    ray = rc.Ray(p0_ray, k0_ray)
    opt_elem_K.propagate_ray(ray)
    opt_elem_L.propagate_ray(ray)
    opt_elem_M.end_ray(ray) #output plane
    ray.plot_x_z_points() #plot the current ray


#These three plots look like expected
#Therefore, the PlanarRefraction and OutputPlane classes work
#And the propagate_ray() method works for all optical elements



#Testing the bundle class and the propagate_bundle(), end_bundle() methods of the optical elements

plt.figure("Bundle class test")
plt.title("Bundle class test")
#Bundle of light rays
beam1 = bc.Bundle([0,0,4],[.05,0,-1],1,20)

opt_elem_K.propagate_bundle(beam1)
opt_elem_L.propagate_bundle(beam1)
opt_elem_M.end_bundle(beam1) #output plane

beam1.plot_x_z_rays()

#The setup is the same as in "Spherical Refraction Example 2" (previous plot).
#The resulting plot looks very similar to Example 2 as well.
#However, the ray projections in the zx-plane do not look that sharp
# => because for the beam, they are actually multple rays on top of each other
#They start at different y, and they take slightly different paths
#Expected behaviour => Test for bundle class successful



#Testing the spot_diagram methods of the Bundle class

plt.figure("Input spot diagram test")
plt.title("Input spot diagram test")

beam1.spot_diagram_input() #plot the input spot diagram (z=4 in this case)

plt.figure("Output spot diagram test")
plt.title("Output spot diagram test")

beam1.spot_diagram_output()  #plot the spot diagram of the output plane (z=-4 in this case, this is not at the focal point)

#These plots for the spot diagrams look like expected; Test successful


plt.show() #Show all figures    