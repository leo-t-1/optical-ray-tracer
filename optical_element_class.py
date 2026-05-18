"""
Current version: Dec 10, 2021

Module for OpticalElement class

Author: Leo Thom
Created in 2nd-year physics computing lab at Imperial College London
"""

import numpy as np
import extra_functions as func #own functions


class OpticalElement:
    """
    A class representing the optical elements.
    It can propagate a light ray through the elements.
    """
    
    def propagate_ray(self,ray):
        "propagate a ray through the optical element"
        raise NotImplementedError()
    
    def propagate_bundle(self,ray):
        "propagate a bundle of rays through the optical element"
        raise NotImplementedError()
        
        
class SphericalRefraction(OpticalElement):
    """
    A class representing spherical surfaces for refraction that are centered on the z-axis
    Derived class from OpticalElement class
    z0, intercept of surface and z-axis
    n1, refractive index of previous material
    n2, refractive index of next material
    curv, curvature = 1/r_curv is positive for a centre of curvature > z0 and negative for a centre < z0
    r_aper, radius of aperture
    
    Method intercept() finds the next point of interception of the ray and the surface.
    Method propagate_ray() propagates ray through the element.
    Method propagate_bundle() propagates a beam through the element.
    """
    
    def __init__(self, z0, n1, n2, curv, r_aper):
        #the parameters of the spherical refraction surface
        self.z0 = z0
        self.n1 = n1
        self.n2 = n2
        self.curv = curv
        self.r_aper = r_aper
        
        if self.curv != 0: #if we have a spherical surface
            
            self.r_curv = 1./self.curv #radius of curvature; is negative for negative curvature
            
            self.O = np.array([0,0,self.z0+self.r_curv]) #Get the coordinates of the centre, O, of the spherical surface

        
    #calculate the first intercept p_new of the ray with the surface if there is an intercept at all, otherwise return np.array([None, None, None])
    def intercept(self, ray):
        
        p_old = ray.p() #current point of ray
        k = ray.k() #current direction of ray
        k_hat = func.normalise(k) #unit vector k_hat in direction of k
    
        if self.curv != 0: #if we have a spherical surface
 
            r = p_old - self.O #vector r from O to p_old, which is the current point of the ray. (r is not the radius!)
    
            #Now calculate the distance l between the current point of the ray and the interception
            r_k_hat_dot = np.dot(r, k_hat) #dot product of r and k_hat
            discriminant = r_k_hat_dot**2 - (np.linalg.norm(r)**2 - self.r_curv**2) # (b**2 - 4ac) / 4; np.linalg.norm() is the magnitude of a vector
            
            if discriminant >= 0: # This is necessary for l to exist
                l1 = -r_k_hat_dot - np.sqrt(discriminant) #The smaller (- np.sqrt) solution
                l2 = -r_k_hat_dot + np.sqrt(discriminant) #The larger (+ np.sqrt) solution
            else: # discriminant <0 and no real solutions for l
                return np.array([None, None, None]) #No interception in that case
            
            l_list = [l1, l2] #list of solutions
            for l in list(l_list): #we need list() because we are removing elements while iterating over them. (We need a copy)
            
                if l<=0: #if the ray points away from the surface (l<0) or if p_old == p_new, i.e. if we are already on the surface (l=0)
                    l_list.remove(l)
                    continue #jump immediately to next value of l
               
                #Find the interception point p_new
                p_new = p_old + l * k_hat        
            
                #if we intercept outside of the aperture radius
                if p_new[0]**2+p_new[1]**2 > self.r_aper**2:
                        l_list.remove(l)
                        continue #jump immediately to next value of l
                
                #difference in z-coordinate from O to p_new
                diff = p_new[2] - self.O[2]
                if diff*self.r_curv > 0: #if l is on the wrong side of the sphere. (curvature is either positive or negative)
                    l_list.remove(l)
                
            #If we removed both values of l => No interception
            if l_list == []:
                return np.array([None, None, None])
            else: #If one is left, use it. If both are left, use the lower l (because it corresponds to the first interception)
                l = min(l_list)
                #Find the interception point p_new
                p_new = p_old + l * k_hat 
                return p_new
            
        else: #if we have a planar surface
            
            #vector d from p_old to plane z=z0 (Shortest possible distance)
            d = np.array([0,0,1]) * (self.z0-p_old[2]) #d is a normal vector pointing to the plane and has length |z0-p_old[2]|
           
            #Calculate the distance l between the current point of the ray and the interception, l>0
            d_k_hat_dot = np.dot(d, k_hat) #dot product of d and k_hat
            
            if d_k_hat_dot !=0: #if the ray and the plane are not parallel
                l = (np.linalg.norm(d)**2) / np.dot(d,k_hat) #Formula for l
            else: #if the ray and the plane are parallel => No interception
                return np.array([None, None, None])
    
            if l <= 0: #if the ray points away from the surface (l<0) or if p_old == p_new, i.e. if we are already on the surface (l=0)
                return np.array([None, None, None])
            else: #if the ray goes towards the surface
                #Find the interception point p_new
                p_new = p_old + l * k_hat
                
                #if we intercept outside of the aperture radius
                if p_new[0]**2+p_new[1]**2 > self.r_aper**2:
                    return np.array([None, None, None])
                else: #if we are inside the aperture radius
                    return p_new
            
            
    #function that propagates ray through a spherical refraction element. (Overwrites method of base class)
    #appends new k and new p to ray
    def propagate_ray(self,ray):
        
        k_old = ray.k() #current direction of ray
        k_old = func.normalise(k_old) #make k_old a unit vector
        
        #Get the point of interception of the ray and the surface
        p_new = self.intercept(ray)
        
        #If the new point does not exist (ray misses the element)
        if p_new[0] == None:
            ray.terminated = True #end of ray
            
        else: #if p_new does exist    
            if self.curv != 0: #if we have a spherical surface, self.O (centre) is defined
                                        
                #Get the normal vector of the surface
                n_surf = self.O - p_new
                n_surf = func.normalise(n_surf)
        
            else: #if we have a planar surface
                n_surf = np.array([0,0,1]) #unit vector in z-direction as surface is a plane parallel to x-y plane
    
            #Now get the new direction from Snell's Law
            k_new = func.snells_law(n_surf,k_old,self.n1,self.n2)
        
            #If no valid new k (due to TIR) can be found (if k_new does not exist)
            if k_new[0] == None:
                ray.terminated = True
        
        #If the ray has not terminated yet
        if ray.terminated == False:
            ray.append(p_new,k_new) #Append the new point and direction to the ray


    #Method that propagates a bundle of rays through a spherical refraction element (Overwrites method of base class)
    def propagate_bundle(self,bundle):
        for ray in bundle.list_rays:
            #propagate every ray in the list according to propagate_ray() method
            self.propagate_ray(ray) 


class PlanarRefraction(SphericalRefraction):
    """
    A class representing planar refracting surfaces parallel to the x-y plane
    Derived class from SphericalRefraction class (Plane is a sphere with curvature 0)
    z0, intercept of plane and z-axis
    n1, refractive index of previous material
    n2, refractive index of next material
    r_aper, radius of aperture
    """
    def __init__(self, z0, n1, n2, r_aper):
        #Calling __innit__() function of parent class but with curvature 0
        SphericalRefraction.__init__(self, z0, n1, n2, 0, r_aper) #Explicitly calling SphericalRefraction class


class OutputPlane(PlanarRefraction):
    """
    A class representing an output plane 
    Derived class from PlanarRefraction class (Like a plane but without refraction, thus n2 = n1)
    z0, intercept of plane and z-axis
    n1, refractive index of previous material
    r_aper, radius of aperture of output plane. (How big should the circular screen be)
    
    Method end_ray() stops the ray at the element.
    Method end_bundle() stops the beam at the element.
    """
    def __init__(self, z0, n1, r_aper):
        #Calling __innit__() function of parent class but n2=n1 (=> No refraction)
        PlanarRefraction.__init__(self, z0, n1, n1, r_aper) #Explicitly calling PlanarRefraction class
    
    
    #Method to stop the ray at the output plane
    def end_ray(self,ray):
        self.propagate_ray(ray) #Propagate ray. (Curvature = 0 and n2=n1)
        ray.terminated = True #Then mark the ray as terminated
        
        
    #Method to stop a bundle of rays at the output plane
    def end_bundle(self,bundle):
       for ray in bundle.list_rays:
            #end every ray in the list according to end_ray() method
            self.end_ray(ray)
    
    

            
            
            
        
    
        
