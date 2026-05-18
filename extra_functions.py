"""
Current version: Dec 10, 2021

Additional functions that are needed for the ray tracing simulation

Author: Leo Thom
Created in 2nd-year physics computing lab at Imperial College London

Function normalise() normalises a given n-dimensional vector (numpy array).
Function snells_law() applies Snell's law to an incoming direction and returns the post-refraction direction.
"""

import numpy as np


#function to normalise any n-dimensional vector
def normalise(vector):
    vector_magn = np.linalg.norm(vector) #np.linalg.norm() is the magnitude of the vector
    if vector_magn == 0:
        raise Exception("Cannot normalise a vector of magnitude 0.")
    return vector / np.linalg.norm(vector) #normalise the vector


# apply snells law given the normal vector of the surface n_surf, the incident ray direction k1, and the refractive indices n1,n2
# theta1 and theta2 are >= 0 and <= pi/2
# function returns normalised k2 (ray direction after refraction)
def snells_law(n_surf,k1,n1,n2):
    
    #Normalise norm_surf and k1
    n_surf = normalise(n_surf)
    k1 = normalise(k1)
    
    #norm_surf and k1 must point in the same direction =>
    dot_n_surf_k1 = np.dot(n_surf, k1)
    if dot_n_surf_k1 < 0: #If they point in opposite directions => Turn n_surf around
        n_surf = - n_surf
    elif dot_n_surf_k1 == 0: #If they are perpendicular, then the ray only touches the surface and does not enter it => Same direction as before
        return k1
    
    #get the normal of the plane spanned by n_surf and k1
    normal_n_surf_k1 = np.cross(n_surf, k1) # cross product has magnitude of sin(angle) as n_surf and k1 are unit vectors
    
    #from the cross product, get the sine of theta1
    sin_theta1 = np.linalg.norm(normal_n_surf_k1) #np.linalg.norm() is magnitude of vector
    
    #check if theta1 = 0 (if k1 is ray normal to surface)
    if sin_theta1 == 0:
        return k1 #k2 ray has same direction as k1 ray (No refraction)
    
    #check if total internal reflection (TIR) occurs
    if sin_theta1 > n2/n1:
        return np.array([None, None, None]) #if the ray experiences TIR, return array of None for k2
    
    #normalise normal_n_surf_k1
    normal_n_surf_k1 = normalise(normal_n_surf_k1) #We could also simply divide by sin_theta1
    
    #get unit vector k2_part that is perpendicular to n_surf and lies in plane spanned by k1 and n_surf)
    k2_part = np.cross(normal_n_surf_k1, n_surf) #Has magnitude 1 already since both vectors are unit vectors and the angle between them is pi/2
    
    #Finally apply Snell's Law
    sin_theta2 = (n1/n2) * sin_theta1
    #get the tangent of theta 2
    tan_theta2 = np.tan(np.arcsin(sin_theta2))
    
    #Get k2 from n_surf, tan_theta2, and k2_part
    k2 = n_surf + tan_theta2 * k2_part #tan_theta2 * k2_part is scalar multiplication of a vector
    k2 = normalise(k2) #normalise k2
    return k2 #return post-refraction direction
    
    
    