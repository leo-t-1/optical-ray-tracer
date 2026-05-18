README file for project „An Optical Ray Tracer."

All files were written by Leo Thom.

Following files are part of the project: ray_class.py, bundle_class.py, optical_element_class.py, extra_functions.py, testing.py, task9_to_13.py, task15.py, task16_optimisation.py

ray_class.py: This module provides a class that represents a light ray. It stores the positions and directions of the ray at the different points in the optical system. The class also has a method to plot the traced ray (projected onto the zx-plane).

bundle_class.py: This module uses composition to create a uniform collimated beam of light rays. It has methods to plot the path of the beam (zx-plane) as well as the spot diagrams (light ray distributions in xy-plane) at the input and output plane. Furthermore, the class has a method to estimate the geometrical spot size of the output spot diagram.

optical_element_class.py: This module represents the optical elements in the system that can propagate single light rays or bundles. There are various subclasses: OpticalElement > SphericalRefraction (single spherical surface) > PlanarRefraction (spherical surface with curvature 0) > OutputPlane (plane element that terminates all rays that reach it)

extra_functions.py: This file contains additional functions needed for the simulation. A function to normalise a given vector and a function to apply Snell's Law in 3D, which is necessary for the ray propagation method of the OpticalElement class.

testing.py: This file contains all the tests of the defined classes and functions. All tests were successful.

task9_to_13.py: This file contains the implementation of tasks 9, 10, 11, 12, and 13. They all use setup I: A single spherical surface.

task15.py: This file contains the implementation of task 15. Setup II and setup III were analysed. Setup II: A plano-convex lens with the planar side facing the input. Setup III: The same plano-convex lens but with the curved side facing the input.

task16_optimisation.py: This file optimises setup IV: A single lens with two spherical surfaces. It contains a function that gives the geometrical spot size in the output plane given the curvatures of the two surfaces.
