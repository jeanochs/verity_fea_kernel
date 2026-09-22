# Script that generates the meshes from the .geo files
# Gmsh should be on the PATH for this to work properly

# Generate the 1D meshes
gmsh -2 -format msh4 -order 1 -o beam_1D_order_1.msh beam_1D.geo
gmsh -2 -format msh4 -order 2 -o beam_1D_order_2.msh beam_1D.geo
gmsh -2 -format msh4 -order 3 -o beam_1D_order_3.msh beam_1D.geo

# Generate the 2D meshes
gmsh -format msh4 surface_2D.geo - # This one has the mesh instructions baked in, so it just needs to run without opening the window
gmsh -2 -format msh4 -order 1 -o plate_2D_order_1.msh plate_2D.geo
gmsh -2 -format msh4 -order 2 -o plate_2D_order_2.msh plate_2D.geo
gmsh -2 -format msh4 -order 3 -o plate_2D_order_3.msh plate_2D.geo

# Generate the solver test meshes
gmsh -format msh4 poisson_solve_test_coarse.geo - # This one has the mesh instructions baked in, so it just needs to run without opening the window
gmsh -format msh4 poisson_solve_test_fine.geo - # This one has the mesh instructions baked in, so it just needs to run without opening the window
