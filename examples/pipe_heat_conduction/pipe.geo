// Gmsh project created on Sun Dec  6 00:19:06 2026
SetFactory("OpenCASCADE");

// Parameters here
inner_radius = 0.5;
outer_radius = 0.75;
thickness = outer_radius - inner_radius;

mesh_radial_thickness = 10;
mesh_circumferential_thickness = 30;

Mesh.MeshSizeMin = thickness/2;
Mesh.MeshSizeMax = thickness/2;

// Top Line
Point(1) = {0, inner_radius, 0, 1.0};
Point(2) = {0, outer_radius, 0, 1.0};
Line(1) = {1, 2};

// Bottom Line
Point(3) = {0, -inner_radius, 0, 1.0};
Point(4) = {0, -outer_radius, 0, 1.0};
Line(2) = {3, 4};

// Right-hand Line
Point(5) = {inner_radius, 0, 0, 1.0};
Point(6) = {outer_radius, 0, 0, 1.0};
Line(3) = {5, 6};

// Left-hand Line
Point(7) = {-inner_radius, 0, 0, 1.0};
Point(8) = {-outer_radius, 0, 0, 1.0};
Line(4) = {7, 8};

// Center Point
Point(9) = {0, 0, 0, 1.0};

// Draw arcs here
// Upper left arc
Circle(5) = {1, 9, 7};
Circle(6) = {2, 9, 8};

// Lower left arc
Circle(7) = {8, 9, 4};
Circle(8) = {7, 9, 3};

// Lower right arc
Circle(9) = {4, 9, 6};
Circle(10) = {3, 9, 5};

// Upper right arc
Circle(11) = {6, 9, 2};
Circle(12) = {5, 9, 1};

// Finally, assign surfaces
// Upper left quarter-circle
Curve Loop(1) = {1, 6, -4, -5};
Plane Surface(1) = {1};

// Lower left quarter-circle
Curve Loop(2) = {8, 2, -7, -4};
Plane Surface(2) = {2};

// Lower right quarter-circle
Curve Loop(3) = {10, 3, -9, -2};
Plane Surface(3) = {3};

// Upper right quarter-circle
Curve Loop(4) = {3, 11, -1, -12};
Plane Surface(4) = {4};

// Geometry complete, now add meshing instructions
// First, select the total number of nodes on the inner and outer wall
// Needed for the transfinite curve to work.
Transfinite Curve {5, 6, 7, 8, 9, 10, 11, 12} = mesh_circumferential_thickness  Using Progression 1;
Transfinite Surface {1, 2, 3, 4};

// Wall mesh thickness
Transfinite Curve {4, 1, 3, 2} = mesh_radial_thickness Using Progression 1;

// Region assignment
Physical Point("inner_wall", 16) = {1, 7, 3, 5};
Physical Point("outer_wall", 17) = {2, 6, 8, 4};
Physical Curve("inner_wall", 13) = {5, 8, 10, 12};
Physical Curve("outer_wall", 14) = {6, 9, 7, 11};
Physical Surface("main", 15) = {1, 2, 3, 4};

// Perform mesh, recombine to get quads
Mesh 2;
RecombineMesh;

