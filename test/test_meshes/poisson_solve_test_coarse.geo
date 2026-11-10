// Gmsh project created on Sun Sep 20 13:05:45 2026
SetFactory("OpenCASCADE");

// Set L, and calculate the number of nodes on the side by dividing by the element side length
L = 1;
h = 0.25;
num_of_points = Floor(L/h) + 1;

//+
Rectangle(1) = {0, -0, 0, L, L, 0};
//+
Transfinite Curve {1, 3} = num_of_points Using Progression 1;
//+
Transfinite Curve {4, 2} = num_of_points Using Progression 1;
//+
Transfinite Surface {1} Left;
//+
Physical Surface("main", 5) = {1};
//+
Physical Curve("left", 6) = {4};
//+
Physical Curve("top", 7) = {3};
//+
Physical Curve("right", 8) = {2};
//+
Physical Curve("bottom", 9) = {1};
//+
//Physical Point("bottom", 10) = {1, 2};
//+
Physical Point("left", 11) = {1, 4};
//+
Physical Point("right", 12) = {2, 3};

// Mesh Options
Mesh 2;
Save "poisson_solve_test_coarse.msh";


