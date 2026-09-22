// Gmsh project created on Sun Sep 20 13:05:45 2026
SetFactory("OpenCASCADE");

// Set L, and calculate the number of nodes on the side by dividing by the element side length
L = 2;
h = 0.0625;
num_of_points = Floor(L/h) + 1;

//+
Rectangle(1) = {0, -0, 0, L, L, 0};
//+
Transfinite Curve {1, 3} = num_of_points Using Progression 1;
//+
Transfinite Curve {4, 2} = num_of_points Using Progression 1;
//+
Transfinite Surface {1} Right;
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

// Mesh Options
Mesh 2;
Save "poisson_solve_test_fine.msh";
