// Gmsh project created on Wed Aug 19 08:17:10 2026
SetFactory("OpenCASCADE");
//+
Point(1) = {-0, -0, 0, 1.0};
//+
Point(2) = {3, -0, 0, 1.0};
//+
Line(1) = {1, 2};
//+
Physical Curve("main", 2) = {1};
//+
Physical Point("begin", 3) = {1};
//+
Physical Point("end", 4) = {2};
