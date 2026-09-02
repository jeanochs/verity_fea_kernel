// Gmsh project created on Wed Aug 19 09:34:58 2026
SetFactory("OpenCASCADE");
//+
Rectangle(1) = {0, 0, 0, 3, 3, 0};
//+
Physical Surface("main", 5) = {1};
//+
Physical Curve("left", 6) = {4};
//+
Physical Curve("upper", 7) = {3};
//+
Physical Curve("right", 8) = {2};
//+
Physical Curve("lower", 9) = {1};
//+
Physical Point("left", 5) = {1, 4};
//+
Physical Point("right", 10) = {2, 3};
//+
Physical Surface(" main", 5) -= {1};
//+
Physical Surface("right", 11) = {1};
//+
Physical Surface(" right", 11) -= {1};
//+
Physical Surface("main", 12) = {1};
