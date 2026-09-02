// Gmsh project created on Wed Aug 19 08:45:21 2026
SetFactory("OpenCASCADE");
//+
Point(1) = {0, -0, 0, 1.0};
//+
Point(2) = {0, 0.5, 0, 1.0};
//+
Point(3) = {-0.5, .5, 0, 1.0};
//+
Point(4) = {3.5, 0, 0, 1.0};
//+
Point(5) = {3.5, .5, 0, 1.0};
//+
Point(6) = {4, .5, 0, 1.0};
//+
Point(7) = {4, 3.5, 0, 1.0};
//+
Point(8) = {6, 0.5, 0, 1.0};
//+
Recursive Delete {
  Point{8}; 
}
//+
Point(8) = {6.5, 3.5, 0, 1.0};
//+
Point(9) = {6.5, 4.5, 0, 1.0};
//+
Point(10) = {4.5, 4.5, 0, 1.0};
//+
Point(11) = {4.5, 9.5, 0, 1.0};
//+
Point(12) = {-3.5, 9.5, 0, 1.0};
//+
Line(1) = {1, 4};
//+
Line(2) = {6, 7};
//+
Line(3) = {7, 8};
//+
Line(4) = {9, 10};
//+
Line(5) = {10, 11};
//+
Line(6) = {11, 12};
//+
Circle(8) = {1, 2, 3};
//+
Circle(9) = {4, 5, 6};
//+
Point(13) = {6.5, 4, 0, 1.0};
//+
Circle(10) = {9, 13, 8};
//+
Point(14) = {-0.5, 3, 0, 1.0};
//+
Point(15) = {-3.5, 6, 0, 1.0};
//+
Point(16) = {-.5, 6, 0, 1.0};
//+
Line(11) = {3, 14};
//+
Line(12) = {15, 12};
//+
Circle(13) = {14, 16, 15};
//+
Curve Loop(1) = {12, -6, -5, -4, 10, -3, -2, -9, -1, 8, 11, 13};
//+
Line(14) = {14, 7};
//+
Line(15) = {7, 10};
//+
Curve Loop(2) = {13, 12, -6, -5, -15, -14};
//+
Surface(1) = {2};
//+
Curve Loop(4) = {14, -2, -9, -1, 8, 11};
//+
Surface(2) = {4};
//+
Curve Loop(6) = {15, -4, 10, -3};
//+
Surface(3) = {6};
//+
Physical Curve("left", 16) = {12, 13, 11, 8};
//+
Physical Curve("upper", 17) = {6};
//+
Physical Curve("lower", 18) = {1};
//+
Physical Curve("right_wo_curve", 19) = {9, 2, 3, 5, 4};
//+
Physical Curve("right_curve", 20) = {10};
//+
Physical Surface("upper_main", 21) = {1};
//+
Physical Surface("lower_main", 22) = {2};
//+
Physical Surface("curved_main", 23) = {3};

//+
Physical Point("bottom", 24) = {1, 4};
//+
Physical Point("left", 25) = {3, 14, 15, 12};
//+
Physical Point("right_wo_curve", 26) = {6, 7, 8, 9, 11};
//+
Physical Point("right_wo_curve", 26) += {10};

// Mesh options
Mesh 2;
RecombineMesh;

Save "surface_2D_order_1.msh";

