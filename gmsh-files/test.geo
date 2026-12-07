// Gmsh project created on Thu Dec 03 20:09:43 2026
//+
Point(1) = {0, 0, 0, 1.0};
//+
Point(2) = {1, 0, 0, 1.0};
//+
Point(3) = {1, 1, 0, 1.0};
//+
Point(4) = {0, 1, 0, 1.0};
//+
Point(5) = {-1, 0, 0, 1.0};
//+
Point(6) = {0, -1, 0, 1.0};
//+
Circle(1) = {2, 1, 4};
//+
Circle(2) = {4, 1, 5};
//+
Circle(3) = {5, 1, 6};
//+
Circle(4) = {6, 1, 2};
//+
Curve Loop(1) = {2, 3, 4, 1};
//+
Plane Surface(1) = {1};
