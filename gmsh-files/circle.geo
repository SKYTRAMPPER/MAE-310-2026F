//---------------------------------------------------------------
// Unit disk with four-node bilinear quadrilaterals (Q1)
// Run in this directory to export the MATLAB mesh for heat2D:
//   gmsh circle.geo -2 -o circle.m
//---------------------------------------------------------------
R    = 1.0;     // disk radius
r    = 0.6 * R; // distance from the center to each inner square vertex
nArc = 12;      // elements per quarter circle and per square side
nRad = 4;       // elements from a square vertex to the circle

//---------------------------------------------------------------
// Geometry: a central square and four surrounding blocks.
// The square keeps the radial mesh lines from collapsing at the
// origin. Point 1 is the center used to construct the arcs.
//---------------------------------------------------------------
Point(1) = { 0,  0, 0};
Point(2) = { R,  0, 0};
Point(3) = { 0,  R, 0};
Point(4) = {-R,  0, 0};
Point(5) = { 0, -R, 0};

Point(6) = { r,  0, 0};
Point(7) = { 0,  r, 0};
Point(8) = {-r,  0, 0};
Point(9) = { 0, -r, 0};

// Outer arcs, counterclockwise: {start, center, end}.
Circle(1) = {2, 1, 3};
Circle(2) = {3, 1, 4};
Circle(3) = {4, 1, 5};
Circle(4) = {5, 1, 2};

// Inner square sides and radial connectors shared by adjacent blocks.
Line(5) = {6, 7};
Line(6) = {7, 8};
Line(7) = {8, 9};
Line(8) = {9, 6};

Line(9)  = {6, 2};
Line(10) = {7, 3};
Line(11) = {8, 4};
Line(12) = {9, 5};

// Trace each block counterclockwise. A minus sign reverses a curve.
Curve Loop(10) = {5,   6,  7,  8};  // central square
Curve Loop(11) = {1, -10, -5,  9};  // first quadrant
Curve Loop(12) = {2, -11, -6, 10};  // second quadrant
Curve Loop(13) = {3, -12, -7, 11};  // third quadrant
Curve Loop(14) = {4,  -9, -8, 12};  // fourth quadrant

Plane Surface(20) = {10};
Plane Surface(21) = {11};
Plane Surface(22) = {12};
Plane Surface(23) = {13};
Plane Surface(24) = {14};

//---------------------------------------------------------------
// Structured mesh: opposite sides of each block need equal counts.
// Transfinite Curve counts points, including both endpoints.
// Double nArc and nRad together for uniform refinement.
//---------------------------------------------------------------
Transfinite Curve {1:8}  = nArc + 1;
Transfinite Curve {9:12} = nRad + 1;
Transfinite Surface {20:24};
Recombine Surface {20:24};  // merge each pair of triangles into a quad
Mesh.ElementOrder = 1;      // Q1: four corner nodes, straight edges

//---------------------------------------------------------------
// Physical tags match the defaults in heat2D/read_gmsh_mesh.m.
// Only the exterior arcs carry boundary conditions.
//---------------------------------------------------------------
Physical Surface("Domain", 1)  = {20:24};
Physical Curve("Dirichlet", 2) = {1, 2};  // upper semicircle
Physical Curve("Neumann", 3)   = {3, 4};  // lower semicircle

// EOF
//+
MeshSize {7, 6, 1, 8, 9} = 0.03;
