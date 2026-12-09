//---------------------------------------------------------------
// Example: simple square geometry for Gmsh
//---------------------------------------------------------------
L  = 1.0;          // side length of the square domain
ms = 0.1;         // characteristic mesh size

//---------------------------------------------------------------
// Geometrical entities
//---------------------------------------------------------------
Point(1) = {0, 0, 0};
Point(2) = {L, 0, 0};
Point(3) = {L, L, 0};
Point(4) = {0, L, 0};

Line(1) = {1, 2};   // bottom
Line(2) = {2, 3};   // right
Line(3) = {3, 4};   // top
Line(4) = {4, 1};   // left

Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

//---------------------------------------------------------------
// Physical groups
//---------------------------------------------------------------
Physical Surface("Domain")     = {1};
Physical Curve("Dirichlet")   = {4};      // left   (x = 0)
Physical Curve("Neumann")     = {1, 2};   // bottom + right
Physical Curve("Robin")       = {3};      // top    (y = L)

//---------------------------------------------------------------
// Mesh options
//---------------------------------------------------------------
Mesh.ElementOrder = 1;
Mesh.Algorithm = 8;
Mesh.CharacteristicLengthMax = ms;
Mesh.CharacteristicLengthMin = ms;
Mesh.Optimize = 1;
Recombine Surface{1};          // recombine triangles into quadrangles
Mesh.RecombinationAlgorithm = 2;       // full-quad recombination

// EOF
