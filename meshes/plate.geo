// meshes/plate.geo
DefineConstant[ lc = {0.1, Name "mesh size"} ];

L = 1.0;  H = 1.0;

Point(1) = {0, 0, 0, lc*30};      // {x, y, z, target element size}
Point(2) = {L, 0, 0, lc};
Point(3) = {L, H, 0, lc*30};
Point(4) = {0, H, 0, lc};

Line(1) = {1, 2};   // bottom
Line(2) = {2, 3};   // right
Line(3) = {3, 4};   // top
Line(4) = {4, 1};   // left

Curve Loop(1) = {1, 2, 3, 4};  // must go round in order
Plane Surface(1) = {1};

// Physical groups
Physical Curve("Bottom") = {1};
Physical Curve("Right")  = {2};
Physical Curve("Top")    = {3};
Physical Curve("Left")   = {4};
Physical Surface("Wall") = {1};

Mesh.MshFileVersion = 2.2;