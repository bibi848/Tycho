// All measurements in mm

DefineConstant[ i_t = {0.7, Name "inner wall thickness"}, 
                h_c = {1.0, Name "channel height"}, 
                w_c = {2.0, Name "channel width"}, 
                w_r = {1.0, Name "rib width"}, 
                o_t = {2.0, Name "outer wall thickness"}, 
                r_c = {0.1, Name "channel radii"}, 
                lc  = {0.05, Name "mesh size"} 
                ];

// Points
Point(1) = {0, 0, 0, lc};
Point(2) = {0, i_t, 0, lc};

Point(3) = {(w_c/2)-r_c, i_t,     0, lc};
Point(4) = {(w_c/2)-r_c, i_t+r_c, 0, lc};
Point(5) = {(w_c/2),     i_t+r_c, 0, lc};

Point(6) = {(w_c/2),     i_t+h_c-r_c, 0, lc};
Point(7) = {(w_c/2)-r_c, i_t+h_c-r_c, 0, lc};
Point(8) = {(w_c/2)-r_c, i_t+h_c,     0, lc};

Point(9)  = {0, i_t+h_c, 0, lc};
Point(10) = {0, i_t+h_c+o_t, 0, lc};
Point(11) = {(w_c/2)+w_r, i_t+h_c+o_t, 0, lc};
Point(12) = {(w_c/2)+w_r, 0, 0, lc};

// Lines
Line(1)   = {1, 2};
Line(2)   = {2, 3};
Circle(3) = {3, 4, 5};
Line(4)   = {5, 6};
Circle(5) = {6, 7, 8};
Line(6)   = {8, 9};
Line(7)   = {9, 10};
Line(8)   = {10, 11};
Line(9)   = {11, 12};
Line(10)  = {12, 1};

Curve Loop(1) = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
Plane Surface(1) = {1};

// Physical groups
Physical Curve("Symmetry")     = {1, 7, 9};
Physical Curve("Coolant Wall") = {2, 3, 4, 5, 6};
Physical Curve("Outer")        = {8};
Physical Curve("Hot Gas")      = {10};

Physical Surface("Solid") = {1};

Mesh.MshFileVersion = 2.2;