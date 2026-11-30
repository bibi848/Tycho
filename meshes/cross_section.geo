// All measurements in mm

// Measurements are in radial and hoop directions
DefineConstant[ i_t = {1.0, Name "inner wall thickness"},
                o_t = {2.0, Name "outer wall thickness"},
                r_i = {10.0, Name "inner radius"},
                h_c = {1.0, Name "channel height"},
                r_c = {0.1, Name "channel inner radii"},
                lc  = {0.05, Name "mesh size"} 
                ];

// Calculated parameters
r_o = r_i + i_t + h_c + o_t; // outer radius

// Main nozzle torus
// Outer Ring
Point(1) = {0, 0, 0, lc};
Point(2) = {0, r_o, 0, lc};
Point(3) = {r_o, 0, 0, lc};
Point(4) = {0, -r_o, 0, lc};
Point(5) = {-r_o, 0, 0, lc};

Circle(1) = {2, 1, 3};
Circle(2) = {3, 1, 4};
Circle(3) = {4, 1, 5};
Circle(4) = {5, 1, 2};

Curve Loop(1) = {1, 2, 3, 4};

// Inner Ring
Point(6) = {0, r_i, 0, lc};
Point(7) = {r_i, 0, 0, lc};
Point(8) = {0, -r_i, 0, lc};
Point(9) = {-r_i, 0, 0, lc};

Circle(5) = {6, 1, 7};
Circle(6) = {7, 1, 8};
Circle(7) = {8, 1, 9};
Circle(8) = {9, 1, 6};

Curve Loop(2) = {5, 6, 7, 8};

// Single cooling channel
Point(10) = {r_i+i_t, 0, 0, lc};
Point(11) = {0, r_i+i_t, 0, lc};
Point(12) = {0, r_i+i_t+h_c, 0, lc};
Point(13) = {r_i+i_t+h_c, 0, 0, lc};

Circle(9)  = {10, 1, 11};
Line(10)   = {11, 12};
Circle(11) = {12, 1, 13};
Line(12)   = {13, 10};

Curve Loop(3) = {9, 10, 11, 12};

Plane Surface(1) = {1, 2, 3};





