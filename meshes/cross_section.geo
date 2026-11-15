// All measurements in mm

// Measurements are in radial and hoop directions
DefineConstant[ i_t = {0.7, Name "inner wall thickness"}, 
                h_c = {1.0, Name "channel height"}, 
                w_c = {2.0, Name "channel width"},
                w_r = {1.0, Name "rib width"}, 
                o_t = {2.0, Name "outer wall thickness"}, 
                r_c = {0.1, Name "channel radii"},
                r_i = {20.0, Name "inner radius"},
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
Plane Surface(1) = {1, 2};