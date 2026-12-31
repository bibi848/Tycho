// Parametric cross-section of a regen nozzle, cut perpendicular to the nozzle axis.
// mm, radians

// r_i:                   inner surface
// r_i + i_t:             channel floor   (R1)
// r_i + i_t + h_c:       channel ceiling (R2)
// r_i + i_t + h_c + o_t: outer surface   (r_o)

// N helical channels are spaced evenly around the ring.
// Each channel has curved floor and ceiling, radial side walls, and corners rounded with radius r_c.

DefineConstant[
  N   = {54,    Min 1, Max 500, Step 1, Name "Number of channels"},
  w_r = {1.0,   Min 0,                  Name "Rib width (normal to the channel)"},
  phi = {40,    Min 0, Max 89,          Name "Helix angle to the generatrix (deg)"},
  h_c = {1.5,   Min 0,                  Name "Channel height (radial)"},
  r_c = {0.1,  Min 0,                  Name "Channel corner radius"},
  th0 = {1.0,                           Name "Angle of first channel (rad)"},
  r_i = {20.78, Min 0,                  Name "Inner radius"},
  i_t = {0.8,   Min 0,                  Name "Inner wall thickness"},
  o_t = {2.0,   Min 0,                  Name "Outer wall thickness"},
  lc  = {0.05,  Min 0,                  Name "Mesh size"},
  lc_c = {0.02, Min 0,                  Name "Mesh size at the channel corners"}
];

// Parameters
r_o = r_i + i_t + h_c + o_t; // outer radius
R1  = r_i + i_t;             // channel floor radius
R2  = R1 + h_c;              // channel ceiling radius
dth = 2*Pi/N;                // angular pitch between channels

// Channel width at the floor, true width, normal to the channel:
// w = (2 Pi R1 / N) cos(phi) - w_r
// A helical channel cut perpendicular to the axis looks 1/cos(phi) wider, so in this section
// w / cos(phi) = 2 Pi R1 / N - w_r / cos(phi)
alpha = 0.5*(dth - w_r/(Cos(phi*Pi/180)*R1)); // half the angle a channel spans

If (alpha <= 0)
  Error("Ribs do not fit: N*w_r/cos(phi) is larger than the floor circumference");
EndIf

// Corner fillets
// floor corners:   centre at radius rho1 = R1 + r_c, rotated beta1 = asin(r_c/rho1) into the channel
// ceiling corners: centre at radius rho2 = R2 - r_c, rotated beta2 = asin(r_c/rho2) into the channel
// The fillet touches the side wall at radius d = sqrt(rho^2 - r_c^2)
rho1  = R1 + r_c;  beta1 = Asin(r_c/rho1);  d1 = Sqrt(rho1^2 - r_c^2);
rho2  = R2 - r_c;  beta2 = Asin(r_c/rho2);  d2 = Sqrt(rho2^2 - r_c^2);

If (beta1 >= alpha || beta2 >= alpha || 2*r_c >= h_c)
  Error("Corner radius r_c is too large for the channel");
EndIf

// Outer and inner rings
o = newp; Point(o) = {0, 0, 0, lc}; // Centre

ringR[] = {r_o, r_i};
For k In {0:1}
  R = ringR[k];
  For q In {0:3}
    pq[q] = newp; Point(pq[q]) = {R*Cos(q*Pi/2), R*Sin(q*Pi/2), 0, lc};
  EndFor

  For q In {0:3}
    cq[q] = newc; Circle(cq[q]) = {pq[q], o, pq[(q+1)%4]};
  EndFor

  ringLoop[k] = newcl; Curve Loop(ringLoop[k]) = {cq[0], cq[1], cq[2], cq[3]};
  ringCurves~{k}[] = {cq[0], cq[1], cq[2], cq[3]};
EndFor

// Cooling channels
channelLoops[]  = {};
channelCurves[] = {};

For i In {0:N-1}
  th = th0 + i*dth;   // channel centre line angle
  a  = th - alpha;    // right side wall angle
  b  = th + alpha;    // left side wall angle

  // Points listed anticlockwise around the channel starting on the floor.
  // Floor and ceiling are split at the centre line so no arc reaches Pi.
  p1  = newp; Point(p1)  = {R1*Cos(a+beta1),   R1*Sin(a+beta1),   0, lc_c}; // floor, right fillet end
  p2  = newp; Point(p2)  = {R1*Cos(th),        R1*Sin(th),        0, lc}; // floor, middle
  p3  = newp; Point(p3)  = {R1*Cos(b-beta1),   R1*Sin(b-beta1),   0, lc_c}; // floor, left fillet end
  p4  = newp; Point(p4)  = {d1*Cos(b),         d1*Sin(b),         0, lc_c}; // left wall, bottom
  p5  = newp; Point(p5)  = {d2*Cos(b),         d2*Sin(b),         0, lc_c}; // left wall, top
  p6  = newp; Point(p6)  = {R2*Cos(b-beta2),   R2*Sin(b-beta2),   0, lc_c}; // ceiling, left fillet end
  p7  = newp; Point(p7)  = {R2*Cos(th),        R2*Sin(th),        0, lc}; // ceiling, middle
  p8  = newp; Point(p8)  = {R2*Cos(a+beta2),   R2*Sin(a+beta2),   0, lc_c}; // ceiling, right fillet end
  p9  = newp; Point(p9)  = {d2*Cos(a),         d2*Sin(a),         0, lc_c}; // right wall, top
  p10 = newp; Point(p10) = {d1*Cos(a),         d1*Sin(a),         0, lc_c}; // right wall, bottom

  // Fillet centres
  f1 = newp; Point(f1) = {rho1*Cos(b-beta1), rho1*Sin(b-beta1), 0, lc_c}; // floor-left
  f2 = newp; Point(f2) = {rho2*Cos(b-beta2), rho2*Sin(b-beta2), 0, lc_c}; // ceiling-left
  f3 = newp; Point(f3) = {rho2*Cos(a+beta2), rho2*Sin(a+beta2), 0, lc_c}; // ceiling-right
  f4 = newp; Point(f4) = {rho1*Cos(a+beta1), rho1*Sin(a+beta1), 0, lc_c}; // floor-right

  c1  = newc; Circle(c1)  = {p1, o, p2};    // floor
  c2  = newc; Circle(c2)  = {p2, o, p3};    // floor
  c3  = newc; Circle(c3)  = {p3, f1, p4};   // fillet
  c4  = newc; Line(c4)    = {p4, p5};       // left side wall
  c5  = newc; Circle(c5)  = {p5, f2, p6};   // fillet
  c6  = newc; Circle(c6)  = {p6, o, p7};    // ceiling
  c7  = newc; Circle(c7)  = {p7, o, p8};    // ceiling
  c8  = newc; Circle(c8)  = {p8, f3, p9};   // fillet
  c9  = newc; Line(c9)    = {p9, p10};      // right side wall
  c10 = newc; Circle(c10) = {p10, f4, p1};  // fillet

  cl = newcl; Curve Loop(cl) = {c1, c2, c3, c4, c5, c6, c7, c8, c9, c10};
  channelLoops[]  += {cl};
  channelCurves[] += {c1, c2, c3, c4, c5, c6, c7, c8, c9, c10};
EndFor

// Surface
s = news; Plane Surface(s) = {ringLoop[0], ringLoop[1], channelLoops[]};

// Groups, named as in channel.geo so both meshes share the same boundary conditions
Physical Curve("Outer")        = {ringCurves~{0}[]};
Physical Curve("Hot Gas")      = {ringCurves~{1}[]};
Physical Curve("Coolant Wall") = {channelCurves[]};
Physical Surface("Solid")      = {s};

Mesh.MshFileVersion = 2.2;
