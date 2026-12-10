// ============================================================================
// RPC 10x10 cm, 3+3 orthogonal strips -- geometry mirrored from RPCGeom.hh
// Units: cm.  Same coordinate system as neBEM model:
//   y = stack normal, gas-gap centre at y = 0;  x,z in-plane, centred at 0.
//   TOP strips run along z (spaced along x); BOTTOM strips run along x (spaced along z).
//
//   mode = 0 : DRIFT mesh     (graphite = conductors 0 V / +HV; no pickup, no honeycomb)
//   mode = 1 : WEIGHTING mesh (graphite = eps 1 dielectric; pickup planes included)
// Run:  gmsh -3 rpc.geo -setnumber mode 1 -format msh2 -o weight.msh
// ============================================================================
SetFactory("OpenCASCADE");
DefineConstant[ mode = 0, wGraphite = 1, wHoneycomb = 1,   // wGraphite/wHoneycomb = weightingIncludeGraphite / weightingIncludeHoneycomb
                nStrips = 3, stripWidth = 2.8, stripGap = 0.2,   // strip layout per plane [cm] (<= 11 strips; pattern must fit the 9 cm mylar span)
                useCentral = 1,                            // = useCentralSpacer (gas layer only)
                hCentral = 0.05,                           // mesh size around the central spacer [cm]
                hEdge = 0.0,                               // >0: refine along the long edges of the strips (weighting mode) [cm]
                hEnd = 0.0,                                // >0: refine around the strip ENDS (weighting mode) [cm]
                pad = 8.0,                                 // air padding around the stack [cm]
                hGas = 0.10, hGlass = 0.15, hPick = 0.25, hFar = 2.0 ];  // mesh sizes [cm]

// ---- mirrored constants (RPCGeom.hh) ----
detX = 10.0; detZ = 10.0;
stripPitch = stripWidth + stripGap;
If (nStrips < 1 || nStrips > 11) Printf("ERROR: nStrips must be 1..11"); Exit; EndIf
If (nStrips*stripWidth + (nStrips-1)*stripGap > 9.0 + 1e-9) Printf("ERROR: the strip pattern is wider than the 9 cm mylar span"); Exit; EndIf
dCopper = 0.005; dMylar = 0.010; dGraphite = 0.002; dGlass = 0.300; dGas = 0.200; dHoneycomb = 0.500;
sideSpacerWidth = 0.5;
buttonWidth = 1.1;  bHalf = 0.5*buttonWidth;      // central spacer, 11 mm square, full gas height
gasSpanX = detX - 2*sideSpacerWidth;  gasSpanZ = detZ - 2*sideSpacerWidth;   // 9 cm
graphiteSpanX = gasSpanX; graphiteSpanZ = gasSpanZ;
mylarSpanX = graphiteSpanX; mylarSpanZ = graphiteSpanZ;
stripLength = mylarSpanZ;

dGra = dGraphite;
If (mode == 1 && wGraphite == 0) dGra = 0; EndIf
useHoney = 1;
If (mode == 1 && wHoneycomb == 0) useHoney = 0; EndIf

// ---- y layers (relative to gas-gap centre = 0) ----
yG0 = -0.5*dGas;            yG1 = 0.5*dGas;
yGlsB1 = yG0;               yGlsB0 = yGlsB1 - dGlass;
yGraB1 = yGlsB0;            yGraB0 = yGraB1 - dGra;
yMylB1 = yGraB0;            yMylB0 = yMylB1 - dMylar;
yCuB1  = yMylB0;            yCuB0  = yCuB1  - dCopper;
yHcB1  = yCuB0;             yHcB0  = yHcB1  - dHoneycomb;
yGlsT0 = yG1;               yGlsT1 = yGlsT0 + dGlass;
yGraT0 = yGlsT1;            yGraT1 = yGraT0 + dGra;
yMylT0 = yGraT1;            yMylT1 = yMylT0 + dMylar;
yCuT0  = yMylT1;            yCuT1  = yCuT0  + dCopper;
yHcT0  = yCuT1;             yHcT1  = yHcT0  + dHoneycomb;

// ---- air box ----
If (mode == 1)
  yLo = yHcB0 - pad;  yHi = yHcT1 + pad;
Else
  yLo = yGraB0 - pad; yHi = yGraT1 + pad;
EndIf
XA = 0.5*detX + pad;  ZA = 0.5*detZ + pad;
Box(1) = {-XA, yLo, -ZA, 2*XA, yHi - yLo, 2*ZA};
nv = 2;
solid[] = {};

// MakeBox: uses bx0..bz1, result id in vlast
Function MakeBox
  Box(nv) = {bx0, by0, bz0, bx1-bx0, by1-by0, bz1-bz0};
  vlast = nv; nv += 1;
  solid[] += {vlast};
Return

hx = 0.5*detX; hz = 0.5*detZ; gx = 0.5*gasSpanX; gz = 0.5*gasSpanZ; w = sideSpacerWidth;

// ---- glass (full footprint) ----
bx0=-hx; bx1=hx; bz0=-hz; bz1=hz;
by0=yGlsB0; by1=yGlsB1; Call MakeBox;
glsV[] = {vlast};
by0=yGlsT0; by1=yGlsT1; Call MakeBox;
glsV[] += {vlast};

// ---- gas + side spacers (4 spacer boxes like the neBEM tiling) ----
by0=yG0; by1=yG1;
bx0=-gx; bx1=gx; bz0=-gz; bz1=gz; Call MakeBox;
gasV[] = {vlast};
bx0=-hx; bx1=-gx; bz0=-hz; bz1=hz; Call MakeBox;
spV[] = {vlast};   // left
bx0= gx; bx1= hx; bz0=-hz; bz1=hz; Call MakeBox;
spV[] += {vlast};  // right
bx0=-gx; bx1= gx; bz0=-hz; bz1=-gz; Call MakeBox;
spV[] += {vlast}; // front
bx0=-gx; bx1= gx; bz0= gz; bz1= hz; Call MakeBox;
spV[] += {vlast}; // back

cenV[] = {};
If (useCentral)
  bx0=-bHalf; bx1=bHalf; bz0=-bHalf; bz1=bHalf; by0=yG0; by1=yG1;
  Call MakeBox;
  cenV[] = {vlast};
EndIf

// ---- graphite 9x9 ----
condV[] = {}; graDV[] = {};
If (dGra > 0)
  bx0=-0.5*graphiteSpanX; bx1=0.5*graphiteSpanX; bz0=-0.5*graphiteSpanZ; bz1=0.5*graphiteSpanZ;
  by0=yGraB0; by1=yGraB1; Call MakeBox;
graB = vlast;
  by0=yGraT0; by1=yGraT1; Call MakeBox;
graT = vlast;
  If (mode == 0)
    condV[] += {graB, graT};
  Else
    graDV[] += {graB, graT};
  EndIf
EndIf

// ---- pickup planes (weighting mode only) ----
mylV[] = {}; hcV[] = {}; stripTop[] = {}; stripBot[] = {};
If (mode == 1)
  bx0=-0.5*mylarSpanX; bx1=0.5*mylarSpanX; bz0=-0.5*mylarSpanZ; bz1=0.5*mylarSpanZ;
  by0=yMylB0; by1=yMylB1; Call MakeBox;
mylV[] += {vlast};
  by0=yMylT0; by1=yMylT1; Call MakeBox;
mylV[] += {vlast};
  For i In {0:nStrips-1}
    c = (i - (nStrips-1)/2)*stripPitch;
    // top strip i: along z, at x = c
    bx0=c-0.5*stripWidth; bx1=c+0.5*stripWidth; bz0=-0.5*stripLength; bz1=0.5*stripLength;
    by0=yCuT0; by1=yCuT1; Call MakeBox;
stripTop[] += {vlast}; condV[] += {vlast};
    // bottom strip i: along x, at z = c
    bx0=-0.5*stripLength; bx1=0.5*stripLength; bz0=c-0.5*stripWidth; bz1=c+0.5*stripWidth;
    by0=yCuB0; by1=yCuB1; Call MakeBox;
stripBot[] += {vlast}; condV[] += {vlast};
  EndFor
  If (useHoney)
    bx0=-hx; bx1=hx; bz0=-hz; bz1=hz;
    by0=yHcB0; by1=yHcB1; Call MakeBox;
hcV[] += {vlast};
    by0=yHcT0; by1=yHcT1; Call MakeBox;
hcV[] += {vlast};
  EndIf
EndIf

// ---- make everything conformal ----
BooleanFragments{ Volume{1}; Delete; }{ Volume{solid[]}; Delete; }

// ---- physical volumes (body id = material index) ----
e = 1e-5;
q1[] = Volume In BoundingBox{-hx-e, yGlsB0-e, -hz-e,  hx+e, yGlsB1+e, hz+e};
q2[] = Volume In BoundingBox{-hx-e, yGlsT0-e, -hz-e,  hx+e, yGlsT1+e, hz+e};
gl[] = {q1[], q2[]};
sp[] = Volume In BoundingBox{-hx-e, yG0-e, -hz-e, hx+e, yG1+e, hz+e};  // gas + spacers
ga[] = Volume In BoundingBox{-gx-e, yG0-e, -gz-e, gx+e, yG1+e, gz+e};
sp[] -= ga[];
cs[] = {};
If (useCentral)
  cs[] = Volume In BoundingBox{-bHalf-e, yG0-e, -bHalf-e, bHalf+e, yG1+e, bHalf+e};
  ga[] -= cs[];      // gas = 9x9 footprint minus the central square
  sp[] += cs[];      // central spacer is spacer material (body 3)
EndIf
my[] = {}; hc[] = {}; gd[] = {};
If (mode == 1)
  my[] = Volume In BoundingBox{-hx-e, yMylB0-e, -hz-e, hx+e, yMylB1+e, hz+e};
  my2[] = Volume In BoundingBox{-hx-e, yMylT0-e, -hz-e, hx+e, yMylT1+e, hz+e};
  my[] += my2[];
  If (useHoney)
    hc[] = Volume In BoundingBox{-hx-e, yHcB0-e, -hz-e, hx+e, yHcB1+e, hz+e};
    hc2[] = Volume In BoundingBox{-hx-e, yHcT0-e, -hz-e, hx+e, yHcT1+e, hz+e};
    hc[] += hc2[];
  EndIf
  If (dGra > 0)
    gd[] = Volume In BoundingBox{-hx-e, yGraB0-e, -hz-e, hx+e, yGraB1+e, hz+e};
    gd2[] = Volume In BoundingBox{-hx-e, yGraT0-e, -hz-e, hx+e, yGraT1+e, hz+e};
    gd[] += gd2[];
  EndIf
EndIf

// ---- physical surfaces (conductors) ----
If (mode == 0)
  gb[] = Surface In BoundingBox{-0.5*graphiteSpanX-e, yGraB0-e, -0.5*graphiteSpanZ-e, 0.5*graphiteSpanX+e, yGraB1+e, 0.5*graphiteSpanZ+e};
  gt[] = Surface In BoundingBox{-0.5*graphiteSpanX-e, yGraT0-e, -0.5*graphiteSpanZ-e, 0.5*graphiteSpanX+e, yGraT1+e, 0.5*graphiteSpanZ+e};
  Physical Surface(10) = {gb[]};     // bottom graphite, 0 V
  Physical Surface(11) = {gt[]};     // top graphite, +HV
Else
  For i In {0:nStrips-1}
    c = (i - (nStrips-1)/2)*stripPitch;
    st[] = Surface In BoundingBox{c-0.5*stripWidth-e, yCuT0-e, -0.5*stripLength-e, c+0.5*stripWidth+e, yCuT1+e, 0.5*stripLength+e};
    sb[] = Surface In BoundingBox{-0.5*stripLength-e, yCuB0-e, c-0.5*stripWidth-e, 0.5*stripLength+e, yCuB1+e, c+0.5*stripWidth+e};
    Physical Surface(21+i) = {st[]};   // TopStrip(i+1)
    Physical Surface(41+i) = {sb[]};   // BottomStrip(i+1)  (41.. so that up to 11 top strips 21..31 do not collide)
  EndFor
EndIf
o1[] = Surface In BoundingBox{-XA-e, yLo-e, -ZA-e, -XA+e, yHi+e, ZA+e};
o2[] = Surface In BoundingBox{ XA-e, yLo-e, -ZA-e,  XA+e, yHi+e, ZA+e};
o3[] = Surface In BoundingBox{-XA-e, yLo-e, -ZA-e,  XA+e, yLo+e, ZA+e};
o4[] = Surface In BoundingBox{-XA-e, yHi-e, -ZA-e,  XA+e, yHi+e, ZA+e};
o5[] = Surface In BoundingBox{-XA-e, yLo-e, -ZA-e,  XA+e, yHi+e, -ZA+e};
o6[] = Surface In BoundingBox{-XA-e, yLo-e,  ZA-e,  XA+e, yHi+e,  ZA+e};
Physical Surface(99) = {o1[], o2[], o3[], o4[], o5[], o6[]};

// ---- air = everything not otherwise classified; conductors are removed from the mesh ----
all[] = Volume{:};
air[] = all[];
air[] -= gl[]; air[] -= sp[]; air[] -= ga[]; air[] -= my[]; air[] -= hc[]; air[] -= gd[];
cv[] = {};
If (mode == 0)
  c1[] = Volume In BoundingBox{-0.5*graphiteSpanX-e, yGraB0-e, -0.5*graphiteSpanZ-e, 0.5*graphiteSpanX+e, yGraB1+e, 0.5*graphiteSpanZ+e};
  c2[] = Volume In BoundingBox{-0.5*graphiteSpanX-e, yGraT0-e, -0.5*graphiteSpanZ-e, 0.5*graphiteSpanX+e, yGraT1+e, 0.5*graphiteSpanZ+e};
  cv[] = {c1[], c2[]};
Else
  For i In {0:nStrips-1}
    c = (i - (nStrips-1)/2)*stripPitch;
    c3[] = Volume In BoundingBox{c-0.5*stripWidth-e, yCuT0-e, -0.5*stripLength-e, c+0.5*stripWidth+e, yCuT1+e, 0.5*stripLength+e};
    c4[] = Volume In BoundingBox{-0.5*stripLength-e, yCuB0-e, c-0.5*stripWidth-e, 0.5*stripLength+e, yCuB1+e, c+0.5*stripWidth+e};
    cv[] += {c3[], c4[]};
  EndFor
EndIf
air[] -= cv[];

Physical Volume(1) = {ga[]};   // gas
Physical Volume(2) = {gl[]};   // glass
Physical Volume(3) = {sp[]};   // side spacers
If (mode == 1)
  Physical Volume(4) = {my[]};   // mylar
  If (useHoney)
    Physical Volume(5) = {hc[]}; // honeycomb
  EndIf
  If (dGra > 0)
    Physical Volume(6) = {gd[]}; // graphite as eps=1 dielectric
  EndIf
EndIf
Physical Volume(7) = {air[]};  // free space

Delete { Volume{cv[]}; }       // conductors are boundaries, not meshed regions

// ---- mesh size ----
Field[1] = Box; Field[1].VIn = hGas;   Field[1].VOut = hFar; Field[1].Thickness = 0.4;
Field[1].XMin=-hx-0.05; Field[1].XMax=hx+0.05; Field[1].ZMin=-hz-0.05; Field[1].ZMax=hz+0.05;
Field[1].YMin=yG0-0.02; Field[1].YMax=yG1+0.02;
Field[2] = Box; Field[2].VIn = hGlass; Field[2].VOut = hFar; Field[2].Thickness = 0.6;
Field[2].XMin=-hx-0.05; Field[2].XMax=hx+0.05; Field[2].ZMin=-hz-0.05; Field[2].ZMax=hz+0.05;
Field[2].YMin=yGlsB0-0.05; Field[2].YMax=yGlsT1+0.05;
Field[5] = Box; Field[5].VIn = hCentral; Field[5].VOut = hFar; Field[5].Thickness = 0.5;
Field[5].XMin=-bHalf-0.1; Field[5].XMax=bHalf+0.1; Field[5].ZMin=-bHalf-0.1; Field[5].ZMax=bHalf+0.1;
Field[5].YMin=yG0-0.02; Field[5].YMax=yG1+0.02;
fl[] = {1, 2, 5};
If (mode == 1)
  Field[3] = Box; Field[3].VIn = hPick; Field[3].VOut = hFar; Field[3].Thickness = 1.0;
  Field[3].XMin=-hx-0.05; Field[3].XMax=hx+0.05; Field[3].ZMin=-hz-0.05; Field[3].ZMax=hz+0.05;
  Field[3].YMin=yHcB0-0.05; Field[3].YMax=yHcT1+0.05;
  fl[] += {3};
  // optional refinement along the long edges of every strip (hEdge > 0): bands of +-0.3 cm
  // around each edge, from mid-gap up to (down to) the strip plane
  If (hEdge > 0)
    nf = 10;
    For i In {0:nStrips-1}
      c = (i - (nStrips-1)/2)*stripPitch;
      For sg In {-1:1:2}
        xe = c + sg*0.5*stripWidth;
        Field[nf] = Box; Field[nf].VIn = hEdge; Field[nf].VOut = hFar; Field[nf].Thickness = 0.4;   // top strip edge: line along z at x = xe
        Field[nf].XMin=xe-0.3; Field[nf].XMax=xe+0.3; Field[nf].ZMin=-0.5*stripLength-0.3; Field[nf].ZMax=0.5*stripLength+0.3;
        Field[nf].YMin=-0.05; Field[nf].YMax=yCuT1+0.02;
        fl[] += {nf}; nf += 1;
        Field[nf] = Box; Field[nf].VIn = hEdge; Field[nf].VOut = hFar; Field[nf].Thickness = 0.4;   // bottom strip edge: line along x at z = xe
        Field[nf].XMin=-0.5*stripLength-0.3; Field[nf].XMax=0.5*stripLength+0.3; Field[nf].ZMin=xe-0.3; Field[nf].ZMax=xe+0.3;
        Field[nf].YMin=yCuB0-0.02; Field[nf].YMax=0.05;
        fl[] += {nf}; nf += 1;
      EndFor
    EndFor
  EndIf
  // optional refinement around the two ENDS of every strip (hEnd > 0): the top strips end at z = +-stripLength/2, the bottom strips at
  // x = +-stripLength/2; boxes of +-0.3 cm around each end, covering the strip width +-0.3 cm
  If (hEnd > 0)
    nf = 60;
    For i In {0:nStrips-1}
      c = (i - (nStrips-1)/2)*stripPitch;
      For sg In {-1:1:2}
        ze = sg*0.5*stripLength;
        Field[nf] = Box; Field[nf].VIn = hEnd; Field[nf].VOut = hFar; Field[nf].Thickness = 0.4;   // top strip end (line along x at z = ze)
        Field[nf].XMin=c-0.5*stripWidth-0.3; Field[nf].XMax=c+0.5*stripWidth+0.3; Field[nf].ZMin=ze-0.3; Field[nf].ZMax=ze+0.3;
        Field[nf].YMin=-0.05; Field[nf].YMax=yCuT1+0.02;
        fl[] += {nf}; nf += 1;
        Field[nf] = Box; Field[nf].VIn = hEnd; Field[nf].VOut = hFar; Field[nf].Thickness = 0.4;   // bottom strip end (line along z at x = ze)
        Field[nf].XMin=ze-0.3; Field[nf].XMax=ze+0.3; Field[nf].ZMin=c-0.5*stripWidth-0.3; Field[nf].ZMax=c+0.5*stripWidth+0.3;
        Field[nf].YMin=yCuB0-0.02; Field[nf].YMax=0.05;
        fl[] += {nf}; nf += 1;
      EndFor
    EndFor
  EndIf
EndIf
Field[4] = Min; Field[4].FieldsList = {fl[]};
Background Field = 4;
Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromCurvature = 0;
Mesh.MeshSizeMax = hFar;
Mesh.Algorithm3D = 1;
Mesh.Optimize = 1;
Mesh.MshFileVersion = 2.2;
Mesh.SaveAll = 0;
