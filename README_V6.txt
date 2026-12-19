STRENGTH OF MATERIALS - SFD AND BMD VIRTUAL LAB
Version 6 | GitHub Pages ready

FILES
- index.html: Six-stage browser virtual lab.
- beam_sfd_bmd_matlab.m: MATLAB Euler-Bernoulli beam FEM solver with section-cut SFD/BMD recovery.
- MATLAB_Examples.m: Three benchmark examples with numerical assertions.
- README_V6.txt: This guide.

BROWSER USE
Open index.html in a modern browser. No MATLAB installation is needed for the
browser virtual lab. Enter beam type, dimensions, supports and loads; calculate
and review the reactions, SFD, BMD, section properties and PDF report.

MATLAB USE
1. Place beam_sfd_bmd_matlab.m and MATLAB_Examples.m in the same MATLAB folder.
2. Run MATLAB_Examples.m for the three included benchmark cases.
3. Call the solver using the format shown below.

R = beam_sfd_bmd_matlab(L,E_GPa,I_mm4,supports,loads,nPerSegment)

SUPPORT INPUT
supports is an N-by-2 matrix: [support_position_m, fixedRotation].
Use 0 for a pin/roller (vertical translation restrained, rotation free).
Use 1 for a fixed support (vertical translation and rotation restrained).
Examples:
Simply supported: [0 0; L 0]
Cantilever:        [0 1]
Fixed-fixed:       [0 1; L 1]
Continuous:        [0 0; L1 0; L1+L2 0]
Overhanging:       [0 0; Lsupport 0] with total beam length greater than Lsupport.

LOAD INPUT
Point:  struct('type','point','magnitude',P_kN,'x1',x_m)
UDL:    struct('type','udl','magnitude',w_kN_per_m,'x1',a_m,'x2',b_m)
UVL:    struct('type','uvl','magnitude',wA,'magnitude2',wB,'x1',a_m,'x2',b_m)
Moment: struct('type','moment','magnitude',M_kN_m,'x1',x_m)
Combine multiple loads in a struct array with matching fields. For mixed load
types, include all fields (unused fields can be set to zero).

UNITS AND SIGN CONVENTION
L and load coordinates: m; E: GPa; I: mm^4; point load: kN;
distributed load: kN/m; applied couple: kN.m. Positive force magnitudes act
downward. Positive applied couples act clockwise. Reported sagging bending
moment is positive. Deflection output is in metres.

MODEL LIMITATIONS
Linear elastic Euler-Bernoulli beam theory, small deflection, prismatic beam,
constant EI, ideal supports, and vertical loading are assumed. Shear
flexibility, axial deformation, support settlement, plasticity and variable
EI are not modelled. Increase nPerSegment to refine the finite-element mesh.
The included MATLAB example assertions are intended as basic regression
checks. MATLAB execution was not available in the build environment; run the
examples in MATLAB before using results for assessment or publication.

GITHUB PAGES
Upload the contents of this ZIP to the repository root. Keep index.html,
beam_sfd_bmd_matlab.m, and MATLAB_Examples.m at the same directory level so
the download links work. Enable Pages from Settings > Pages > Deploy from a
branch > main > /(root).
