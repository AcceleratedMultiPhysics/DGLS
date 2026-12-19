/*

The MIT License (MIT)

Copyright (c) 2017-2022 Tim Warburton, Noel Chalmers, Jesse Chan, Ali Karakus

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

*/

#include "mps.hpp"

//settings for mps solver
mpsSettings_t::mpsSettings_t(comm_t _comm):
  settings_t(_comm) {

  newSetting("DATA FILE",
             "data/mpsZalesak2D.h",
             "Velocity field, boundary and initial conditions header");

  newSetting("TIME INTEGRATOR",
             "LSERK4",
             "Time integration method for the level set",
             {"LSERK4"});

  newSetting("CFL NUMBER",
             "1.0",
             "Multiplier for timestep stability bound");

  newSetting("LEVEL SET CFL NUMBER",
             "0",
             "CFL number of the level set substeps within a flow step (dt_LS = CFL h/(|u|max (N+1)^2)); 0: use CFL NUMBER");
  newSetting("LEVEL SET MAX SUBSTEPS",
             "200",
             "The run stops when a flow step needs more level set substeps than this (the flow velocity has blown up)");

  newSetting("START TIME",
             "0",
             "Start time for time integration");

  newSetting("FINAL TIME",
             "10",
             "End time for time integration");

  newSetting("SUBCELL MARKING",
             "DETECTOR",
             "Elements solved with subcell finite volumes",
             {"NONE", "ALL", "DETECTOR"});

  newSetting("SUBCELL RECONSTRUCTION",
             "MUSCL",
             "Subcell finite volume reconstruction",
             {"FIRST", "MUSCL"});

  newSetting("DETECTOR THRESHOLD",
             "2.0",
             "Mark element when modal decay exponent drops below this value");

  newSetting("DETECTOR RELEASE THRESHOLD",
             "2.5",
             "Unmark element only when modal decay exponent exceeds this value");

  newSetting("NARROW BAND",
             "TRUE",
             "Solve the level set only in a band of element layers around the interface",
             {"TRUE", "FALSE"});

  newSetting("BAND LAYERS",
             "6",
             "Number of element layers around the cut elements");

  newSetting("BAND REBUILD LAYER",
             "1",
             "Rebuild the band when a cut element lies beyond this layer");

  newSetting("BAND EXTENSION DEGREE",
             "1",
             "Degree of the polynomial extension into elements entering the band (-1: N; high degrees amplify noise)");

  newSetting("BAND CLIP DISTANCE",
             "-1",
             "phi outside the band is clipped to +/- this distance (in units of h; -1: (BAND LAYERS+2) sqrt(2))");

  newSetting("BAND TAPER",
             "FALSE",
             "Taper the velocity to zero near the band edge (Peng et al.); only with reinitialization",
             {"TRUE", "FALSE"});

  newSetting("BAND TAPER START",
             "2.0",
             "Velocity taper starts at |phi| = value*h");

  newSetting("BAND TAPER END",
             "3.0",
             "Velocity taper reaches zero at |phi| = value*h");

  newSetting("REINITIALIZATION",
             "TRUE",
             "Reinitialize the level set with the flow of time Eikonal equation",
             {"TRUE", "FALSE"});

  newSetting("REINIT INTERVAL",
             "0",
             "Time steps between reinitializations (0: none during the run)");

  newSetting("REINIT INITIAL",
             "FALSE",
             "Reinitialize the initial condition",
             {"TRUE", "FALSE"});

  newSetting("REINIT DISTANCE",
             "-1",
             "Distance (in units of h) covered by reinitialization (-1: BAND LAYERS+1)");

  newSetting("REINIT CFL NUMBER",
             "1.0",
             "Pseudo time step multiplier");

  newSetting("REINIT SUBCELL MARKING",
             "DETECTOR",
             "Elements solved with subcell differences during reinitialization",
             {"NONE", "ALL", "DETECTOR"});

  newSetting("REINIT GRADIENT TOLERANCE",
             "0.2",
             "Reinitialize when the mean ||grad phi|-1| in the two innermost layers exceeds this (0: off)");

  newSetting("REINIT LOCAL TOLERANCE",
             "0",
             "Also reinitialize when, in any band element, the mean ||grad phi|-1| over the nodes inside the property transition exceeds this (subcell-marked elements excluded; 0: off)");

  newSetting("REINIT CHECK INTERVAL",
             "10",
             "Time steps between checks of the gradient tolerance");

  newSetting("MASS CORRECTION",
             "TRUE",
             "Shift phi after each reinitialization to restore the initial enclosed area",
             {"TRUE", "FALSE"});

  newSetting("REINIT DETECTOR THRESHOLD",
             "3.0",
             "Mark element during reinitialization when the modal decay exponent drops below this value");

  newSetting("REINIT DETECTOR RELEASE THRESHOLD",
             "3.5",
             "Unmark element during reinitialization only when the decay exponent exceeds this value");

  newSetting("TWO PHASE FLOW",
             "FALSE",
             "Solve the variable density incompressible flow",
             {"TRUE", "FALSE"});

  newSetting("LEVEL SET MOTION",
             "PRESCRIBED",
             "Velocity that moves the level set",
             {"PRESCRIBED", "STATIC", "FLOW"});

  newSetting("DENSITY INSIDE",  "1.0", "Density where phi < 0");
  newSetting("DENSITY OUTSIDE", "1.0", "Density where phi > 0");
  newSetting("VISCOSITY INSIDE",  "0.01", "Dynamic viscosity where phi < 0");
  newSetting("VISCOSITY OUTSIDE", "0.01", "Dynamic viscosity where phi > 0");
  newSetting("SURFACE TENSION", "0.0", "Surface tension coefficient");
  newSetting("GRAVITY X", "0.0", "Body force per unit mass, x");
  newSetting("GRAVITY Y", "0.0", "Body force per unit mass, y");
  newSetting("GRAVITY Z", "0.0", "Body force per unit mass, z (3D)");
  newSetting("CHECKPOINT INTERVAL", "0",
             "Time between checkpoints (0: none); a checkpoint is also written at the end of the run");
  newSetting("CHECKPOINT FILE", "NONE",
             "Base name of the checkpoint files <name>_<rank>.chk (NONE: <OUTPUT FILE NAME>_chk)");
  newSetting("CHECKPOINT DENSE INTERVAL", "0",
             "Additional checkpoints every this time in [CHECKPOINT DENSE START, CHECKPOINT DENSE END] (0: none)");
  newSetting("CHECKPOINT DENSE START", "0", "Start of the dense checkpoint window");
  newSetting("CHECKPOINT DENSE END", "0", "End of the dense checkpoint window");
  newSetting("DIAGNOSTIC INTERVAL", "-1",
             "Time between diagnostic lines in <OUTPUT FILE NAME>_diag.txt (max|u| and where, per phase and on the outflow, KE per phase, max|p|, iterations) in [DIAGNOSTIC START, DIAGNOSTIC END]; 0: every step; < 0: off");
  newSetting("DIAGNOSTIC START", "0", "Start of the diagnostic window");
  newSetting("DIAGNOSTIC END", "0", "End of the diagnostic window");
  newSetting("CHECKPOINT KEEP", "FALSE",
             "TRUE: keep every checkpoint, <name>_t<time>_<rank>.chk (restart with RESTART FILE <name>_t<time>); FALSE: overwrite <name>_<rank>.chk");
  newSetting("CHECKPOINT WALLTIME", "0",
             "Wall time in hours after which a checkpoint is written and the run stops (0: off), for jobs with a time limit");
  newSetting("RESTART FILE", "NONE",
             "Base name of the checkpoint to restart from (same mesh and number of ranks); NONE: start from the initial condition");
  newSetting("RESTART LEVEL SET", "FILE",
             "FILE: level set from the checkpoint; INITIAL: level set from the initial condition (e.g. bubbles added to a single-phase flow)");
  newSetting("PROBE FILE", "NONE",
             "Probe definitions, one per line: 'P name x y [z]' (pressure at a point) or 'H name x y z0 z1 n' (3D; 2D: 'H name x y0 y1 n', water height = length of the vertical line inside phi < 0, n samples); output <OUTPUT FILE NAME>_probes.txt");
  newSetting("PROBE INTERVAL", "0.01", "Time between probe outputs");
  newSetting("PROFILE AXIS", "NONE",
             "X, Y or Z: averages over the other two directions in bins along this axis, at every output (gas fraction, mean and liquid velocities, liquid second moments), written to <OUTPUT FILE NAME>_profiles.txt; NONE: off");
  newSetting("PROFILE BINS", "64", "Number of bins of the profiles");
  newSetting("DRIVING FORCE X", "0.0", "Uniform force per unit volume, x (e.g. minus an imposed mean pressure gradient); enters as f/rho");
  newSetting("DRIVING FORCE Y", "0.0", "Uniform force per unit volume, y");
  newSetting("DRIVING FORCE Z", "0.0", "Uniform force per unit volume, z (3D)");
  newSetting("GRAVITY MEAN DENSITY", "FALSE",
             "Fully periodic domains: body force g (1 - rhoMean/rho), rhoMean the volume mean density, so that the weight of the mixture, which a periodic pressure cannot carry, is removed and only buoyancy acts (TRUE or FALSE)");

  newSetting("PROPERTY THICKNESS",
             "3.0",
             "Half width of the property transition in units of h/N");

  newSetting("PROPERTY THICKNESS SCALE",
             "HMIN",
             "Length scale h of the property half width THICKNESS h/N: HMIN, the global minimum element size; LOCAL, at every node the mean size of the elements sharing it (for meshes with local refinement)",
             {"HMIN", "LOCAL"});

  newSetting("CURVATURE WALL MIRROR",
             "TRUE",
             "LSQ curvature: add the mirror images of wall element nodes to the fit (90 degree contact angle)",
             {"TRUE", "FALSE"});

  newSetting("CURVATURE WALL MIRROR WEIGHT",
             "4.0",
             "Weight of the mirrored wall points in the LSQ curvature fit (the element's own points have weight 1)");

  newSetting("CURVATURE WALL MIRROR GRADIENT SCALING",
             "FALSE",
             "Scale the contact angle shift of the mirrored values with the local |grad phi|, d phi/dn = -|grad phi| cos(theta): ELEMENT (or TRUE) = plane fit on the element nodes, CONTACT = |d phi/ds|/sin(theta) at the zero of phi on the wall face",
             {"FALSE", "TRUE", "ELEMENT", "CONTACT"});

  newSetting("SURFACE FORCE SUBCELL",
             "FALSE",
             "Thin structures: in elements whose largest |kappa| exceeds THRESHOLD*CURVATURE LIMIT, compute the gradient of the smoothed Heaviside of the surface force by compact differences on the GLL subcell nodes instead of the DG gradient",
             {"TRUE", "FALSE"});

  newSetting("VISCOUS TREATMENT",
             "EXPLICIT",
             "EXPLICIT: the variable viscous remainder V(u~) is extrapolated; IMPLICIT: (gamma - nu0 Lap - V) U = f is solved by FGMRES preconditioned with the nu0 velocity Helmholtz solve (homogeneous velocity boundary data)",
             {"EXPLICIT", "IMPLICIT"});

  newSetting("IMPLICIT VISCOUS TOLERANCE",
             "1e-6",
             "Relative residual reduction of the implicit viscous FGMRES");

  newSetting("IMPLICIT VISCOUS MAX ITERATIONS",
             "20",
             "Krylov dimension (no restart) of the implicit viscous FGMRES");

  newSetting("SURFACE FORCE SUBCELL THRESHOLD",
             "0.25",
             "Fraction of the curvature limit above which an element uses the subcell surface force");

  newSetting("WALL SLIP LENGTH",
             "0",
             "Navier slip on no-slip walls (flag 1, IPDG velocity): slip length l in length units, du_t/dn = -u_t/l for the tangential velocity, u.n = 0 (Robin condition in the velocity Helmholtz operators); 0: off (plain weak no-slip)");

  newSetting("OUTFLOW BACKFLOW STABILIZATION",
             "0",
             "Backflow stabilization of the outflow boundary (flag 3): traction (1/rho)(-p n + mu du/dn) = beta (u.n)_- u instead of the do-nothing zero, explicit with the extrapolated velocity; beta >= 0.5 removes the inflow energy flux; 0: off");

  newSetting("WALL SLIP REGION",
             "ALL",
             "Where the Navier slip acts: ALL wall faces, or CONTACT, only wall faces with min |phi| < WALL SLIP CONTACT WIDTH * eps (near contact lines; elsewhere plain no-slip)",
             {"ALL", "CONTACT"});

  newSetting("WALL SLIP CONTACT WIDTH",
             "1.0",
             "Width of the Navier slip region at contact lines in multiples of the property half width eps (WALL SLIP REGION CONTACT)");

  newSetting("LEVEL SET CUBATURE",
             "-1",
             "Volume term of the level set equation in the DG elements by over-integration: L2 projection (full mass matrix) of u.grad(phi) evaluated at this number of Gauss points per direction, as in a quadrature-based DG level set; the wall node values then move with the velocity inside the wall element (-1, default: N+2 points as the flow cubature; 0: collocation at the GLL nodes; quads and hexes)");

  newSetting("WALL BOUNDARY FLAGS",
             "1456",
             "Boundary flags of the faces that get the wall treatments, written as digits without blanks (e.g. 145) (contact angle mirror and model, local wall reinitialization and its ghost condition); flags not listed, e.g. slip planes of symmetry, are left alone.");

  newSetting("SYMMETRY BOUNDARY FLAGS",
             "0",
             "Boundary flags of symmetry planes, digits without blanks (0: none): the least squares curvature fits the mirror images of the nodes there (weight 1, 90 degree angle); the wall treatments are not applied");

  newSetting("WALL REINITIALIZATION",
             "FALSE",
             "Local reinitialization near walls: the flow of time reinitialization with the contact angle ghost condition d phi/dn = -cos(theta) on wall faces near the interface, blended into phi within 2h of the walls (the ghost condition is then also used by the global reinitialization)",
             {"TRUE", "FALSE"});

  newSetting("WALL REINITIALIZATION RELAXATION",
             "1.0",
             "Relaxation of the local wall reinitialization: phi <- phi + beta w (phi_reinit - phi), w = 1 within h of a wall, 0 beyond 2h");

  newSetting("WALL REINITIALIZATION INTERVAL",
             "50",
             "Flow steps between local wall reinitializations");

  newSetting("CONTACT ANGLE MODEL",
             "CURVATURE",
             "CURVATURE: static contact angle only through the wall mirror of the LSQ curvature; LEVELSET: in addition, rotate the level set gradient at walls to the contact angle in L0/L1 wall elements after every step",
             {"CURVATURE", "LEVELSET"});

  newSetting("CONTACT ANGLE",
             "90.0",
             "Static contact angle in degrees, measured in the phi < 0 fluid, imposed through the wall mirror of the LSQ curvature");

  newSetting("DENSITY INTERPOLATION",
             "ARITHMETIC",
             "ARITHMETIC: rho linear in H; HARMONIC: 1/rho linear in H (smooth 1/rho across the transition); GEOMETRIC: log rho linear in H (rho = rhoOut (rhoIn/rhoOut)^H: the largest relative density change per node is halved and sits mid-transition instead of at the light (ARITHMETIC) or heavy (HARMONIC) edge)",
             {"ARITHMETIC", "HARMONIC", "GEOMETRIC"});

  newSetting("SURFACE FORCE DENSITY SCALING",
             "TRUE",
             "Weight the surface force with rho/rho_avg (Brackbill et al. 1992)",
             {"TRUE", "FALSE"});

  newSetting("CURVATURE METHOD",
             "LSQ",
             "LSQ: least squares cubic patch fit of phi (element and face neighbours), kappa at the closest interface point; DG: div of the DG normals",
             {"LSQ", "DG"});

  newSetting("CURVATURE FIT NEIGHBOUR WEIGHT",
             "0.1",
             "Least squares weight of the face neighbours' nodes (the element's own nodes have weight 1)");

  newSetting("CURVATURE LIMIT",
             "-1",
             "Clip |kappa| to this value (-1: N/(2h), the curvature the mesh resolves; 0: no limit)");

  newSetting("VISCOUS SPLIT FACTOR",
             "1.0",
             "Implicit viscosity nu0 = factor * max(mu/rho)");

  newSetting("EXPLICIT VISCOUS REMAINDER",
             "TRUE",
             "Include (1/rho) div(mu (grad u + grad u^T)) - nu0 Lap u explicitly",
             {"TRUE", "FALSE"});

  newSetting("FLOW FILTER STRENGTH",
             "0",
             "Attenuation of the highest velocity mode per step (modal filter; 0: off)");

  newSetting("TIME STEP",
             "0",
             "Flow time step (0: from the CFL number and the capillary limit)");

  newSetting("TIME STEP ADAPTIVE",
             "FALSE",
             "Set the flow step before every step from CFL NUMBER and the current max |u|/h (variable step BDF2/EXT2); never longer"
             " than TIME STEP if given, else the step for |u| = 1/h_min, growth limited to 20% per step; FLOW ORDER 1 or 2, no ADVECTION SUBCYCLES",
             {"TRUE", "FALSE"});
  newSetting("FLOW ORDER",
             "2",
             "Order of the EXT/BDF flow time stepping",
             {"1", "2", "3"});

  newSetting("PRESSURE SOLVER",
             "SPLIT",
             "SPLIT: constant coefficient pressure with the density split; VARIABLE: -div((1/rho) grad dp) = -gamma div U* solved with the ins pressure preconditioner",
             {"SPLIT", "VARIABLE"});

  newSetting("PRESSURE ITERATIONS",
             "1",
             "Maximum passes of the velocity/pressure split per step, each using the latest pressure as p~");

  newSetting("ADVECTION SUBCYCLES",
             "0",
             "OIFS subcycling of the momentum advection: number of LSERK4 substeps per flow step (0: explicit EXT advection)");

  newSetting("PRESSURE UPDATE RELAXATION",
             "1.0",
             "theta in p^{n+1} = p~ + theta dp (the projection always uses the full dp); theta < 1 under-relaxes the pressure update, as the ins EXT/BDF step does with theta = 1/b0");

  newSetting("PRESSURE ITERATION TOLERANCE",
             "1e-5",
             "Stop the pressure iterations when ||p_new - p~||/||p_new|| drops below this");

  newSetting("INTERFACE THICKNESS",
             "1.0",
             "Half-width of smoothed Heaviside in units of h/N (used for diagnostics)");

  newSetting("OUTPUT INTERVAL",
             ".1",
             "Time between printing output data");

  newSetting("OUTPUT TO FILE",
             "FALSE",
             "Flag for writing fields to VTU files",
             {"TRUE", "FALSE"});

  newSetting("OUTPUT FILE NAME",
             "mps");

  newSetting("OUTPUT PLANE",
             "NONE",
             "3D: write the nodes on a coordinate plane (x y z u v w p phi, float32) at every output to <OUTPUT FILE NAME>_<rank>_<k>.pln; NONE, X, Y or Z (the plane must be a nodal plane, e.g. an element face)",
             {"NONE", "X", "Y", "Z"});

  newSetting("OUTPUT PLANE POSITION",
             "0.5",
             "Coordinate of the OUTPUT PLANE");

  newSetting("OUTPUT INTERFACE",
             "FALSE",
             "3D: write the zero level triangles (tetrahedra of the GLL subcells) at every output to <name>_<rank>_<k>.tri",
             {"TRUE", "FALSE"});

  newSetting("OUTPUT FILE STRIDE",
             "1",
             "Write the field files at every k-th output only (the log is printed at every output)");

  newSetting("TIMING STEPS",
             "0",
             "Performance run (two-phase flow): take TIMING WARMUP STEPS + TIMING STEPS flow steps (FINAL TIME and the "
             "outputs in between are skipped) and print the wall time of the last TIMING STEPS (0: off)");

  newSetting("TIMING WARMUP STEPS",
             "10",
             "Untimed flow steps before the timed ones in a performance run");
}

void mpsSettings_t::report() {

  if (comm.rank()==0) {
    std::cout << "MPS Settings:\n\n";
    reportSetting("DATA FILE");
    reportSetting("TIME INTEGRATOR");
    reportSetting("CFL NUMBER");
    reportSetting("LEVEL SET CFL NUMBER");
    reportSetting("START TIME");
    reportSetting("FINAL TIME");
    reportSetting("SUBCELL MARKING");
    reportSetting("SUBCELL RECONSTRUCTION");
    reportSetting("DETECTOR THRESHOLD");
    reportSetting("DETECTOR RELEASE THRESHOLD");
    reportSetting("NARROW BAND");
    reportSetting("BAND LAYERS");
    reportSetting("BAND REBUILD LAYER");
    reportSetting("BAND EXTENSION DEGREE");
    reportSetting("BAND CLIP DISTANCE");
    reportSetting("BAND TAPER");
    reportSetting("BAND TAPER START");
    reportSetting("BAND TAPER END");
    reportSetting("REINITIALIZATION");
    reportSetting("REINIT INTERVAL");
    reportSetting("REINIT INITIAL");
    reportSetting("REINIT DISTANCE");
    reportSetting("REINIT CFL NUMBER");
    reportSetting("REINIT SUBCELL MARKING");
    reportSetting("REINIT GRADIENT TOLERANCE");
    reportSetting("REINIT LOCAL TOLERANCE");
    reportSetting("REINIT CHECK INTERVAL");
    reportSetting("MASS CORRECTION");
    reportSetting("REINIT DETECTOR THRESHOLD");
    reportSetting("REINIT DETECTOR RELEASE THRESHOLD");
    reportSetting("TWO PHASE FLOW");
    if (compareSetting("TWO PHASE FLOW","TRUE")) {
      reportSetting("LEVEL SET MOTION");
      reportSetting("DENSITY INSIDE");
      reportSetting("DENSITY OUTSIDE");
      reportSetting("VISCOSITY INSIDE");
      reportSetting("VISCOSITY OUTSIDE");
      reportSetting("SURFACE TENSION");
      reportSetting("GRAVITY X");
      reportSetting("GRAVITY Y");
      reportSetting("GRAVITY Z");
      reportSetting("GRAVITY MEAN DENSITY");
      reportSetting("DRIVING FORCE X");
      reportSetting("DRIVING FORCE Y");
      reportSetting("DRIVING FORCE Z");
      reportSetting("CHECKPOINT INTERVAL");
      reportSetting("CHECKPOINT FILE");
      reportSetting("CHECKPOINT DENSE INTERVAL");
      reportSetting("CHECKPOINT DENSE START");
      reportSetting("CHECKPOINT DENSE END");
      reportSetting("CHECKPOINT KEEP");
      reportSetting("DIAGNOSTIC INTERVAL");
      reportSetting("DIAGNOSTIC START");
      reportSetting("DIAGNOSTIC END");
      reportSetting("CHECKPOINT WALLTIME");
      reportSetting("RESTART FILE");
      reportSetting("RESTART LEVEL SET");
      reportSetting("PROBE FILE");
      reportSetting("PROBE INTERVAL");
      reportSetting("PROFILE AXIS");
      reportSetting("PROFILE BINS");
      reportSetting("PROPERTY THICKNESS");
      reportSetting("PROPERTY THICKNESS SCALE");
      reportSetting("DENSITY INTERPOLATION");
      reportSetting("CURVATURE WALL MIRROR");
      reportSetting("CONTACT ANGLE");
      reportSetting("CONTACT ANGLE MODEL");
      reportSetting("CURVATURE WALL MIRROR WEIGHT");
      reportSetting("CURVATURE WALL MIRROR GRADIENT SCALING");
      reportSetting("SURFACE FORCE SUBCELL");
      reportSetting("SURFACE FORCE SUBCELL THRESHOLD");
      reportSetting("VISCOUS TREATMENT");
      reportSetting("IMPLICIT VISCOUS TOLERANCE");
      reportSetting("IMPLICIT VISCOUS MAX ITERATIONS");
      reportSetting("LEVEL SET CUBATURE");
      reportSetting("WALL SLIP LENGTH");
      reportSetting("WALL SLIP REGION");
      reportSetting("OUTFLOW BACKFLOW STABILIZATION");
      reportSetting("WALL SLIP CONTACT WIDTH");
      reportSetting("WALL BOUNDARY FLAGS");
      reportSetting("SYMMETRY BOUNDARY FLAGS");
      reportSetting("WALL REINITIALIZATION");
      reportSetting("WALL REINITIALIZATION INTERVAL");
      reportSetting("WALL REINITIALIZATION RELAXATION");
      reportSetting("SURFACE FORCE DENSITY SCALING");
      reportSetting("CURVATURE METHOD");
      reportSetting("CURVATURE FIT NEIGHBOUR WEIGHT");
      reportSetting("CURVATURE LIMIT");
      reportSetting("VISCOUS SPLIT FACTOR");
      reportSetting("TIME STEP");
      reportSetting("FLOW ORDER");
      reportSetting("PRESSURE SOLVER");
      reportSetting("PRESSURE ITERATIONS");
      reportSetting("PRESSURE ITERATION TOLERANCE");
      reportSetting("PRESSURE UPDATE RELAXATION");
      reportSetting("ADVECTION SUBCYCLES");
    }
    reportSetting("INTERFACE THICKNESS");
    reportSetting("OUTPUT INTERVAL");
    reportSetting("OUTPUT TO FILE");
    reportSetting("OUTPUT FILE STRIDE");
    reportSetting("TIMING STEPS");
    reportSetting("TIMING WARMUP STEPS");
    reportSetting("OUTPUT INTERFACE");
    reportSetting("OUTPUT PLANE");
    reportSetting("OUTPUT PLANE POSITION");
    reportSetting("OUTPUT FILE NAME");
  }
}

// Setting routing: DATA FILE goes to both mps and the flow (one header holds the
// level set and the ins macros); names mps defines go to mps; "FLOW <name>" goes to the
// ins settings as <name>; other ins names (VELOCITY ..., PRESSURE ...) go to ins.
void mpsSettings_t::parseFromFile(platformSettings_t& platformSettings,
                                  meshSettings_t& meshSettings,
                                  insSettings_t& flowSettings,
                                  const std::string filename) {
  // mps default: over-integrated (cubature) momentum advection; [ADVECTION TYPE] COLLOCATION in the setup restores the
  // collocated ins form (LEVEL SET CUBATURE is the level set counterpart)
  flowSettings.changeSetting("ADVECTION TYPE", "CUBATURE");

  //read all settings from file
  settings_t s(comm);
  s.readSettingsFromFile(filename);

  for(auto it = s.settings.begin(); it != s.settings.end(); ++it) {
    setting_t& set = it->second;
    const std::string name = set.getName();
    const std::string val = set.getVal<std::string>();
    if (platformSettings.hasSetting(name))
      platformSettings.changeSetting(name, val);
    else if (meshSettings.hasSetting(name))
      meshSettings.changeSetting(name, val);
    else if (name == "DATA FILE") {
      changeSetting(name, val);
      flowSettings.changeSetting(name, val);
    } else if (name.rfind("FLOW ", 0) == 0 && flowSettings.hasSetting(name.substr(5)))
      flowSettings.changeSetting(name.substr(5), val);
    else if (hasSetting(name)) //self
      changeSetting(name, val);
    else if (flowSettings.hasSetting(name))
      flowSettings.changeSetting(name, val);
    else  {
      LIBP_FORCE_ABORT("Unknown setting: [" << name << "] requested");
    }
  }
}
