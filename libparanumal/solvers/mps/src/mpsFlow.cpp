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
#include "mpsProfile.hpp"
#include <sstream>
#include <unordered_map>
#include <vector>
#include <iomanip>
#include <chrono>

// EXT/BDF coefficients (as in libs/timeStepper extbdf3), row = order-1
static const dfloat extA[3][3] = {{1., 0., 0.}, {2., -1., 0.}, {3., -3., 1.}};
static const dfloat bdfB[3][4] = {{1., 1., 0., 0.}, {1.5, 2., -0.5, 0.}, {11./6., 3., -1.5, 1./3.}};

static std::string toString(const dfloat v){
  std::ostringstream s; s << std::setprecision(17) << v; return s.str();
}

// Nodal distance to the nearest wall face (WALL BOUNDARY FLAGS), exact for straight (2D) and planar parallelogram (3D)
// faces and needed only up to dmax (the taper of the local wall reinitialization). The wall faces of all ranks are
// gathered (the nearest wall face of a node near a partition boundary may lie on another rank), bucketed on a grid of
// cell size dmax by their bounding boxes widened by dmax, and each node is compared with the faces of its cell only;
// nodes farther than dmax from every wall get 1e30.
static memory<dfloat> WallDistance(const mesh_t& mesh, const int wallMask, const dfloat dmax, const dlong Ntot){
  struct face_t { dfloat o[3], u[3], v[3]; };
  std::vector<face_t> faces;
  std::unordered_map<long long, std::vector<int>> cells;
  auto key = [](long long i, long long j, long long k){ return ((i+1048576LL)<<42) | ((j+1048576LL)<<21) | (k+1048576LL); };
  const int Nq = mesh.Nq, Nfp = mesh.Nfp;
  const bool is3D = (mesh.dim==3);
  // local wall faces: origin o and edge vectors u (and v in 3D) from the face corner nodes
  std::vector<dfloat> loc;
  for (dlong e=0;e<mesh.Nelements;++e)
    for (int f=0;f<mesh.Nfaces;++f) {
      const int bc = mesh.EToB[e*mesh.Nfaces+f];
      if (!(bc>0 && ((wallMask>>bc)&1))) continue;
      const int n0 = mesh.faceNodes[f*Nfp];
      const int n1 = is3D ? mesh.faceNodes[f*Nfp+Nq-1] : mesh.faceNodes[f*Nfp+Nfp-1];
      const int n2 = is3D ? mesh.faceNodes[f*Nfp+Nfp-Nq] : n0;
      const dlong b = e*mesh.Np;
      const dfloat *X[3] = {mesh.x.ptr(), mesh.y.ptr(), is3D ? mesh.z.ptr() : nullptr};
      for (int c=0;c<3;++c) {
        const dfloat o = X[c] ? X[c][b+n0] : 0.0;
        loc.push_back(o);
        loc.push_back(X[c] ? X[c][b+n1]-o : 0.0);
        loc.push_back(X[c] ? X[c][b+n2]-o : 0.0);
      }
    }
  // gather the faces of all ranks
  const int Nr = mesh.size;
  memory<int> counts(Nr), offsets(Nr);
  int nloc = (int)loc.size();
  mesh.comm.Allgather(nloc, counts);
  int ntot = 0;
  for (int r=0;r<Nr;++r) { offsets[r] = ntot; ntot += counts[r]; }
  memory<dfloat> snd(std::max(nloc,1)), all(std::max(ntot,1));
  for (int i=0;i<nloc;++i) snd[i] = loc[i];
  mesh.comm.Allgatherv(snd, nloc, all, counts, offsets);
  for (int i=0;i<ntot;i+=9) {
    face_t F;
    dfloat lo[3], hi[3];
    for (int c=0;c<3;++c) {
      F.o[c] = all[i+3*c]; F.u[c] = all[i+3*c+1]; F.v[c] = all[i+3*c+2];
      const dfloat q[4] = {F.o[c], F.o[c]+F.u[c], F.o[c]+F.v[c], F.o[c]+F.u[c]+F.v[c]};
      lo[c] = std::min(std::min(q[0],q[1]),std::min(q[2],q[3])) - dmax;
      hi[c] = std::max(std::max(q[0],q[1]),std::max(q[2],q[3])) + dmax;
    }
    if (!is3D) { lo[2] = 0.0; hi[2] = 0.0; }
    const int id = (int)faces.size();
    faces.push_back(F);
    for (long long i=(long long)floor(lo[0]/dmax);i<=(long long)floor(hi[0]/dmax);++i)
      for (long long j=(long long)floor(lo[1]/dmax);j<=(long long)floor(hi[1]/dmax);++j)
        for (long long k=(long long)floor(lo[2]/dmax);k<=(long long)floor(hi[2]/dmax);++k)
          cells[key(i,j,k)].push_back(id);
  }

  // distance from p to the segment a + t d, t in [0,1]
  auto segDist = [](const dfloat *p, const dfloat *a, const dfloat *d){
    dfloat dd = 0, pd = 0;
    for (int c=0;c<3;++c) { dd += d[c]*d[c]; pd += (p[c]-a[c])*d[c]; }
    dfloat t = (dd > 0) ? pd/dd : 0; t = std::max((dfloat)0, std::min((dfloat)1, t));
    dfloat r = 0; for (int c=0;c<3;++c) { const dfloat q = p[c]-a[c]-t*d[c]; r += q*q; }
    return sqrt(r);
  };

  memory<dfloat> wd(Ntot, (dfloat)1e30);
  for (dlong n=0;n<mesh.Nelements*mesh.Np;++n) {
    const dfloat p[3] = {mesh.x[n], mesh.y[n], is3D ? mesh.z[n] : (dfloat)0.0};
    auto it = cells.find(key((long long)floor(p[0]/dmax), (long long)floor(p[1]/dmax), (long long)floor(p[2]/dmax)));
    if (it == cells.end()) continue;
    dfloat dmin = 1e30;
    for (int id : it->second) {
      const face_t& F = faces[id];
      if (!is3D) { dmin = std::min(dmin, segDist(p, F.o, F.u)); continue; }
      // closest point of the plane: normal equations of min |p - o - s u - t v|
      dfloat uu=0, uv=0, vv=0, pu=0, pv=0;
      for (int c=0;c<3;++c) {
        const dfloat q = p[c]-F.o[c];
        uu += F.u[c]*F.u[c]; uv += F.u[c]*F.v[c]; vv += F.v[c]*F.v[c]; pu += q*F.u[c]; pv += q*F.v[c];
      }
      const dfloat det = uu*vv - uv*uv;
      const dfloat sp = (vv*pu - uv*pv)/det, tp = (uu*pv - uv*pu)/det;
      dfloat d;
      if (sp >= 0 && sp <= 1 && tp >= 0 && tp <= 1) {
        dfloat r = 0; for (int c=0;c<3;++c) { const dfloat q = p[c]-F.o[c]-sp*F.u[c]-tp*F.v[c]; r += q*q; }
        d = sqrt(r);
      } else {
        dfloat ou[3], ov[3];
        for (int c=0;c<3;++c) { ou[c] = F.o[c]+F.u[c]; ov[c] = F.o[c]+F.v[c]; }
        d = std::min(std::min(segDist(p, F.o, F.u), segDist(p, F.o, F.v)),
                     std::min(segDist(p, ou, F.v), segDist(p, ov, F.u)));
      }
      dmin = std::min(dmin, d);
    }
    if (dmin <= dmax) wd[n] = dmin;
  }
  return wd;
}

// Set up the ins operators and solvers with the constant viscosity nu0 of the split
// viscous term, plus the two-phase fields and kernels.
void mps_t::FlowSetup(properties_t& kernelInfo){

  settings.getSetting("DENSITY INSIDE", rhoIn);
  settings.getSetting("DENSITY OUTSIDE", rhoOut);
  settings.getSetting("VISCOSITY INSIDE", muIn);
  settings.getSetting("VISCOSITY OUTSIDE", muOut);
  settings.getSetting("SURFACE TENSION", sigma);
  settings.getSetting("GRAVITY X", gravX);
  settings.getSetting("GRAVITY Y", gravY);
  settings.getSetting("GRAVITY Z", gravZ);
  gravityMeanDensity = settings.compareSetting("GRAVITY MEAN DENSITY","TRUE") ? 1 : 0;
  settings.getSetting("DRIVING FORCE X", driveX);
  settings.getSetting("DRIVING FORCE Y", driveY);
  settings.getSetting("DRIVING FORCE Z", driveZ);
  settings.getSetting("FLOW ORDER", flowOrder);
  settings.getSetting("PRESSURE EXTRAPOLATION ORDER", pressureOrder);
  settings.getSetting("TIME STEP", flowDt);
  explicitViscous = settings.compareSetting("EXPLICIT VISCOUS REMAINDER","TRUE") ? 1 : 0;
  settings.getSetting("FLOW FILTER STRENGTH", filterStrength);
  pressureIncremental = settings.compareSetting("PRESSURE SPLITTING","INCREMENTAL") ? 1 : 0;
  pressureVariable = settings.compareSetting("PRESSURE SOLVER","VARIABLE") ? 1 : 0;
  if (pressureVariable) pressureIncremental = 1; // pressure increment on top of p~
  settings.getSetting("PRESSURE ITERATIONS", pressureIterations);
  settings.getSetting("PRESSURE ITERATION TOLERANCE", pressureIterationTol);
  settings.getSetting("PRESSURE UPDATE RELAXATION", pressureRelaxation);
  settings.getSetting("ADVECTION SUBCYCLES", advectionSubcycles);
  if (pressureIterations < 1) pressureIterations = 1;
  NpressureIters = 0;
  pressureIterationChange = 0.0;
  // the incremental form with a second order extrapolated pressure is unstable
  if (pressureIncremental) pressureOrder = 1;

  dfloat thickness, factor;
  settings.getSetting("PROPERTY THICKNESS", thickness);
  settings.getSetting("VISCOUS SPLIT FACTOR", factor);
  propertyEps = thickness*hmin/mesh.N;
  // nodal half width: THICKNESS h/N with h the global minimum (HMIN), or (LOCAL) the mean characteristic length of the
  // elements sharing the node (continuous across element faces, so the properties have no jumps there)
  propertyLocal = settings.compareSetting("PROPERTY THICKNESS SCALE","LOCAL") ? 1 : 0;
  {
    const dlong Nloc = mesh.Nelements*mesh.Np;
    memory<dfloat> epsN(Nloc, propertyEps);
    if (propertyLocal) {
      memory<dfloat> cnt(Nloc, 1.0);
      for (dlong e=0;e<mesh.Nelements;++e) {
        const dfloat he = mesh.ElementCharacteristicLength(e);
        for (int n=0;n<mesh.Np;++n) epsN[e*mesh.Np+n] = he;
      }
      nodeOgs.GatherScatter(epsN, 1, ogs::Add, ogs::Sym);
      nodeOgs.GatherScatter(cnt,  1, ogs::Add, ogs::Sym);
      dfloat emin = std::numeric_limits<dfloat>::max(), emax = 0.0;
      for (dlong n=0;n<Nloc;++n) {
        epsN[n] = thickness*epsN[n]/(cnt[n]*mesh.N);
        emin = std::min(emin, epsN[n]); emax = std::max(emax, epsN[n]);
      }
      mesh.comm.Allreduce(emin, Comm::Min);
      mesh.comm.Allreduce(emax, Comm::Max);
      propertyEps = emin;
      if (mesh.rank==0)
        printf("mps: local property half width %g .. %g (global hmin scale %g)\n", emin, emax, thickness*hmin/mesh.N);
    }
    o_propEps = platform.malloc<dfloat>(epsN);
  }
  harmonicDensity = settings.compareSetting("DENSITY INTERPOLATION","HARMONIC") ? 1 : 0;
  densityScaling = settings.compareSetting("SURFACE FORCE DENSITY SCALING","TRUE") ? 1 : 0;
  curvatureLSQ = settings.compareSetting("CURVATURE METHOD","LSQ") ? 1 : 0;
  curvatureWallMirror = settings.compareSetting("CURVATURE WALL MIRROR","TRUE") ? 1 : 0;
  if (curvatureWallMirror && (settings.compareSetting("CURVATURE WALL MIRROR GRADIENT SCALING","TRUE") ||
                              settings.compareSetting("CURVATURE WALL MIRROR GRADIENT SCALING","ELEMENT"))) curvatureWallMirror = 2;
  if (curvatureWallMirror && settings.compareSetting("CURVATURE WALL MIRROR GRADIENT SCALING","CONTACT")) curvatureWallMirror = 3;
  settings.getSetting("CONTACT ANGLE", contactAngle);
  cosContactAngle = cos(contactAngle*M_PI/180.0);
  settings.getSetting("CURVATURE WALL MIRROR WEIGHT", curvatureMirrorWeight);
  contactAngleModel = settings.compareSetting("CONTACT ANGLE MODEL","LEVELSET") ? 1 : 0;
  wallReinit = settings.compareSetting("WALL REINITIALIZATION","TRUE") ? 1 : 0;
  reinitGhostWall = wallReinit;   // the contact angle ghost condition is then also used by the global reinitialization
  settings.getSetting("WALL REINITIALIZATION INTERVAL", wallReinitInterval);
  if (wallReinitInterval < 1) wallReinitInterval = 1;
  settings.getSetting("WALL REINITIALIZATION RELAXATION", wallReinitRelax);
  settings.getSetting("CURVATURE FIT NEIGHBOUR WEIGHT", curvatureNbrWeight);
  settings.getSetting("CURVATURE LIMIT", kappaMax);
  if (kappaMax < 0.0) kappaMax = 0.5*mesh.N/hmin;
  surfaceForceSubcell = settings.compareSetting("SURFACE FORCE SUBCELL","TRUE") ? 1 : 0;
  settings.getSetting("SURFACE FORCE SUBCELL THRESHOLD", surfaceForceSubcellThr);
  surfaceForceSubcellThr *= kappaMax;
  viscousImplicit = settings.compareSetting("VISCOUS TREATMENT","IMPLICIT") ? 1 : 0;
  settings.getSetting("IMPLICIT VISCOUS TOLERANCE", viscousImplicitTol);
  settings.getSetting("IMPLICIT VISCOUS MAX ITERATIONS", viscousImplicitMaxIt);

  // Dodd & Ferrante: rho0 = min(rho); implicit viscosity nu0 >= max(mu/rho) for stability
  rho0 = std::min(rhoIn, rhoOut);
  nu0 = factor*std::max(muIn/rhoIn, muOut/rhoOut);

  if      (settings.compareSetting("LEVEL SET MOTION","STATIC")) levelSetMotion = 1;
  else if (settings.compareSetting("LEVEL SET MOTION","FLOW"))   levelSetMotion = 2;
  else                                                           levelSetMotion = 0;

  flowSettings.changeSetting("TIME INTEGRATOR", "EXTBDF3");
  flowSettings.changeSetting("PRESSURE INCREMENT", pressureIncremental ? "TRUE" : "FALSE");
  flowSettings.changeSetting("VISCOSITY", toString(nu0));
  flowSettings.changeSetting("OUTPUT TO FILE", "FALSE");
  if (mesh.rank==0) flowSettings.report();

  // Navier slip: the elliptic IPDG operators of the velocity get the Robin term (1/l) on faces of type 3
  settings.getSetting("WALL SLIP LENGTH", wallSlipLength);
  if (wallSlipLength > 0.0) mesh.props["defines/p_ellipticRobin"] = 1.0/wallSlipLength;

  flow.Setup(platform, mesh, flowSettings);

  // variable coefficient pressure operator on the ins pressure space
  if (pressureVariable) {
    LIBP_ABORT("mps: PRESSURE SOLVER VARIABLE needs PRESSURE DISCRETIZATION CONTINUOUS",
               !flow.pDisc_c0);
    static_cast<elliptic_t&>(varPressure) = flow.pSolver;
    std::string fileName = std::string(DMPS "/okl/") + "mpsVarPoisson" + mesh.elementSuffix() + ".okl";
    varPressure.varAxKernel = platform.buildKernel(fileName, "mpsVarPartialAx" + mesh.elementSuffix(), kernelInfo);
    massWeightKernel = platform.buildKernel(fileName, "mpsMassWeight", kernelInfo);
    inverseKernel    = platform.buildKernel(fileName, "mpsInverse", kernelInfo);
    varProjectKernel = platform.buildKernel(fileName, "mpsVarProject", kernelInfo);
  }

  const dlong Ntot = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np;
  o_rho   = platform.malloc<dfloat>(Ntot);
  o_mu    = platform.malloc<dfloat>(Ntot);
  o_Hf    = platform.malloc<dfloat>(Ntot);
  o_Gf    = platform.malloc<dfloat>(Ntot);
  o_kappa = platform.malloc<dfloat>(Ntot);
  o_wallPhiOld = platform.malloc<dfloat>(Ntot);
  // nodal distance to the nearest wall face (WALL BOUNDARY FLAGS), for the taper of the local wall reinitialization
  o_wallDist = platform.malloc<dfloat>(WallDistance(mesh, wallMask, 2.0*hmin, Ntot));
  {
    // wall face nodes and their distance to the nearest contact point (ghost condition of the reinitialization)
    std::vector<char> seen(mesh.Nelements*mesh.Np, 0);
    std::vector<dlong> ids;
    for (dlong e=0;e<mesh.Nelements;++e)
      for (int f=0;f<mesh.Nfaces;++f) {
        const int bc = mesh.EToB[e*mesh.Nfaces+f];
        if (!(bc>0 && ((wallMask>>bc)&1))) continue;
        for (int i=0;i<mesh.Nfp;++i) {
          const dlong id = mesh.vmapM[(e*mesh.Nfaces+f)*mesh.Nfp+i];
          if (!seen[id]) { seen[id] = 1; ids.push_back(id); }
        }
      }
    if (!ids.empty()) {
      wallNodeIds.malloc(ids.size());
      for (size_t m=0;m<ids.size();++m) wallNodeIds[m] = ids[m];
    }
    contactDistH.malloc(Ntot, (dfloat)1e30);
    o_contactDist = platform.malloc<dfloat>(contactDistH);
  }
  o_Uhist = platform.malloc<dfloat>(3*Ntot*NVfields);
  o_Nhist = platform.malloc<dfloat>(3*Ntot*NVfields);
  o_pPrev  = platform.malloc<dfloat>(Ntot);
  o_pTilde = platform.malloc<dfloat>(Ntot);
  o_Pnew   = platform.malloc<dfloat>(Ntot);
  o_GP      = platform.malloc<dfloat>(Ntot*NVfields);
  o_Visc    = platform.malloc<dfloat>(Ntot*NVfields);
  o_Fst     = platform.malloc<dfloat>(Ntot*NVfields);
  o_stFlag  = platform.malloc<int>(mesh.Nelements);
  if (viscousImplicit) {
    LIBP_ABORT("mps: VISCOUS TREATMENT IMPLICIT needs EXPLICIT VISCOUS REMAINDER TRUE", !explicitViscous);
    const int m = viscousImplicitMaxIt;
    o_gmV = platform.malloc<dfloat>((m+1)*Ntot*NVfields);
    o_gmZ = platform.malloc<dfloat>(m*Ntot*NVfields);
    o_gmW = platform.malloc<dfloat>(Ntot*NVfields);
    // preconditioner solves: own PCG objects with a zero initial guess, so that the Krylov vectors do not
    // enter the extrapolation history of the main velocity solve
    // (one per velocity component: with C0 velocity the masked dof counts differ between components)
    elliptic_t* S[3] = {&flow.uSolver, &flow.vSolver, &flow.wSolver};
    linearSolver_t<dfloat>* L[3] = {&precULinearSolver, &precVLinearSolver, &precWLinearSolver};
    for (int c=0;c<NVfields;++c) {
      const dlong Nl = S[c]->Ndofs, Nh = S[c]->Nhalo;
      L[c]->Setup<LinearSolver::pcg<dfloat>>(Nl, Nh, platform, flow.vSettings, mesh.comm);
      L[c]->SetupInitialGuess<InitialGuess::Zero<dfloat>>(Nl, platform, flow.vSettings, mesh.comm);
    }
  }
  o_gradPhi = platform.malloc<dfloat>(Ntot*NVfields);
  o_Utilde  = platform.malloc<dfloat>(Ntot*NVfields);
  o_Ustar   = platform.malloc<dfloat>(Ntot*NVfields);
  o_flowRhs = platform.malloc<dfloat>(Ntot*NVfields);
  o_rhsP    = platform.malloc<dfloat>(Ntot);
  o_dP      = platform.malloc<dfloat>(Ntot);
  if (pressureVariable) {
    o_irho = platform.malloc<dfloat>(Ntot);
    o_dPL  = platform.malloc<dfloat>(Ntot);
    o_GdP  = platform.malloc<dfloat>(Ntot*NVfields);
    varPressure.o_irho = o_irho;
  }
  o_S8      = platform.malloc<dfloat>(Ntot*NSfields);
  o_gradMu  = platform.malloc<dfloat>(Ntot*NVfields);
  s8TraceHalo = mesh.HaloTraceSetup(NSfields);

  std::string oklFilePrefix = DMPS "/okl/";
  std::string suffix = mesh.elementSuffix();
  std::string fileName = oklFilePrefix + "mpsFlow.okl";
  propertiesKernel   = platform.buildKernel(fileName, "mpsProperties", kernelInfo);
  flowRhsKernel      = platform.buildKernel(fileName, "mpsFlowRhs", kernelInfo);
  combine3Kernel     = platform.buildKernel(fileName, "mpsCombine3", kernelInfo);
  normalizeKernel    = platform.buildKernel(fileName, "mpsNormalize", kernelInfo);
  surfaceForceKernel = platform.buildKernel(fileName, "mpsSurfaceForce", kernelInfo);
  surfaceForceSubcellKernel = platform.buildKernel(fileName, "mpsSurfaceForceSubcell" + suffix, kernelInfo);
  filterKernel       = platform.buildKernel(fileName, "mpsFilter" + suffix, kernelInfo);

  // 1D modal filter F = V diag(sigma) V^{-1}, top mode(s) above kc = N-1 attenuated by alpha
  {
    const int Nq = mesh.Nq;
    memory<dfloat> V; mesh.Vandermonde1D(mesh.N, mesh.gllz, V);
    memory<dfloat> Vi(Nq*Nq); for (int n=0;n<Nq*Nq;++n) Vi[n] = V[n];
    linAlg_t::matrixInverse(Nq, Vi);
    const int kc = std::max(0, mesh.N-1);
    memory<dfloat> F(Nq*Nq);
    for (int i=0;i<Nq;++i)
      for (int j=0;j<Nq;++j) {
        dfloat s = 0.0;
        for (int k=0;k<Nq;++k) {
          dfloat sig = 1.0;
          if (k > kc) { const dfloat r = (dfloat)(k-kc)/(mesh.N-kc); sig = 1.0 - filterStrength*r*r; }
          s += V[i*Nq+k]*sig*Vi[k*Nq+j];
        }
        F[i*Nq+j] = s;
      }
    o_filter1D = platform.malloc<dfloat>(F);
  }
  fileName = oklFilePrefix + "mpsViscous" + suffix + ".okl";
  viscousGradKernel = platform.buildKernel(fileName, "mpsViscousGrad" + suffix, kernelInfo);
  viscousDivKernel  = platform.buildKernel(fileName, "mpsViscousDiv" + suffix, kernelInfo);
  curvatureKernel   = platform.buildKernel(fileName, "mpsCurvature" + suffix, kernelInfo);
  wallBlendKernel = platform.buildKernel(fileName, "mpsWallBlend", kernelInfo);
  curvatureLSQKernel = platform.buildKernel(fileName, "mpsCurvatureLSQ" + suffix, kernelInfo);
  contactAngleKernel = platform.buildKernel(std::string(DMPS "/okl/") + "mpsContactAngle" + suffix + ".okl",
                                            "mpsContactAngle" + suffix, kernelInfo);
  o_gllz = platform.malloc<dfloat>(mesh.gllz);

  // Navier slip at walls (WALL SLIP LENGTH): tangential velocity components of wall faces become Robin faces
  if (wallSlipLength > 0.0) {
    LIBP_ABORT("mps: WALL SLIP LENGTH needs IPDG velocity", flow.vDisc_c0);
    LIBP_ABORT("mps: WALL SLIP LENGTH is implemented for quadrilaterals and hexahedra only (Robin term in ellipticAxIpdgQuad2D/Hex3D)",
               mesh.elementType!=Mesh::QUADRILATERALS && mesh.elementType!=Mesh::HEXAHEDRA);
    wallSlipWidth = -1.0;
    if (settings.compareSetting("WALL SLIP REGION", "CONTACT")) {
      settings.getSetting("WALL SLIP CONTACT WIDTH", wallSlipWidth);
      wallSlipWidth *= propertyEps;
    }
    wallNavierKernel = platform.buildKernel(std::string(DMPS "/okl/") + "mpsWallNavier.okl", "mpsWallNavier", kernelInfo);
    // local viscosity in the Navier stress: correction of the explicit viscous remainder
    if (explicitViscous)
      wallNavierStressKernel = platform.buildKernel(std::string(DMPS "/okl/") + "mpsWallNavier.okl", "mpsWallNavierStress", kernelInfo);
    o_EToBnav0 = platform.malloc<int>(mesh.EToB);
    WallNavierSlip();
    if (mesh.rank==0) printf("mps: Navier slip at walls, slip length %g, %s\n", wallSlipLength,
                             wallSlipWidth < 0.0 ? "all wall faces" : "wall faces near contact lines");
  }

  // backflow stabilization of the outflow boundary (OUTFLOW BACKFLOW STABILIZATION)
  settings.getSetting("OUTFLOW BACKFLOW STABILIZATION", outflowBackflowBeta);
  if (outflowBackflowBeta > 0.0) {
    outflowBackflowKernel = platform.buildKernel(std::string(DMPS "/okl/") + "mpsOutflowBackflow.okl", "mpsOutflowBackflow", kernelInfo);
    if (mesh.rank==0) printf("mps: outflow backflow stabilization, beta %g\n", outflowBackflowBeta);
  }

  // subcycling: the ins subcycle advection kernels (advecting velocity Ue, advected field U)
  if (advectionSubcycles > 0) {
    properties_t subInfo = kernelInfo;
    const int maxNodes = std::max(mesh.Np, mesh.Nfp*mesh.Nfaces);
    subInfo["defines/" "p_maxNodes"] = maxNodes;
    subInfo["defines/" "p_NblockV"] = std::max(1, 256/mesh.Np);
    subInfo["defines/" "p_NblockS"] = std::max(1, 256/maxNodes);
    const std::string subFile = std::string(DMPS "/../ins/okl/") + "insSubcycleAdvection" + suffix + ".okl";
    subAdvVolumeKernel  = platform.buildKernel(subFile, "insSubcycleAdvectionVolume" + suffix, subInfo);
    subAdvSurfaceKernel = platform.buildKernel(subFile, "insSubcycleAdvectionSurface" + suffix, subInfo);
    const dlong NUs = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np*NVfields;
    o_Usub   = platform.malloc<dfloat>(3*NUs);
    o_Ue     = platform.malloc<dfloat>(NUs);
    o_subRes = platform.malloc<dfloat>(NUs);
    o_subRhs = platform.malloc<dfloat>(NUs);
  }

  flowStep = 0;
  flowShift = 0;
  lsFlowT0 = 0.0; lsFlowDt = 0.0; NlsSubsteps = 0;
  NiterU = NiterV = NiterP = 0;
}

// rho, mu, H from phi; curvature kappa = div(grad phi/|grad phi|) and the surface force
// sigma kappa grad G with the same DG gradient as the pressure (balanced force), G the
// density weighted Heaviside (the force sits on the heavy side and f/rho does not blow
// up in the light phase at large density ratios)
// Navier slip: Robin type for the tangential velocity components of wall faces (all, or near contact lines)
void mps_t::WallNavierSlip(){
  if (wallSlipLength <= 0.0) return;
  if (mesh.dim==3)
    wallNavierKernel(mesh.Nelements, wallSlipWidth, o_EToBnav0, mesh.o_vmapM, mesh.o_sgeo, o_phi,
                     mesh.o_EToB, flow.uSolver.o_EToB, flow.vSolver.o_EToB, flow.wSolver.o_EToB);
  else
    wallNavierKernel(mesh.Nelements, wallSlipWidth, o_EToBnav0, mesh.o_vmapM, mesh.o_sgeo, o_phi,
                     mesh.o_EToB, flow.uSolver.o_EToB, flow.vSolver.o_EToB);
}

void mps_t::UpdateProperties(const dfloat T){

  if (wallSlipWidth >= 0.0) WallNavierSlip();   // the contact line region moves

  const dlong N = mesh.Nelements*mesh.Np;
  propertiesKernel(N, densityScaling, harmonicDensity, o_propEps, rhoIn, rhoOut, muIn, muOut, o_phi, o_rho, o_mu, o_Hf, o_Gf);

  // mean density for GRAVITY MEAN DENSITY: (int rho) / |Omega| with the mass matrix weights
  if (gravityMeanDensity) {
    if (domainVolume <= 0.0) {
      deviceMemory<dfloat> o_one = platform.reserve<dfloat>(N);
      platform.linAlg().set(N, (dfloat)1.0, o_one);
      domainVolume = platform.linAlg().innerProd(N, o_one, mesh.o_wJ, mesh.comm);
    }
    rhoMean = platform.linAlg().innerProd(N, o_rho, mesh.o_wJ, mesh.comm)/domainVolume;
  }

  if (pressureVariable) inverseKernel(N, o_rho, o_irho);

  // viscosity gradient for the (grad u)^T grad mu term
  flow.Gradient(1.0, o_mu, 0.0, o_gradMu, T);

  const dlong Ntot = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np;
  if (sigma != 0.0) {
    // normals and curvature; the divergence uses the interior trace on boundary faces
    // (a 90 degree contact angle) instead of the ins wall velocity condition
    if (curvatureLSQ) {
      platform.linAlg().set(Ntot, (dfloat)0.0, o_kappa);
      // the fit uses the face neighbours, also those on other ranks: full element halo of phi, halo coordinates
      mesh.halo.Exchange(o_phi, mesh.Np);
      const dlong NeT = mesh.Nelements + mesh.totalHaloPairs;
      if (mesh.dim==3)
        curvatureLSQKernel(NbandElements, o_bandElements, NeT, o_EToE, o_elementLayer,
                           o_xh, o_yh, o_zh, mesh.o_EToB, mesh.o_vmapM, mesh.o_sgeo, mesh.o_vgeo, mesh.o_D,
                           curvatureWallMirror, cosContactAngle, curvatureMirrorWeight,
                           hmin, kappaMax, curvatureNbrWeight, o_phi, o_kappa);
      else
        curvatureLSQKernel(NbandElements, o_bandElements, NeT, o_EToE, o_elementLayer,
                           o_xh, o_yh, mesh.o_EToB, mesh.o_vmapM, mesh.o_sgeo, curvatureWallMirror, cosContactAngle, curvatureMirrorWeight,
                           hmin, kappaMax, curvatureNbrWeight, o_phi, o_kappa);
    } else {
      flow.Gradient(1.0, o_phi, 0.0, o_gradPhi, T);
      normalizeKernel(mesh.Nelements, o_gradPhi);
      flow.vTraceHalo.Exchange(o_gradPhi, 1);
      curvatureKernel(mesh.Nelements, mesh.o_vgeo, mesh.o_sgeo, mesh.o_D,
                      mesh.o_vmapP, mesh.o_EToB, kappaMax, o_gradPhi, o_kappa);
    }

    flow.Gradient(1.0, o_Gf, 0.0, o_Fst, T);
    // thin structures: gradient of G on the subcell nodes instead of the DG gradient
    if (surfaceForceSubcell)
      surfaceForceSubcellKernel(mesh.Nelements, surfaceForceSubcellThr, mesh.o_vgeo, o_gllz, o_kappa, o_Gf, o_Fst, o_stFlag);
    surfaceForceKernel(mesh.Nelements, sigma, o_kappa, o_Fst);
  } else {
    platform.linAlg().set(Ntot*NVfields, (dfloat)0.0, o_Fst);
  }
}

void mps_t::ViscousRemainder(deviceMemory<dfloat>& o_Uin, deviceMemory<dfloat>& o_Vout, const dfloat T){

  flow.vTraceHalo.Exchange(o_Uin, 1);
  viscousGradKernel(mesh.Nelements, mesh.o_vgeo, mesh.o_sgeo, mesh.o_D,
                    mesh.o_vmapM, mesh.o_vmapP, mesh.o_EToB, T,
                    mesh.o_x, mesh.o_y, mesh.o_z, nu0, o_mu, o_Uin, o_S8);
  s8TraceHalo.Exchange(o_S8, 1);
  viscousDivKernel(mesh.Nelements, mesh.o_vgeo, mesh.o_sgeo, mesh.o_D,
                   mesh.o_vmapP, mesh.o_EToB, nu0, o_rho, o_gradMu, o_S8, o_Vout);
  if (wallSlipLength > 0.0 && wallNavierStressKernel.isInitialized())
    wallNavierStressKernel(mesh.Nelements, (dfloat)(1.0/wallSlipLength), nu0, o_EToBnav0, mesh.o_EToB,
                           mesh.o_sgeo, o_rho, o_mu, o_S8, o_Uin, o_Vout);
}

// One step of the JCP 2019 splitting (eq. 17) with variable density, Dodd & Ferrante
// pressure force grad p/rho0 + (1/rho - 1/rho0) grad p~:
//  (a) explicit: rhs = sum b_i U/dt + sum a_i F(U) + V(u~) + g + Fst/rho - (1/rho - s/rho0) grad p~
//  (b) gamma U* - nu0 Lap U* = rhs                     (ins velocity Helmholtz, nu0)
//  INCREMENTAL (s = 0, default; p~ = p^n, as the first order pressure increment of
//  JCP 2019 -- with p~ = 2p^n - p^{n-1} this form is unstable):
//  (c) -Lap dp = -(gamma rho0) div U*,  p = p~ + dp
//  (d) U = U* - (1/(gamma rho0)) grad dp
//  Pressure iterations (INCREMENTAL): (a)-(d) are repeated with p~ = the latest pressure
//  until ||p - p~|| is small, which removes the split error (1/rho0 - 1/rho) grad(p - p~)
//  (each pass contracts it by about 1 - rho0/rho_max, so it helps most at moderate
//  density ratios). Advection, the viscous remainder and the surface force are kept.
//  DODD-FERRANTE (s = 1, testing only): in this velocity-first order U* already meets
//  the wall condition, so the full pressure gets dp/dn = 0 at walls instead of the
//  physical rho g.n (Saini et al. solve the pressure before the viscous step and use
//  the consistent Neumann condition, their eq. 74); an O(1) wall error results.
//  (c) -Lap p = -(gamma rho0) div U*
//  (d) U = U* - (1/(gamma rho0)) grad p
void mps_t::FlowStep(const dfloat time, const dfloat _dt){

  const dlong Ntot = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np;
  const dlong NU = Ntot*NVfields;
  const int order = std::min(flowOrder, flowStep+1);
  const dfloat *a = extA[order-1];
  const dfloat *b = bdfB[order-1];
  const dfloat T = time + _dt;

  // wall audit (env MPS_WALLAUDIT = step interval, diagnostic only): tangential wall-node contributions of each
  // explicit and split stage, max over wall face nodes in the dense phase (phi < 0), as velocity increments
  static const int auditEvery = getenv("MPS_WALLAUDIT") ? atoi(getenv("MPS_WALLAUDIT")) : 0;
  const bool audit = auditEvery > 0 && (flowStep % auditEvery == 0) && mesh.size==1;
  std::vector<dlong> aNode; std::vector<int> aComp;
  std::string aLine;
  if (audit) {
    memory<dfloat> ph(mesh.Nelements*mesh.Np);
    o_phi.copyTo(ph, mesh.Nelements*mesh.Np);
    for (dlong e=0;e<mesh.Nelements;++e)
      for (int f=0;f<mesh.Nfaces;++f) {
        const int bc = mesh.EToB[e*mesh.Nfaces+f];
        if (bc!=1 && bc!=4 && bc!=5) continue;
        for (int n=0;n<mesh.Nfp;++n) {
          const dlong sk = (e*mesh.Nfaces+f)*mesh.Nfp+n;
          const dlong id = mesh.vmapM[sk];
          if (ph[id] >= 0.0) continue;
          const dfloat nx = mesh.sgeo[sk*mesh.Nsgeo+mesh.NXID], ny = mesh.sgeo[sk*mesh.Nsgeo+mesh.NYID];
          aNode.push_back(id); aComp.push_back(std::abs(ny) >= std::abs(nx) ? 0 : 1);
        }
      }
  }
  // max |scale*V_t| (V velocity-shaped, element-major), optionally times 1/rho (irho) or minus o_Ref
  auto auditMax = [&](const char* tag, deviceMemory<dfloat>& o_V, dfloat scale, bool irho, deviceMemory<dfloat>* o_Ref) {
    if (!audit) return;
    const dlong NV = NVfields*mesh.Nelements*mesh.Np;
    memory<dfloat> V(NV), R(o_Ref ? NV : 1), r(irho ? mesh.Nelements*mesh.Np : 1);
    o_V.copyTo(V, NV);
    if (o_Ref) o_Ref->copyTo(R, NV);
    if (irho)  o_rho.copyTo(r, mesh.Nelements*mesh.Np);
    dfloat m = 0;
    for (size_t q=0;q<aNode.size();++q) {
      const dlong e = aNode[q]/mesh.Np, n = aNode[q]%mesh.Np;
      const dlong id = e*mesh.Np*NVfields + aComp[q]*mesh.Np + n;
      dfloat v = V[id] - (o_Ref ? R[id] : 0.0);
      if (irho) v /= r[aNode[q]];
      m = std::max(m, std::abs(scale*v));
    }
    char buf[64]; snprintf(buf, sizeof(buf), " %s %.3e", tag, m); aLine += buf;
  };
  // copy of a velocity-shaped field before a stage
  deviceMemory<dfloat> o_aPrev;
  if (audit) o_aPrev = platform.reserve<dfloat>(NVfields*Ntot);

  // history slices: U^{n-i} and F(U^{n-i})
  deviceMemory<dfloat> U0 = o_Uhist + ((flowShift+0)%3)*NU;
  deviceMemory<dfloat> U1 = o_Uhist + ((flowShift+1)%3)*NU;
  deviceMemory<dfloat> U2 = o_Uhist + ((flowShift+2)%3)*NU;
  deviceMemory<dfloat> N0 = o_Nhist + ((flowShift+0)%3)*NU;
  deviceMemory<dfloat> N1 = o_Nhist + ((flowShift+1)%3)*NU;
  deviceMemory<dfloat> N2 = o_Nhist + ((flowShift+2)%3)*NU;

  // advection: explicit EXT (N^{n-i} histories) or OIFS subcycling (u~_i in the BDF sum, no N term)
  MPS_PROF("other");
  if (advectionSubcycles > 0)
    SubcycleAdvection(time, _dt, order);
  else
    flow.Advection(1.0, U0, 0.0, N0, time);
  MPS_PROF("flow: advection");
  const dlong NUs = NU;
  deviceMemory<dfloat> B0 = (advectionSubcycles > 0) ? o_Usub + 0*NUs : U0;
  deviceMemory<dfloat> B1 = (advectionSubcycles > 0) ? o_Usub + 1*NUs : U1;
  deviceMemory<dfloat> B2 = (advectionSubcycles > 0) ? o_Usub + 2*NUs : U2;
  const dfloat ea0 = (advectionSubcycles > 0) ? 0.0 : a[0];
  const dfloat ea1 = (advectionSubcycles > 0) ? 0.0 : a[1];
  const dfloat ea2 = (advectionSubcycles > 0) ? 0.0 : a[2];

  // extrapolated velocity and the explicit viscous remainder at t^{n+1}
  combine3Kernel(NU, a[0], U0, a[1], U1, a[2], U2, o_Utilde);
  MPS_PROF("flow: extrapolation");
  if (explicitViscous)
    ViscousRemainder(o_Utilde, o_Visc, T);
  else
    platform.linAlg().set(NU, (dfloat)0.0, o_Visc);
  MPS_PROF("flow: viscous remainder");
  // outflow traction beta (u.n)_- u (extrapolated u), lifted into the explicit forcing
  if (outflowBackflowBeta > 0.0)
    outflowBackflowKernel(mesh.Nelements, outflowBackflowBeta, mesh.o_EToB, mesh.o_vmapM, mesh.o_sgeo, o_Utilde, o_Visc);

  // extrapolated pressure
  if (pressureOrder==2 && flowStep>0)
    combine3Kernel(Ntot, 2.0, flow.o_p, -1.0, o_pPrev, 0.0, o_pPrev, o_pTilde);
  else
    o_pTilde.copyFrom(flow.o_p);

  const dfloat sRho0 = pressureIncremental ? 0.0 : 1.0/rho0;
  const dfloat gamma = b[0]/_dt;
  if (audit) {
    auditMax("Utilde", o_Utilde, 1.0, false, nullptr);
    if (advectionSubcycles == 0) auditMax("adv", N0, (dfloat)(1.0/gamma), false, nullptr);
    auditMax("visc", o_Visc, (dfloat)(1.0/gamma), false, nullptr);
    flow.Gradient(1.0, o_pTilde, 0.0, o_GP, T);
    auditMax("gradp/rho", o_GP, (dfloat)(1.0/gamma), true, nullptr);
  }
  const dfloat c = 1.0/(gamma*rho0);
  const int maxPasses = (pressureIncremental && !pressureVariable) ? pressureIterations : 1;

  for (int pass=0;pass<maxPasses;++pass) {

    // p~ from the previous pass
    if (pass>0) o_pTilde.copyFrom(o_Pnew);
    MPS_PROF("other");
    flow.Gradient(1.0, o_pTilde, 0.0, o_GP, T);
    MPS_PROF("flow: pressure gradient");

    flowRhsKernel(mesh.Nelements, _dt, b[1], b[2], b[3], ea0, ea1, ea2,
                  B0, B1, B2, N0, N1, N2,
                  o_Visc, o_GP, o_Fst, o_rho, sRho0, gravX, gravY, gravZ, rhoMean,
                  driveX, driveY, driveZ, o_flowRhs);

    // velocity Helmholtz with the constant nu0 of the ins solver
    if (pass==0) o_Ustar.copyFrom(o_Utilde);
    MPS_PROF("flow: rhs");
    flow.VelocitySolve(o_Ustar, o_flowRhs, gamma, T);
    MPS_PROF("flow: velocity solves");
    NiterU = flow.NiterU; NiterV = flow.NiterV; if (mesh.dim==3) NiterW = flow.NiterW;
    // implicit variable viscosity: correct U* from the explicit V(u~) to V(U*)
    if (viscousImplicit) ImplicitViscousSolve(o_Ustar, gamma, T);
    if (audit && pass==0) { auditMax("U*", o_Ustar, 1.0, false, nullptr); o_aPrev.copyFrom(o_Ustar, NU); }

    // constant coefficient pressure (increment) solve: -Lap p = -(gamma rho0) div U*
    MPS_PROF("other");
    flow.Divergence(-1.0, o_Ustar, 0.0, o_rhsP, T);
    o_Pnew.copyFrom(o_pTilde);
    MPS_PROF("flow: divergence");
    if (pressureVariable) {
      // -div((1/rho) grad dp) = -gamma div U*: mass weighted local rhs, gather, solve
      const dlong Nloc = mesh.Nelements*mesh.Np;
      deviceMemory<dfloat> o_rhsL = platform.reserve<dfloat>(Nloc);
      massWeightKernel(Nloc, gamma, mesh.o_wJ, o_rhsP, o_rhsL);
      deviceMemory<dfloat> o_Grhs = platform.reserve<dfloat>(varPressure.Ndofs+varPressure.Nhalo);
      deviceMemory<dfloat> o_Gdp  = platform.reserve<dfloat>(varPressure.Ndofs+varPressure.Nhalo);
      varPressure.ogsMasked.Gather(o_Grhs, o_rhsL, 1, ogs::Add, ogs::Trans);
      platform.linAlg().set(varPressure.Ndofs+varPressure.Nhalo, (dfloat)0.0, o_Gdp);
      NiterP = varPressure.Solve(flow.pLinearSolver, o_Gdp, o_Grhs, flow.presTOL, 5000, 0);
      varPressure.ogsMasked.Scatter(o_dPL, o_Gdp, 1, ogs::NoTrans);
      o_Gdp.free(); o_Grhs.free(); o_rhsL.free();
      // p = p~ + dp, U = U* - (1/gamma)(1/rho) grad dp
      platform.linAlg().axpy(Nloc, (dfloat)1.0, o_dPL, (dfloat)1.0, o_Pnew);
      flow.Gradient(1.0, o_dPL, 0.0, o_GdP, T);
      varProjectKernel(mesh.Nelements, (dfloat)(1.0/gamma), o_irho, o_GdP, o_Ustar);
    } else if (pressureIncremental)
      flow.PressureIncrementSolve(o_Pnew, o_rhsP, c, T, _dt);
    else
      flow.PressureSolve(o_Pnew, o_rhsP, c, T);
    if (!pressureVariable) NiterP = flow.NiterP;
    NpressureIters = pass+1;
    MPS_PROF("flow: pressure solve");

    if (maxPasses > 1) {
      const dlong Nloc = mesh.Nelements*mesh.Np;
      combine3Kernel(Nloc, 1.0, o_Pnew, -1.0, o_pTilde, 0.0, o_pTilde, o_dP);
      const dfloat d2 = platform.linAlg().innerProd(Nloc, o_dP, o_dP, mesh.comm);
      const dfloat p2 = platform.linAlg().innerProd(Nloc, o_Pnew, o_Pnew, mesh.comm);
      pressureIterationChange = (p2 > 0.0) ? sqrt(d2/p2) : sqrt(d2);
      if (pressureIterationChange < pressureIterationTol) break;
    }
  }


  // projection (done above for the variable coefficient pressure)
  if (!pressureVariable) {
    flow.Gradient(-c, o_Pnew, 1.0, o_Ustar, T);
    if (pressureIncremental)
      flow.Gradient( c, o_pTilde, 1.0, o_Ustar, T);
  }

  if (audit) { auditMax("dproj", o_Ustar, 1.0, false, &o_aPrev); o_aPrev.copyFrom(o_Ustar, NU); }

  // under-relaxed pressure update p = p~ + theta (p - p~); the velocity keeps the full projection
  if (pressureIncremental && pressureRelaxation != 1.0)
    combine3Kernel(Ntot, pressureRelaxation, o_Pnew, 1.0 - pressureRelaxation, o_pTilde, 0.0, o_pTilde, o_Pnew);

  // divergence and continuity penalty of the projected velocity (ins option; on by default with IPDG velocity)
  MPS_PROF("flow: projection");
  flow.PenaltyStep(o_Ustar, _dt);
  MPS_PROF("flow: div/continuity penalty");
  if (audit) { auditMax("dpen", o_Ustar, 1.0, false, &o_aPrev); o_aPrev.copyFrom(o_Ustar, NU); }

  // modal filter of the new velocity (spectral-vanishing-viscosity-like stabilization)
  if (filterStrength > 0.0) filterKernel(mesh.Nelements, o_filter1D, o_Ustar);
  if (audit) {
    auditMax("dfilt", o_Ustar, 1.0, false, &o_aPrev);
    auditMax("Unew", o_Ustar, 1.0, false, nullptr);
    printf("wallaudit t %.5f nodes %d%s\n", T, (int)aNode.size(), aLine.c_str());
  }

  // rotate histories: U^{n+1} goes to the slot of U^{n-2}
  MPS_PROF("other");
  U2.copyFrom(o_Ustar, NU);
  // the history keeps valid trace halos: the level set stage velocity is a combination of U^n and U^{n-1} over the
  // halo too, so it needs no exchange of its own (one exchange per step instead of one per level set stage)
  flow.vTraceHalo.Exchange(U2, 1);
  flowShift = (flowShift+2)%3;
  MPS_PROF("flow: history + velocity exchange");
  flow.o_u.copyFrom(o_Ustar, NU);
  o_pPrev.copyFrom(flow.o_p);
  flow.o_p.copyFrom(o_Pnew);

  flowStep++;
}

void mps_t::RunFlow(){

  dfloat startTime, finalTime;
  settings.getSetting("START TIME", startTime);
  settings.getSetting("FINAL TIME", finalTime);

  // level set and band
  levelSetInitialKernel(mesh.Nelements, startTime, mesh.o_x, mesh.o_y, mesh.o_z, o_phi);
  BandBuild(true);
  if (reinitEnabled && reinitInitial) Reinitialize();
  if (massCorrection) { dfloat Lint; MassIntegrals(0.0, massTarget, Lint); }
  MarkElements(o_phi);

  // flow initial condition (ins data macros), all history levels equal
  flow.initialConditionKernel(mesh.Nelements, startTime, mesh.o_x, mesh.o_y, mesh.o_z,
                              nu0, flow.o_u, flow.o_p);
  const dlong NU = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np*NVfields;
  flow.vTraceHalo.Exchange(flow.o_u, 1);            // valid trace halos in the history (see FlowStep)
  for (int i=0;i<3;++i) (o_Uhist + i*NU).copyFrom(flow.o_u, NU);
  o_pPrev.copyFrom(flow.o_p);

  // restart (RESTART FILE): flow state from the checkpoint; the level set from it too, or from the initial condition
  // above (RESTART LEVEL SET INITIAL, e.g. bubbles added to a single-phase flow)
  int restartStep = 0;
  const bool restarted = ReadCheckpoint(startTime, restartStep);
  if (restarted)                                     // checkpoints of older versions may carry stale halos
    for (int i=0;i<3;++i) { deviceMemory<dfloat> Ui = o_Uhist + i*NU; flow.vTraceHalo.Exchange(Ui, 1); }
  if (restarted && !settings.compareSetting("RESTART LEVEL SET", "INITIAL") && !restoredBand) {
    BandBuild(true);
    MarkElements(o_phi);
  }

  UpdateProperties(startTime);

  // time step: given, or advective CFL and the capillary limit (Brackbill et al.)
  dfloat cfl = 1.0;
  settings.getSetting("CFL NUMBER", cfl);
  // a restart keeps the step of the run it continues (the BDF/EXT histories assume it), unless TIME STEP is given; a
  // different step restarts the scheme at first order
  if (restarted && flowDt <= 0.0) flowDt = restartDt;
  if (restarted && std::fabs(flowDt - restartDt) > 1e-12*restartDt) flowStep = 0;
  if (flowDt <= 0.0) {
    // ins wave speed estimate already carries the 1/h scaling
    dfloat vmax = std::max(flow.MaxWaveSpeed(flow.o_u, startTime), (dfloat)(1.0/hmin));
    flowDt = cfl/(vmax*(mesh.N+1.)*(mesh.N+1.));
    if (advectionSubcycles > 0) flowDt *= advectionSubcycles;   // advection is subcycled
    if (sigma > 0.0) {
      const dfloat hN = hmin/mesh.N;
      flowDt = std::min(flowDt, (dfloat)sqrt((rhoIn+rhoOut)*hN*hN*hN/(4.0*M_PI*sigma)));
    }
  }
  dt = flowDt;

  if (mesh.rank==0)
    printf("two-phase flow: rho in/out %g/%g, mu in/out %g/%g, sigma %g, g (%g,%g,%g), rho0 %g, nu0 %g, dt %g, %s split, p~ order %d, EXT/BDF order %d\n",
           rhoIn, rhoOut, muIn, muOut, sigma, gravX, gravY, gravZ, rho0, nu0, flowDt,
           pressureIncremental ? "incremental" : "Dodd-Ferrante", pressureOrder, flowOrder);

  dfloat outputInterval;
  settings.getSetting("OUTPUT INTERVAL", outputInterval);

  dfloat time = startTime;
  int tstep = restarted ? restartStep : 0;
  // Outputs, checkpoints and probes lie on fixed grids t0 + k*interval (t0 = START TIME of the setting). A restarted run
  // continues them: outputs k = 0..kDone (t_k <= restart time) were written by the run it continues (an output is written
  // before a checkpoint of the same step), so the report counter (.tri index) and the frame counter continue from
  // kDone+1 and the next output is at t_{kDone+1}, also when the checkpoint was written at an arbitrary time (CHECKPOINT
  // WALLTIME). No report is written at the restart time itself.
  dfloat gridStart = 0.0;
  settings.getSetting("START TIME", gridStart);
  auto nextOnGrid = [&](const dfloat t, const dfloat iv) {
    const dfloat k = std::floor((t - gridStart)/iv + 1e-6);
    return gridStart + (k + 1.0)*iv;
  };
  if (restarted) {
    int stride = 1;
    settings.getSetting("OUTPUT FILE STRIDE", stride);
    const int kDone = (int)std::floor((time - gridStart)/outputInterval + 1e-6);
    NreportCalls = kDone + 1;
    outputFrame = (NreportCalls + std::max(1, stride) - 1)/std::max(1, stride);
  }

  // checkpoints every CHECKPOINT INTERVAL (and at the end); CHECKPOINT WALLTIME [h]: write one and stop when the wall
  // time of this run exceeds it (jobs with a time limit)
  dfloat checkpointInterval = 0.0, checkpointWalltime = 0.0;
  settings.getSetting("CHECKPOINT INTERVAL", checkpointInterval);
  settings.getSetting("CHECKPOINT WALLTIME", checkpointWalltime);
  dfloat checkpointTime = restarted ? nextOnGrid(time, checkpointInterval) : time + checkpointInterval;
  const double wall0 = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
  bool wallStop = false;
  int lastCheckpointStep = -1;
  if (!restarted) Report(time, tstep);
  dfloat outputTime = restarted ? nextOnGrid(time, outputInterval) : time + outputInterval;
  const dfloat tol = 1e-10*flowDt;

  // probes (PROBE FILE): located once, written every PROBE INTERVAL
  ProbeSetup();
  ProbeOutput(time);
  if (!restarted) ProfileOutput(time);
  dfloat probeTime = (restarted && probeInterval > 0.0) ? nextOnGrid(time, probeInterval) : time + probeInterval;

  // performance run: TIMING WARMUP STEPS untimed steps, then TIMING STEPS timed ones, no output in between. The wall
  // clock is read after a device synchronization and a barrier, around the level set part (advection, reinitialization,
  // mass correction, band update, properties) and the flow step; setup, kernel compilation and output are excluded.
  int timingSteps = 0, timingWarmup = 10;
  settings.getSetting("TIMING STEPS", timingSteps);
  settings.getSetting("TIMING WARMUP STEPS", timingWarmup);
  const bool timing = (timingSteps > 0);
  auto syncClock = [&]() {
    platform.device.finish();
    comm.Barrier();
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
  };
  double tLevelSet = 0.0, tFlow = 0.0, sumBand = 0.0, sumP = 0.0, sumU = 0.0, sumV = 0.0, sumW = 0.0, sumLS = 0.0;
  int NreinitsT0 = 0, Ntimed = 0;
  double tA = 0.0, tB = 0.0;

  while (timing ? (tstep < timingWarmup + timingSteps) : (time < finalTime - tol)) {

    const bool timed = timing && (tstep >= timingWarmup);
    if (timed && Ntimed == 0) NreinitsT0 = Nreinits;
    if (timed) tA = syncClock();
    mpsprof::active() = timed; mpsprof::last() = tA;

    // level set first, then properties at t^{n+1}, then the flow (Saini et al., Alg. 1)
    if (levelSetMotion == 2) {
      LevelSetAdvance(time, flowDt, tstep+1);
      // local reinitialization of the wall elements with the contact angle (ghost condition through the LSQ mirror)
      // (collective: the band count is global, a rank without band elements still takes part)
      hlong nbG = (wallReinit && (tstep+1) % wallReinitInterval == 0) ? NbandElements : 0;
      if (wallReinit && (tstep+1) % wallReinitInterval == 0) comm.Allreduce(nbG, Comm::Sum);
      if (nbG > 0) {
        WallRedistance();
        if (massCorrection) MassCorrection();
        BandCheck();
      }
      // level set contact angle correction in wall elements near the contact line
      if (contactAngleModel==1 && NbandElements)
        contactAngleKernel(NbandElements, o_bandElements, o_elementLayer, mesh.o_EToB, mesh.o_vgeo,
                           mesh.o_sgeo, mesh.o_D, o_gllz, cosContactAngle,
                           (dfloat)sin(contactAngle*M_PI/180.0), o_phi);
      MPS_PROF("ls: wall reinit/contact angle");
      UpdateProperties(time + flowDt);
      MPS_PROF("properties (rho, mu, grad mu, surface force)");
    } else if (levelSetMotion == 0) {
      LIBP_ABORT("mps: use LEVEL SET MOTION STATIC or FLOW with TWO PHASE FLOW", true);
    }

    if (timed) tB = syncClock();
    if (timed && mpsprof::active()) { mpsprof::acc()["(barrier wait)"] += tB - mpsprof::last(); mpsprof::last() = tB; }

    FlowStep(time, flowDt);
    time += flowDt;
    tstep++;

    if (timed) {
      MPS_PROF("other");
      const double tC = syncClock();
      if (mpsprof::active()) mpsprof::acc()["(barrier wait)"] += tC - mpsprof::last();
      mpsprof::active() = false;
      tLevelSet += tB - tA;
      tFlow += tC - tB;
      hlong nb = NbandElements;
      comm.Allreduce(nb, Comm::Sum);
      sumBand += (double)nb;
      sumP += NiterP; sumU += NiterU; sumV += NiterV; sumW += NiterW; sumLS += NlsSubsteps;
      Ntimed++;
    }

    // flag slow pressure solves; stop (with a final snapshot) once the solver hits its limit
    if (NiterP >= 1000 && mesh.rank==0)
      printf("   %.5f (%6d): pressure solve took %d iterations (U %d, V %d)\n",
             time, tstep, NiterP, NiterU, NiterV);
    if (NiterP >= 5000) {
      Report(time, tstep);
      LIBP_FORCE_ABORT("mps: pressure solver did not converge in 5000 iterations");
    }

    if (!timing && !probes.empty() && time >= probeTime - tol) {
      ProbeOutput(time);                                   // once per step, also when PROBE INTERVAL < dt
      while (probeTime <= time + tol) probeTime += probeInterval;
    }

    if (!timing && time >= outputTime - tol) {
      Report(time, tstep);
      ProfileOutput(time);
      outputTime += outputInterval;
    }

    if (!timing && checkpointInterval > 0.0 && time >= checkpointTime - tol) {
      WriteCheckpoint(time, tstep);
      lastCheckpointStep = tstep;
      while (checkpointTime <= time + tol) checkpointTime += checkpointInterval;
    }
    if (!timing && checkpointWalltime > 0.0) {
      int stop = (std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count() - wall0
                  > 3600.0*checkpointWalltime) ? 1 : 0;
      comm.Allreduce(stop, Comm::Max);        // the same decision on every rank
      if (stop) {
        if (mesh.rank==0) printf("%10.5f (%6d): CHECKPOINT WALLTIME reached, stopping\n", time, tstep);
        WriteCheckpoint(time, tstep);
        wallStop = true;
        break;
      }
    }
  }

  // final checkpoint (also lets a later run continue past FINAL TIME)
  if (!timing && !wallStop && checkpointInterval > 0.0 && lastCheckpointStep != tstep) WriteCheckpoint(time, tstep);

  if (timing) {
    Report(time, tstep);
    hlong Kg = mesh.Nelements, Kmax = mesh.Nelements, Kmin = mesh.Nelements;
    comm.Allreduce(Kg, Comm::Sum);
    comm.Allreduce(Kmax, Comm::Max);
    comm.Allreduce(Kmin, Comm::Min);
    if (mesh.rank==0 && Ntimed > 0) {
      const double n = Ntimed;
      printf("timing: %d ranks, %lld elements (%lld..%lld per rank), N %d, %lld nodes, dt %g, %d steps after %d warm-up steps "
             "(t = %g at the end)\n", mesh.size, (long long)Kg, (long long)Kmin, (long long)Kmax, mesh.N,
             (long long)(Kg*mesh.Np), flowDt, Ntimed, timingWarmup, time);
      printf("timing: total %.6e s, per step %.6e s (level set %.6e s, flow %.6e s), mean band elements %.1f, "
             "mean iterations P %.2f U %.2f V %.2f W %.2f, level set substeps %.2f, reinitializations %d\n",
             tLevelSet + tFlow, (tLevelSet + tFlow)/n, tLevelSet/n, tFlow/n, sumBand/n, sumP/n, sumU/n, sumV/n, sumW/n,
             sumLS/n, Nreinits - NreinitsT0);
      printf("TIMING ranks %d elements %lld N %d steps %d per_step %.6e levelset %.6e flow %.6e band %.1f itP %.2f "
             "itU %.2f itV %.2f itW %.2f\n", mesh.size, (long long)Kg, mesh.N, Ntimed, (tLevelSet + tFlow)/n,
             tLevelSet/n, tFlow/n, sumBand/n, sumP/n, sumU/n, sumV/n, sumW/n);
    }
    // section times per step (MPS_PROFILE): rank 0 and the maximum over the ranks
    if (mpsprof::enabled() && Ntimed > 0) {
      int nk = (int)mpsprof::acc().size(), nkMin = nk, nkMax = nk;
      comm.Allreduce(nkMin, Comm::Min); comm.Allreduce(nkMax, Comm::Max);
      if (mesh.rank==0) printf("PROFILE per step (s): section, rank 0, max over ranks, share of rank 0 step\n");
      double tot = 0.0;
      for (auto& kv : mpsprof::acc()) tot += kv.second;
      for (auto& kv : mpsprof::acc()) {
        double v = kv.second/Ntimed, vmax = v;
        if (nkMin == nkMax) comm.Allreduce(vmax, Comm::Max);
        if (mesh.rank==0) printf("PROFILE %-46s %.4e %.4e %5.1f%%\n", kv.first.c_str(), v, vmax, 100.0*kv.second/tot);
      }
    }
  }
}

// Level set over one flow step: LSERK4 substeps on the band with the flow velocity
// extrapolated from U^n, U^{n-1}; then the band check, adaptive/interval reinitialization
// and the mass correction, as in the level set only run.
void mps_t::LevelSetAdvance(const dfloat t0, const dfloat _dt, const int tstep){

  lsFlowT0 = t0;
  lsFlowDt = _dt;

  // level set CFL from the current flow velocity (ins estimate carries 1/h)
  dfloat cfl = 1.0, lsCfl = 0.0;
  settings.getSetting("CFL NUMBER", cfl);
  settings.getSetting("LEVEL SET CFL NUMBER", lsCfl);
  if (lsCfl > 0.0) cfl = lsCfl;
  MPS_PROF("other");
  dfloat vmax = flow.MaxWaveSpeed(flow.o_u, t0);
  MPS_PROF("ls: max wave speed");
  dfloat dtLS = (vmax > 0.0) ? cfl/(vmax*(mesh.N+1.)*(mesh.N+1.)) : _dt;
  NlsSubsteps = std::max(1, (int)ceil(_dt/dtLS - 1e-12));
  if (NlsSubsteps > 10 && mesh.rank==0)
    printf("   %.5f (%6d): %d level set substeps (wave speed %g)\n", t0, tstep, NlsSubsteps, vmax);
  if (NlsSubsteps > 200) {
    Report(t0, tstep);
    LIBP_FORCE_ABORT("mps: level set substeps exceed 200, the flow velocity has blown up");
  }
  const dfloat h = _dt/NlsSubsteps;

  for (int s=0;s<NlsSubsteps;++s) {
    Step(t0 + s*h, h);
    BandCheck();
    MPS_PROF("ls: band check/rebuild");
  }

  if (reinitEnabled) {
    bool doReinit = (reinitInterval > 0 && tstep % reinitInterval == 0);
    if (!doReinit) doReinit = ReinitTriggered(tstep, t0 + _dt);
    if (doReinit) {
      Reinitialize();
      if (massCorrection) MassCorrection();
      BandCheck();
    }
  }
  MPS_PROF("ls: reinit trigger/reinit");
}

// A q = -div((1/rho) grad q) on the gathered C0 space (cf. elliptic_t::Operator)
void mpsVarPressure_t::Operator(deviceMemory<double>& o_q, deviceMemory<double>& o_Aq){

  deviceMemory<double> o_AqL = platform.reserve<double>(mesh.Np*mesh.Nelements);

  gHalo.Exchange(o_q, 1);

  if (mesh.NlocalGatherElements)
    varAxKernel(mesh.NlocalGatherElements, mesh.o_localGatherElementList, o_GlobalToLocal,
                mesh.o_ggeo, mesh.o_D, o_irho, o_q, o_AqL);
  if (mesh.NglobalGatherElements)
    varAxKernel(mesh.NglobalGatherElements, mesh.o_globalGatherElementList, o_GlobalToLocal,
                mesh.o_ggeo, mesh.o_D, o_irho, o_q, o_AqL);

  ogsMasked.Gather(o_Aq, o_AqL, 1, ogs::Add, ogs::Trans);
}

// OIFS subcycling (Maday, Patera & Ronquist; as in the ins SSBDF scheme): for every BDF history level i,
// integrate u~_t = -div(u~ (x) v) from t^{n+1-i} to t^{n+1} with i*ADVECTION SUBCYCLES LSERK4 substeps,
// starting from u^{n+1-i}; v(t) is the linear extrapolation of u^n, u^{n-1}. The results replace
// u^{n+1-i} in the BDF sum, and the explicit advection term is dropped.
void mps_t::SubcycleAdvection(const dfloat time, const dfloat _dt, const int order){

  const dlong NU = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np*NVfields;
  deviceMemory<dfloat> Uh[3];
  for (int i=0;i<3;++i) Uh[i] = o_Uhist + ((flowShift+i)%3)*NU;
  const dfloat dts = _dt/advectionSubcycles;

  for (int i=1;i<=order;++i) {
    deviceMemory<dfloat> o_S = o_Usub + (i-1)*NU;
    o_S.copyFrom(Uh[i-1], NU);
    platform.linAlg().set(NU, (dfloat)0.0, o_subRes);
    dfloat t = time - (i-1)*_dt;
    const int Nsteps = i*advectionSubcycles;
    for (int k=0;k<Nsteps;++k) {
      for (int rk=0;rk<5;++rk) {
        const dfloat ts = t + rkc[rk]*dts;
        // advecting velocity at ts
        const dfloat th = (ts - time)/_dt;
        const dfloat c1 = (flowStep > 0) ? -th : 0.0;
        combine3Kernel(NU, 1.0 - c1, Uh[0], c1, Uh[1], 0.0, Uh[1], o_Ue);
        flow.vTraceHalo.Exchange(o_Ue, 1);
        flow.vTraceHalo.Exchange(o_S, 1);
        subAdvVolumeKernel(mesh.Nelements, mesh.o_vgeo, mesh.o_D, o_Ue, o_S, o_subRhs);
        subAdvSurfaceKernel(mesh.Nelements, mesh.o_sgeo, mesh.o_LIFT, mesh.o_vmapM, mesh.o_vmapP,
                            mesh.o_EToB, ts, mesh.o_x, mesh.o_y, mesh.o_z, nu0, o_Ue, o_S, o_subRhs);
        combine3Kernel(NU, rka[rk], o_subRes, dts, o_subRhs, 0.0, o_subRhs, o_subRes);
        combine3Kernel(NU, 1.0, o_S, rkb[rk], o_subRes, 0.0, o_subRes, o_S);
      }
      t += dts;
    }
  }
}

// local reinitialization near walls: the flow of time reinitialization with the contact angle ghost condition on
// the walls, blended into phi near the walls only, phi <- phi + beta w (phi_reinit - phi), w = 1 within h of a wall,
// cosine taper to 0 at 2h
void mps_t::WallRedistance(){
  const dlong Nlocal = mesh.Nelements*mesh.Np;
  o_wallPhiOld.copyFrom(o_phi);
  Reinitialize();
  Nreinits--;
  wallBlendKernel(Nlocal, wallReinitRelax, hmin, o_wallDist, o_wallPhiOld, o_phi);
  NwallReinits++;
}
