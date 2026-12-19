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

// smoothed Heaviside, equal to 1 inside (phi<0) and 0 outside
static dfloat Heaviside(const dfloat p, const dfloat eps){
  if (p < -eps) return 1.0;
  if (p >  eps) return 0.0;
  return 0.5*(1.0 - p/eps - sin(M_PI*p/eps)/M_PI);
}

void mps_t::LevelSetErrors(const dfloat T, dfloat& errL2, dfloat& errInf,
                           dfloat& errL1H, dfloat& area, dfloat& areaExact){

  dlong Nlocal = mesh.Nelements*mesh.Np;

  deviceMemory<dfloat> o_phiEx = platform.reserve<dfloat>(Nlocal);
  levelSetExactKernel(mesh.Nelements,
                      T,
                      mesh.o_x,
                      mesh.o_y,
                      mesh.o_z,
                      o_phiEx);

  memory<dfloat> phiEx(Nlocal);
  o_phiEx.copyTo(phiEx, Nlocal);
  o_phi.copyTo(phi, Nlocal);

  dfloat thickness = 1.0;
  settings.getSetting("INTERFACE THICKNESS", thickness);
  const dfloat eps = thickness*hmin/mesh.N;

  // phi errors are measured near the interface, on nodes with |phi_exact| <= 2h
  errL2 = 0.0; errInf = 0.0; errL1H = 0.0; area = 0.0; areaExact = 0.0;
  for (dlong n=0;n<Nlocal;++n) {
    const dfloat w  = mesh.wJ[n];
    const dfloat d  = phi[n] - phiEx[n];
    const dfloat H  = Heaviside(phi[n], eps);
    const dfloat He = Heaviside(phiEx[n], eps);

    if (fabs(phiEx[n]) <= 2.0*hmin) {
      errL2  += w*d*d;
      errInf  = std::max(errInf, fabs(d));
    }
    errL1H += w*fabs(H-He);
    area      += w*H;
    areaExact += w*He;
  }

  comm.Allreduce(errL2,  Comm::Sum);
  comm.Allreduce(errInf, Comm::Max);
  comm.Allreduce(errL1H, Comm::Sum);
  comm.Allreduce(area,   Comm::Sum);
  comm.Allreduce(areaExact, Comm::Sum);
  errL2 = sqrt(errL2);
}


// Sharp-interface measures in 3D: every GLL subcell of every element is split into six tetrahedra (Kuhn
// triangulation), phi, y and v are linear on each tetrahedron, and the part phi < 0 is integrated exactly: volume,
// interface area (the zero level polygon), first moment in y and the integral of v. Used for the benchmark
// quantities of the three-dimensional rising bubble (sphericity, centre of mass, rise velocity).
namespace {
struct cutAcc { double V=0, A=0, Y=0, W=0; std::vector<float>* tri=nullptr; };
inline void tetAdd(cutAcc& a, const double P[4][3], const double f[4], const double v[4], const double sgnVol=1.0){
  // volume, moments of the tet P with linear fields
  const double ax=P[1][0]-P[0][0], ay=P[1][1]-P[0][1], az=P[1][2]-P[0][2];
  const double bx=P[2][0]-P[0][0], by=P[2][1]-P[0][1], bz=P[2][2]-P[0][2];
  const double cx=P[3][0]-P[0][0], cy=P[3][1]-P[0][1], cz=P[3][2]-P[0][2];
  const double vol = fabs(ax*(by*cz-bz*cy) - ay*(bx*cz-bz*cx) + az*(bx*cy-by*cx))/6.0;
  (void)f;
  a.V += sgnVol*vol;
  a.Y += sgnVol*vol*0.25*(P[0][1]+P[1][1]+P[2][1]+P[3][1]);
  a.W += sgnVol*vol*0.25*(v[0]+v[1]+v[2]+v[3]);
}
inline void triKeep(cutAcc& acc, const double a[3], const double b[3], const double c[3]){
  if (!acc.tri) return;
  for (const double* X : {a, b, c}) for (int k=0;k<3;++k) acc.tri->push_back((float)X[k]);
}
inline double triArea(const double a[3], const double b[3], const double c[3]){
  const double ux=b[0]-a[0], uy=b[1]-a[1], uz=b[2]-a[2], vx=c[0]-a[0], vy=c[1]-a[1], vz=c[2]-a[2];
  const double nx=uy*vz-uz*vy, ny=uz*vx-ux*vz, nz=ux*vy-uy*vx;
  return 0.5*sqrt(nx*nx+ny*ny+nz*nz);
}
// the part phi < 0 of one tetrahedron
inline void cutTet(cutAcc& a, const double P[4][3], const double f[4], const double v[4]){
  int neg[4], pos[4], nn=0, np=0;
  for (int i=0;i<4;++i) { if (f[i] < 0.0) neg[nn++] = i; else pos[np++] = i; }
  if (nn==0) return;
  if (nn==4) { tetAdd(a, P, f, v); return; }
  // point and field on edge (i,j) at phi = 0
  auto cut = [&](int i, int j, double X[3], double& vv){
    const double t = f[i]/(f[i]-f[j]);
    for (int c=0;c<3;++c) X[c] = P[i][c] + t*(P[j][c]-P[i][c]);
    vv = v[i] + t*(v[j]-v[i]);
  };
  if (nn==1 || nn==3) {
    // small corner tet at the single vertex k (negative if nn==1, positive if nn==3)
    const int k = (nn==1) ? neg[0] : pos[0];
    const int *o = (nn==1) ? pos : neg;
    double T[4][3], tf[4] = {0,0,0,0}, tv[4];
    for (int c=0;c<3;++c) T[0][c] = P[k][c];
    tv[0] = v[k];
    for (int m=0;m<3;++m) cut(k, o[m], T[m+1], tv[m+1]);
    a.A += triArea(T[1], T[2], T[3]);
    triKeep(a, T[1], T[2], T[3]);
    if (nn==1) tetAdd(a, T, tf, tv);
    else { tetAdd(a, P, f, v); tetAdd(a, T, tf, tv, -1.0); }
    return;
  }
  // nn==2: wedge between the negative edge (n0,n1) and the four cut points
  const int n0=neg[0], n1=neg[1], p0=pos[0], p1=pos[1];
  double A0[3], A1[3], B0[3], B1[3], va0, va1, vb0, vb1;   // A: cuts from n0, B: cuts from n1
  cut(n0, p0, A0, va0); cut(n0, p1, A1, va1); cut(n1, p0, B0, vb0); cut(n1, p1, B1, vb1);
  a.A += triArea(A0, A1, B1) + triArea(A0, B1, B0);
  triKeep(a, A0, A1, B1); triKeep(a, A0, B1, B0);
  // wedge (n0, A0, A1 | n1, B0, B1) = 3 tets
  double T[4][3], tv[4], tf[4] = {0,0,0,0};
  auto set = [&](int m, const double* X, double vv){ for (int c=0;c<3;++c) T[m][c] = X[c]; tv[m] = vv; };
  set(0, P[n0], v[n0]); set(1, A0, va0); set(2, A1, va1); set(3, P[n1], v[n1]); tetAdd(a, T, tf, tv);
  set(0, A0, va0); set(1, A1, va1); set(2, P[n1], v[n1]); set(3, B1, vb1); tetAdd(a, T, tf, tv);
  set(0, A0, va0); set(1, P[n1], v[n1]); set(2, B0, vb0); set(3, B1, vb1); tetAdd(a, T, tf, tv);
}
}

static void SharpMeasures3D(const mesh_t& mesh, const memory<dfloat>& phi, const memory<dfloat>& U, const int NVfields,
                            double& V, double& A, double& Yc, double& Vc, std::vector<float>* tri=nullptr){
  const int Nq = mesh.Nq, Np = mesh.Np;
  // Kuhn split of the unit cube (vertex bits: 1 = r, 2 = s, 4 = t)
  static const int kuhn[6][4] = {{0,1,3,7},{0,1,5,7},{0,2,3,7},{0,2,6,7},{0,4,5,7},{0,4,6,7}};
  cutAcc acc;
  acc.tri = tri;
  for (dlong e=0;e<mesh.Nelements;++e) {
    const dlong b = e*Np;
    bool any = false;
    for (int n=0;n<Np;++n) if (phi[b+n] < 0.0) { any = true; break; }
    if (!any) continue;
    for (int k=0;k<Nq-1;++k)
      for (int j=0;j<Nq-1;++j)
        for (int i=0;i<Nq-1;++i) {
          dlong id[8];
          for (int c=0;c<8;++c) id[c] = b + ((k+((c>>2)&1))*Nq + (j+((c>>1)&1)))*Nq + (i+(c&1));
          for (int t=0;t<6;++t) {
            double P[4][3], f[4], v[4];
            for (int m=0;m<4;++m) {
              const dlong q = id[kuhn[t][m]];
              P[m][0] = mesh.x[q]; P[m][1] = mesh.y[q]; P[m][2] = mesh.z[q];
              f[m] = phi[q];
              v[m] = U[e*Np*NVfields + Np + (q-b)];
            }
            cutTet(acc, P, f, v);
          }
        }
  }
  double s[4] = {acc.V, acc.A, acc.Y, acc.W};
  for (int i=0;i<4;++i) mesh.comm.Allreduce(s[i], Comm::Sum);
  V = s[0]; A = s[1]; Yc = (s[0]>0) ? s[2]/s[0] : 0.0; Vc = (s[0]>0) ? s[3]/s[0] : 0.0;
}

void mps_t::Report(dfloat time, int tstep){

  int& frame = outputFrame;   // frame number of the VTU files (continued by a restart)

  dfloat errL2, errInf, errL1H, area, areaExact;
  LevelSetErrors(time, errL2, errInf, errL1H, area, areaExact);

  hlong Nmarked = NumberOfMarkedElements();
  hlong Ntotal = mesh.Nelements;
  comm.Allreduce(Ntotal, Comm::Sum);

  hlong Nband = NbandElements;
  comm.Allreduce(Nband, Comm::Sum);

  if (twoPhase) {
    // flow diagnostics: max |u|, kinetic energy, pressure inside/outside (means over H)
    const dlong N = mesh.Nelements*mesh.Np;
    memory<dfloat> hu(N*NVfields), hp(N), hH(N), hrho(N);
    flow.o_u.copyTo(hu, N*NVfields);
    flow.o_p.copyTo(hp, N);
    o_Hf.copyTo(hH, N);
    o_rho.copyTo(hrho, N);
    memory<dfloat> hy(N);
    for (dlong n=0;n<N;++n) hy[n] = mesh.y[n];
    const bool is3D = (mesh.dim==3);
    dfloat umax=0, ke=0, pin=0, win=0, pout=0, wout=0, Hint=0, yH=0, vH=0, zH=0, wH=0;
    dfloat vol=0, wAll=0, wLiq=0, rhoW=0, wGas=0;   // swarm/channel: mixture, liquid, gas mean velocity along gravity
    const dfloat ga[3] = {std::fabs(gravX), std::fabs(gravY), std::fabs(gravZ)};
    const int gidx = (ga[0] >= ga[1] && ga[0] >= ga[2]) ? 0 : ((ga[1] >= ga[2] || NVfields < 3) ? 1 : 2);
    dfloat exmin=1e30, exmax=-1e30, eymin=1e30, eymax=-1e30, ezmin=1e30, ezmax=-1e30;
    dlong umaxId = -1;
    for (dlong e=0;e<mesh.Nelements;++e)
      for (int n=0;n<mesh.Np;++n) {
        const dlong id = e*mesh.Np+n;
        const dfloat v = hu[e*mesh.Np*NVfields+mesh.Np+n];
        dfloat u2 = 0.0;
        for (int fld=0;fld<NVfields;++fld) { const dfloat uf = hu[e*mesh.Np*NVfields+fld*mesh.Np+n]; u2 += uf*uf; }
        const dfloat w = mesh.wJ[id];
        if (sqrt(u2) > umax) { umax = sqrt(u2); umaxId = id; }
        ke += 0.5*w*hrho[id]*u2;
        Hint += w*hH[id]; yH += w*hH[id]*hy[id]; vH += w*hH[id]*v;
        if (is3D) {
          zH += w*hH[id]*mesh.z[id]; wH += w*hH[id]*hu[e*mesh.Np*NVfields+2*mesh.Np+n];
        }
        {
          const dfloat wv = hu[e*mesh.Np*NVfields+gidx*mesh.Np+n];   // velocity component along gravity
          vol += w; wAll += w*wv; wLiq += w*(1.0-hH[id])*wv; rhoW += w*hrho[id]*wv; wGas += w*hH[id]*wv;
        }
        if (hH[id] > 0.5) {
          exmin = std::min(exmin, mesh.x[id]); exmax = std::max(exmax, mesh.x[id]);
          eymin = std::min(eymin, hy[id]);     eymax = std::max(eymax, hy[id]);
          if (is3D) { ezmin = std::min(ezmin, mesh.z[id]); ezmax = std::max(ezmax, mesh.z[id]); }
        }
        if (hH[id] > 0.999) { pin += w*hp[id]; win += w; }
        if (hH[id] < 0.001) { pout += w*hp[id]; wout += w; }
      }
    const dfloat umaxLocal = umax;
    comm.Allreduce(umax, Comm::Max);
    // MPS_MAXULOC=1: where max|u| is (node, element, H, phi, band layer), printed by the rank that holds it
    if (getenv("MPS_MAXULOC") && umaxId >= 0 && umaxLocal == umax) {
      o_phi.copyTo(phi);
      o_elementLayer.copyTo(elementLayer);
      const dlong e = umaxId/mesh.Np;
      const dfloat* ue = hu.ptr() + e*mesh.Np*NVfields + (umaxId - e*mesh.Np);
      printf("%10.5f (%6d): max|u| at (%.4f, %.4f, %.4f), u (%.3e, %.3e, %.3e), element %lld (rank %d), H %.4f, phi %.4e, layer %d\n",
             time, tstep, mesh.x[umaxId], mesh.y[umaxId], is3D ? mesh.z[umaxId] : 0.0, ue[0], ue[mesh.Np],
             NVfields > 2 ? ue[2*mesh.Np] : 0.0, (long long)e, mesh.rank, hH[umaxId], phi[umaxId], (int)elementLayer[e]);
    }
    comm.Allreduce(ke, Comm::Sum);
    comm.Allreduce(pin, Comm::Sum);  comm.Allreduce(win, Comm::Sum);
    comm.Allreduce(pout, Comm::Sum); comm.Allreduce(wout, Comm::Sum);
    comm.Allreduce(Hint, Comm::Sum); comm.Allreduce(yH, Comm::Sum); comm.Allreduce(vH, Comm::Sum);
    comm.Allreduce(exmin, Comm::Min); comm.Allreduce(exmax, Comm::Max);
    comm.Allreduce(eymin, Comm::Min); comm.Allreduce(eymax, Comm::Max);
    comm.Allreduce(zH, Comm::Sum);    comm.Allreduce(wH, Comm::Sum);
    comm.Allreduce(ezmin, Comm::Min); comm.Allreduce(ezmax, Comm::Max);
    comm.Allreduce(vol, Comm::Sum); comm.Allreduce(wAll, Comm::Sum); comm.Allreduce(wLiq, Comm::Sum);
    comm.Allreduce(rhoW, Comm::Sum); comm.Allreduce(wGas, Comm::Sum);
    // GRAVITY MEAN DENSITY (periodic swarm, bubbly channel): void fraction, mean velocity along gravity of the gas
    // (inside), of the liquid and of the mixture (the bulk velocity of a channel), slip w_gas - w_liquid, mean density and
    // momentum per volume along gravity
    if (mesh.rank==0 && gravityMeanDensity) {
      const dfloat alpha = Hint/vol, wg = Hint>0 ? wGas/Hint : 0.0, wl = (vol>Hint) ? wLiq/(vol-Hint) : 0.0;
      printf("%10.5f (%6d): swarm alpha %.6f, w gas %.6f, w liquid %.6f, w mixture %.6f, slip %.6f, rho mean %.6f, momentum %.3e\n",
             time, tstep, alpha, wg, wl, wAll/vol, wg-wl, rhoMean, rhoW/vol);
    }
    if (mesh.rank==0 && levelSetMotion==2)
      printf("%10.5f (%6d): inside area %.8e, centroid y %.6f, rise velocity %.6f, extent x [%.5f,%.5f] y [%.5f,%.5f], LS substeps %d, reinits %d, rebuilds %d\n",
             time, tstep, Hint, Hint>0?yH/Hint:0.0, Hint>0?vH/Hint:0.0, exmin, exmax, eymin, eymax,
             NlsSubsteps, Nreinits, Nrebuilds);
    // 3D: the "area" above is the volume; add the z centroid, the mean w and the z extent (GRAVITY Z cases rise in z)
    if (mesh.rank==0 && levelSetMotion==2 && is3D)
      printf("%10.5f (%6d): 3D inside volume %.8e, centroid z %.6f, mean w %.6f, extent z [%.5f,%.5f], iters W %d\n",
             time, tstep, Hint, Hint>0?zH/Hint:0.0, Hint>0?wH/Hint:0.0, ezmin, ezmax, NiterW);
    if (levelSetMotion==2 && is3D) {
      // sharp measures of phi < 0 (linear phi on the tetrahedra of the GLL subcells); sphericity = area of the sphere of
      // the same volume / interface area
      o_phi.copyTo(phi);
      double Vs, As, Ys, Ws;
      std::vector<float> tri;
      const bool isoOut = settings.compareSetting("OUTPUT INTERFACE", "TRUE");
      SharpMeasures3D(mesh, phi, hu, NVfields, Vs, As, Ys, Ws, isoOut ? &tri : nullptr);
      if (isoOut) {
        // zero level triangles of this rank: binary float32, 9 values per triangle, after a header line with the time
        std::string nm;
        settings.getSetting("OUTPUT FILE NAME", nm);
        char tn[BUFSIZ];
        sprintf(tn, "%s_%04d_%05d.tri", nm.c_str(), mesh.rank, NreportCalls);
        FILE *ft = fopen(tn, "wb");
        if (ft) {
          fprintf(ft, "%.8f %lld\n", (double)time, (long long)(tri.size()/9));
          if (!tri.empty()) fwrite(tri.data(), sizeof(float), tri.size(), ft);
          fclose(ft);
        }
      }
      // nodes on a coordinate plane (OUTPUT PLANE X|Y|Z, OUTPUT PLANE POSITION): binary float32 records
      // x y z u v w p phi of this rank after a header line with the time and the record count (<name>_<rank>_<k>.pln);
      // the plane must be a nodal plane (element faces), nodes on a shared face appear once per element
      if (!settings.compareSetting("OUTPUT PLANE", "NONE")) {
        const int ax = settings.compareSetting("OUTPUT PLANE", "X") ? 0 : (settings.compareSetting("OUTPUT PLANE", "Y") ? 1 : 2);
        dfloat pos = 0.0; settings.getSetting("OUTPUT PLANE POSITION", pos);
        std::vector<float> rec;
        for (dlong e=0;e<mesh.Nelements;++e)
          for (int n=0;n<mesh.Np;++n) {
            const dlong id = e*mesh.Np+n;
            const dfloat c = (ax==0) ? mesh.x[id] : ((ax==1) ? mesh.y[id] : mesh.z[id]);
            if (std::fabs(c-pos) > 1e-7) continue;
            const float r[8] = {(float)mesh.x[id], (float)mesh.y[id], (float)mesh.z[id],
                                (float)hu[e*mesh.Np*NVfields+n], (float)hu[e*mesh.Np*NVfields+mesh.Np+n],
                                (float)hu[e*mesh.Np*NVfields+2*mesh.Np+n], (float)hp[id], (float)phi[id]};
            rec.insert(rec.end(), r, r+8);
          }
        hlong nrec = rec.size()/8;
        hlong ntot = nrec; comm.Allreduce(ntot, Comm::Sum);
        if (ntot==0 && mesh.rank==0) printf("mps: OUTPUT PLANE: no nodes on the plane (it must be a nodal plane)\n");
        std::string nm;
        settings.getSetting("OUTPUT FILE NAME", nm);
        char pn[BUFSIZ];
        sprintf(pn, "%s_%04d_%05d.pln", nm.c_str(), mesh.rank, NreportCalls);
        FILE *fp = fopen(pn, "wb");
        if (fp) {
          fprintf(fp, "%.8f %lld\n", (double)time, (long long)nrec);
          if (nrec) fwrite(rec.data(), sizeof(float), rec.size(), fp);
          fclose(fp);
        }
      }
      const double sph = (As > 0) ? pow(M_PI, 1.0/3.0)*pow(6.0*Vs, 2.0/3.0)/As : 0.0;
      if (mesh.rank==0)
        printf("%10.5f (%6d): 3D sharp: volume %.8e, area %.8e, sphericity %.6f, centre of mass y %.6f, rise velocity %.6f\n",
               time, tstep, Vs, As, sph, Ys, Ws);
    }
    if (levelSetMotion==2) {   // collective (Allreduce inside): all ranks, also without band elements
      dlong eMax; const dfloat dloc = GradientDeviationLocal(eMax);
      if (mesh.rank==0)
        printf("%10.5f (%6d): transition gradient: max element ||grad phi|-1| %.4f (element %lld), local triggers %d\n",
               time, tstep, dloc, (long long)eMax, NlocalTriggers);
    }
    if (surfaceForceSubcell && sigma != 0.0) {
      memory<int> fl(mesh.Nelements); o_stFlag.copyTo(fl);
      hlong nf = 0; for (dlong e=0;e<mesh.Nelements;++e) nf += fl[e];
      comm.Allreduce(nf, Comm::Sum);
      if (mesh.rank==0) printf("%10.5f (%6d): subcell surface force in %lld elements\n", time, tstep, (long long)nf);
    }
    if (mesh.rank==0 && viscousImplicit)
      printf("%10.5f (%6d): implicit viscous FGMRES its %d, residual reduction %.1e\n", time, tstep, NiterVisc, viscousImplicitRes);
    if (mesh.rank==0)
      printf("%10.5f (%6d): max|u| %.3e, KE %.3e, <p>in %.6e, <p>out %.6e, dp %.6e, iters U %d V %d P %d, split passes %d (dp/p %.1e)\n",
             time, tstep, umax, ke, win>0?pin/win:0.0, wout>0?pout/wout:0.0,
             (win>0?pin/win:0.0)-(wout>0?pout/wout:0.0), NiterU, NiterV, NiterP,
             NpressureIters, pressureIterationChange);
    if (mesh.rank==0 && adaptiveDt)
      printf("%10.5f (%6d): adaptive dt %.4e (CFL with the current max|u|/h)\n", time, tstep, flowDt);
  } else if(mesh.rank==0)
    printf("%8.4f (%6d): L2 err %.3e, L1(H) err %.3e, area ratio %.8f, band %lld/%lld, marked %lld, rebuilds %d, reinits %d, mass shift %.2e\n",
           time, tstep, errL2, errL1H, area/areaExact, (long long)Nband, (long long)Ntotal,
           (long long)Nmarked, Nrebuilds, Nreinits, lastMassShift);

  int fileStride = 1;
  settings.getSetting("OUTPUT FILE STRIDE", fileStride);
  const bool writeFiles = (NreportCalls++ % std::max(1, fileStride) == 0);
  if (settings.compareSetting("OUTPUT TO FILE","TRUE") && writeFiles) {

    // copy data back to host
    o_phi.copyTo(phi);
    if (!twoPhase) {
      SetVelocity(time);
      o_U.copyTo(U);
    }

    // output field files
    std::string name;
    settings.getSetting("OUTPUT FILE NAME", name);
    char fname[BUFSIZ];
    sprintf(fname, "%s_%04d_%04d.vtu", name.c_str(), mesh.rank, frame++);

    o_decayRate.copyTo(decayRate);
    if (twoPhase) {
      const dlong Nt = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np;
      memory<dfloat> hp(Nt), hrho(Nt), hk(Nt);
      flow.o_u.copyTo(U);
      flow.o_p.copyTo(hp);
      o_rho.copyTo(hrho);
      o_kappa.copyTo(hk);
      PlotFields(phi, U, elementMark, decayRate, std::string(fname),
                 {{"Pressure", hp}, {"Density", hrho}, {"Curvature", hk}});
    } else
      PlotFields(phi, U, elementMark, decayRate, std::string(fname));

    // MPI: one .vtu per rank; rank 0 writes the .pvtu index of the frame (opened directly by ParaView)
    if (mesh.size > 1 && mesh.rank == 0) {
      sprintf(fname, "%s_%04d.pvtu", name.c_str(), frame-1);
      FILE *fp = fopen(fname, "w");
      if (fp) {
        const std::string base = name.substr(name.find_last_of('/') == std::string::npos ? 0 : name.find_last_of('/')+1);
        fprintf(fp, "<?xml version=\"1.0\"?>\n<VTKFile type=\"PUnstructuredGrid\" version=\"0.1\" byte_order=\"BigEndian\">\n");
        fprintf(fp, "  <PUnstructuredGrid GhostLevel=\"0\">\n    <PPoints>\n");
        fprintf(fp, "      <PDataArray type=\"Float32\" NumberOfComponents=\"3\"/>\n    </PPoints>\n");
        fprintf(fp, "    <PPointData Scalars=\"scalars\">\n");
        fprintf(fp, "      <PDataArray type=\"Float32\" Name=\"LevelSet\"/>\n");
        fprintf(fp, "      <PDataArray type=\"Float32\" Name=\"Velocity\" NumberOfComponents=\"3\"/>\n");
        fprintf(fp, "      <PDataArray type=\"Int32\" Name=\"SubcellMark\"/>\n");
        if (twoPhase)
          for (const char* nm : {"Pressure", "Density", "Curvature"})
            fprintf(fp, "      <PDataArray type=\"Float32\" Name=\"%s\"/>\n", nm);
        fprintf(fp, "      <PDataArray type=\"Float32\" Name=\"DecayRate\"/>\n    </PPointData>\n");
        for (int r=0;r<mesh.size;++r)
          fprintf(fp, "    <Piece Source=\"%s_%04d_%04d.vtu\"/>\n", base.c_str(), r, frame-1);
        fprintf(fp, "  </PUnstructuredGrid>\n</VTKFile>\n");
        fclose(fp);
      }
    }

    // element data for detector calibration: centroid, decay exponent, mark, min|phi|
    sprintf(fname, "%s_%04d_%04d.elm", name.c_str(), mesh.rank, frame-1);
    FILE *fe = fopen(fname, "w");
    for (dlong e=0;e<mesh.Nelements;++e) {
      dfloat xc=0, yc=0, pmin=1e30;
      for (int n=0;n<mesh.Np;++n) {
        xc += mesh.x[e*mesh.Np+n]/mesh.Np;
        yc += mesh.y[e*mesh.Np+n]/mesh.Np;
        pmin = std::min(pmin, (dfloat)fabs(phi[e*mesh.Np+n]));
      }
      int cut = 0; dfloat pmn=1e30, pmx=-1e30;
      for (int n=0;n<mesh.Np;++n) { pmn=std::min(pmn,phi[e*mesh.Np+n]); pmx=std::max(pmx,phi[e*mesh.Np+n]); }
      cut = (pmn<=0 && pmx>=0);
      fprintf(fe, "%g %g %g %d %g %d\n", xc, yc, decayRate[e], elementMark[e], pmin, cut);
    }
    fclose(fe);
  }
}

// DIAGNOSTIC INTERVAL/START/END: one line per DIAGNOSTIC INTERVAL in [START, END] in <OUTPUT FILE NAME>_diag.txt, to
// find where a blow-up starts: dt, KE of the inside (H > 0.5) and outside phases, max|u| overall, in each phase and on
// the outflow boundary (flag 3) with location, H, phi and band layer, max|p|, level set substeps, solver iterations
void mps_t::DiagnosticOutput(const dfloat time, const int tstep) {
  const dlong N = mesh.Nelements*mesh.Np;
  memory<dfloat> hu(N*NVfields), hp(N), hH(N), hrho(N);
  flow.o_u.copyTo(hu, N*NVfields);
  flow.o_p.copyTo(hp, N);
  o_Hf.copyTo(hH, N);
  o_rho.copyTo(hrho, N);
  o_phi.copyTo(phi);
  o_elementLayer.copyTo(elementLayer);
  const bool is3D = (mesh.dim==3);
  auto speed = [&](const dlong id) {
    const dlong e = id/mesh.Np, n = id - e*mesh.Np;
    dfloat u2 = 0.0;
    for (int f=0;f<NVfields;++f) { const dfloat uf = hu[e*mesh.Np*NVfields+f*mesh.Np+n]; u2 += uf*uf; }
    return sqrt(u2);
  };
  // 0: all, 1: inside, 2: outside, 3: outflow boundary nodes
  dfloat um[4] = {0,0,0,0}; dlong ui[4] = {-1,-1,-1,-1};
  dfloat keIn = 0, keOut = 0, pmax = 0;
  for (dlong id=0;id<N;++id) {
    const dfloat s = speed(id);
    const int ph = (hH[id] > 0.5) ? 1 : 2;
    if (s > um[0]) { um[0] = s; ui[0] = id; }
    if (s > um[ph]) { um[ph] = s; ui[ph] = id; }
    const dfloat ke = 0.5*mesh.wJ[id]*hrho[id]*s*s;
    if (ph==1) keIn += ke; else keOut += ke;
    pmax = std::max(pmax, std::fabs(hp[id]));
  }
  for (dlong e=0;e<mesh.Nelements;++e)
    for (int f=0;f<mesh.Nfaces;++f) {
      if (mesh.EToB[e*mesh.Nfaces+f] != 3) continue;
      for (int i=0;i<mesh.Nfp;++i) {
        const dlong id = e*mesh.Np + mesh.faceNodes[f*mesh.Nfp+i];
        const dfloat s = speed(id);
        if (s > um[3]) { um[3] = s; ui[3] = id; }
      }
    }
  comm.Allreduce(keIn, Comm::Sum); comm.Allreduce(keOut, Comm::Sum); comm.Allreduce(pmax, Comm::Max);
  char buf[4*256] = "";
  for (int k=0;k<4;++k) {
    const dfloat loc = um[k];
    comm.Allreduce(um[k], Comm::Max);
    int holder = (ui[k] >= 0 && loc == um[k]) ? mesh.rank : -1;
    comm.Allreduce(holder, Comm::Max);   // one rank sends the location, the others add zeros
    memory<dfloat> r(7);
    for (int j=0;j<7;++j) r[j] = 0.0;
    if (mesh.rank == holder) {
      const dlong id = ui[k], e = id/mesh.Np;
      r[0] = mesh.x[id]; r[1] = mesh.y[id]; r[2] = is3D ? mesh.z[id] : 0.0; r[3] = hH[id]; r[4] = phi[id];
      r[5] = (dfloat)mesh.rank; r[6] = (dfloat)elementLayer[e];
    }
    comm.Allreduce(r, Comm::Sum);
    if (holder < 0) r[6] = -2;
    char one[256];
    snprintf(one, sizeof(one), " %.4e %.4f %.4f %.4f %.3f %.3e %d", um[k], r[0], r[1], r[2], r[3], r[4], (int)r[6]);
    strcat(buf, one);
  }
  if (mesh.rank==0) {
    std::string nm;
    settings.getSetting("OUTPUT FILE NAME", nm);
    const std::string fn = nm + "_diag.txt";
    static bool first = true;
    FILE* f = fopen(fn.c_str(), "a");
    if (f) {
      if (first)
        fprintf(f, "# t step dt KEin KEout max|p| LSsubsteps itU itV itP | for all, inside (H>0.5), outside, outflow (flag 3): "
                   "max|u| x y z H phi layer\n");
      first = false;
      fprintf(f, "%.6f %d %.4e %.4e %.4e %.4e %d %d %d %d%s\n", (double)time, tstep, (double)flowDt, keIn, keOut, pmax,
              NlsSubsteps, NiterU, NiterV, NiterP, buf);
      fclose(f);
    }
  }
}
