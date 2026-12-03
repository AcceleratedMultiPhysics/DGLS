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
#include <unordered_map>

// Reinitialize phi on the band: evolve u_t + |grad u| = 0 from u = phi and
// v_t + |grad v| = 0 from v = -phi in pseudo time up to reinitDistance, and set phi to
// the signed first arrival time of the zero level (CAMWA 2022).
void mps_t::Reinitialize(){

  const dlong Ntotal2 = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np*2;

  // pseudo time step (unit characteristic speed)
  dfloat dtau = reinitCFL*hmin/((mesh.N+1.)*(mesh.N+1.));
  int K = std::max(4, (int)ceil(reinitDistance/dtau));
  dtau = reinitDistance/K;

  o_phi0.copyFrom(o_phi);

  // contact points on the walls, where the contact angle ghost condition applies
  const dlong Ncp = (dlong)mesh.dim*NcontactPts*(mesh.Nelements+mesh.totalHaloPairs);
  if (o_contactDist.length() == 0) {   // level set only runs (no FlowSetup): no ghost condition, a dummy array
    contactDistH.malloc((mesh.Nelements+mesh.totalHaloPairs)*mesh.Np, (dfloat)1e30);
    o_contactDist = platform.malloc<dfloat>(contactDistH);
  }
  if (o_contactPts.length() == 0) {
    memory<dfloat> big(Ncp, (dfloat)1e30);
    o_contactPts = platform.malloc<dfloat>(big);
  }
  if (reinitGhostWall) {
    platform.linAlg().set(Ncp, (dfloat)1e30, o_contactPts);   // no stale points
    wallContactPointsKernel(NbandElements, o_bandElements, mesh.o_EToB, mesh.o_vmapM, mesh.o_x, mesh.o_y, mesh.o_z,
                            o_phi0, o_contactPts);
    ContactDistance();
  }

  reinitInitKernel(NbandElements, o_bandElements, o_phi, o_Q);
  reinitClearFoundKernel((mesh.Nelements+mesh.totalHaloPairs)*mesh.Np, o_found);
  reinitSaveHistoryKernel(NbandElements, o_bandElements, Ntotal2, 0, o_Q, o_Qhist);

  for (int k=1;k<=K;++k) {
    if (reinitMarkMode==2) {
      reinitTraceHalo.Exchange(o_Q, 1);
      levelSetDetectorKernel(NbandElements, o_bandElements, mesh.o_vgeo, o_invV1D,
                             reinitDetectorOn, reinitDetectorOff, (dlong)(2*mesh.Np), (dlong)0,
                             o_Q, o_reinitDecay, o_reinitMark);
      levelSetDetectorKernel(NbandElements, o_bandElements, mesh.o_vgeo, o_invV1D,
                             reinitDetectorOn, reinitDetectorOff, (dlong)(2*mesh.Np), (dlong)mesh.Np,
                             o_Q, o_reinitDecay, o_reinitMarkV);
    }

    // previous step values and element minima for the Hopf-Lax bounds
    o_Qprev.copyFrom(o_Q);
    reinitElementMinKernel(NbandElements, o_bandElements, o_Q, o_Qmin);

    for (int rk=0;rk<5;++rk) {
      reinitTraceHalo.Exchange(o_Q, 1);

      reinitRhsKernel(NbandElements, o_bandElements,
                      mesh.o_vgeo, mesh.o_sgeo, mesh.o_D, o_gllw,
                      mesh.o_vmapP, mesh.o_EToB, o_elementLayer,
                      o_reinitMark, o_reinitMarkV,
                      o_Q, reinitGhostWall, cosContactAngle, (dfloat)(2.0*hmin), o_phi0, mesh.Nelements, o_EToE, mesh.o_x, mesh.o_y, mesh.o_z, o_contactDist, o_Qrhs);

      reinitUpdateKernel(NbandElements, o_bandElements, dtau, rka[rk], rkb[rk],
                         o_Qrhs, o_Qres, o_Q);
    }

    // Hopf-Lax bound over the face neighbours, also on other ranks
    mesh.halo.Exchange(o_Qmin, 2);
    reinitBoundKernel(NbandElements, o_bandElements, mesh.Nelements+mesh.totalHaloPairs, o_EToE, o_elementLayer,
                      o_Qmin, o_Qprev, o_Q);

    reinitSaveHistoryKernel(NbandElements, o_bandElements, Ntotal2, k%Nhist, o_Q, o_Qhist);

    if (k>=2)
      reinitArrivalKernel(NbandElements, o_bandElements, Ntotal2, k, 0, dtau,
                          o_phi0, o_Qhist, o_found, o_arrival);
  }
  reinitArrivalKernel(NbandElements, o_bandElements, Ntotal2, K, 1, dtau,
                      o_phi0, o_Qhist, o_found, o_arrival);

  reinitFinalizeKernel(NbandElements, o_bandElements, reinitDistance,
                       o_found, o_arrival, o_phi);

  Nreinits++;
}

// Distance from every wall face node to the nearest contact point (zero of phi0 on a wall face, mpsWallContactPoints)
// of ANY rank, for the weight of the contact angle ghost condition. The points of all ranks are gathered and bucketed
// on a grid of cell size 2h (the weight vanishes beyond 2h, so the neighbouring cells suffice); nodes without a point
// within reach get 1e30.
void mps_t::ContactDistance(){

  const int d = mesh.dim;
  const dlong Ncl = (dlong)d*NcontactPts*mesh.Nelements;
  memory<dfloat> cp(Ncl);
  o_contactPts.copyTo(cp, Ncl);

  std::vector<dfloat> loc;
  for (dlong e=0;e<mesh.Nelements;++e)
    for (int c=0;c<NcontactPts;++c) {
      const dlong b = (e*NcontactPts + c)*d;
      if (cp[b] > 1e29) continue;
      for (int k=0;k<d;++k) loc.push_back(cp[b+k]);
    }

  const int Nr = mesh.size;
  memory<int> counts(Nr), offsets(Nr);
  int nloc = (int)loc.size();
  mesh.comm.Allgather(nloc, counts);
  int ntot = 0;
  for (int r=0;r<Nr;++r) { offsets[r] = ntot; ntot += counts[r]; }
  memory<dfloat> snd(std::max(nloc,1)), all(std::max(ntot,1));
  for (int i=0;i<nloc;++i) snd[i] = loc[i];
  mesh.comm.Allgatherv(snd, nloc, all, counts, offsets);

  const dfloat L = 2.0*hmin;
  auto key = [](long long i, long long j, long long k){ return ((i+1048576LL)<<42) | ((j+1048576LL)<<21) | (k+1048576LL); };
  std::unordered_map<long long, std::vector<int>> cells;
  for (int i=0;i<ntot;i+=d) {
    const long long ci = (long long)floor(all[i]/L), cj = (long long)floor(all[i+1]/L);
    const long long ck = (d==3) ? (long long)floor(all[i+2]/L) : 0;
    cells[key(ci,cj,ck)].push_back(i);
  }

  const int kr = (d==3) ? 1 : 0;
  for (dlong m=0;m<wallNodeIds.length();++m) {
    const dlong id = wallNodeIds[m];
    const dfloat px = mesh.x[id], py = mesh.y[id], pz = (d==3) ? mesh.z[id] : 0.0;
    const long long ci = (long long)floor(px/L), cj = (long long)floor(py/L);
    const long long ck = (d==3) ? (long long)floor(pz/L) : 0;
    dfloat dc2 = 1e60;
    for (long long a=-1;a<=1;++a)
      for (long long b=-1;b<=1;++b)
        for (long long c=-kr;c<=kr;++c) {
          auto it = cells.find(key(ci+a, cj+b, ck+c));
          if (it == cells.end()) continue;
          for (int i : it->second) {
            dfloat d2 = (px-all[i])*(px-all[i]) + (py-all[i+1])*(py-all[i+1]);
            if (d==3) d2 += (pz-all[i+2])*(pz-all[i+2]);
            dc2 = (d2 < dc2) ? d2 : dc2;
          }
        }
    contactDistH[id] = sqrt(dc2);
  }
  o_contactDist.copyFrom(contactDistH);
}
