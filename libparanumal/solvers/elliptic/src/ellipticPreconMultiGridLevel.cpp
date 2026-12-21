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

#include "elliptic.hpp"
#include "ellipticPrecon.hpp"
#include <cmath>
#include <cstdlib>
#include <type_traits>
#include <algorithm>

void MGLevel::Operator(deviceMemory<pfloat>& o_x, deviceMemory<pfloat>& o_Ax) {

  elliptic.Operator(o_x,o_Ax);
}

void MGLevel::residual(deviceMemory<pfloat>& o_rhs, deviceMemory<pfloat>& o_x, deviceMemory<pfloat>& o_res) {
  elliptic.Operator(o_x,o_res);

  // subtract res = rhs - A*x
  platform.linAlg().axpy(elliptic.Ndofs, (pfloat)1.f, o_rhs, (pfloat)-1.f, o_res);

}

void MGLevel::coarsen(deviceMemory<pfloat>& o_x, deviceMemory<pfloat>& o_Rx) {

  pfloat one = 1.0, zero = 0.0;

  linAlg_t& linAlg = platform.linAlg();

  if (elliptic.disc_c0) {
    //scratch spaces
    deviceMemory<pfloat> o_wx  = platform.reserve<pfloat>(Ncols);
    deviceMemory<pfloat> o_RxL = platform.reserve<pfloat>(mesh.Nelements*mesh.Np);

    //pre-weight
    linAlg.amxpy(elliptic.Ndofs, one, elliptic.o_weightG, o_x, zero, o_wx);

    elliptic.gHalo.ExchangeStart(o_wx, 1);

    if(mesh.NlocalGatherElements/2)
      partialCoarsenKernel(mesh.NlocalGatherElements/2,
                           mesh.o_localGatherElementList,
                           elliptic.o_GlobalToLocal,
                           o_P, o_wx, o_RxL);

    elliptic.gHalo.ExchangeFinish(o_wx, 1);

    if(mesh.NglobalGatherElements)
      partialCoarsenKernel(mesh.NglobalGatherElements,
                           mesh.o_globalGatherElementList,
                           elliptic.o_GlobalToLocal,
                           o_P, o_wx, o_RxL);

    ellipticC.ogsMasked.GatherStart(o_Rx, o_RxL, 1, ogs::Add, ogs::Trans);

    if((mesh.NlocalGatherElements+1)/2)
      partialCoarsenKernel((mesh.NlocalGatherElements+1)/2,
                           mesh.o_localGatherElementList + mesh.NlocalGatherElements/2,
                           elliptic.o_GlobalToLocal,
                           o_P, o_wx, o_RxL);

    ellipticC.ogsMasked.GatherFinish(o_Rx, o_RxL, 1, ogs::Add, ogs::Trans);

  } else {
    coarsenKernel(mesh.Nelements, o_P, o_x, o_Rx);
  }
}

void MGLevel::prolongate(deviceMemory<pfloat>& o_x, deviceMemory<pfloat>& o_Px) {

  linAlg_t& linAlg = platform.linAlg();

  if (elliptic.disc_c0) {
    //scratch spaces
    deviceMemory<pfloat> o_PxG = platform.reserve<pfloat>(Ncols);
    deviceMemory<pfloat> o_PxL = platform.reserve<pfloat>(mesh.Nelements*mesh.Np);

    ellipticC.gHalo.ExchangeStart(o_x, 1);

    if(meshC.NlocalGatherElements/2)
      partialProlongateKernel(meshC.NlocalGatherElements/2,
                              meshC.o_localGatherElementList,
                              ellipticC.o_GlobalToLocal,
                              o_P, o_x, o_PxL);

    ellipticC.gHalo.ExchangeFinish(o_x, 1);

    if(meshC.NglobalGatherElements)
      partialProlongateKernel(meshC.NglobalGatherElements,
                              meshC.o_globalGatherElementList,
                              ellipticC.o_GlobalToLocal,
                              o_P, o_x, o_PxL);

    //ogs_notrans -> no summation at repeated nodes, just one value
    elliptic.ogsMasked.GatherStart(o_PxG, o_PxL, 1, ogs::Add, ogs::NoTrans);

    if((meshC.NlocalGatherElements+1)/2)
      partialProlongateKernel((meshC.NlocalGatherElements+1)/2,
                              meshC.o_localGatherElementList + meshC.NlocalGatherElements/2,
                              ellipticC.o_GlobalToLocal,
                              o_P, o_x, o_PxL);

    elliptic.ogsMasked.GatherFinish(o_PxG, o_PxL, 1, ogs::Add, ogs::NoTrans);

    linAlg.axpy(elliptic.Ndofs, static_cast<pfloat>(1.0), o_PxG, static_cast<pfloat>(1.0), o_Px);

  } else {
    prolongateKernel(mesh.Nelements, o_P, o_x, o_Px);
  }
}

void MGLevel::smooth(deviceMemory<pfloat>& o_rhs, deviceMemory<pfloat>& o_x, bool x_is_zero) {
  if (stype==JACOBI) {
    smoothJacobi(o_rhs, o_x, x_is_zero);
  } else if (stype==CHEBYSHEV) {
    smoothChebyshev(o_rhs, o_x, x_is_zero);
  }
}

void MGLevel::smoothJacobi(deviceMemory<pfloat>& o_r, deviceMemory<pfloat>& o_x, bool xIsZero) {

  pfloat one = 1.0, zero = 0.0;

  linAlg_t& linAlg = platform.linAlg();

  deviceMemory<pfloat> o_res = platform.reserve<pfloat>(Ncols);

  if (xIsZero) {
    linAlg.amxpy(elliptic.Ndofs, one, o_invDiagA, o_r, zero, o_x);
    return;
  }

  //res = r-Ax
  Operator(o_x,o_res);
  linAlg.axpy(elliptic.Ndofs, one, o_r, -one, o_res);

  //smooth the fine problem x = x + S(r-Ax)
  linAlg.amxpy(elliptic.Ndofs, one, o_invDiagA, o_res, one, o_x);
}

void MGLevel::smoothChebyshev (deviceMemory<pfloat>& o_r, deviceMemory<pfloat>& o_x, bool xIsZero) {

  const pfloat theta = 0.5*(lambda1+lambda0);
  const pfloat delta = 0.5*(lambda1-lambda0);
  const pfloat invTheta = 1.0/theta;
  const pfloat sigma = theta/delta;
  pfloat rho_n = 1./sigma;
  pfloat rho_np1;

  deviceMemory<pfloat> o_res = platform.reserve<pfloat>(Ncols);
  deviceMemory<pfloat> o_Ad  = platform.reserve<pfloat>(Ncols);
  deviceMemory<pfloat> o_d   = platform.reserve<pfloat>(Ncols);

  linAlg_t& linAlg = platform.linAlg();
  pfloat one = 1.0, zero = 0;

  if(xIsZero){ //skip the Ax if x is zero
    //res = S*r
    linAlg.amxpy(elliptic.Ndofs, one, o_invDiagA, o_r, zero, o_res);

    //d = invTheta*res
    linAlg.axpy(elliptic.Ndofs, invTheta, o_res, zero, o_d);
  } else {
    //res = S*(r-Ax)
    Operator(o_x,o_res);
    linAlg.axpy(elliptic.Ndofs, one, o_r, -one, o_res);
    linAlg.amx(elliptic.Ndofs, one, o_invDiagA, o_res);

    //d = invTheta*res
    linAlg.axpy(elliptic.Ndofs, invTheta, o_res, zero, o_d);
  }

  for (int k=0;k<ChebyshevIterations;k++) {
    //x_k+1 = x_k + d_k
    if (xIsZero&&(k==0))
      linAlg.axpy(elliptic.Ndofs, one, o_d, zero, o_x);
    else
      linAlg.axpy(elliptic.Ndofs, one, o_d, one, o_x);

    //r_k+1 = r_k - SAd_k
    Operator(o_d,o_Ad);
    linAlg.amxpy(elliptic.Ndofs, -one, o_invDiagA, o_Ad, one, o_res);

    rho_np1 = 1.0/(2.*sigma-rho_n);
    pfloat rhoDivDelta = 2.0*rho_np1/delta;

    //d_k+1 = rho_k+1*rho_k*d_k  + 2*rho_k+1*r_k+1/delta
    linAlg.axpy(elliptic.Ndofs, rhoDivDelta, o_res, rho_np1*rho_n, o_d);

    rho_n = rho_np1;
  }
  //x_k+1 = x_k + d_k
  linAlg.axpy(elliptic.Ndofs, one, o_d, one, o_x);
}


/******************************************
*
* MG Level Setup
*
*******************************************/

//build a level and connect it to the next one
MGLevel::MGLevel(elliptic_t& _elliptic,
                 dlong _Nrows, dlong _Ncols,
                 int Nc, int NpCoarse):
  multigridLevel(_Nrows, _Ncols,
                 _elliptic.platform,
                 _elliptic.settings,
                 _elliptic.comm),
  elliptic(_elliptic),
  mesh(_elliptic.mesh) {

  SetupSmoother();

  memory<dfloat> P;

  if (   mesh.elementType==Mesh::QUADRILATERALS
      || mesh.elementType==Mesh::HEXAHEDRA) {
    mesh.DegreeRaiseMatrix1D(Nc, mesh.N, P);
  } else if (mesh.elementType==Mesh::TRIANGLES) {
    mesh.DegreeRaiseMatrixTri2D(Nc, mesh.N, P);
  } else { //Mesh::TETRAHEDRA
    mesh.DegreeRaiseMatrixTet3D(Nc, mesh.N, P);
  }

  memory<pfloat> pfloatP(P.length());
  for(size_t n=0;n<P.length();++n){
    pfloatP[n] = P[n];
  }
  o_P = elliptic.platform.malloc<pfloat>(pfloatP);

  //build kernels
  properties_t kernelInfo = elliptic.platform.props();

  // set kernel name suffix
  std::string suffix = mesh.elementSuffix();

  std::string oklFilePrefix = DELLIPTIC "/okl/";
  std::string oklFileSuffix = ".okl";

  std::string fileName, kernelName;

  kernelInfo["defines/" "dfloat"]= pfloatString; // TW
  kernelInfo["defines/" "dfloat4"]= std::string(pfloatString) + std::string("4");

  kernelInfo["defines/" "p_NqFine"]= mesh.N+1;
  kernelInfo["defines/" "p_NqCoarse"]= Nc+1;

  kernelInfo["defines/" "p_NpFine"]= mesh.Np;
  kernelInfo["defines/" "p_NpCoarse"]= NpCoarse;


  int blockMax = 256;
  if (elliptic.platform.device.mode() == "CUDA") blockMax = 512;

  int NblockVFine = std::max(1,blockMax/mesh.Np);
  int NblockVCoarse = std::max(1,blockMax/NpCoarse);
  kernelInfo["defines/" "p_NblockVFine"]= NblockVFine;
  kernelInfo["defines/" "p_NblockVCoarse"]= NblockVCoarse;

  if (settings.compareSetting("DISCRETIZATION", "CONTINUOUS")) {
    fileName   = oklFilePrefix + "ellipticPreconCoarsen" + suffix + oklFileSuffix;
    kernelName = "ellipticPartialPreconCoarsen" + suffix;
    partialCoarsenKernel = elliptic.platform.buildKernel(fileName, kernelName, kernelInfo);

    fileName   = oklFilePrefix + "ellipticPreconProlongate" + suffix + oklFileSuffix;
    kernelName = "ellipticPartialPreconProlongate" + suffix;
    partialProlongateKernel = elliptic.platform.buildKernel(fileName, kernelName, kernelInfo);
  } else { //IPDG
    fileName   = oklFilePrefix + "ellipticPreconCoarsen" + suffix + oklFileSuffix;
    kernelName = "ellipticPreconCoarsen" + suffix;
    coarsenKernel = elliptic.platform.buildKernel(fileName, kernelName, kernelInfo);

    fileName   = oklFilePrefix + "ellipticPreconProlongate" + suffix + oklFileSuffix;
    kernelName = "ellipticPreconProlongate" + suffix;
    prolongateKernel = elliptic.platform.buildKernel(fileName, kernelName, kernelInfo);
  }
}

size_t MGLevel::SmootherScratchSize() {
  size_t Nentries = 0;
  if (stype==JACOBI) {
    //Need a single residual vector for Jacobi smoothing
    Nentries += Ncols + platform.memPoolAlignment<pfloat>();
  } else { //(stype==CHEBYSHEV)
    //Need 3 vectors for Cheby smoothing
    Nentries += 3*(Ncols + platform.memPoolAlignment<pfloat>());
  }

  // Add some space for scratch usage in elliptic operator
  if (settings.compareSetting("DISCRETIZATION", "CONTINUOUS")) {
    Nentries += mesh.Np*mesh.Nelements + platform.memPoolAlignment<pfloat>();
  } else { //IPDG
    dlong Ntotal = mesh.Np*(mesh.Nelements+mesh.totalHaloPairs);
    Nentries += 4*Ntotal + platform.memPoolAlignment<pfloat>();
  }
  return Nentries;
}

void MGLevel::Report() {

  int totalActive=(Nrows>0) ? 1:0;
  mesh.comm.Allreduce(totalActive);

  dlong minNrows=Nrows, maxNrows=Nrows;
  hlong totalNrows=Nrows;
  mesh.comm.Allreduce(maxNrows, Comm::Max);
  mesh.comm.Allreduce(totalNrows, Comm::Sum);
  pfloat avgNrows = static_cast<pfloat>(totalNrows)/totalActive;

  if (Nrows==0) Nrows=maxNrows; //set this so it's ignored for the global min
  mesh.comm.Allreduce(minNrows, Comm::Min);

  char smootherString[BUFSIZ];
  if (stype==JACOBI)
    strcpy(smootherString, "Damped Jacobi   ");
  else if (stype==CHEBYSHEV)
    strcpy(smootherString, "Chebyshev       ");

  //This setup can be called by many subcommunicators, so only
  // print on the global root.
  if (mesh.rank==0){
    printf(      "|    pMG     |    %10lld  |    %10d  |   Matrix-free   |   %s|\n", (long long int)totalNrows, minNrows, smootherString);
    printf("      |            |                |    %10d  |     Degree %2d   |                   |\n", maxNrows, mesh.N);
    printf("      |            |                |    %10d  |                 |                   |\n", (int) avgNrows);
  }
}

void MGLevel::SetupSmoother() {

  //set up the fine problem smoothing
  memory<dfloat> diagA   (Nrows);
  memory<pfloat> invDiagA(Nrows);
  elliptic.BuildOperatorDiagonal(diagA);

  for (dlong n=0;n<Nrows;n++) {
    invDiagA[n] = 1.0/diagA[n];
  }

  o_invDiagA = elliptic.platform.malloc<pfloat>(invDiagA);

  if (elliptic.settings.compareSetting("MULTIGRID SMOOTHER","CHEBYSHEV")) {
    stype = CHEBYSHEV;

    ChebyshevIterations = 2; //default to degree 2
    elliptic.settings.getSetting("MULTIGRID CHEBYSHEV DEGREE", ChebyshevIterations);

    //estimate the max eigenvalue of S*A
    pfloat rho = maxEigSmoothAx();

    lambda1 = rho;
    lambda0 = rho/10.;
  } else {
    stype = JACOBI;

    //estimate the max eigenvalue of S*A
    pfloat rho = maxEigSmoothAx();

    //set the stabilty weight (jacobi-type interation)
    lambda0 = (4./3.)/rho;

    for (dlong n=0;n<Nrows;n++)
      invDiagA[n] *= lambda0;

    //update diagonal with weight
    o_invDiagA.copyFrom(invDiagA);
  }
}


//------------------------------------------------------------------------
//
//  Estimate max Eigenvalue of diagA^{-1}*A
//
//------------------------------------------------------------------------

pfloat MGLevel::maxEigSmoothAx(){

  const dlong N = Nrows;
  const dlong M = Ncols;

  linAlg_t& linAlg = platform.linAlg();

  pfloat one = 1.0, zero = 0;

  int k = 10;

  hlong Ntotal = Nrows;
  mesh.comm.Allreduce(Ntotal);
  if(k > Ntotal) k = static_cast<int>(Ntotal);

  // do an arnoldi

  // allocate memory for Hessenberg matrix
  memory<double> H(k*k,0.0);

  // allocate memory for basis
  memory<pfloat> Vx(M);
  memory<deviceMemory<pfloat>> o_V(k+1);

  deviceMemory<pfloat> o_Vx  = elliptic.platform.malloc<pfloat>(Vx);
  deviceMemory<pfloat> o_AVx = elliptic.platform.malloc<pfloat>(Vx);

  for(int i=0; i<=k; i++)
    o_V[i] = elliptic.platform.malloc<pfloat>(Vx);

  // generate a random vector for initial basis vector
  for (dlong i=0;i<N;i++) Vx[i] = (pfloat) drand48();

  o_Vx.copyFrom(Vx); //copy to device

  pfloat norm_vo =  linAlg.norm2(N, o_Vx, mesh.comm);

  // LIBP_MG_EIG_VERBOSE=1: print the Arnoldi norms and the Hessenberg matrix (rank 0), e.g. to find a backend whose
  // operator returns zeros or NaN (DGEBAL then reports a bad parameter)
  const bool eigVerbose = (getenv("LIBP_MG_EIG_VERBOSE") != nullptr) && (mesh.rank == 0);
  if (eigVerbose) printf("\nmaxEigSmoothAx: N %d M %d k %d |v0| %g |invDiagA|_max ", (int)N, (int)M, k, (double)norm_vo);
  if (getenv("LIBP_MG_EIG_VERBOSE") != nullptr) {
    memory<pfloat> d(N);
    o_invDiagA.copyTo(d);
    double dmax = 0.0; dlong nbad = 0;
    for (dlong n = 0; n < N; ++n) { const double v = std::abs((double)d[n]); if (!(v < 1e30)) ++nbad; else dmax = std::max(dmax, v); }
    if (eigVerbose) printf("%g (non-finite %d)\n", dmax, (int)nbad);
    // isolate the NaN: host vector, device copy read back, float and double device reductions
    double hn = 0.0, dn = 0.0; dlong nbadV = 0;
    for (dlong n = 0; n < N; ++n) hn += (double)Vx[n]*(double)Vx[n];
    memory<pfloat> back(M);
    o_Vx.copyTo(back);
    for (dlong n = 0; n < N; ++n) { dn += (double)back[n]*(double)back[n]; if (!(std::abs((double)back[n]) < 1e30)) ++nbadV; }
    pfloat nrm2b = linAlg.norm2(N, o_Vx, mesh.comm);
    pfloat ip = linAlg.innerProd(N, o_Vx, o_Vx, mesh.comm);
    pfloat mx = linAlg.max(N, o_Vx, mesh.comm);
    memory<double> Vd(N);
    for (dlong n = 0; n < N; ++n) Vd[n] = (double)Vx[n];
    deviceMemory<double> o_Vd = elliptic.platform.malloc<double>(Vd);
    double nd = linAlg.norm2(N, o_Vd, mesh.comm);
    if (eigVerbose) printf("maxEigSmoothAx: host |v| %g, device copy read back |v| %g (non-finite %d), device float norm2 %g "
                           "innerProd %g max %g, device double norm2 %g (rank 0 values; device ones are global)\n",
                           std::sqrt(hn), std::sqrt(dn), (int)nbadV, (double)nrm2b, (double)ip, (double)mx, nd);
  }

  linAlg.axpy(N, (pfloat)1./norm_vo, o_Vx, zero, o_V[0]);

  for(int j=0; j<k; j++){
    // v[j+1] = invD*(A*v[j])
    Operator(o_V[j],o_AVx);
    if (getenv("LIBP_MG_EIG_VERBOSE") != nullptr) {
      pfloat nA = linAlg.norm2(N, o_AVx, mesh.comm);
      if (eigVerbose) printf("maxEigSmoothAx: j %d |A v_j| %g\n", j, (double)nA);
      if (j == 0) {
        // inputs and the gradient alone (double operator path only): non-finite counts on rank 0
        if constexpr (std::is_same_v<pfloat, dfloat>) {
          auto nonfinite = [](const memory<dfloat>& a, const dlong n0, const dlong n1) {
            dlong c = 0; for (dlong n = n0; n < n1; ++n) if (!(std::abs((double)a[n]) < 1e30)) ++c; return c; };
          const dlong Nloc = (dlong)mesh.Nelements*mesh.Np;
          memory<dfloat> h(std::max<dlong>(Nloc*4, (dlong)mesh.o_vgeo.length()));
          o_V[j].copyTo(h, Nloc);                const dlong bq = nonfinite(h, 0, Nloc);
          mesh.o_vgeo.copyTo(h, mesh.o_vgeo.length()); const dlong bv = nonfinite(h, 0, mesh.o_vgeo.length());
          memory<dfloat> hs(mesh.o_sgeo.length()); mesh.o_sgeo.copyTo(hs); const dlong bs = nonfinite(hs, 0, mesh.o_sgeo.length());
          // output preset to zero: an exact 0 afterwards means 'not written' (the gradient of a random vector is never 0)
          memory<dfloat> zero(Nloc*4 + (dlong)mesh.totalHaloPairs*mesh.Np*4, 0.0);
          deviceMemory<dfloat> o_g = elliptic.platform.malloc<dfloat>(zero);
          elliptic.partialGradientKernel(mesh.Nelements, (dlong)0, mesh.o_vgeo, mesh.o_D, o_V[j], o_g);
          memory<dfloat> hg(Nloc*4); o_g.copyTo(hg, Nloc*4);
          const dlong bg = nonfinite(hg, 0, Nloc*4);
          // per node position inside the element (node n = i + Nq j + Nq^2 k, 4 values each): elements with a
          // non-finite value there / elements with an unwritten (exact 0) w component (w = q itself)
          if (eigVerbose) {
            const int Np = mesh.Np;
            memory<dlong> nbad(Np, 0), nzero(Np, 0);
            for (dlong e = 0; e < mesh.Nelements; ++e)
              for (int n = 0; n < Np; ++n) {
                const dlong b = 4*((dlong)e*Np + n);
                bool bad = false; for (int c = 0; c < 4; ++c) if (!(std::abs((double)hg[b+c]) < 1e30)) bad = true;
                if (bad) ++nbad[n];
                if (hg[b+3] == 0.0) ++nzero[n];
              }
            printf("maxEigSmoothAx: gradient per node n (Np %d): elements with non-finite / with unwritten w, of %d\n", Np, (int)mesh.Nelements);
            for (int n = 0; n < Np; ++n) printf("  n %2d: %d / %d%s", n, (int)nbad[n], (int)nzero[n], (n % 4 == 3) ? "\n" : ";");
            if (Np % 4) printf("\n");
            // which elements: first/second half of the element range, even/odd element index
            dlong bh[2] = {0, 0}, bp[2] = {0, 0};
            for (dlong e = 0; e < mesh.Nelements; ++e) {
              bool bad = false;
              for (int n = 0; n < Np && !bad; ++n) { const dlong b = 4*((dlong)e*Np + n); if (hg[b+3] == 0.0 || !(std::abs((double)hg[b]) < 1e30)) bad = true; }
              if (bad) { ++bh[(2*e >= mesh.Nelements) ? 1 : 0]; ++bp[e % 2]; }
            }
            printf("maxEigSmoothAx: bad elements: first half %d, second half %d, even %d, odd %d; first bad element ",
                   (int)bh[0], (int)bh[1], (int)bp[0], (int)bp[1]);
            for (dlong e = 0; e < mesh.Nelements; ++e) {
              bool bad = false;
              for (int n = 0; n < Np && !bad; ++n) { const dlong b = 4*((dlong)e*Np + n); if (hg[b+3] == 0.0) bad = true; }
              if (bad) { printf("%d", (int)e); break; }
            }
            printf("; device %s\n", elliptic.platform.device.properties().toString().c_str());
            // first element: the w components should equal v_0 there
            memory<dfloat> q0(Np); o_V[j].copyTo(q0, Np);
            printf("maxEigSmoothAx: element 0, w vs v_0 for n = 0..7:");
            for (int n = 0; n < std::min(Np, 8); ++n) printf(" (%.3g %.3g)", (double)hg[4*n+3], (double)q0[n]);
            printf("\n");
          }
          double gmax = 0.0; for (dlong n = 0; n < Nloc*4; ++n) if (std::abs((double)hg[n]) < 1e30) gmax = std::max(gmax, std::abs((double)hg[n]));
          if (eigVerbose) printf("maxEigSmoothAx: non-finite in v_0 %d, vgeo %d of %d, sgeo %d of %d, gradient alone %d of %d (max |finite| %g)\n",
                                 (int)bq, (int)bv, (int)mesh.o_vgeo.length(), (int)bs, (int)mesh.o_sgeo.length(), (int)bg, (int)(Nloc*4), gmax);
        }
        // where are the non-finite entries of A v_0: internal elements or halo elements (next to other ranks)?
        memory<pfloat> av(M);
        o_AVx.copyTo(av);
        const int Np = mesh.Np;
        dlong badInt = 0, badHalo = 0, badTail = 0;
        for (dlong e = 0; e < mesh.NinternalElements; ++e) {
          const dlong el = mesh.internalElementIds[e];
          for (int n = 0; n < Np; ++n) if (!(std::abs((double)av[el*Np+n]) < 1e30)) { ++badInt; }
        }
        for (dlong e = 0; e < mesh.NhaloElements; ++e) {
          const dlong el = mesh.haloElementIds[e];
          for (int n = 0; n < Np; ++n) if (!(std::abs((double)av[el*Np+n]) < 1e30)) { ++badHalo; }
        }
        for (dlong n = (dlong)mesh.Nelements*Np; n < N; ++n) if (!(std::abs((double)av[n]) < 1e30)) ++badTail;
        if (eigVerbose) printf("maxEigSmoothAx: A v_0 non-finite: internal %d of %d elements x Np, halo %d of %d, beyond Nelements*Np %d "
                               "(Nelements %d, N %d, Np %d, ranks %d)\n", (int)badInt, (int)mesh.NinternalElements,
                               (int)badHalo, (int)mesh.NhaloElements, (int)badTail, (int)mesh.Nelements, (int)N, Np, mesh.size);
      }
    }
    linAlg.amxpy(N, one, o_invDiagA, o_AVx, zero, o_V[j+1]);

    // modified Gram-Schmidth
    for(int i=0; i<=j; i++){
      // H(i,j) = v[i]'*A*v[j]
      pfloat hij =  linAlg.innerProd(N, o_V[i], o_V[j+1], mesh.comm);

      // v[j+1] = v[j+1] - hij*v[i]
      linAlg.axpy(N, -hij, o_V[i], one, o_V[j+1]);

      H[i + j*k] = static_cast<double>(hij);
    }

    if(j+1 < k){
      // v[j+1] = v[j+1]/||v[j+1]||
      pfloat norm_vj =  linAlg.norm2(N, o_V[j+1], mesh.comm);
      linAlg.scale(N, (pfloat)1.0/norm_vj, o_V[j+1]);

      H[j+1+ j*k] = static_cast<double>(norm_vj);
      if (eigVerbose) printf("maxEigSmoothAx: j %d |v_j+1| %g\n", j, (double)norm_vj);
    }
  }
  if (eigVerbose) {
    printf("maxEigSmoothAx: H =\n");
    for (int i = 0; i < k; ++i) { for (int jj = 0; jj < k; ++jj) printf(" %10.3e", H[i + jj*k]); printf("\n"); }
    fflush(stdout);
  }

  memory<double> WR(k);
  memory<double> WI(k);

  linAlg_t::matrixEigenValues(k, H, WR, WI);

  double rho = 0.;

  for(int i=0; i<k; i++){
    double rho_i  = sqrt(WR[i]*WR[i] + WI[i]*WI[i]);

    if(rho < rho_i) {
      rho = rho_i;
    }
  }

  // if((mesh.rank==0)) printf("weight = %g \n", rho);

  return rho;
}
