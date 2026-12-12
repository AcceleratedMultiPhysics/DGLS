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

// Dam break on hexahedra, the 3D extension of mpsDamBreakRound2D.h (Saini et al. 2026; Martin & Moyce 1952): water column
// [0,1]x[0,1]x[0,Lz] (phi < 0) in the tank [0,5]x[0,1.25]x[0,Lz], gravity -y, rho 1 / 0.0012, mu 1/Re (Re = 42791),
// viscosity ratio 55.55; the top corner of the column is rounded with radius MPS_DAM_RC (uniform in z). Walls: flag 1
// (no slip, optionally Navier slip: WALL SLIP LENGTH), or slip flags 4, 5, 6; z planes that are symmetry planes take
// flag 6 and are left out of WALL BOUNDARY FLAGS. Initial pressure: hydrostatic in the column; the nodes on the column
// faces x = 1, y = 1 (element faces of the usual meshes) get the air value, independent of round-off in their coordinates.

#define MPS_DAM_RC 0.1

// signed distance to an axis-aligned rectangle with center (cx,cy) and half widths (hx,hy)
dfloat mpsBoxDistance(const dfloat x, const dfloat y,
                      const dfloat cx, const dfloat cy,
                      const dfloat hx, const dfloat hy){
  const dfloat qx = fabs(x-cx) - hx;
  const dfloat qy = fabs(y-cy) - hy;
  const dfloat ox = (qx > 0.0) ? qx : 0.0;
  const dfloat oy = (qy > 0.0) ? qy : 0.0;
  const dfloat outside = sqrt(ox*ox + oy*oy);
  const dfloat mq = (qx > qy) ? qx : qy;
  const dfloat inside = (mq < 0.0) ? mq : 0.0;
  return outside + inside;
}

// ---- flow (ins) macros ----
#define insInitialConditions3D(nu, t, x, y, z, u, v, w, p)                    \
{                                                                             \
  *(u) = 0.0;                                                                 \
  *(v) = 0.0;                                                                 \
  *(w) = 0.0;                                                                 \
  *(p) = ((x) < 1.0-1e-9 && (y) < 1.0-1e-9) ? (1.0 - (y)) : 0.0;              \
}

/* wall 1, inflow 2, outflow 3, x-slip 4, y-slip 5, z-slip 6 */
#define insVelocityDirichletConditions3D(bc, nu, t, x, y, z, nx, ny, nz, uM, vM, wM, uB, vB, wB) \
{                                   \
  if(bc==1 || bc==2){               \
    *(uB) = 0.f;                    \
    *(vB) = 0.f;                    \
    *(wB) = 0.f;                    \
  } else if(bc==3){                 \
    *(uB) = uM;                     \
    *(vB) = vM;                     \
    *(wB) = wM;                     \
  } else if(bc==4){                 \
    *(uB) = 0.f;                    \
    *(vB) = vM;                     \
    *(wB) = wM;                     \
  } else if(bc==5){                 \
    *(uB) = uM;                     \
    *(vB) = 0.f;                    \
    *(wB) = wM;                     \
  } else if(bc==6){                 \
    *(uB) = uM;                     \
    *(vB) = vM;                     \
    *(wB) = 0.f;                    \
  }                                 \
}

#define insVelocityNeumannConditions3D(bc, nu, t, x, y, z, nx, ny, nz, uxM, uyM, uzM, vxM, vyM, vzM, wxM, wyM, wzM, uxB, uyB, uzB, vxB, vyB, vzB, wxB, wyB, wzB) \
{                                          \
  if(bc==1 || bc==2){                      \
    *(uxB) = uxM; *(uyB) = uyM; *(uzB) = uzM; \
    *(vxB) = vxM; *(vyB) = vyM; *(vzB) = vzM; \
    *(wxB) = wxM; *(wyB) = wyM; *(wzB) = wzM; \
  } else if(bc==3){                        \
    *(uxB) = 0.f; *(uyB) = 0.f; *(uzB) = 0.f; \
    *(vxB) = 0.f; *(vyB) = 0.f; *(vzB) = 0.f; \
    *(wxB) = 0.f; *(wyB) = 0.f; *(wzB) = 0.f; \
  } else if(bc==4){                        \
    *(uxB) = uxM; *(uyB) = uyM; *(uzB) = uzM; \
    *(vxB) = 0.f; *(vyB) = 0.f; *(vzB) = 0.f; \
    *(wxB) = 0.f; *(wyB) = 0.f; *(wzB) = 0.f; \
  } else if(bc==5){                        \
    *(uxB) = 0.f; *(uyB) = 0.f; *(uzB) = 0.f; \
    *(vxB) = vxM; *(vyB) = vyM; *(vzB) = vzM; \
    *(wxB) = 0.f; *(wyB) = 0.f; *(wzB) = 0.f; \
  } else if(bc==6){                        \
    *(uxB) = 0.f; *(uyB) = 0.f; *(uzB) = 0.f; \
    *(vxB) = 0.f; *(vyB) = 0.f; *(vzB) = 0.f; \
    *(wxB) = wxM; *(wyB) = wyM; *(wzB) = wzM; \
  }                                        \
}

#define insPressureDirichletConditions3D(bc, nu, t, x, y, z, nx, ny, nz, pM, pB) \
{                                   \
  if(bc==3){                        \
    *(pB) = 0.0;                    \
  } else {                          \
    *(pB) = pM;                     \
  }                                 \
}

#define insPressureNeumannConditions3D(bc, nu, t, x, y, z, nx, ny, nz, pxM, pyM, pzM, pxB, pyB, pzB) \
{                                          \
  if(bc==3){                               \
    *(pxB) = pxM;                          \
    *(pyB) = pyM;                          \
    *(pzB) = pzM;                          \
  } else {                                 \
    *(pxB) = 0.f;                          \
    *(pyB) = 0.f;                          \
    *(pzB) = 0.f;                          \
  }                                        \
}

// ---- level set macros ----
#define mpsPrescribedVelocity3D(t, x, y, z, u, v, w) \
{                                                    \
  *(u) = 0.0;                                        \
  *(v) = 0.0;                                        \
  *(w) = 0.0;                                        \
}

#define mpsExactLevelSet3D(t, x, y, z, phi)                                                       \
{                                                                                                 \
  *(phi) = mpsBoxDistance(x, y, 0.0, 0.0, 1.0-MPS_DAM_RC, 1.0-MPS_DAM_RC) - MPS_DAM_RC;            \
}

#define mpsLevelSetDirichletConditions3D(bc, t, x, y, z, nx, ny, nz, phiM, phiB) \
{                                                                          \
  *(phiB) = phiM;                                                          \
}
