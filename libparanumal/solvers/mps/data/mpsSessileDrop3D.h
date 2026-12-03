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

// Sessile drop on hexahedra (3D extension of mpsSessileDrop2D.h): a hemisphere of radius MPS_R centred at the origin on
// the wall y = 0 (phi < 0 inside), no gravity. With a static contact angle theta (CONTACT ANGLE) and a slip wall the drop
// relaxes to the spherical cap of the same volume V = 2 pi R0^3/3: pi R^3 (2 - 3 cos(theta) + cos^3(theta))/3 = V, height
// H = R (1 - cos(theta)), contact radius L = R sin(theta), Laplace pressure jump 2 sigma/R. The usual setup computes a quarter
// of the drop, x, z >= 0, with symmetry planes x = 0 (flag 4) and z = 0 (flag 6) that are left out of WALL BOUNDARY FLAGS.

#define MPS_R 0.5

// Initial pressure: the Laplace jump 2 sigma/R inside (sharp), or 0 with MPS_BUBBLE_P0 0.
// MPS_SIGMA must match SURFACE TENSION in the setup.
#ifndef MPS_BUBBLE_P0
#define MPS_BUBBLE_P0 1
#endif
#define MPS_SIGMA 1.0

// ---- flow (ins) macros ----
#define insInitialConditions3D(nu, t, x, y, z, u, v, w, p)                    \
{                                                                             \
  *(u) = 0.0;                                                                 \
  *(v) = 0.0;                                                                 \
  *(w) = 0.0;                                                                 \
  *(p) = MPS_BUBBLE_P0*((((x)*(x) + (y)*(y) + (z)*(z)) < MPS_R*MPS_R) ? 2.0*MPS_SIGMA/MPS_R : 0.0); \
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

#define mpsExactLevelSet3D(t, x, y, z, phi)                \
{                                                          \
  *(phi) = sqrt((x)*(x) + (y)*(y) + (z)*(z)) - MPS_R;      \
}

#define mpsLevelSetDirichletConditions3D(bc, t, x, y, z, nx, ny, nz, phiM, phiB) \
{                                                                          \
  *(phiB) = phiM;                                                          \
}
