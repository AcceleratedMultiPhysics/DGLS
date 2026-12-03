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

// Three-dimensional rising bubble benchmark (Adelsberger et al. 2014; Turek, Mierka & Baeumler 2019): box
// [0,1]x[0,2]x[0,1], no-slip on all walls (bc 1), sphere of radius 0.25 centred at (0.5,0.5,0.5) (phi < 0 inside),
// gravity -0.98 in y. The constants are set by the case headers mpsRisingBubble3DTC1.h / mpsRisingBubble3DTC2.h and must
// match the setup file. Initial state: at rest, liquid hydrostatics outside, inside the bubble the gas hydrostatics
// about the centre plus the Laplace jump 2 sigma/R of a sphere.
#ifndef MPS_RHO_GAS
#error "include a case header (mpsRisingBubble3DTC1.h or mpsRisingBubble3DTC2.h)"
#endif
#define MPS_XC 0.5
#define MPS_YC 0.5
#define MPS_ZC 0.5
#define MPS_R  0.25
#define MPS_RHO_LIQUID 1000.0
#define MPS_G 0.98

// ---- flow (ins) macros ----
#define insInitialConditions3D(nu, t, x, y, z, u, v, w, p)                    \
{                                                                             \
  const dfloat dx_ = (x) - MPS_XC, dy_ = (y) - MPS_YC, dz_ = (z) - MPS_ZC;     \
  const dfloat pl_ = MPS_RHO_LIQUID*MPS_G*(2.0 - (y));                         \
  const dfloat pg_ = MPS_RHO_LIQUID*MPS_G*(2.0 - MPS_YC) + 2.0*MPS_SIGMA/MPS_R \
                   + MPS_RHO_GAS*MPS_G*(MPS_YC - (y));                         \
  *(u) = 0.0;                                                                 \
  *(v) = 0.0;                                                                 \
  *(w) = 0.0;                                                                 \
  *(p) = (dx_*dx_ + dy_*dy_ + dz_*dz_ < MPS_R*MPS_R) ? pg_ : pl_;             \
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


#define mpsLevelSetDirichletConditions3D(bc, t, x, y, z, nx, ny, nz, phiM, phiB) \
{                                                                          \
  *(phiB) = phiM;                                                          \
}
#define mpsExactLevelSet3D(t, x, y, z, phi)                                \
{                                                                          \
  const dfloat dx_ = (x) - MPS_XC, dy_ = (y) - MPS_YC, dz_ = (z) - MPS_ZC;  \
  *(phi) = sqrt(dx_*dx_ + dy_*dy_ + dz_*dz_) - MPS_R;                      \
}
