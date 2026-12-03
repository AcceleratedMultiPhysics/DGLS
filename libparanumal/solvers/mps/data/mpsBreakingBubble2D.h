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

// Breaking bubble (Smolianski 2001, PhD thesis Univ. Jyvaskyla, sec. 4.3, figs. 24 and 26): the initial and boundary
// conditions and the density ratio of Hysing test case 2 (bubble R=0.25 at (0.5,0.5), domain [0,1]x[0,2], phi < 0 inside,
// rho 1000/1, g 0.98) with Re = 700, Bo = 500: mu 0.5/0.005 (viscosity ratio 100), sigma 0.49. The skirt pinches off.
// No-slip top and bottom (bc 1), free slip sides (bc 4), see meshes/genRectQuad.py.
// Initial pressure: hydrostatic in the liquid plus the Laplace jump inside the bubble;
// the constants must match the setup file.

#define MPS_XC 0.5
#define MPS_YC 0.5
#define MPS_R  0.25
#define MPS_RHO_LIQUID 1000.0
#define MPS_G 0.98
#define MPS_SIGMA 0.49
#define MPS_RHO_GAS 1.0

// ---- flow (ins) macros ----
/* initial pressure: liquid hydrostatics outside; inside the bubble the gas hydrostatics about the centre plus the
   Laplace jump (the liquid gradient inside the gas would accelerate it by ~1000 at density ratio 1000) */
#define insInitialConditions2D(nu, t, x, y, u, v, p)                          \
{                                                                             \
  const dfloat dx_ = (x) - MPS_XC, dy_ = (y) - MPS_YC;                         \
  const dfloat pl_ = MPS_RHO_LIQUID*MPS_G*(2.0 - (y));                         \
  const dfloat pg_ = MPS_RHO_LIQUID*MPS_G*(2.0 - MPS_YC) + MPS_SIGMA/MPS_R     \
                   + MPS_RHO_GAS*MPS_G*(MPS_YC - (y));                         \
  *(u) = 0.0;                                                                 \
  *(v) = 0.0;                                                                 \
  *(p) = (dx_*dx_ + dy_*dy_ < MPS_R*MPS_R) ? pg_ : pl_;                       \
}

/* wall 1, inflow 2, outflow 3, x-slip 4, y-slip 5 */
#define insVelocityDirichletConditions2D(bc, nu, t, x, y, nx, ny, uM, vM, uB, vB) \
{                                   \
  if(bc==1 || bc==2){               \
    *(uB) = 0.f;                    \
    *(vB) = 0.f;                    \
  } else if(bc==3){                 \
    /* directional outflow: zero gradient where fluid leaves, the incoming normal velocity is removed where it enters (backflow) */ \
    const dfloat unB = (uM)*(nx) + (vM)*(ny);                      \
    *(uB) = (unB < 0.0) ? (uM) - unB*(nx) : (uM);                  \
    *(vB) = (unB < 0.0) ? (vM) - unB*(ny) : (vM);                  \
  } else if(bc==4){                 \
    *(uB) = 0.f;                    \
    *(vB) = vM;                     \
  } else if(bc==5){                 \
    *(uB) = uM;                     \
    *(vB) = 0.f;                    \
  }                                 \
}

#define insVelocityNeumannConditions2D(bc, nu, t, x, y, nx, ny, uxM, uyM, vxM, vyM, uxB, uyB, vxB, vyB) \
{                                          \
  if(bc==1 || bc==2){                      \
    *(uxB) = uxM;                          \
    *(uyB) = uyM;                          \
    *(vxB) = vxM;                          \
    *(vyB) = vyM;                          \
  } else if(bc==3){                        \
    *(uxB) = 0.f;                          \
    *(uyB) = 0.f;                          \
    *(vxB) = 0.f;                          \
    *(vyB) = 0.f;                          \
  } else if(bc==4){                        \
    *(uxB) = uxM;                          \
    *(uyB) = uyM;                          \
    *(vxB) = 0.f;                          \
    *(vyB) = 0.f;                          \
  } else if(bc==5){                        \
    *(uxB) = 0.f;                          \
    *(uyB) = 0.f;                          \
    *(vxB) = vxM;                          \
    *(vyB) = vyM;                          \
  }                                        \
}

#define insPressureDirichletConditions2D(bc, nu, t, x, y, nx, ny, pM, pB) \
{                                   \
  if(bc==3){                        \
    *(pB) = 0.0;                    \
  } else {                          \
    *(pB) = pM;                     \
  }                                 \
}

#define insPressureNeumannConditions2D(bc, nu, t, x, y, nx, ny, pxM, pyM, pxB, pyB) \
{                                          \
  if(bc==3){                               \
    *(pxB) = pxM;                          \
    *(pyB) = pyM;                          \
  } else {                                 \
    *(pxB) = 0.f;                          \
    *(pyB) = 0.f;                          \
  }                                        \
}

// ---- level set macros ----
#define mpsPrescribedVelocity2D(t, x, y, u, v) \
{                                              \
  *(u) = 0.0;                                  \
  *(v) = 0.0;                                  \
}

#define mpsExactLevelSet2D(t, x, y, phi)                                   \
{                                                                          \
  *(phi) = sqrt(((x)-MPS_XC)*((x)-MPS_XC) + ((y)-MPS_YC)*((y)-MPS_YC)) - MPS_R; \
}

#define mpsLevelSetDirichletConditions2D(bc, t, x, y, nx, ny, phiM, phiB) \
{                                                                          \
  *(phiB) = phiM;                                                          \
}
