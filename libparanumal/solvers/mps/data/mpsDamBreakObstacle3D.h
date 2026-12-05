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

// 3D dam break with a box obstacle: the MARIN experiment of Kleefsman et al. (J. Comput. Phys. 206, 2005), SPHERIC
// benchmark Test 2. SI lengths and times (m, s), g = 9.81 m/s^2 in -z, densities scaled by the water density:
// rho_w = 1, rho_air = 0.0012 (pressures in kPa), mu_w = 1e-6 (nu_w = 1e-6 m^2/s), mu_air = mu_w/55.5.
// Tank [0,3.22]x[0,1]x[0,1] (open top: outflow, p = 0), box obstacle [0.6635,0.8245]x[0.2985,0.7015]x[0,0.161]
// (removed from the mesh, meshes/genTankObstacleHex.py), water column x in [1.992,3.22], full width, height 0.55, at rest
// with hydrostatic pressure. The upper edge of the column (x = 1.992, z = 0.55, along y) is rounded with radius
// MPS_DAM_RC (the sharp corner leaves a hook and an air vortex, sec:dam of the paper).

#define MPS_DAM_RC 0.1
#define MPS_DAM_X0 1.992
#define MPS_DAM_LX 3.22
#define MPS_DAM_H  0.55
#define MPS_DAM_G  9.81

// signed distance to an axis-aligned rectangle with center (cx,cz) and half widths (hx,hz)
dfloat mpsBoxDistance(const dfloat x, const dfloat z,
                      const dfloat cx, const dfloat cz,
                      const dfloat hx, const dfloat hz){
  const dfloat qx = fabs(x-cx) - hx;
  const dfloat qz = fabs(z-cz) - hz;
  const dfloat ox = (qx > 0.0) ? qx : 0.0;
  const dfloat oz = (qz > 0.0) ? qz : 0.0;
  const dfloat outside = sqrt(ox*ox + oz*oz);
  const dfloat mq = (qx > qz) ? qx : qz;
  const dfloat inside = (mq < 0.0) ? mq : 0.0;
  return outside + inside;
}

// water column (x,z), uniform in y: the rectangle [X0,LX]x[0,H] mirrored about its wall corner (LX,0), shrunk by the
// radius and offset, so that only the upper edge inside the tank is rounded
dfloat mpsDamPhi(const dfloat x, const dfloat z){
  return mpsBoxDistance(x, z, MPS_DAM_LX, 0.0, (MPS_DAM_LX-MPS_DAM_X0)-MPS_DAM_RC, MPS_DAM_H-MPS_DAM_RC) - MPS_DAM_RC;
}

// ---- flow (ins) macros ----
#define insInitialConditions3D(nu, t, x, y, z, u, v, w, p)                    \
{                                                                             \
  *(u) = 0.0;                                                                 \
  *(v) = 0.0;                                                                 \
  *(w) = 0.0;                                                                 \
  *(p) = (mpsDamPhi(x, z) < 0.0) ? MPS_DAM_G*(MPS_DAM_H - (z)) : 0.0;         \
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

#define mpsExactLevelSet3D(t, x, y, z, phi) \
{                                           \
  *(phi) = mpsDamPhi(x, z);                 \
}

#define mpsLevelSetDirichletConditions3D(bc, t, x, y, z, nx, ny, nz, phiM, phiB) \
{                                                                          \
  *(phiB) = phiM;                                                          \
}
