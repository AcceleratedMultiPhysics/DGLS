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

// 3D dam break with a vertical cylinder: Marchandise & Remacle, J. Comput. Phys. 219 (2006), sec. 4.4. SI lengths and
// times (m, s), g = 9.81 m/s^2 in -z, densities scaled by the water density (rho_w = 1, rho_air = 0.001; pressures in
// kPa); viscosities in the setup file. Tank [0,6]x[0,1.5]x[0,1.5] (depth 1.5 assumed), cylinder R = 0.2 through the full
// height with axis (3, 0.75) (removed from the mesh, meshes/genTankCylinderHex.py), water column x in [0,1.5] (hw), full
// depth, height 1 (hl), at rest with hydrostatic pressure. The upper edge of the column (x = hw, z = hl, along y) is
// rounded with radius MPS_DAM_RC (sec:dam of the paper).

#define MPS_DAM_RC 0.1
#define MPS_DAM_HW 1.5
#define MPS_DAM_H  1.0
#define MPS_DAM_G  9.81
// level set value of the air entering through the open top (the water stays > 0.37 below the lid)
#define MPS_DAM_TOPPHI 0.25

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

// water column (x,z), uniform in y: the rectangle [0,HW]x[0,H] mirrored about its wall corner (0,0), shrunk by the
// radius and offset, so that only the upper edge inside the tank is rounded
dfloat mpsDamPhi(const dfloat x, const dfloat z){
  return mpsBoxDistance(x, z, 0.0, 0.0, MPS_DAM_HW-MPS_DAM_RC, MPS_DAM_H-MPS_DAM_RC) - MPS_DAM_RC;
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
    /* open top: zero gradient (removing the incoming normal velocity here blew up at t = 0.03: air must enter above the falling column) */ \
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
  /* open top (outflow): what enters is air at least MPS_DAM_TOPPHI from the water (upwind inflow value); with */ \
  /* phiB = phiM the band extension and reinitialization left phi falling to 0 at the lid and the inflowing air */ \
  /* carried it below zero (false water under the lid from t = 0.51, blow-up at t = 0.61) */ \
  *(phiB) = (bc==3) ? ((phiM) > MPS_DAM_TOPPHI ? (phiM) : MPS_DAM_TOPPHI) : (phiM); \
}
