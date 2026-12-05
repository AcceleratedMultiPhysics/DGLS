/* Bubble swarm in the fully periodic cube [-2,2]^3 (BOX PERIODIC XYZ): 8 spheres of radius 0.5
   (void fraction 0.0654), centres from paperSetup/bubbleSwarm3D/make_setups.py (seed 1, minimum centre
   distance 1.5 D with periodic images). phi < 0 inside the bubbles. Fluid at rest, p = 0 (the weight of the mean
   density is removed by GRAVITY MEAN DENSITY, so there is no hydrostatic pressure to start from). */
#define MPS_SWARM_L 4.0
#define MPS_SWARM_R 0.500000

// distance to the centre (cx,cy,cz), minimum image in the periodic cube
dfloat mpsSwarmDist(const dfloat x, const dfloat y, const dfloat z,
                    const dfloat cx, const dfloat cy, const dfloat cz){
  dfloat dx = x - cx, dy = y - cy, dz = z - cz;
  dx -= MPS_SWARM_L*round(dx/MPS_SWARM_L);
  dy -= MPS_SWARM_L*round(dy/MPS_SWARM_L);
  dz -= MPS_SWARM_L*round(dz/MPS_SWARM_L);
  return sqrt(dx*dx + dy*dy + dz*dz);
}

// signed distance to the union of the bubbles
dfloat mpsSwarmPhi(const dfloat x, const dfloat y, const dfloat z){
  dfloat d = 1.0e30;
  d = fmin(d, mpsSwarmDist(x, y, z, -1.46254302, 1.38973495, 1.05509848));
  d = fmin(d, mpsSwarmDist(x, y, z, -0.97972390, -0.01825965, -0.20203574));
  d = fmin(d, mpsSwarmDist(x, y, z, 0.60637189, 1.15489340, -1.62456165));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.04912033, -1.99157579, -0.21845122));
  d = fmin(d, mpsSwarmDist(x, y, z, 0.88616013, -1.08495111, 1.78108278));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.13360241, -0.31153370, -1.88383685));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.35031190, 0.22581729, 0.56917745));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.91672757, -1.92854192, -1.41415304));
  return d - MPS_SWARM_R;
}

// ---- flow (ins) macros: no boundaries (fully periodic); the boundary macros are never used ----
#define insInitialConditions3D(nu, t, x, y, z, u, v, w, p) \
{                                                         \
  *(u) = 0.0; *(v) = 0.0; *(w) = 0.0; *(p) = 0.0;         \
}

#define insVelocityDirichletConditions3D(bc, nu, t, x, y, z, nx, ny, nz, uM, vM, wM, uB, vB, wB) \
{ *(uB) = 0.f; *(vB) = 0.f; *(wB) = 0.f; }

#define insVelocityNeumannConditions3D(bc, nu, t, x, y, z, nx, ny, nz, uxM, uyM, uzM, vxM, vyM, vzM, wxM, wyM, wzM, uxB, uyB, uzB, vxB, vyB, vzB, wxB, wyB, wzB) \
{ *(uxB) = uxM; *(uyB) = uyM; *(uzB) = uzM; *(vxB) = vxM; *(vyB) = vyM; *(vzB) = vzM; *(wxB) = wxM; *(wyB) = wyM; *(wzB) = wzM; }

#define insPressureDirichletConditions3D(bc, nu, t, x, y, z, nx, ny, nz, pM, pB) \
{ *(pB) = pM; }

#define insPressureNeumannConditions3D(bc, nu, t, x, y, z, nx, ny, nz, pxM, pyM, pzM, pxB, pyB, pzB) \
{ *(pxB) = 0.f; *(pyB) = 0.f; *(pzB) = 0.f; }

// ---- level set macros ----
#define mpsPrescribedVelocity3D(t, x, y, z, u, v, w) \
{ *(u) = 0.0; *(v) = 0.0; *(w) = 0.0; }

#define mpsExactLevelSet3D(t, x, y, z, phi) \
{ *(phi) = mpsSwarmPhi(x, y, z); }

#define mpsLevelSetDirichletConditions3D(bc, t, x, y, z, nx, ny, nz, phiM, phiB) \
{ *(phiB) = phiM; }
