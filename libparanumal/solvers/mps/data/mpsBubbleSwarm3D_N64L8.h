/* Bubble swarm in the fully periodic cube [-4,4]^3 (BOX PERIODIC XYZ): 64 spheres of radius 0.5
   (void fraction 0.0654), centres from paperSetup/bubbleSwarm3D/make_setups.py (seed 1, minimum centre
   distance 1.5 D with periodic images). phi < 0 inside the bubbles. Fluid at rest, p = 0 (the weight of the mean
   density is removed by GRAVITY MEAN DENSITY, so there is no hydrostatic pressure to start from). */
#define MPS_SWARM_L 8.0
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
  d = fmin(d, mpsSwarmDist(x, y, z, -2.92508605, 2.77946990, 2.11019695));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.95944779, -0.03651930, -0.40407148));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.21274378, 2.30978681, -3.24912331));
  d = fmin(d, mpsSwarmDist(x, y, z, -3.77322019, 2.68612083, -0.53786346));
  d = fmin(d, mpsSwarmDist(x, y, z, 2.09824066, -3.98315157, -0.43690245));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.77232026, -2.16990223, 3.56216556));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.21141966, -3.75528014, -3.79643311));
  d = fmin(d, mpsSwarmDist(x, y, z, 0.33129978, 3.51319330, -0.95036610));
  d = fmin(d, mpsSwarmDist(x, y, z, -2.26720482, -0.62306740, -3.76767370));
  d = fmin(d, mpsSwarmDist(x, y, z, -2.13532440, -2.15306767, -2.24975170));
  d = fmin(d, mpsSwarmDist(x, y, z, -0.32317227, -1.68174708, -3.82808236));
  d = fmin(d, mpsSwarmDist(x, y, z, 2.70062381, 0.45163458, 1.13835490));
  d = fmin(d, mpsSwarmDist(x, y, z, -3.03288032, -1.33843852, 1.77187526));
  d = fmin(d, mpsSwarmDist(x, y, z, 2.64028555, 1.36244453, -1.57305191));
  d = fmin(d, mpsSwarmDist(x, y, z, 0.70064485, 3.05983201, 2.76957935));
  d = fmin(d, mpsSwarmDist(x, y, z, 0.04227056, 0.71201806, -3.72379336));
  d = fmin(d, mpsSwarmDist(x, y, z, -2.05808021, 2.37923398, -0.68548801));
  d = fmin(d, mpsSwarmDist(x, y, z, -2.61594079, 0.39039009, 1.62432610));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.39588664, -1.00237584, -0.48830696));
  d = fmin(d, mpsSwarmDist(x, y, z, 0.06741191, 2.22754092, 0.16750734));
  d = fmin(d, mpsSwarmDist(x, y, z, -3.65210168, 1.62705671, 3.86550174));
  d = fmin(d, mpsSwarmDist(x, y, z, 0.74546984, -0.85120251, -2.63720643));
  d = fmin(d, mpsSwarmDist(x, y, z, -0.32694614, -1.84576418, 0.38397048));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.65693025, -3.95432696, 2.26924186));
  d = fmin(d, mpsSwarmDist(x, y, z, -0.59127456, -3.55101362, 2.96008124));
  d = fmin(d, mpsSwarmDist(x, y, z, -0.12059910, -1.14568028, -1.23137665));
  d = fmin(d, mpsSwarmDist(x, y, z, -0.33482560, -3.77620013, -2.16315975));
  d = fmin(d, mpsSwarmDist(x, y, z, 2.38751152, 2.37678050, 2.53149896));
  d = fmin(d, mpsSwarmDist(x, y, z, -0.90754316, -0.63265057, -2.49568556));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.75068378, -2.71817926, 1.63684502));
  d = fmin(d, mpsSwarmDist(x, y, z, -3.52971907, -1.61115240, 3.74322648));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.00427395, -1.54890704, 2.86811525));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.51709098, 3.51430746, 1.95073695));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.69760900, 0.56224456, -2.62786324));
  d = fmin(d, mpsSwarmDist(x, y, z, -2.44705084, -3.16460622, 1.32766023));
  d = fmin(d, mpsSwarmDist(x, y, z, 2.26160301, -1.28723482, -2.29576163));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.80372149, -3.32255816, -2.64244687));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.27771812, -1.67027770, 2.93935859));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.86066901, -1.63560112, 0.77256515));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.75370621, 3.86701374, -0.41678208));
  d = fmin(d, mpsSwarmDist(x, y, z, 0.63188349, 0.76770032, -2.03921597));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.65208405, 3.15007038, -2.86655482));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.28385340, -3.74592043, -1.47145058));
  d = fmin(d, mpsSwarmDist(x, y, z, 0.39415945, 0.33102122, 2.81034133));
  d = fmin(d, mpsSwarmDist(x, y, z, -3.94018262, 0.22961392, 0.00719696));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.19071674, -0.49346435, 1.49210505));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.79819709, 1.17132141, -3.61442125));
  d = fmin(d, mpsSwarmDist(x, y, z, -3.42758889, 0.09353367, 3.01939263));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.50558375, 1.54045572, 2.79192898));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.84976847, 2.46354987, 1.02758802));
  d = fmin(d, mpsSwarmDist(x, y, z, -2.34715347, -1.72174709, 0.33871545));
  d = fmin(d, mpsSwarmDist(x, y, z, -1.81419442, 0.68590467, -1.99294216));
  d = fmin(d, mpsSwarmDist(x, y, z, -0.80477802, 2.26469849, 1.46730307));
  d = fmin(d, mpsSwarmDist(x, y, z, -2.36868760, -3.96899474, -1.77902999));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.90073353, -1.55730726, -2.63749740));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.70749599, 2.52002755, -1.84191493));
  d = fmin(d, mpsSwarmDist(x, y, z, -3.06050626, -3.27169834, -3.77901688));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.10010410, 1.95691414, 1.49417101));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.04850419, 3.75675847, 1.13282666));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.87749978, -3.67905652, 0.25172043));
  d = fmin(d, mpsSwarmDist(x, y, z, -0.45320179, -2.97437502, -0.83849390));
  d = fmin(d, mpsSwarmDist(x, y, z, 3.37831459, 2.41094143, -2.92335027));
  d = fmin(d, mpsSwarmDist(x, y, z, 1.97426251, 2.16266009, 0.11427038));
  d = fmin(d, mpsSwarmDist(x, y, z, 2.36985502, 0.67678079, -3.67904733));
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
