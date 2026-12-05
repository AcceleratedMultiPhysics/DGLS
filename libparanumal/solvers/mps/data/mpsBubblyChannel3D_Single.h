/* Turbulent bubbly upflow in a vertical channel (Lu & Tryggvason 2013), written by
   paperSetup/bubblyChannel3D/make_setups.py: x streamwise (up), y wall-normal (walls at y = -1, 1), z spanwise; box
   x in [-pi/2, pi/2], z in [-pi/4, pi/4], periodic in x and z. Single: 0 bubbles, void fraction
   0.0000. Initial velocity: Reichardt mean profile with u_tau = 0.041667 (Re+ = 250, nu = 1/6000)
   plus divergence-free perturbations; p = 0. The perturbations only matter for the single-phase spin-up: the bubbly
   runs restart from its checkpoint and take only the level set from here (RESTART LEVEL SET INITIAL). */
#define MPS_CH_UTAU 0.0416666667
#define MPS_CH_RET 250.0

// Reichardt's law of the wall, u+ (y+)
dfloat mpsChReichardt(const dfloat yp){
  return 2.43902439*log(1.0 + 0.41*yp) + 7.8*(1.0 - exp(-yp/11.0) - (yp/11.0)*exp(-yp/3.0));
}

// perturbation: v, w from psi = sum a (1-y^2)^2 sin(kx x + p) sin(kz z + q) (streamwise vortices, modulated in x)
// and u, v from chi = sum b (1-y^2)^2 cos(kx x + p') sin(kz z + q') (streaks); both divergence free, zero at the walls
void mpsChPerturb(const dfloat x, const dfloat y, const dfloat z, dfloat *up, dfloat *vp, dfloat *wp){
  const dfloat f = (1.0-y*y)*(1.0-y*y), fy = -4.0*y*(1.0-y*y);
  dfloat u = 0.0, v = 0.0, w = 0.0;
  { const dfloat sz = sin(4.00000000*z + 0.79376045), cz = cos(4.00000000*z + 0.79376045); v += 1.03349969e-02*f*4.00000000*cz; w -= 1.03349969e-02*fy*sz; }
  { const dfloat sz = sin(8.00000000*z + 1.55471756), cz = cos(8.00000000*z + 1.55471756); v += 7.18154129e-03*f*8.00000000*cz; w -= 7.18154129e-03*fy*sz; }
  { const dfloat sz = sin(12.00000000*z + 4.03297832), cz = cos(12.00000000*z + 4.03297832); v += 5.61421931e-03*f*12.00000000*cz; w -= 5.61421931e-03*fy*sz; }
  { const dfloat sx = sin(2.00000000*x + 2.84711503), sz = sin(4.00000000*z + 3.11006799), cz = cos(4.00000000*z + 3.11006799); v += 1.22932020e-02*f*sx*4.00000000*cz; w -= 1.22932020e-02*fy*sx*sz; }
  { const dfloat cx = cos(2.00000000*x + 5.21831906), sx = sin(2.00000000*x + 5.21831906), sz = sin(4.00000000*z + 0.56275741); u += 2.00890897e-02*fy*cx*sz; v += 2.00890897e-02*f*2.00000000*sx*sz; }
  { const dfloat sx = sin(2.00000000*x + 0.12560908), sz = sin(8.00000000*z + 1.67614939), cz = cos(8.00000000*z + 1.67614939); v += 5.19899572e-03*f*sx*8.00000000*cz; w -= 5.19899572e-03*fy*sx*sz; }
  { const dfloat cx = cos(2.00000000*x + 5.66783716), sx = sin(2.00000000*x + 5.66783716), sz = sin(8.00000000*z + 2.38180111); u += 2.37191361e-02*fy*cx*sz; v += 2.37191361e-02*f*2.00000000*sx*sz; }
  { const dfloat sx = sin(2.00000000*x + 1.62330306), sz = sin(12.00000000*z + 6.23042161), cz = cos(12.00000000*z + 6.23042161); v += 3.12772769e-03*f*sx*12.00000000*cz; w -= 3.12772769e-03*fy*sx*sz; }
  { const dfloat cx = cos(2.00000000*x + 3.89663023), sx = sin(2.00000000*x + 3.89663023), sz = sin(12.00000000*z + 2.37004976); u += 1.79130443e-02*fy*cx*sz; v += 1.79130443e-02*f*2.00000000*sx*sz; }
  { const dfloat sx = sin(4.00000000*x + 2.12647236), sz = sin(4.00000000*z + 4.34356959), cz = cos(4.00000000*z + 4.34356959); v += 1.39926037e-02*f*sx*4.00000000*cz; w -= 1.39926037e-02*fy*sx*sz; }
  { const dfloat cx = cos(4.00000000*x + 4.08231974), sx = sin(4.00000000*x + 4.08231974), sz = sin(4.00000000*z + 5.66350590); u += 2.52342320e-02*fy*cx*sz; v += 2.52342320e-02*f*4.00000000*sx*sz; }
  { const dfloat sx = sin(4.00000000*x + 0.89307926), sz = sin(8.00000000*z + 0.40447061), cz = cos(8.00000000*z + 0.40447061); v += 6.66222270e-03*f*sx*8.00000000*cz; w -= 6.66222270e-03*fy*sx*sz; }
  { const dfloat cx = cos(4.00000000*x + 3.07038425), sx = sin(4.00000000*x + 3.07038425), sz = sin(8.00000000*z + 1.21802059); u += 3.27909667e-02*fy*cx*sz; v += 3.27909667e-02*f*4.00000000*sx*sz; }
  { const dfloat sx = sin(4.00000000*x + 3.63772418), sz = sin(12.00000000*z + 4.58007427), cz = cos(12.00000000*z + 4.58007427); v += 5.46514115e-03*f*sx*12.00000000*cz; w -= 5.46514115e-03*fy*sx*sz; }
  { const dfloat cx = cos(4.00000000*x + 1.79481218), sx = sin(4.00000000*x + 1.79481218), sz = sin(12.00000000*z + 2.24119171); u += 3.16941707e-02*fy*cx*sz; v += 3.16941707e-02*f*4.00000000*sx*sz; }
  *up = u; *vp = v; *wp = w;
}

// level set: signed distance to the union of the bubbles (minimum image in x and z), or +1 without bubbles
dfloat mpsChDist(const dfloat x, const dfloat y, const dfloat z, const dfloat cx, const dfloat cy, const dfloat cz){
  dfloat dx = x - cx, dz = z - cz;
  dx -= 3.141592653589793*round(dx/3.141592653589793);
  dz -= 1.570796326794897*round(dz/1.570796326794897);
  return sqrt(dx*dx + (y-cy)*(y-cy) + dz*dz);
}

dfloat mpsChPhi(const dfloat x, const dfloat y, const dfloat z){
  dfloat d = 1.0;
  return d;
}

// ---- flow (ins) macros ----
#define insInitialConditions3D(nu, t, x, y, z, u, v, w, p)            \
{                                                                     \
  dfloat up_, vp_, wp_;                                               \
  mpsChPerturb(x, y, z, &up_, &vp_, &wp_);                            \
  *(u) = MPS_CH_UTAU*mpsChReichardt(MPS_CH_RET*(1.0 - fabs(y))) + up_;\
  *(v) = vp_;                                                         \
  *(w) = wp_;                                                         \
  *(p) = 0.0;                                                         \
}

/* wall 1 (no slip) */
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
{ *(phi) = mpsChPhi(x, y, z); }

#define mpsLevelSetDirichletConditions3D(bc, t, x, y, z, nx, ny, nz, phiM, phiB) \
{ *(phiB) = phiM; }
