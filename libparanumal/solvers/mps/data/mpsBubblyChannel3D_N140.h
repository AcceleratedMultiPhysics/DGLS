/* Turbulent bubbly upflow in a vertical channel (Lu & Tryggvason 2013), written by
   paperSetup/bubblyChannel3D/make_setups.py: x streamwise (up), y wall-normal (walls at y = -1, 1), z spanwise; box
   x in [-pi/2, pi/2], z in [-pi/4, pi/4], periodic in x and z. N140: 140 bubbles, void fraction
   0.0304. Initial velocity: Reichardt mean profile with u_tau = 0.041667 (Re+ = 250, nu = 1/6000)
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
  d = fmin(d, mpsChDist(x, y, z, -1.14867860, 0.61148338, 0.41433620) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.76947335, -0.00803425, -0.07933925) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.47624337, 0.50815310, -0.63796387) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.48174010, 0.59094658, -0.10560924) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.82397718, -0.87629335, -0.08578559) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.69598854, -0.47737849, 0.69942957) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.26112155, -0.82616163, -0.74542790) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.13010112, 0.77290253, -0.18660395) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.89032925, -0.13707483, -0.73978100) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.83853993, -0.47367489, -0.44173771) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.12690946, -0.36998436, -0.75164221) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.06053249, 0.09935961, 0.22351546) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.98675457, 0.86687641, 0.56540269) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.19100932, -0.29445647, 0.34790689) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.66347851, 0.76813543, -0.12235404) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.03683771, 0.29973780, -0.30886802) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.27514259, 0.67316304, 0.54380563) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.01659961, 0.15664397, -0.73116512) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.80820621, 0.52343148, -0.13459526) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.02727754, 0.08588582, 0.31893568) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.54816340, -0.22052268, -0.09587885) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.02647259, 0.49005900, 0.03288999) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.33534901, -0.01813940, -0.73894192) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.43417697, 0.35795248, 0.75898949) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.29274532, -0.18726455, -0.51781427) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.00703264, 0.84845488, 0.42493675) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.12446189, 0.63411001, -0.42069675) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.04326496, 0.79634260, 0.12219980) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.12839145, -0.40606812, 0.07539243) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.43607315, -0.86995193, 0.44556460) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.00683619, 0.67967606, 0.37778188) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.23219298, -0.78122300, 0.58121059) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.21990939, -0.52828262, 0.00741489) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.04735916, -0.25204966, -0.24178024) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.12088470, 0.21734144, 0.17663992) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.13148571, -0.83076403, -0.42473542) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.01407074, 0.14865113, 0.56707139) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.93757358, 0.52289171, 0.49705866) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.76876645, 0.60147090, 0.27192609) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.30930857, -0.85062449, -0.76252741) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.80294954, -0.44077576, -0.61341383) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.39207731, -0.27381576, -0.67620366) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.06931795, 0.04818950, -0.52127670) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.55919794, -0.04616302, -0.74827306) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.35639137, -0.13918312, -0.49002671) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.22911139, 0.70368056, 0.01589015) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.50539431, -0.84855844, -0.55533660) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.68749191, -0.59799944, 0.32139377) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.55975577, 0.07867581, -0.43888089) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.49412424, 0.52414711, 0.02607446) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.86960610, 0.26137130, -0.16509382) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.23827712, -0.31460738, 0.20569242) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.38611744, -0.35445353, 0.73498080) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.17977562, -0.34075955, 0.56315311) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.59576024, 0.77314764, 0.38302630) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.18977737, -0.81326691, 0.50173451) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.45204766, 0.12369380, -0.51597974) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.15541829, 0.83384442, 0.32047880) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.96095462, -0.69621337, 0.26068548) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.64065659, -0.00035214, -0.27434640) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.16748340, 0.70343375, -0.75697777) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.88812942, -0.28319166, -0.45077174) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.54806677, 0.59435388, 0.67887849) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.04869870, 0.85449448, -0.41682583) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.70831977, -0.73096279, -0.51884323) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.29115620, -0.50517598, 0.40701875) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.31481532, 0.60039266, -0.20717547) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.50175873, -0.36746109, 0.57714171) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.44784131, -0.75117958, 0.57517591) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.90514452, 0.57817051, -0.24991768) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.22236672, -0.48626323, -0.65699615) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.33538800, -0.07432610, -0.35000049) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.90168316, 0.57687196, -0.76594896) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.20970189, -0.80955858, -0.40898295) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.53359515, -0.13901609, -0.60387980) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.04494575, -0.45510030, 0.38328438) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.24773333, 0.72294538, -0.19120162) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.47737804, 0.72023200, -0.32354700) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.47767979, -0.81026842, -0.76889514) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.51608118, -0.35983225, 0.15169281) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.22094131, -0.50125984, 0.18505061) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.50781646, 0.07552723, 0.29560786) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.50841785, -0.42400865, 0.06534868) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.60531856, -0.44636909, -0.65758441) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.68867882, 0.85074302, -0.08183497) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.47755518, 0.25250030, 0.69230417) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.34407178, -0.34005964, -0.27136855) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.57574352, 0.61095719, 0.61810874) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.61949276, -0.29157321, 0.06946912) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.24814007, 0.16889407, -0.40039912) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.50678943, -0.45098363, -0.67178634) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.16086448, -0.75518719, -0.66738456) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.42531539, -0.36815407, 0.45896274) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.00449118, 0.51917095, -0.66427879) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.23503002, 0.02527052, 0.65872434) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.64877189, 0.69301548, -0.56284672) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.26633919, 0.53478705, 0.63955564) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.07039881, 0.43328540, 0.29781541) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.67489092, 0.29529058, -0.38863636) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.36843317, 0.81555915, 0.48420210) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.15478605, 0.07282467, 0.55180923) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.76036252, -0.83704104, 0.23002560) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.45570861, -0.63661996, -0.58884597) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.31075958, 0.19790306, -0.41857064) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.54730609, 0.05051506, 0.00141312) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.46759337, -0.10856216, 0.29297414) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.72703350, -0.46046057, -0.00774049) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.06651729, -0.48389073, -0.13784345) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.70615035, 0.25769071, -0.70968995) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.06981368, 0.46820903, 0.60163002) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.59124135, 0.33890026, 0.54819397) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.40333548, 0.35425749, 0.37136471) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.78352763, -0.49699111, 0.10919760) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.80974587, -0.78824553, 0.28531388) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.05306766, 0.40461722, -0.72145311) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.73033784, 0.72663869, 0.72168484) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.50176687, 0.35271767, -0.08630154) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.33300228, 0.82932525, -0.18479898) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.54831072, -0.65765907, 0.64227468) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.44332331, -0.67023135, 0.15814633) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.28832250, -0.67216155, -0.32126631) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.79100160, 0.43925519, -0.77910091) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.71243248, 0.15089903, -0.39131328) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.57656755, 0.51231966, 0.48483354) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.36676088, -0.38007650, -0.61553349) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.96619396, -0.67219411, 0.38840332) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.18122487, -0.08878823, -0.30662072) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.02419299, 0.25989611, -0.19233111) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.93018144, -0.87317884, -0.34931172) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.05115644, -0.16022100, 0.38426488) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 1.53181448, -0.34260760, -0.51787140) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.37709702, 0.05448288, -0.22081936) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -1.55974030, -0.19507375, -0.11644396) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.29765940, 0.63579174, 0.13261923) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.73460110, 0.70032014, 0.39077244) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.02292718, 0.43255228, 0.22046975) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, 0.13900529, -0.61235686, 0.52303635) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.04855935, -0.05789937, -0.71410277) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.45497389, 0.27604463, -0.75438846) - 0.080000);
  d = fmin(d, mpsChDist(x, y, z, -0.30811569, 0.33247850, 0.16492406) - 0.080000);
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
