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

// Point and line probes (PROBE FILE, PROBE INTERVAL), quads and hexes with tensor GLL nodes.
// Probe file, one probe per line ('#' comments):
//   P <name> x y [z]                    pressure and level set at the point
//   H <name> x y [z0 z1 n]   (3D)        water column height on the vertical line (x,y,z0..z1): the length of the line
//   H <name> x [y0 y1 n]     (2D)        where phi < 0 (inside fluid), sampled at n points (midpoint rule)
// Every point is located once (bounding box, then Newton on the element map); the rank that owns the containing element
// with the lowest rank number evaluates the nodal interpolant of p (or phi) there. Output: <OUTPUT FILE NAME>_probes.txt,
// a header line with the names, then one line per PROBE INTERVAL: t, then p of every P probe and the height of every
// H probe. A point outside the mesh gives nan.

#include "mps.hpp"
#include <fstream>
#include <array>
#include <vector>
#include <sstream>

namespace {

// Lagrange basis on the 1D nodes z (n nodes) and its derivative at r
void lagrange(const memory<dfloat>& z, const int n, const dfloat r, dfloat* l, dfloat* dl) {
  for (int a=0;a<n;++a) {
    dfloat p = 1.0, d = 0.0;
    for (int b=0;b<n;++b) {
      if (b==a) continue;
      dfloat q = 1.0;
      for (int c=0;c<n;++c) if (c!=a && c!=b) q *= (r - z[c])/(z[a] - z[c]);
      d += q/(z[a] - z[b]);
      p *= (r - z[b])/(z[a] - z[b]);
    }
    l[a] = p; dl[a] = d;
  }
}

} // namespace

// locate (x,y,z) in element e: reference coordinates by Newton; true if inside (with a small tolerance)
static bool locate(mesh_t& mesh, const dlong e, const dfloat X[3], dfloat rst[3]) {
  const int Nq = mesh.N+1, dim = mesh.dim;
  std::vector<dfloat> lr(Nq), ls(Nq), lt(Nq), dr(Nq), ds(Nq), dt(Nq);
  rst[0] = rst[1] = rst[2] = 0.0;
  for (int it=0;it<30;++it) {
    lagrange(mesh.gllz, Nq, rst[0], lr.data(), dr.data());
    lagrange(mesh.gllz, Nq, rst[1], ls.data(), ds.data());
    if (dim==3) lagrange(mesh.gllz, Nq, rst[2], lt.data(), dt.data());
    dfloat f[3] = {0,0,0}, J[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    const int Nk = (dim==3) ? Nq : 1;
    for (int k=0;k<Nk;++k)
      for (int j=0;j<Nq;++j)
        for (int i=0;i<Nq;++i) {
          const dlong id = e*mesh.Np + i + Nq*(j + Nq*k);
          const dfloat c[3] = {mesh.x[id], mesh.y[id], (dim==3) ? mesh.z[id] : 0.0};
          const dfloat wk = (dim==3) ? lt[k] : 1.0, dwk = (dim==3) ? dt[k] : 0.0;
          const dfloat w = lr[i]*ls[j]*wk;
          const dfloat wr = dr[i]*ls[j]*wk, ws = lr[i]*ds[j]*wk, wt = lr[i]*ls[j]*dwk;
          for (int a=0;a<dim;++a) { f[a] += w*c[a]; J[a][0] += wr*c[a]; J[a][1] += ws*c[a]; if (dim==3) J[a][2] += wt*c[a]; }
        }
    for (int a=0;a<dim;++a) f[a] -= X[a];
    dfloat d[3];
    if (dim==2) {
      const dfloat det = J[0][0]*J[1][1] - J[0][1]*J[1][0];
      d[0] = ( J[1][1]*f[0] - J[0][1]*f[1])/det;
      d[1] = (-J[1][0]*f[0] + J[0][0]*f[1])/det;
      d[2] = 0.0;
    } else {
      const dfloat det = J[0][0]*(J[1][1]*J[2][2]-J[1][2]*J[2][1]) - J[0][1]*(J[1][0]*J[2][2]-J[1][2]*J[2][0])
                       + J[0][2]*(J[1][0]*J[2][1]-J[1][1]*J[2][0]);
      dfloat inv[3][3];
      inv[0][0] =  (J[1][1]*J[2][2]-J[1][2]*J[2][1])/det; inv[0][1] = -(J[0][1]*J[2][2]-J[0][2]*J[2][1])/det;
      inv[0][2] =  (J[0][1]*J[1][2]-J[0][2]*J[1][1])/det; inv[1][0] = -(J[1][0]*J[2][2]-J[1][2]*J[2][0])/det;
      inv[1][1] =  (J[0][0]*J[2][2]-J[0][2]*J[2][0])/det; inv[1][2] = -(J[0][0]*J[1][2]-J[0][2]*J[1][0])/det;
      inv[2][0] =  (J[1][0]*J[2][1]-J[1][1]*J[2][0])/det; inv[2][1] = -(J[0][0]*J[2][1]-J[0][1]*J[2][0])/det;
      inv[2][2] =  (J[0][0]*J[1][1]-J[0][1]*J[1][0])/det;
      for (int a=0;a<3;++a) d[a] = inv[a][0]*f[0] + inv[a][1]*f[1] + inv[a][2]*f[2];
    }
    dfloat dn = 0.0;
    for (int a=0;a<dim;++a) { rst[a] -= d[a]; dn += d[a]*d[a]; }
    if (dn < 1e-24) break;
    if (std::fabs(rst[0]) > 3 || std::fabs(rst[1]) > 3 || std::fabs(rst[2]) > 3) return false;
  }
  for (int a=0;a<dim;++a) if (std::fabs(rst[a]) > 1.0 + 1e-6) return false;
  for (int a=0;a<dim;++a) rst[a] = std::max((dfloat)-1.0, std::min((dfloat)1.0, rst[a]));
  return true;
}

void mps_t::ProbeSetup() {
  std::string fn;
  settings.getSetting("PROBE FILE", fn);
  if (fn.empty() || fn == "NONE") return;
  settings.getSetting("PROBE INTERVAL", probeInterval);

  std::ifstream in(fn);
  LIBP_ABORT("mps: cannot open PROBE FILE " << fn, !in.good());
  std::string line;
  std::vector<std::array<dfloat,3>> pts;     // all sample points
  while (std::getline(in, line)) {
    const size_t h = line.find('#');
    if (h != std::string::npos) line = line.substr(0, h);
    std::istringstream ss(line);
    std::string kind, name;
    if (!(ss >> kind >> name)) continue;
    probe_t p; p.name = name; p.kind = kind[0]; p.first = (int)pts.size();
    dfloat c[6] = {0,0,0,0,0,0};
    if (p.kind == 'P') {
      for (int a=0;a<mesh.dim;++a) ss >> c[a];
      pts.push_back({c[0], c[1], c[2]}); p.n = 1; p.dz = 0.0;
    } else if (p.kind == 'H') {
      int n = 100;
      if (mesh.dim==3) { ss >> c[0] >> c[1] >> c[2] >> c[3] >> n; }
      else             { ss >> c[0] >> c[2] >> c[3] >> n; }
      p.n = n; p.dz = (c[3]-c[2])/n;
      for (int k=0;k<n;++k) {
        const dfloat zk = c[2] + (k+0.5)*p.dz;
        if (mesh.dim==3) pts.push_back({c[0], c[1], zk});
        else             pts.push_back({c[0], zk, 0.0});
      }
    } else {
      LIBP_FORCE_ABORT("mps: unknown probe kind '" << kind << "' in " << fn << " (P or H)");
    }
    probes.push_back(p);
  }

  // locate: element bounding boxes, Newton; the lowest owning rank keeps the point
  const int Nq = mesh.N+1;
  const dlong Npt = (dlong)pts.size();
  probeElem.malloc(Npt, -1);
  probeW.malloc(Npt*mesh.Np, 0.0);
  memory<int> owner(Npt, mesh.size);
  std::vector<dfloat> lr(Nq), ls(Nq), lt(Nq), dd(Nq);
  for (dlong q=0;q<Npt;++q) {
    const dfloat X[3] = {pts[q][0], pts[q][1], pts[q][2]};
    for (dlong e=0;e<mesh.Nelements;++e) {
      dfloat lo[3] = {1e30,1e30,1e30}, hi[3] = {-1e30,-1e30,-1e30};
      for (int n=0;n<mesh.Np;++n) {
        const dlong id = e*mesh.Np+n;
        const dfloat c[3] = {mesh.x[id], mesh.y[id], (mesh.dim==3) ? mesh.z[id] : 0.0};
        for (int a=0;a<mesh.dim;++a) { lo[a] = std::min(lo[a], c[a]); hi[a] = std::max(hi[a], c[a]); }
      }
      bool in = true;
      for (int a=0;a<mesh.dim;++a) {
        const dfloat tol = 1e-6*(hi[a]-lo[a]);
        if (X[a] < lo[a]-tol || X[a] > hi[a]+tol) in = false;
      }
      if (!in) continue;
      dfloat rst[3];
      if (!locate(mesh, e, X, rst)) continue;
      probeElem[q] = e;
      owner[q] = mesh.rank;
      lagrange(mesh.gllz, Nq, rst[0], lr.data(), dd.data());
      lagrange(mesh.gllz, Nq, rst[1], ls.data(), dd.data());
      if (mesh.dim==3) lagrange(mesh.gllz, Nq, rst[2], lt.data(), dd.data());
      const int Nk = (mesh.dim==3) ? Nq : 1;
      for (int k=0;k<Nk;++k)
        for (int j=0;j<Nq;++j)
          for (int i=0;i<Nq;++i)
            probeW[q*mesh.Np + i + Nq*(j + Nq*k)] = lr[i]*ls[j]*((mesh.dim==3) ? lt[k] : 1.0);
      break;
    }
  }
  memory<int> gown(Npt);
  for (dlong q=0;q<Npt;++q) gown[q] = owner[q];
  comm.Allreduce(gown, Comm::Min);
  hlong Nmissing = 0;
  for (dlong q=0;q<Npt;++q) {
    if (gown[q] != mesh.rank) probeElem[q] = -1;   // another rank (lower number) evaluates it
    if (gown[q] == mesh.size) ++Nmissing;
  }
  probeInside.malloc(Npt, 0.0);
  probeFound.malloc(Npt);
  for (dlong q=0;q<Npt;++q) probeFound[q] = (gown[q] < mesh.size) ? 1 : 0;
  probeNpts = Npt;

  if (mesh.rank==0) {
    std::string out;
    settings.getSetting("OUTPUT FILE NAME", out);
    probeFile = out + "_probes.txt";
    // a run continued from a checkpoint appends to the probe file of the run it continues
    std::string rst;
    settings.getSetting("RESTART FILE", rst);
    const bool append = !(rst.empty() || rst == "NONE");
    std::ofstream f(probeFile, append ? std::ios::app : std::ios::trunc);
    f << "# t";
    for (auto& p : probes) f << " " << p.name << (p.kind=='P' ? "[p]" : "[h]");
    f << "\n";
    printf("mps: %d probes (%d sample points, %lld outside the mesh), every %g, written to %s\n",
           (int)probes.size(), (int)Npt, (long long)Nmissing, probeInterval, probeFile.c_str());
  }
}

void mps_t::ProbeOutput(const dfloat time) {
  if (probes.empty()) return;
  memory<dfloat> val(probeNpts, 0.0), pe(mesh.Np), fe(mesh.Np);
  for (dlong q=0;q<probeNpts;++q) {
    const dlong e = probeElem[q];
    if (e < 0) continue;
    flow.o_p.copyTo(pe, mesh.Np, e*mesh.Np);
    o_phi.copyTo(fe, mesh.Np, e*mesh.Np);
    dfloat sp = 0.0, sf = 0.0;
    for (int n=0;n<mesh.Np;++n) { sp += probeW[q*mesh.Np+n]*pe[n]; sf += probeW[q*mesh.Np+n]*fe[n]; }
    // P probes: pressure; H probes: 1 where the sample is inside the fluid (phi < 0)
    val[q] = sp;
    probeInside[q] = sf;
  }
  memory<dfloat> ph(probeNpts);
  for (dlong q=0;q<probeNpts;++q) ph[q] = probeInside[q];
  comm.Allreduce(val, Comm::Sum);
  comm.Allreduce(ph, Comm::Sum);
  if (mesh.rank==0) {
    std::ofstream f(probeFile, std::ios::app);
    f.precision(8);
    f << time;
    for (auto& p : probes) {
      if (!probeFound[p.first]) { f << " nan"; continue; }
      if (p.kind == 'P') f << " " << val[p.first];
      else {
        dfloat hgt = 0.0;
        for (int k=0;k<p.n;++k) if (probeFound[p.first+k] && ph[p.first+k] < 0.0) hgt += p.dz;
        f << " " << hgt;
      }
    }
    f << "\n";
  }
  for (dlong q=0;q<probeNpts;++q) probeInside[q] = 0.0;
}

// Plane-averaged profiles (PROFILE AXIS X|Y|Z, PROFILE BINS n): averages over the two other (homogeneous) directions,
// in n bins of equal width along the axis, at every output. Written to <OUTPUT FILE NAME>_profiles.txt as blocks
// "# t <time>" followed by one line per bin: centre, gas fraction <H>, mean velocities <u> <v> <w> (all fluid), liquid
// mean velocities <(1-H)u>/<1-H> etc., and the second moments <uu> <vv> <ww> <uv> of the liquid (raw, not centred;
// the post-processing subtracts the means), with H the smoothed indicator of the inside fluid (the bubbles).
void mps_t::ProfileOutput(const dfloat time) {
  std::string ax;
  settings.getSetting("PROFILE AXIS", ax);
  if (ax.empty() || ax == "NONE") return;
  int nb = 64;
  settings.getSetting("PROFILE BINS", nb);
  const int a = (ax == "X") ? 0 : ((ax == "Y") ? 1 : 2);
  const dlong N = mesh.Nelements*mesh.Np;
  memory<dfloat> hu(N*NVfields), hH(N);
  flow.o_u.copyTo(hu, N*NVfields);
  o_Hf.copyTo(hH, N);
  // axis range
  dfloat lo = 1e30, hi = -1e30;
  for (dlong n=0;n<N;++n) {
    const dfloat c = (a==0) ? mesh.x[n] : ((a==1) ? mesh.y[n] : mesh.z[n]);
    lo = std::min(lo, c); hi = std::max(hi, c);
  }
  comm.Allreduce(lo, Comm::Min);
  comm.Allreduce(hi, Comm::Max);
  const int NQ = 13;   // vol, H, u v w, liquid vol, liquid u v w, uu vv ww uv (liquid)
  memory<dfloat> acc(nb*NQ, 0.0);
  for (dlong e=0;e<mesh.Nelements;++e)
    for (int n=0;n<mesh.Np;++n) {
      const dlong id = e*mesh.Np+n;
      const dfloat c = (a==0) ? mesh.x[id] : ((a==1) ? mesh.y[id] : mesh.z[id]);
      int b = (int)((c - lo)/(hi - lo)*nb);
      b = std::max(0, std::min(nb-1, b));
      const dfloat w = mesh.wJ[id], H = hH[id], L = 1.0 - H;
      const dfloat u = hu[e*mesh.Np*NVfields + 0*mesh.Np + n];
      const dfloat v = hu[e*mesh.Np*NVfields + 1*mesh.Np + n];
      const dfloat ww = (NVfields > 2) ? hu[e*mesh.Np*NVfields + 2*mesh.Np + n] : 0.0;
      dfloat* q = acc.ptr() + b*NQ;
      q[0] += w; q[1] += w*H; q[2] += w*u; q[3] += w*v; q[4] += w*ww;
      q[5] += w*L; q[6] += w*L*u; q[7] += w*L*v; q[8] += w*L*ww;
      q[9] += w*L*u*u; q[10] += w*L*v*v; q[11] += w*L*ww*ww; q[12] += w*L*u*v;
    }
  comm.Allreduce(acc, Comm::Sum);
  if (mesh.rank==0) {
    std::string out;
    settings.getSetting("OUTPUT FILE NAME", out);
    // a new run starts the file, a restarted one (RESTART FILE) appends to it
    std::string rst;
    settings.getSetting("RESTART FILE", rst);
    const bool fresh = !profileStarted && (rst.empty() || rst == "NONE");
    std::ofstream f(out + "_profiles.txt", fresh ? std::ios::trunc : std::ios::app);
    f.precision(8);
    f << "# t " << time << "  columns: " << ax << " H u v w uL vL wL uuL vvL wwL uvL\n";
    for (int b=0;b<nb;++b) {
      const dfloat* q = acc.ptr() + b*NQ;
      const dfloat V = std::max(q[0], (dfloat)1e-300), VL = std::max(q[5], (dfloat)1e-300);
      f << lo + (b+0.5)*(hi-lo)/nb << " " << q[1]/V << " " << q[2]/V << " " << q[3]/V << " " << q[4]/V << " "
        << q[6]/VL << " " << q[7]/VL << " " << q[8]/VL << " " << q[9]/VL << " " << q[10]/VL << " " << q[11]/VL << " "
        << q[12]/VL << "\n";
    }
  }
  profileStarted = true;
}
