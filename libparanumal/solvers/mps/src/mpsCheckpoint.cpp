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

// Checkpoint and restart of the two-phase flow (CHECKPOINT INTERVAL, CHECKPOINT FILE, RESTART FILE, RESTART LEVEL SET).
// One binary file per rank, <name>_<rank>.chk, with the full time-stepping state: the velocity histories U^{n-i} and
// advection histories N^{n-i} of the BDF/EXT scheme, u, p, p^{n-1}, the level set, the step counters, the time step and
// the mass correction target. A restart needs the same mesh and the same number of ranks (the BOX mesh and the mesh
// partitioner are deterministic). A file is written to <name>_<rank>.chk.tmp and renamed after all ranks have written,
// so that a job killed while writing leaves the previous checkpoint intact.
// RESTART LEVEL SET INITIAL keeps the level set of the initial condition instead of the stored one: e.g. bubbles placed
// into a single-phase turbulent flow computed before (the stored phi is then ignored).

#include "mps.hpp"
#include <cstdio>

namespace {
const int CHK_MAGIC = 0x6d707331;   // "mps1"
const int CHK_VERSION = 1;

template <typename T>
void wr(FILE* f, const T& v) { fwrite(&v, sizeof(T), 1, f); }
template <typename T>
void rd(FILE* f, T& v) { LIBP_ABORT("mps: truncated checkpoint", fread(&v, sizeof(T), 1, f) != 1); }

void wrDev(FILE* f, deviceMemory<dfloat>& o, const dlong N) {
  memory<dfloat> h(N);
  o.copyTo(h, N);
  const long long n = N;
  wr(f, n);
  fwrite(h.ptr(), sizeof(dfloat), N, f);
}
void rdDev(FILE* f, deviceMemory<dfloat>& o, const dlong N, bool keep) {
  long long n;
  rd(f, n);
  LIBP_ABORT("mps: checkpoint array length " << n << " does not match " << N, n != (long long)N);
  memory<dfloat> h(N);
  LIBP_ABORT("mps: truncated checkpoint", fread(h.ptr(), sizeof(dfloat), N, f) != (size_t)N);
  if (!keep) o.copyFrom(h, N);
}
} // namespace

void mps_t::WriteCheckpoint(const dfloat time, const int tstep) {
  std::string base;
  settings.getSetting("CHECKPOINT FILE", base);
  if (base.empty() || base == "NONE") {
    settings.getSetting("OUTPUT FILE NAME", base);
    base += "_chk";
  }
  const std::string fn = base + "_" + std::to_string(mesh.rank) + ".chk";
  const dlong Ntot = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np;
  const dlong NU = Ntot*NVfields;

  FILE* f = fopen((fn + ".tmp").c_str(), "wb");
  LIBP_ABORT("mps: cannot write checkpoint " << fn, f == nullptr);
  wr(f, CHK_MAGIC); wr(f, CHK_VERSION);
  wr(f, mesh.rank); wr(f, mesh.size);
  const long long Ne = mesh.Nelements, Nh = mesh.totalHaloPairs;
  wr(f, Ne); wr(f, Nh); wr(f, mesh.Np); wr(f, NVfields);
  const double t = time, dts = flowDt, mt = massTarget;
  wr(f, t); wr(f, tstep); wr(f, flowStep); wr(f, flowShift); wr(f, dts); wr(f, mt); wr(f, Nreinits);
  wrDev(f, o_Uhist, 3*NU);
  wrDev(f, o_Nhist, 3*NU);
  wrDev(f, flow.o_u, NU);
  wrDev(f, flow.o_p, Ntot);
  wrDev(f, o_pPrev, Ntot);
  wrDev(f, o_phi, Ntot);
  fclose(f);
  comm.Barrier();
  std::rename((fn + ".tmp").c_str(), fn.c_str());
  comm.Barrier();
  if (mesh.rank==0)
    printf("%10.5f (%6d): checkpoint written to %s_<rank>.chk\n", time, tstep, base.c_str());
}

// returns true if a restart was read; time, tstep and the flow and level set state are set from the file
bool mps_t::ReadCheckpoint(dfloat& time, int& tstep) {
  std::string base;
  settings.getSetting("RESTART FILE", base);
  if (base.empty() || base == "NONE") return false;
  const bool keepPhi = settings.compareSetting("RESTART LEVEL SET", "INITIAL");
  const std::string fn = base + "_" + std::to_string(mesh.rank) + ".chk";
  const dlong Ntot = (mesh.Nelements+mesh.totalHaloPairs)*mesh.Np;
  const dlong NU = Ntot*NVfields;

  FILE* f = fopen(fn.c_str(), "rb");
  LIBP_ABORT("mps: cannot open restart file " << fn, f == nullptr);
  int magic, version, rank, size, Np, Nv;
  long long Ne, Nh;
  rd(f, magic); rd(f, version);
  LIBP_ABORT("mps: " << fn << " is not an mps checkpoint", magic != CHK_MAGIC || version != CHK_VERSION);
  rd(f, rank); rd(f, size); rd(f, Ne); rd(f, Nh); rd(f, Np); rd(f, Nv);
  LIBP_ABORT("mps: restart file " << fn << " was written by rank " << rank << " of " << size << " (this run: "
             << mesh.rank << " of " << mesh.size << ")", rank != mesh.rank || size != mesh.size);
  LIBP_ABORT("mps: restart file " << fn << " does not match the mesh (" << Ne << " elements, " << Nh << " halo, Np " << Np
             << ")", Ne != mesh.Nelements || Nh != mesh.totalHaloPairs || Np != mesh.Np || Nv != NVfields);
  double t, dts, mt;
  int ts, fs, fsh, nre;
  rd(f, t); rd(f, ts); rd(f, fs); rd(f, fsh); rd(f, dts); rd(f, mt); rd(f, nre);
  rdDev(f, o_Uhist, 3*NU, false);
  rdDev(f, o_Nhist, 3*NU, false);
  rdDev(f, flow.o_u, NU, false);
  rdDev(f, flow.o_p, Ntot, false);
  rdDev(f, o_pPrev, Ntot, false);
  rdDev(f, o_phi, Ntot, keepPhi);
  fclose(f);

  time = t; tstep = ts; flowStep = fs; flowShift = fsh; restartDt = dts;
  if (!keepPhi) { massTarget = mt; Nreinits = nre; }
  if (mesh.rank==0)
    printf("mps: restart from %s_<rank>.chk at t = %g (step %d, dt %g), level set %s\n", base.c_str(), t, ts, dts,
           keepPhi ? "from the initial condition" : "from the file");
  return true;
}
