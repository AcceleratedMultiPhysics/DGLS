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

#include "mesh.hpp"

namespace libp {

// Curved hexahedra on a vertical cylinder (axis along z through (MESH CYLINDER CENTER X, MESH CYLINDER CENTER Y), radius
// MESH CYLINDER RADIUS > 0). A face whose four vertices lie on the cylinder is curved: each of its nodes is placed on the
// cylinder at the angle and height interpolated bilinearly from the face vertices (equal-angle spacing along the arc,
// straight along the axis), and the displacement d of the face is blended linearly into the element,
// x(r,s,t) += (1 + sigma xi)/2 d(face coordinates), xi the reference coordinate normal to the face (sigma = +-1 its side):
// single-face transfinite (Gordon-Hall) map, zero on the opposite face. Elements sharing an arc edge through a face
// between them get identical edge displacements, so the mesh stays conforming. Called at the end of PhysicalNodesHex3D,
// hence used by every mesh built from the settings (p-multigrid levels included).
void mesh_t::CurveCylinderHex3D(){

  dfloat R = 0.0, xc = 0.0, yc = 0.0;
  settings.getSetting("MESH CYLINDER RADIUS", R);
  if (R <= 0.0) return;
  settings.getSetting("MESH CYLINDER CENTER X", xc);
  settings.getSetting("MESH CYLINDER CENTER Y", yc);
  const dfloat tol = 1e-6*R;

  // reference coordinate normal to face f and its side (faces 0: t=-1, 1: s=-1, 2: r=+1, 3: s=+1, 4: r=-1, 5: t=+1)
  const int normalDir[6] = {2, 1, 0, 1, 0, 2};
  const dfloat side[6]   = {-1, -1, +1, +1, -1, +1};
  // reference coordinates of the vertices (libParanumal order)
  const dfloat vr[8] = {-1, +1, +1, -1, -1, +1, +1, -1};
  const dfloat vs[8] = {-1, -1, +1, +1, -1, -1, +1, +1};
  const dfloat vt[8] = {-1, -1, -1, -1, +1, +1, +1, +1};
  // edges (vertex pairs)
  const int edges[12][2] = {{0,1},{1,2},{2,3},{3,0},{4,5},{5,6},{6,7},{7,4},{0,4},{1,5},{2,6},{3,7}};

  hlong Ncurved = 0, Nbad = 0;
  dfloat dmax = 0.0;

  for (dlong e=0;e<Nelements;++e) {
    const dlong id = e*Nverts;
    int onC[8];
    dfloat th[8];
    for (int v=0;v<Nverts;++v) {
      const dfloat dx = EX[id+v]-xc, dy = EY[id+v]-yc;
      onC[v] = (std::abs(std::sqrt(dx*dx+dy*dy) - R) < tol) ? 1 : 0;
      th[v] = std::atan2(dy, dx);
    }

    int curved[6] = {0,0,0,0,0,0}, nCurved = 0;
    for (int f=0;f<Nfaces;++f) {
      int all = 1;
      for (int m=0;m<NfaceVertices;++m) all &= onC[faceVertices[f*NfaceVertices+m]];
      if (all) { curved[f] = 1; ++nCurved; }
    }

    // an arc edge (both vertices on the cylinder, different angles) must belong to a curved face of this element,
    // otherwise the element would keep a straight chord where a neighbour has the arc
    for (int g=0;g<12;++g) {
      const int a = edges[g][0], b = edges[g][1];
      if (!(onC[a] && onC[b])) continue;
      dfloat dth = th[b]-th[a];
      while (dth >  M_PI) dth -= 2*M_PI;
      while (dth < -M_PI) dth += 2*M_PI;
      if (std::abs(dth) < 1e-12) continue;
      int ok = 0;
      for (int f=0;f<Nfaces;++f) {
        if (!curved[f]) continue;
        int ha = 0, hb = 0;
        for (int m=0;m<NfaceVertices;++m) {
          ha |= (faceVertices[f*NfaceVertices+m]==a);
          hb |= (faceVertices[f*NfaceVertices+m]==b);
        }
        ok |= (ha && hb);
      }
      if (!ok) ++Nbad;
    }
    if (nCurved == 0) continue;
    LIBP_ABORT("CurveCylinderHex3D: element " << e << " has " << nCurved << " faces on the cylinder", nCurved > 1);

    int f = 0;
    while (!curved[f]) ++f;
    ++Ncurved;

    // vertex angles unwrapped around the first face vertex
    const int v0 = faceVertices[f*NfaceVertices+0];
    for (int v=0;v<Nverts;++v) {
      dfloat d = th[v]-th[v0];
      while (d >  M_PI) d -= 2*M_PI;
      while (d < -M_PI) d += 2*M_PI;
      th[v] = th[v0] + d;
    }

    for (int n=0;n<Np;++n) {
      dfloat rst[3] = {r[n], s[n], t[n]};
      const dfloat lambda = 0.5*(1.0 + side[f]*rst[normalDir[f]]);
      rst[normalDir[f]] = side[f];                       // projection onto the curved face
      dfloat px = 0, py = 0, pz = 0, ang = 0;
      for (int v=0;v<Nverts;++v) {
        const dfloat w = 0.125*(1+vr[v]*rst[0])*(1+vs[v]*rst[1])*(1+vt[v]*rst[2]);
        px += w*EX[id+v]; py += w*EY[id+v]; pz += w*EZ[id+v];
        if (onC[v]) ang += w*th[v];                      // only the face vertices have w != 0
      }
      const dfloat dx = xc + R*std::cos(ang) - px;
      const dfloat dy = yc + R*std::sin(ang) - py;
      x[e*Np+n] += lambda*dx;
      y[e*Np+n] += lambda*dy;
      (void) pz;                                         // the axis direction is straight: no displacement in z
      dmax = std::max(dmax, std::sqrt(dx*dx+dy*dy));
    }
  }

  comm.Allreduce(Ncurved);
  comm.Allreduce(Nbad);
  comm.Allreduce(dmax, Comm::Max);
  if (rank==0)
    std::cout << "mesh: cylinder (" << xc << ", " << yc << "), R " << R << ": " << Ncurved
              << " curved hexes, max face displacement " << dmax << std::endl;
  LIBP_ABORT("CurveCylinderHex3D: " << Nbad << " arc edges on the cylinder are not on a curved face (non-conforming)",
             Nbad > 0);
}

// Volume of the mesh (sum of the quadrature weights times J) and area of the boundary faces on the cylinder (all face
// nodes at distance R from the axis): checks of the curved geometry, printed after the geometric factors.
void mesh_t::ReportCylinderGeometryHex3D(){

  dfloat R = 0.0, xc = 0.0, yc = 0.0;
  settings.getSetting("MESH CYLINDER RADIUS", R);
  if (R <= 0.0) return;
  settings.getSetting("MESH CYLINDER CENTER X", xc);
  settings.getSetting("MESH CYLINDER CENTER Y", yc);

  dfloat vol = 0.0, area = 0.0, rerr = 0.0;
  for (dlong e=0;e<Nelements;++e)
    for (int n=0;n<Np;++n) vol += vgeo[Nvgeo*Np*e + Np*JWID + n];
  for (dlong e=0;e<Nelements;++e)
    for (int f=0;f<Nfaces;++f) {
      if (EToB[e*Nfaces+f] <= 0) continue;
      int on = 1;
      dfloat er = 0.0;
      for (int i=0;i<Nfp;++i) {
        const dlong k = e*Np + faceNodes[f*Nfp+i];
        const dfloat d = std::sqrt((x[k]-xc)*(x[k]-xc) + (y[k]-yc)*(y[k]-yc)) - R;
        const dfloat nz = sgeo[Nsgeo*(Nfaces*Nfp*e + Nfp*f + i) + NZID];
        on &= (std::abs(d) < 0.25*R) && (std::abs(nz) < 0.5);   // horizontal normal, near the circle (chords: ~h^2/(8R))
        er = std::max(er, std::abs(d));
      }
      if (!on) continue;
      rerr = std::max(rerr, er);
      for (int i=0;i<Nfp;++i) area += sgeo[Nsgeo*(Nfaces*Nfp*e + Nfp*f + i) + WSJID];
    }
  comm.Allreduce(vol);
  comm.Allreduce(area);
  comm.Allreduce(rerr, Comm::Max);
  if (rank==0)
    std::cout << std::setprecision(12) << "mesh: volume " << vol << ", cylinder wall area " << area
              << ", max |dist-R| of cylinder face nodes " << rerr << std::setprecision(6) << std::endl;
}

} //namespace libp
