#!/usr/bin/env python3
"""Structured hexahedral mesh of [x0,x1]x[y0,y1]x[z0,z1] in Gmsh 2.2 ASCII format, with the boundary condition id
of each side as the physical tag of its boundary quads (ins/mps convention: 1 wall, 2 inflow, 3 outflow,
4 x-slip (u=0), 5 y-slip (v=0), 6 z-slip (w=0)). The vertex order of each hex is the libParanumal one
(r along x, s along y, t along z).

usage: genBoxHex.py out.msh x0 x1 y0 y1 z0 z1 NX NY NZ bcXmin bcXmax bcYmin bcYmax bcZmin bcZmax
e.g. (Rayleigh-Taylor, h = 1/10, two elements in z):
       genBoxHex.py rt3d_h10.msh 0 1 0 4 0 0.2 10 40 2 4 4 1 3 6 6
"""
import sys
out = sys.argv[1]
x0, x1, y0, y1, z0, z1 = map(float, sys.argv[2:8])
NX, NY, NZ = map(int, sys.argv[8:11])
bcX0, bcX1, bcY0, bcY1, bcZ0, bcZ1 = map(int, sys.argv[11:17])

def nid(i, j, k): return (k*(NY+1) + j)*(NX+1) + i + 1

quads = []
for k in range(NZ):
    for j in range(NY):
        quads.append((bcX0, nid(0, j, k), nid(0, j+1, k), nid(0, j+1, k+1), nid(0, j, k+1)))
        quads.append((bcX1, nid(NX, j, k), nid(NX, j, k+1), nid(NX, j+1, k+1), nid(NX, j+1, k)))
for k in range(NZ):
    for i in range(NX):
        quads.append((bcY0, nid(i, 0, k), nid(i, 0, k+1), nid(i+1, 0, k+1), nid(i+1, 0, k)))
        quads.append((bcY1, nid(i, NY, k), nid(i+1, NY, k), nid(i+1, NY, k+1), nid(i, NY, k+1)))
for j in range(NY):
    for i in range(NX):
        quads.append((bcZ0, nid(i, j, 0), nid(i+1, j, 0), nid(i+1, j+1, 0), nid(i, j+1, 0)))
        quads.append((bcZ1, nid(i, j, NZ), nid(i, j+1, NZ), nid(i+1, j+1, NZ), nid(i+1, j, NZ)))

with open(out, 'w') as f:
    f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n%d\n" % ((NX+1)*(NY+1)*(NZ+1)))
    for k in range(NZ+1):
        for j in range(NY+1):
            for i in range(NX+1):
                f.write("%d %.16g %.16g %.16g\n" % (nid(i, j, k), x0+(x1-x0)*i/NX, y0+(y1-y0)*j/NY, z0+(z1-z0)*k/NZ))
    f.write("$EndNodes\n$Elements\n%d\n" % (len(quads) + NX*NY*NZ))
    n = 1
    for (bc, a, b, c, d) in quads:
        f.write("%d 3 2 %d 1 %d %d %d %d\n" % (n, bc, a, b, c, d)); n += 1
    for k in range(NZ):
        for j in range(NY):
            for i in range(NX):
                v = (nid(i, j, k), nid(i+1, j, k), nid(i+1, j+1, k), nid(i, j+1, k),
                     nid(i, j, k+1), nid(i+1, j, k+1), nid(i+1, j+1, k+1), nid(i, j+1, k+1))
                f.write("%d 5 2 0 1 %s\n" % (n, " ".join(map(str, v)))); n += 1
    f.write("$EndElements\n")
print('%s: %d hexes, %d boundary quads' % (out, NX*NY*NZ, len(quads)))
