#!/usr/bin/env python3
"""Hexahedral mesh (Gmsh 2.2 ASCII) of the 3D dam break tank with a box obstacle (Kleefsman et al. 2005, MARIN; SPHERIC
benchmark Test 2): tank [0,3.22]x[0,1]x[0,1] m, box [0.6635,0.8245]x[0.2985,0.7015]x[0,0.161] m removed. The grid is a
tensor product with lines at the faces of the box, every interval divided into near-uniform cells of size about h.
Boundary tags (ins/mps convention): 1 no-slip wall (floor, side walls, end walls and the five faces of the box),
3 outflow at the open top z = 1 (TOP=1 tags the top as a wall instead). Hex vertex order: libParanumal (r along x,
s along y, t along z).

usage: genTankObstacleHex.py out.msh h [TOP]
e.g.   genTankObstacleHex.py dam3d_h30.msh 0.03       (108 x 34 x 34 cells minus the box)
"""
import sys, math

out = sys.argv[1]
h = float(sys.argv[2])
topTag = 1 if (len(sys.argv) > 3 and sys.argv[3] == '1') else 3

XB = [0.0, 0.6635, 0.8245, 3.22]
YB = [0.0, 0.2985, 0.7015, 1.0]
ZB = [0.0, 0.161, 1.0]


def lines(br):
    pts = [br[0]]
    for a, b in zip(br[:-1], br[1:]):
        n = max(1, math.ceil((b - a) / h - 1e-9))
        pts += [a + (b - a) * k / n for k in range(1, n + 1)]
    return pts


X, Y, Z = lines(XB), lines(YB), lines(ZB)
NX, NY, NZ = len(X) - 1, len(Y) - 1, len(Z) - 1


def solid(i, j, k):
    """cell (i,j,k) inside the box obstacle"""
    xc, yc, zc = 0.5 * (X[i] + X[i + 1]), 0.5 * (Y[j] + Y[j + 1]), 0.5 * (Z[k] + Z[k + 1])
    return XB[1] < xc < XB[2] and YB[1] < yc < YB[2] and zc < ZB[1]


def keep(i, j, k):
    return 0 <= i < NX and 0 <= j < NY and 0 <= k < NZ and not solid(i, j, k)


def nid(i, j, k):
    return (k * (NY + 1) + j) * (NX + 1) + i + 1


hexes, quads = [], []
for k in range(NZ):
    for j in range(NY):
        for i in range(NX):
            if not keep(i, j, k):
                continue
            v = (nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                 nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1))
            hexes.append(v)
            # boundary faces: neighbour outside the tank or inside the box
            faces = {(-1, 0, 0): (v[0], v[3], v[7], v[4]), (1, 0, 0): (v[1], v[5], v[6], v[2]),
                     (0, -1, 0): (v[0], v[4], v[5], v[1]), (0, 1, 0): (v[3], v[2], v[6], v[7]),
                     (0, 0, -1): (v[0], v[1], v[2], v[3]), (0, 0, 1): (v[4], v[7], v[6], v[5])}
            for (di, dj, dk), q in faces.items():
                if not keep(i + di, j + dj, k + dk):
                    tag = topTag if (dk == 1 and k + 1 == NZ) else 1
                    quads.append((tag,) + q)

with open(out, 'w') as f:
    f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n%d\n" % ((NX + 1) * (NY + 1) * (NZ + 1)))
    for k in range(NZ + 1):
        for j in range(NY + 1):
            for i in range(NX + 1):
                f.write("%d %.16g %.16g %.16g\n" % (nid(i, j, k), X[i], Y[j], Z[k]))
    f.write("$EndNodes\n$Elements\n%d\n" % (len(quads) + len(hexes)))
    n = 1
    for q in quads:
        f.write("%d 3 2 %d 1 %d %d %d %d\n" % ((n, q[0]) + q[1:])); n += 1
    for v in hexes:
        f.write("%d 5 2 0 1 %s\n" % (n, " ".join(map(str, v)))); n += 1
    f.write("$EndElements\n")
dx = [b - a for a, b in zip(X[:-1], X[1:])]
print('%s: %d x %d x %d grid, %d hexes (%.0f GB at N=4), %d boundary quads, cell %.4f..%.4f m'
      % (out, NX, NY, NZ, len(hexes), len(hexes) * 270e3 / 1e9, len(quads), min(dx), max(dx)))
