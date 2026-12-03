#!/usr/bin/env python3
"""Quad mesh (gmsh 2.2) of the dam break with an obstacle (Koshizuka et al. 1995), lengths scaled by the column width
a = 0.146 m: tank [0,4]x[0,4], obstacle [XO,XO+WO]x[0,HO] on the bottom removed from the mesh. The grid is tensor product,
piecewise uniform with lines on the obstacle edges and spacing at most h = 1/n. Every boundary edge (tank walls and obstacle
faces) is tagged 1 (no-slip wall).
usage: make_obstacle_mesh.py <n> <out.msh>"""
import sys, math
from collections import Counter
n = int(sys.argv[1]); out = sys.argv[2]
L, XO, WO, HO = 4.0, 0.292 / 0.146, 0.024 / 0.146, 0.048 / 0.146

def axis(breaks):
    """piecewise uniform coordinates through the break points, spacing <= 1/n"""
    c = [breaks[0]]
    for a, b in zip(breaks[:-1], breaks[1:]):
        m = max(1, math.ceil((b - a) * n - 1e-9)); c += [a + (b - a) * k / m for k in range(1, m + 1)]
    return c
X, Y = axis([0.0, XO, XO + WO, L]), axis([0.0, HO, L])
solid = lambda i, j: XO - 1e-12 <= 0.5 * (X[i] + X[i + 1]) <= XO + WO + 1e-12 and 0.5 * (Y[j] + Y[j + 1]) <= HO + 1e-12
quads = [(i, j) for j in range(len(Y) - 1) for i in range(len(X) - 1) if not solid(i, j)]
used = sorted({(i + di, j + dj) for i, j in quads for di, dj in ((0, 0), (1, 0), (1, 1), (0, 1))}, key=lambda p: (p[1], p[0]))
nid = {p: k + 1 for k, p in enumerate(used)}
Q = [[nid[(i, j)], nid[(i + 1, j)], nid[(i + 1, j + 1)], nid[(i, j + 1)]] for i, j in quads]
edges = Counter(tuple(sorted((q[k], q[(k + 1) % 4]))) for q in Q for k in range(4))
B = [(q[k], q[(k + 1) % 4]) for q in Q for k in range(4) if edges[tuple(sorted((q[k], q[(k + 1) % 4])))] == 1]
Ls = ['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes', str(len(used))]
Ls += [f'{nid[p]} {X[p[0]]:.15g} {Y[p[1]]:.15g} 0' for p in used] + ['$EndNodes']
E = [f'1 2 1 1 {a} {b}' for a, b in B] + [f'3 2 9 1 {a} {b} {c} {d}' for a, b, c, d in Q]
Ls += ['$Elements', str(len(E))] + [f'{k + 1} {e}' for k, e in enumerate(E)] + ['$EndElements']
open(out, 'w').write('\n'.join(Ls) + '\n')
print(f'{out}: {len(Q)} quads, {len(B)} wall edges, {len(X)-1}x{len(Y)-1} grid, obstacle [{XO:.4f},{XO+WO:.4f}]x[0,{HO:.4f}],'
      f' min spacing {min(min(b-a for a,b in zip(X,X[1:])), min(b-a for a,b in zip(Y,Y[1:]))):.5f}')
