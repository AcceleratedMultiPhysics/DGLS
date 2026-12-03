#!/usr/bin/env python3
"""Structured quad mesh of the dam break tank [0,LX]x[0,LY] (gmsh 2.2), h = 1/n, every boundary line tagged 1 (no-slip wall).
usage: make_dam_mesh.py <n> <out.msh> [LX=5] [LY=1.25]"""
import sys
n = int(sys.argv[1]); out = sys.argv[2]
LX = float(sys.argv[3]) if len(sys.argv) > 3 else 5.0; LY = float(sys.argv[4]) if len(sys.argv) > 4 else 1.25
nx, ny = round(LX * n), round(LY * n); h = 1.0 / n
nid = lambda i, j: j * (nx + 1) + i + 1
L = ['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes', str((nx + 1) * (ny + 1))]
for j in range(ny + 1):
    for i in range(nx + 1): L.append(f'{nid(i, j)} {i * h:.15g} {j * h:.15g} 0')
L.append('$EndNodes')
E = []
for i in range(nx): E.append(f'1 2 1 1 {nid(i, 0)} {nid(i + 1, 0)}')            # bottom
for j in range(ny): E.append(f'1 2 1 1 {nid(nx, j)} {nid(nx, j + 1)}')          # right
for i in range(nx, 0, -1): E.append(f'1 2 1 1 {nid(i, ny)} {nid(i - 1, ny)}')   # top
for j in range(ny, 0, -1): E.append(f'1 2 1 1 {nid(0, j)} {nid(0, j - 1)}')     # left
for j in range(ny):
    for i in range(nx): E.append(f'3 2 9 1 {nid(i, j)} {nid(i + 1, j)} {nid(i + 1, j + 1)} {nid(i, j + 1)}')
L += ['$Elements', str(len(E))] + [f'{k + 1} {e}' for k, e in enumerate(E)] + ['$EndElements']
open(out, 'w').write('\n'.join(L) + '\n')
