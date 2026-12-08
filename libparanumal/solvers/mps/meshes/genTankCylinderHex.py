#!/usr/bin/env python3
"""Hexahedral mesh (Gmsh 2.2 ASCII) of the 3D dam break with a vertical cylinder (Marchandise & Remacle, JCP 219 (2006),
sec. 4.4): tank [0,L]x[0,W]x[0,H] (x along the tank, y across, z up), water column [0,hw]x[0,W]x[0,hl] (set by the data
header, the grid has lines at x=hw and z=hl), cylinder of radius R through the full height, axis at (xc, W/2) with
xc = hw + gap + R ("located 1.3 m downstream the water column" read as the gap to the cylinder surface).

Horizontal (x,y) mesh: an O-grid between the circle and the square |x-xc|,|y-yc| <= a (four blocks, equal angles on the
circle, the square nodes of the tensor grid on the square), and a tensor-product grid outside the square with lines at
x = hw, xc-a, xc+a and y = yc-a, yc+a; every interval is divided into near-uniform cells of size about h. The O-grid has
nr radial layers (default ceil((a-R)/h)) with a geometric stretching ratio q toward the cylinder (default 1). The 2D mesh
is extruded in z with lines at z = hl. The cylinder faces are straight-sided (trilinear hexes): their vertices lie on the
circle; curving them is left to the solver (GLL node warping).

Boundary tags (ins/mps convention): 1 no-slip wall (floor, tank walls, cylinder), 3 outflow at the open top z = H
(TOP=1 tags the top as a wall). Elementary (geometric) tags of the boundary quads: 1 tank, 2 cylinder, 3 top.
Hex vertex order: libParanumal (counterclockwise bottom face seen from +z, then top face).

usage: genTankCylinderHex.py out.msh h [key=value ...]
keys:  L=6 W=1.5 H=1.5 hw=1.5 hl=1 R=0.2 gap=1.3 a=0.35 nr=auto q=1 TOP=0 hc=h
       hc: cell size inside the square |x-xc|,|y-yc| <= a (the O-grid has 4 ceil(2a/hc) faces on the cylinder and
       ceil((a-R)/hc) layers); its grid lines continue through the tank as strips of the tensor grid
e.g.   genTankCylinderHex.py mrcyl_h10.msh 0.1
       genTankCylinderHex.py mrcyl_h20c05.msh 0.2 hc=0.05
"""
import sys, math
import numpy as np

out, h = sys.argv[1], float(sys.argv[2])
P = dict(L=6.0, W=1.5, H=1.5, hw=1.5, hl=1.0, R=0.2, gap=1.3, a=0.35, nr=0, q=1.0, TOP=0, hc=0.0)
for kv in sys.argv[3:]:
    k, v = kv.split('=')
    P[k] = type(P[k])(float(v)) if k not in ('nr', 'TOP') else int(v)
L, W, H, hw, hl, R, a, q = P['L'], P['W'], P['H'], P['hw'], P['hl'], P['R'], P['a'], P['q']
xc, yc = hw + P['gap'] + R, 0.5 * W
assert a > R and xc - a > hw and xc + a < L and a < yc, 'square around the cylinder must fit between column and walls'
topTag = 1 if P['TOP'] else 3


hc = P['hc'] if P['hc'] > 0 else h


def lines(br, sizes=None):
    pts = [br[0]]
    for k, (s, e) in enumerate(zip(br[:-1], br[1:])):
        hh = sizes[k] if sizes else h
        n = max(1, math.ceil((e - s) / hh - 1e-9))
        pts += [s + (e - s) * k / n for k in range(1, n + 1)]
    return np.array(pts)


X = lines([0.0, hw, xc - a, xc + a, L], [h, h, hc, h])
Y = lines([0.0, yc - a, yc + a, W], [h, hc, h])
Z = lines([0.0, hl, H])
assert np.sum((X > xc - a + 1e-12) & (X < xc + a - 1e-12)) == np.sum((Y > yc - a + 1e-12) & (Y < yc + a - 1e-12))
ns = int(np.sum((X >= xc - a - 1e-12) & (X <= xc + a + 1e-12))) - 1        # cells along one side of the square
nr = P['nr'] if P['nr'] > 0 else max(1, math.ceil((a - R) / hc - 1e-9))

# ---- 2D nodes (shared via a coordinate key) and quads
nodes, key = [], {}


def node(x, y):
    k = (round(x, 10), round(y, 10))
    if k not in key:
        key[k] = len(nodes); nodes.append((x, y))
    return key[k]


quads = []
for j in range(len(Y) - 1):                                   # tensor grid outside the square
    for i in range(len(X) - 1):
        xm, ym = 0.5 * (X[i] + X[i + 1]), 0.5 * (Y[j] + Y[j + 1])
        if abs(xm - xc) < a and abs(ym - yc) < a:
            continue
        quads.append([node(X[i], Y[j]), node(X[i + 1], Y[j]), node(X[i + 1], Y[j + 1]), node(X[i], Y[j + 1])])

# O-grid: square perimeter counterclockwise from the corner (xc+a, yc-a); side s spans angles -45+90s .. 45+90s deg
Xs = X[(X >= xc - a - 1e-12) & (X <= xc + a + 1e-12)]
Ys = Y[(Y >= yc - a - 1e-12) & (Y <= yc + a + 1e-12)]
sq = ([(xc + a, y) for y in Ys[:-1]] + [(x, yc + a) for x in Xs[::-1][:-1]]
      + [(xc - a, y) for y in Ys[::-1][:-1]] + [(x, yc - a) for x in Xs[:-1]])
m = len(sq)                                                     # = 4 ns
th = -0.25 * math.pi + 0.5 * math.pi * np.arange(m) / ns          # equal angles per side
circ = [(xc + R * math.cos(t), yc + R * math.sin(t)) for t in th]
w = np.cumsum(np.r_[0.0, q ** np.arange(nr)]); w /= w[-1]          # radial weights 0 (circle) .. 1 (square)
ring = [[None] * m for _ in range(nr + 1)]
for k in range(m):
    for l in range(nr + 1):
        if l == nr:
            ring[l][k] = node(*sq[k])
        else:
            # blend the circle point and the square point (l=0 exactly on the circle)
            ring[l][k] = node(circ[k][0] + w[l] * (sq[k][0] - circ[k][0]), circ[k][1] + w[l] * (sq[k][1] - circ[k][1]))
for l in range(nr):
    for k in range(m):
        k1 = (k + 1) % m
        quads.append([ring[l][k], ring[l + 1][k], ring[l + 1][k1], ring[l][k1]])

V2 = np.array(nodes)
for qd in quads:                                                 # counterclockwise seen from +z
    p = V2[qd]
    if 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1]) < 0:
        qd.reverse()

# 2D boundary edges (oriented with the quad: domain on the left)
cnt = {}
for qd in quads:
    for e in range(4):
        u, v = qd[e], qd[(e + 1) % 4]
        cnt[tuple(sorted((u, v)))] = cnt.get(tuple(sorted((u, v))), 0) + 1
bedges = []
for qd in quads:
    for e in range(4):
        u, v = qd[e], qd[(e + 1) % 4]
        if cnt[tuple(sorted((u, v)))] == 1:
            onCyl = all(abs(math.hypot(V2[n, 0] - xc, V2[n, 1] - yc) - R) < 1e-9 for n in (u, v))
            bedges.append((u, v, 2 if onCyl else 1))

# ---- extrusion
nn2, NZ = len(V2), len(Z) - 1
def nid(n, k): return k * nn2 + n + 1


hexes, bquads = [], []
for k in range(NZ):
    for qd in quads:
        hexes.append([nid(n, k) for n in qd] + [nid(n, k + 1) for n in qd])
    for u, v, ent in bedges:                                      # side faces, outward normal
        bquads.append((1, ent, nid(v, k), nid(u, k), nid(u, k + 1), nid(v, k + 1)))
for qd in quads:
    bquads.append((1, 1, nid(qd[0], 0), nid(qd[3], 0), nid(qd[2], 0), nid(qd[1], 0)))             # floor, normal -z
    bquads.append((topTag, 3, nid(qd[0], NZ), nid(qd[1], NZ), nid(qd[2], NZ), nid(qd[3], NZ)))  # top, normal +z

# ---- checks: Jacobian of the trilinear map at the 8 corners of every hex
V3 = np.array([(x, y, z) for z in Z for (x, y) in V2])
Hx = np.array(hexes) - 1
c = V3[Hx]                                                       # (K, 8, 3)
corner_nbrs = [(1, 3, 4), (2, 0, 5), (3, 1, 6), (0, 2, 7), (7, 5, 0), (4, 6, 1), (5, 7, 2), (6, 4, 3)]
detmin = np.inf
for v, (i, j, k) in enumerate(corner_nbrs):
    d = np.einsum('ki,ki->k', np.cross(c[:, i] - c[:, v], c[:, j] - c[:, v]), c[:, k] - c[:, v])
    detmin = min(detmin, d.min())
assert detmin > 0, 'inverted hex'
# plan area of the straight-sided mesh vs the exact one (the polygonal cylinder is smaller than the circle)
A2 = sum(0.5 * abs(np.sum(V2[qd, 0] * np.roll(V2[qd, 1], -1) - np.roll(V2[qd, 0], -1) * V2[qd, 1])) for qd in quads)
Aex = L * W - math.pi * R * R

with open(out, 'w') as f:
    f.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n%d\n" % len(V3))
    for n, (x, y, z) in enumerate(V3):
        f.write("%d %.16g %.16g %.16g\n" % (n + 1, x, y, z))
    f.write("$EndNodes\n$Elements\n%d\n" % (len(bquads) + len(hexes)))
    e = 1
    for b in bquads:
        f.write("%d 3 2 %d %d %d %d %d %d\n" % ((e,) + b)); e += 1
    for v in hexes:
        f.write("%d 5 2 0 1 %s\n" % (e, " ".join(map(str, v)))); e += 1
    f.write("$EndElements\n")

hmin = min(np.min(np.diff(X)), np.min(np.diff(Y)), 2 * R * math.sin(math.pi / (4 * ns)))
print(f'{out}: {len(hexes)} hexes ({len(quads)} quads x {NZ} layers; O-grid {4*ns} x {nr}), {len(bquads)} boundary quads '
      f'({sum(1 for b in bquads if b[1]==2)} on the cylinder)')
print(f'  cylinder axis ({xc:g}, {yc:g}), R {R:g}, square half-width {a:g}; cell {hmin:.4f}..{h:.4f} '
      f'(chord on the cylinder {2*R*math.sin(math.pi/(4*ns)):.4f}); min corner Jacobian {detmin:.3e}')
print(f'  plan area {A2:.6f} vs exact {Aex:.6f} (polygonal cylinder: rel. error {(A2-Aex)/Aex:.2e}); '
      f'N=4: {len(hexes)*125/1e6:.2f} M nodes, ~{len(hexes)*125*2.15e3/1e9:.1f} GB')
