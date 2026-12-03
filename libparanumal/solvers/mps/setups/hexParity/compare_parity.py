#!/usr/bin/env python3
"""Node-wise comparison of mps VTU outputs (equispaced plot nodes, Nplot^d per element).

  compare_parity.py extr <2d.vtu> <3d.vtu>   extruded hex run against the quad run: every z layer of plot nodes of
                                              every hex is compared with the quad of the same (x,y) centroid
  compare_parity.py mirror <m0.vtu> <m1.vtu>  x<->z mirror pair on the full box: hex at (x,y,z) of run m1 against the
                                              hex at (z,y,x) of run m0, nodes (i,j,k)<->(k,j,i), (u,v,w)<->(w,v,u)
Prints the maximum differences of phi (nodes within PHIBAND=0.2 of the interface: the band plateau value
(J+2) sqrt(d) h differs between 2D and 3D by design), the in-plane velocity, p, and the largest cross velocity (|w| for extr).
"""
import sys, re
import numpy as np
PHIBAND = 0.2


def dphimax(a, b):
    m = np.minimum(np.abs(a), np.abs(b)) < PHIBAND
    return np.abs(a - b)[m].max() if m.any() else 0.0


def read(path):
    txt = open(path).read()
    def arr(pat):
        m = re.search(pat + r'[^>]*>(.*?)</DataArray>', txt, re.S)
        return np.array(m.group(1).split(), dtype=float)
    X = arr(r'<Points>\s*<DataArray').reshape(-1, 3)
    return dict(X=X, phi=arr(r'Name="LevelSet"'), U=arr(r'Name="Velocity"').reshape(-1, 3),
                p=arr(r'Name="Pressure"'))


def blocks(d, dim):
    npts = len(d['X'])
    # plot nodes per element: the first element's points are contiguous; Nplot from the x spacing pattern
    x0 = d['X'][:, 0]
    nplot = int(np.argmax(np.diff(x0) < 0)) + 1 if np.any(np.diff(x0) < 0) else len(x0)
    npe = nplot**dim
    E = npts // npe
    out = {k: v.reshape(E, npe, *v.shape[1:]) for k, v in d.items()}
    out['c'] = out['X'].mean(axis=1)
    return out, nplot, E


def key(c):
    return tuple(np.round(c, 5))


def main():
    mode, fa, fb = sys.argv[1:4]
    if mode == 'extr':
        A, n, EA = blocks(read(fa), 2)
        B, nb, EB = blocks(read(fb), 3)
        assert n == nb
        idx = {key(c[:2]): e for e, c in enumerate(A['c'])}
        dphi = dU = dp = 0.0; cross = 0.0; dX = 0.0
        for e in range(EB):
            ea = idx[key(B['c'][e][:2])]
            for k in range(n):
                sl = slice(k*n*n, (k+1)*n*n)
                dX = max(dX, np.abs(B['X'][e, sl, :2] - A['X'][ea, :, :2]).max())
                dphi = max(dphi, dphimax(B['phi'][e, sl], A['phi'][ea]))
                dU = max(dU, np.abs(B['U'][e, sl, :2] - A['U'][ea, :, :2]).max())
                dp = max(dp, np.abs(B['p'][e, sl] - A['p'][ea]).max())
                cross = max(cross, np.abs(B['U'][e, sl, 2]).max())
    else:
        A, n, EA = blocks(read(fa), 3)
        B, nb, EB = blocks(read(fb), 3)
        idx = {key(c): e for e, c in enumerate(A['c'])}
        ii = np.arange(n**3)
        i, j, k = ii % n, (ii // n) % n, ii // (n*n)
        perm = (i*n + j)*n + k          # node (i,j,k) of B <-> node (k,j,i) of A
        dphi = dU = dp = 0.0; cross = 0.0; dX = 0.0
        for e in range(EB):
            c = B['c'][e]
            ea = idx[key(np.array([c[2], c[1], c[0]]))]
            XA = A['X'][ea][perm][:, [2, 1, 0]]
            dX = max(dX, np.abs(B['X'][e] - XA).max())
            dphi = max(dphi, dphimax(B['phi'][e], A['phi'][ea][perm]))
            dU = max(dU, np.abs(B['U'][e] - A['U'][ea][perm][:, [2, 1, 0]]).max())
            dp = max(dp, np.abs(B['p'][e] - A['p'][ea][perm]).max())
            cross = max(cross, np.abs(B['U'][e]).max())
    print(f'{fb.split("/")[-1]}: coord {dX:.1e}  phi {dphi:.2e}  vel {dU:.2e}  p {dp:.2e}  '
          f'{"|w|" if mode == "extr" else "max|u|"} {cross:.2e}  (|phi|max {np.abs(B["phi"]).max():.2f}, '
          f'|p|max {np.abs(B["p"]).max():.2f})')


if __name__ == '__main__':
    main()
