"""Assign street-facing wall pieces to streets and compare cut-stone share with modelled flow.

Usage:
    python facade_assignment.py walls.shp streets.gpkg street_means_hell.csv street_means_rom.csv out.csv
walls.shp:   line layer with fields 'id' (1 Hellenistic rubble, 2 Hellenistic cut stone,
             3 Roman rubble, 4 Roman cut stone, 5 Late Antique) and 'wall_func'
             (domestic, dom/shop, public, fortificat, unknown)
streets:     street network with field 'street_id' (same CRS as the walls)
street_means_*.csv: columns street_id, mean_share_per_segment (model output)
Parameters (defaults used in the study): BUF = 5 m, ANG = 30 degrees, MIN = 20 m.
Each wall is cut into int(length) equal pieces, so pieces are approximately (at least) 1 m long.
"""
import sys, math
import numpy as np, pandas as pd, geopandas as gpd
from shapely.geometry import LineString
from scipy.stats import spearmanr

BUF, ANG, MIN, NPERM = 5.0, 30.0, 20.0, 9999

def direction(line):
    c = list(line.coords); dx = c[-1][0] - c[0][0]; dy = c[-1][1] - c[0][1]
    n = math.hypot(dx, dy) or 1.0
    return dx / n, dy / n

def assign(walls, streets):
    segs = streets[['street_id', 'geometry']].reset_index(drop=True); idx = segs.sindex; rows = []
    for _, w in walls.iterrows():
        L = w.geometry; n = max(1, int(L.length))
        for i in range(n):
            p = LineString([L.interpolate(i / n, normalized=True), L.interpolate((i + 1) / n, normalized=True)])
            mid = p.interpolate(0.5, normalized=True)
            cand = list(idx.query(mid.buffer(BUF)))
            if not cand: continue
            d = [segs.geometry[j].distance(mid) for j in cand]; j = cand[int(np.argmin(d))]
            if min(d) > BUF: continue
            u, v = direction(p), direction(segs.geometry[j])
            if math.degrees(math.acos(min(1.0, abs(u[0] * v[0] + u[1] * v[1])))) <= ANG:
                rows.append((segs.street_id[j], w.wall_func, w.mat, p.length))
    return pd.DataFrame(rows, columns=['street_id', 'func', 'mat', 'length'])

def perm_test(x, y, rng):
    rho = spearmanr(x, y)[0]
    perm = [spearmanr(rng.permutation(x), y)[0] for _ in range(NPERM)]
    return rho, (np.sum(np.abs(perm) >= abs(rho)) + 1) / (NPERM + 1)

if __name__ == '__main__':
    wpath, spath, hpath, rpath, out = sys.argv[1:6]
    streets = gpd.read_file(spath)
    walls = gpd.read_file(wpath)
    if walls.crs is not None and streets.crs is not None and walls.crs != streets.crs:
        walls = walls.to_crs(streets.crs)          # reproject if both layers carry a CRS
    elif walls.crs is None or streets.crs is None:
        # layers without a CRS: only accept them if their extents overlap (same coordinate system)
        wb, sb = walls.total_bounds, streets.total_bounds
        if wb[0] > sb[2] or wb[2] < sb[0] or wb[1] > sb[3] or wb[3] < sb[1]:
            sys.exit('Walls and streets do not overlap: check that they use the same coordinate system.')
    walls = walls[walls.id.isin([1, 2, 3, 4])].copy()
    walls['mat'] = np.where(walls.id.isin([2, 4]), 'cut', 'rubble')
    A = assign(walls, streets)
    H = pd.read_csv(hpath).set_index('street_id').mean_share_per_segment
    R = pd.read_csv(rpath).set_index('street_id').mean_share_per_segment
    D = A[A.func.isin(['domestic', 'dom/shop'])].pivot_table(index='street_id', columns='mat', values='length', aggfunc='sum', fill_value=0)
    D['total'] = D.sum(axis=1); D['cut_share'] = D.get('cut', 0) / D.total
    D['hellenistic'] = H; D['roman'] = R
    X = D[D.total >= MIN].dropna(subset=['hellenistic', 'roman'])
    rng = np.random.default_rng(1)
    for col in ['hellenistic', 'roman']:
        rho, p = perm_test(X.cut_share.values, X[col].values, rng)
        print(f'{col}: n = {len(X)}, rho = {rho:.3f}, permutation p = {p:.3f}')
    A.pivot_table(index='street_id', columns=['func', 'mat'], values='length', aggfunc='sum', fill_value=0).round(1).to_csv(out)
