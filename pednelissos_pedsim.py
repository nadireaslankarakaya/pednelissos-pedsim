"""
Pednelissos Pedestrian Movement Simulation (PedSim)
QGIS Processing script, tested with QGIS 3.40.15.

Simulates individual trips between public buildings on a street network split into
short segments. Walking time per segment is read from the fields cost_down (direction of
digitization) and cost_up (opposite direction), in seconds. Remaining time to each
destination is found with Dijkstra's algorithm. At each junction a pedestrian only
considers segments that reduce the remaining time and chooses among them with a logit
rule: P(segment) / P(best) = exp(-beta * dt), dt = extra time in seconds. A random
deviation rule is available for comparison. Pedestrians do not interact.

Modes: single run; Latin Hypercube weight scan; random placements of the new centres
(scattered or clustered).

Outputs per run: segment counts (CSV), street means (CSV), trip log (CSV), count and
display rasters (GeoTIFF), report (JSON).

Parameter labels, comments and log messages are in Turkish; see README.md.
"""

import os, json, math, random, heapq, csv, zlib
from collections import defaultdict, Counter
from datetime import datetime
import numpy as np, rasterio, rasterio.transform

from qgis.core import (
    QgsProcessing, QgsProcessingAlgorithm, QgsProcessingParameterVectorLayer,
    QgsProcessingParameterMultipleLayers, QgsProcessingParameterRasterLayer,
    QgsProcessingParameterNumber, QgsProcessingParameterString,
    QgsProcessingParameterEnum, QgsProcessingParameterFolderDestination,
)
from qgis.PyQt.QtCore import QCoreApplication

try:
    from scipy.spatial import cKDTree
    HAS_SCIPY = True
except Exception:
    HAS_SCIPY = False


class PednelissosPedSim(QgsProcessingAlgorithm):
    ROADS = "ROADS"
    CENTERS = "CENTERS"
    DEM = "DEM"
    N_TRIPS = "N_TRIPS"
    WEIGHT_MODE = "WEIGHT_MODE"
    P_RANDOM = "P_RANDOM"
    MAX_STEPS = "MAX_STEPS"
    CLUSTER_TOL = "CLUSTER_TOL"
    SNAP_TOL = "SNAP_TOL"
    KERNEL_R = "KERNEL_R"
    RUN_NAME = "RUN_NAME"
    OUTPUT_DIR = "OUTPUT_DIR"
    SEED = "SEED"
    RULE = "RULE"
    BETA = "BETA"
    MODE = "MODE"
    LHS_N = "LHS_N"
    W_MIN = "W_MIN"
    W_MAX = "W_MAX"

    WEIGHT_OPTIONS = ["Esit", "Agirlikli (weight alani)"]
    RULE_OPTIONS = ["Logit", "Rastgele sapma"]
    MODE_OPTIONS = ["Tek kosu", "LHS agirlik taramasi", "Rastgele merkez kontrolu",
                    "Kumelenmis rastgele merkez kontrolu"]
    PERIOD_FIELD = "PERIOD_FIELD"
    BASE_VALUE = "BASE_VALUE"
    NEW_VALUE = "NEW_VALUE"
    CLUSTER_R = "CLUSTER_R"
    NEW_CENTERS = "NEW_CENTERS"
    ALLOC = "ALLOC"
    NULL_K = "NULL_K"
    NULL_N = "NULL_N"
    AXIS_CODES = "AXIS_CODES"
    ALLOC_OPTIONS = ["A: Sabit toplam", "B: Ekleme"]

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterVectorLayer(
            self.ROADS, "Yol Agi (1m draped, cost_down/cost_up)", [QgsProcessing.TypeVectorLine]))
        self.addParameter(QgsProcessingParameterMultipleLayers(
            self.CENTERS, "Temel merkezler (Hellenistik; name, istege bagli weight)", QgsProcessing.TypeVectorPoint))
        self.addParameter(QgsProcessingParameterMultipleLayers(
            self.NEW_CENTERS, "Yeni merkezler (Roma eklemeleri; Hellenistik kosuda bos)",
            QgsProcessing.TypeVectorPoint, optional=True))
        self.addParameter(QgsProcessingParameterEnum(
            self.ALLOC, "Dagilim cercevesi", options=self.ALLOC_OPTIONS, defaultValue=1))
        self.addParameter(QgsProcessingParameterRasterLayer(self.DEM, "DEM (raster izgarasi icin)"))
        self.addParameter(QgsProcessingParameterNumber(
            self.N_TRIPS, "Toplam yolculuk (gidis + donus)", QgsProcessingParameterNumber.Integer,
            defaultValue=20000, minValue=100, maxValue=1000000))
        self.addParameter(QgsProcessingParameterEnum(
            self.WEIGHT_MODE, "Yolculuk dagilimi", options=self.WEIGHT_OPTIONS, defaultValue=0))
        self.addParameter(QgsProcessingParameterEnum(
            self.RULE, "Rota secim kurali", options=self.RULE_OPTIONS, defaultValue=0))
        self.addParameter(QgsProcessingParameterNumber(
            self.BETA, "Logit beta (1/sn)", QgsProcessingParameterNumber.Double,
            defaultValue=0.01, minValue=0.0001, maxValue=100.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.P_RANDOM, "Rastgele sapma (yalnizca kavsakta)", QgsProcessingParameterNumber.Double,
            defaultValue=0.25, minValue=0.0, maxValue=1.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.MAX_STEPS, "Max adim", QgsProcessingParameterNumber.Integer,
            defaultValue=20000, minValue=100, maxValue=200000))
        self.addParameter(QgsProcessingParameterNumber(
            self.CLUSTER_TOL, "Ag dugum kumelenme toleransi (m)", QgsProcessingParameterNumber.Double,
            defaultValue=0.5, minValue=0.01, maxValue=5.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.SNAP_TOL, "Merkez baglanti mesafesi (m)", QgsProcessingParameterNumber.Double,
            defaultValue=10.0, minValue=1.0, maxValue=100.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.KERNEL_R, "Gosterim kernel yaricapi (m, 0 = yok)", QgsProcessingParameterNumber.Integer,
            defaultValue=3, minValue=0, maxValue=20))
        self.addParameter(QgsProcessingParameterString(
            self.RUN_NAME, "Analiz adi", defaultValue="pedsim"))
        self.addParameter(QgsProcessingParameterNumber(
            self.SEED, "Seed", QgsProcessingParameterNumber.Integer, 1))
        self.addParameter(QgsProcessingParameterEnum(
            self.MODE, "Calisma modu", options=self.MODE_OPTIONS, defaultValue=0))
        self.addParameter(QgsProcessingParameterNumber(
            self.LHS_N, "LHS ornek sayisi", QgsProcessingParameterNumber.Integer,
            defaultValue=200, minValue=10, maxValue=5000))
        self.addParameter(QgsProcessingParameterNumber(
            self.W_MIN, "LHS en kucuk agirlik", QgsProcessingParameterNumber.Double,
            defaultValue=0.2, minValue=0.001, maxValue=1.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.W_MAX, "LHS en buyuk agirlik", QgsProcessingParameterNumber.Double,
            defaultValue=5.0, minValue=1.0, maxValue=1000.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.NULL_K, "Rastgele merkez sayisi (0 = yeni merkez sayisi kadar)", QgsProcessingParameterNumber.Integer,
            defaultValue=0, minValue=0, maxValue=100))
        self.addParameter(QgsProcessingParameterNumber(
            self.NULL_N, "Rastgele merkez tekrar sayisi", QgsProcessingParameterNumber.Integer,
            defaultValue=100, minValue=5, maxValue=2000))
        self.addParameter(QgsProcessingParameterNumber(
            self.CLUSTER_R, "Kume yaricapi (m, 0 = yeni merkezlerden otomatik)", QgsProcessingParameterNumber.Double,
            defaultValue=0.0, minValue=0.0, maxValue=1000.0))
        self.addParameter(QgsProcessingParameterString(
            self.PERIOD_FIELD, "Donem alani (bos = iki kutu kullanilir)", defaultValue="", optional=True))
        self.addParameter(QgsProcessingParameterString(
            self.BASE_VALUE, "Temel donem degeri (ornek: Hellenistic)", defaultValue="", optional=True))
        self.addParameter(QgsProcessingParameterString(
            self.NEW_VALUE, "Yeni donem degeri (ornek: Roman; Hellenistik kosuda bos)", defaultValue="", optional=True))
        self.addParameter(QgsProcessingParameterString(
            self.AXIS_CODES, "Izlenecek sokaklar (street_id, virgulle; ilk ikisinin orani hesaplanir)",
            defaultValue="S_01,S_02a,S_02", optional=True))
        self.addParameter(QgsProcessingParameterFolderDestination(self.OUTPUT_DIR, "Cikti"))

    # ------------------------------------------------------------------ graph
    def _build_graph(self, roads_layer, tol, feedback):
        raw_edges, coords = [], []
        fields = [f.name() for f in roads_layer.fields()]
        down_col = "cost_down" if "cost_down" in fields else ("cost_sec" if "cost_sec" in fields else None)
        up_col = "cost_up" if "cost_up" in fields else down_col
        id_col = "seg_id" if "seg_id" in fields else None
        street_col = "street_id" if "street_id" in fields else None
        self.seg_street = {}
        feedback.pushInfo(f"Maliyet alanlari: down={down_col}, up={up_col} | segment kimligi: {id_col or 'feature id'}")
        if down_col is None:
            feedback.reportError("UYARI: maliyet alani bulunamadi; tum segmentler 1 sn kabul edilecek (egim YOK)!")

        missing_cost = 0
        for i, feat in enumerate(roads_layer.getFeatures()):
            if feedback.isCanceled():
                return None
            geom = feat.geometry()
            if not geom or geom.isEmpty():
                continue
            parts = geom.asMultiPolyline() if geom.isMultipart() else [geom.asPolyline()]
            sid = feat[id_col] if id_col else feat.id()
            if street_col and feat[street_col] not in (None, ""):
                self.seg_street[sid] = str(feat[street_col])
            for pts in parts:
                if len(pts) < 2:
                    continue
                p0, p1 = pts[0], pts[-1]
                h = math.hypot(p1.x() - p0.x(), p1.y() - p0.y())
                if h < 0.01:
                    continue
                cd = feat[down_col] if down_col else None
                cu = feat[up_col] if up_col else None
                if not cd:
                    missing_cost += 1
                    cd = 1.0
                if not cu:
                    cu = cd
                raw_edges.append(((p0.x(), p0.y()), (p1.x(), p1.y()), float(cd), float(cu), h, sid))
                coords.append((p0.x(), p0.y()))
                coords.append((p1.x(), p1.y()))

        if not raw_edges:
            feedback.reportError("Yol aginda gecerli segment yok!")
            return None
        if missing_cost:
            feedback.pushWarning(f"  {missing_cost} segmentte maliyet eksik ya da 0 -> 1 sn kullanildi")

        # Spatial clustering (leader clustering within tol)
        coord_to_vid, vxy, vid = {}, {}, 0
        visited = set()
        if HAS_SCIPY:
            tree = cKDTree(np.array(coords, dtype=np.float64))
            query = lambda pt: tree.query_ball_point(pt, r=tol)
        else:
            cell = {}
            for idx, (x, y) in enumerate(coords):
                cell.setdefault((int(x // tol), int(y // tol)), []).append(idx)

            def query(pt):
                cx, cy = int(pt[0] // tol), int(pt[1] // tol)
                out = []
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for j in cell.get((cx + dx, cy + dy), []):
                            if math.hypot(coords[j][0] - pt[0], coords[j][1] - pt[1]) <= tol:
                                out.append(j)
                return out
        for idx, pt in enumerate(coords):
            if idx in visited:
                continue
            for j in query(pt):
                if j not in visited:
                    visited.add(j)
                    coord_to_vid[coords[j]] = vid
            vxy[vid] = pt
            vid += 1

        adj = defaultdict(list)
        self_loops = 0
        for (a, b, cd, cu, h, sid) in raw_edges:
            u, v = coord_to_vid[a], coord_to_vid[b]
            if u == v:
                self_loops += 1
                continue
            adj[u].append((v, cd, h, sid))
            adj[v].append((u, cu, h, sid))
        degrees = {v: len({e[0] for e in adj[v]}) for v in adj}
        feedback.pushInfo(f"  {len(raw_edges)} segment | {vid} dugum | {self_loops} self-loop atlandi")
        self.all_segs = sorted({e[5] for e in raw_edges if coord_to_vid[e[0]] != coord_to_vid[e[1]]}, key=str)
        return vxy, adj, degrees, vid, (down_col, up_col, id_col, street_col), missing_cost

    def _components(self, n, adj):
        comp, cid = {}, 0
        for s in range(n):
            if s in comp:
                continue
            stack = [s]
            while stack:
                nd = stack.pop()
                if nd in comp:
                    continue
                comp[nd] = cid
                stack.extend(e[0] for e in adj.get(nd, []) if e[0] not in comp)
            cid += 1
        sizes = Counter(comp.values())
        return comp, sizes

    def _nearest(self, px, py, vxy, allowed):
        bd, bv = 1e18, -1
        for v in allowed:
            vx, vy = vxy[v]
            d = math.hypot(vx - px, vy - py)
            if d < bd:
                bd, bv = d, v
        return bv, bd

    def _reverse(self, adj):
        rev = defaultdict(list)
        for u in adj:
            for v, cost, _, _ in adj[u]:
                rev[v].append((u, cost))
        return rev

    def _dijkstra(self, target, rev):
        """Her dugumden hedefe (yonlu maliyetle) kalan en kisa sure."""
        dist = {target: 0.0}
        heap = [(0.0, target)]
        while heap:
            d, u = heapq.heappop(heap)
            if d > dist.get(u, 1e18):
                continue
            for v2, cost in rev[u]:
                nd = d + cost
                if nd < dist.get(v2, 1e18):
                    dist[v2] = nd
                    heapq.heappush(heap, (nd, v2))
        return dist

    def _walk(self, sv, dv, dm, adj, degrees, p, maxs, rule=1, beta=0.1):
        path, segs, cur, seen = [sv], [], sv, set()
        total = 0.0
        for _ in range(maxs):
            if cur == dv:
                break
            nb = adj.get(cur, [])
            if not nb:
                break
            seen.add(cur)
            if rule == 0:
                raise RuntimeError("logit _walk_logit ile yapilir")
            elif degrees.get(cur, 0) >= 3 and random.random() < p:
                e = random.choice(nb)
            else:
                pool = [e for e in nb if e[0] not in seen] or nb
                e = min(pool, key=lambda e: e[1] + dm.get(e[0], 1e18))
            nxt, cost, _, sid = e
            total += cost
            segs.append(sid)
            path.append(nxt)
            cur = nxt
        return path, segs, total

    def _links_from(self, u, adj, breakpoints, cache):
        """u kavsagindan cikan, bir sonraki kavsaga (ya da merkeze) kadar uzanan sokak parcalari."""
        if u in cache:
            return cache[u]
        best_first = {}
        for v, c, h, sid in adj.get(u, []):
            if v not in best_first or c < best_first[v][0]:
                best_first[v] = (c, sid)
        links = []
        for v, (c, sid) in best_first.items():
            nodes, segs, cost, prev, cur = [v], [sid], c, u, v
            while cur not in breakpoints and cur != u:
                nxt = {}
                for w, c2, h2, sid2 in adj[cur]:
                    if w != prev and (w not in nxt or c2 < nxt[w][0]):
                        nxt[w] = (c2, sid2)
                if len(nxt) != 1:
                    break
                w, (c2, sid2) = next(iter(nxt.items()))
                prev, cur = cur, w
                nodes.append(w)
                segs.append(sid2)
                cost += c2
            links.append((cur, cost, nodes, segs))
        cache[u] = links
        return links

    def _walk_logit(self, sv, dv, dm, adj, breakpoints, cache, beta, maxs):
        """Dial (1971) tipi: kavsakta yalnizca hedefe kalan sureyi azaltan sokak parcalari aday;
        P ~ exp(-beta * D), D = parca maliyeti + parca sonundan kalan sure - mevcut kalan sure."""
        path, segs, cur, total, n = [sv], [], sv, 0.0, 0
        while cur != dv and n < maxs:
            here = dm.get(cur, 1e18)
            cand = [L for L in self._links_from(cur, adj, breakpoints, cache) if dm.get(L[0], 1e18) < here]
            if not cand:
                break
            ds = [L[1] + dm[L[0]] - here for L in cand]
            dmin = min(ds)
            ws = [math.exp(-beta * (d - dmin)) for d in ds]
            rnd, acc_w, pick = random.random() * sum(ws), 0.0, cand[-1]
            for L, wv in zip(cand, ws):
                acc_w += wv
                if rnd <= acc_w:
                    pick = L
                    break
            end, cost, nodes, lsegs = pick
            path.extend(nodes)
            segs.extend(lsegs)
            total += cost
            n += len(nodes)
            cur = end
        return path, segs, total

    # --------------------------------------------------------------- trips
    def _allocate(self, names, weights, n_out, new_names=frozenset(), frame=1):
        """Gidis yolculuklarini yonlu ciftlere w_i*w_j ile orantili dagitir.
        frame 0 (A): toplam n_out tum ciftlere dagitilir.
        frame 1 (B): n_out yalnizca temel ciftlere dagitilir; yeni ciftler ayni olcekle EKLENIR."""
        pairs = [(a, b) for a in names for b in names if a != b]
        base_pairs = [p for p in pairs if p[0] not in new_names and p[1] not in new_names]
        new_pairs = [p for p in pairs if p not in set(base_pairs)]
        prod = {p: weights[p[0]] * weights[p[1]] for p in pairs}
        ref = pairs if (frame == 0 or not new_names) else base_pairs
        k = n_out / sum(prod[p] for p in ref)
        exact = {p: k * prod[p] for p in pairs}
        alloc = {p: int(math.floor(exact[p])) for p in ref}
        rest = n_out - sum(alloc.values())
        for p in sorted(ref, key=lambda q: exact[q] - alloc[q], reverse=True)[:rest]:
            alloc[p] += 1
        if frame == 1 and new_names:
            for p in new_pairs:
                alloc[p] = int(round(exact[p]))
        return alloc

    # ------------------------------------------------------------- metrics
    def _metrics(self, seg_count, n_trips):
        vals = sorted(seg_count.get(sg, 0) for sg in self.all_segs)
        n = len(vals)
        tot = float(sum(vals))
        if n == 0 or tot == 0:
            return {"gini": None, "top10_share": None}, {}
        cum = sum((i + 1) * v for i, v in enumerate(vals))
        gini = (2.0 * cum) / (n * tot) - (n + 1.0) / n
        k = max(1, int(round(0.1 * n)))
        top10 = sum(vals[-k:]) / tot
        streets = defaultdict(list)
        for sg in self.all_segs:
            st_id = self.seg_street.get(sg)
            if st_id is not None:
                streets[st_id].append(seg_count.get(sg, 0) / n_trips)
        street_means = {k2: sum(v) / len(v) for k2, v in streets.items()}
        return {"gini": round(gini, 5), "top10_share": round(top10, 5)}, street_means

    @staticmethod
    def _ranks(xs):
        order = sorted(range(len(xs)), key=lambda i: xs[i])
        r = [0.0] * len(xs)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
                j += 1
            for k in range(i, j + 1):
                r[order[k]] = (i + j) / 2.0 + 1
            i = j + 1
        return r

    def _overlap(self, seg_base, seg_new):
        """Yeni yolculuklarin temel trafigin ilk %10 segmentindeki payi ve Spearman korelasyonu."""
        tot_new = sum(seg_new.get(sg, 0) for sg in self.all_segs)
        if tot_new == 0:
            return {"new_share_on_base_top10": None, "spearman_base_new": None}
        vals = sorted(self.all_segs, key=lambda sg: seg_base.get(sg, 0), reverse=True)
        k = max(1, int(round(0.1 * len(vals))))
        top = set(vals[:k])
        share = sum(seg_new.get(sg, 0) for sg in top) / tot_new
        used = [sg for sg in self.all_segs if seg_base.get(sg, 0) > 0 or seg_new.get(sg, 0) > 0]
        xb = self._ranks([seg_base.get(sg, 0) for sg in used])
        xn = self._ranks([seg_new.get(sg, 0) for sg in used])
        n = len(used)
        mb, mn = sum(xb) / n, sum(xn) / n
        cov = sum((a - mb) * (b - mn) for a, b in zip(xb, xn))
        vb = math.sqrt(sum((a - mb) ** 2 for a in xb))
        vn = math.sqrt(sum((b - mn) ** 2 for b in xn))
        rho = cov / (vb * vn) if vb > 0 and vn > 0 else None
        return {"new_share_on_base_top10": round(share, 5), "spearman_base_new": round(rho, 5) if rho is not None else None}

    def _lhs_named(self, names, n, wmin, wmax, seed):
        """Merkez adina bagli Latin Hypercube (log-uniform): ayni ad + ayni seed = ayni agirlik dizisi."""
        lo, hi = math.log(wmin), math.log(wmax)
        cols = {}
        for nm in names:
            rng = random.Random(seed * 1000003 + zlib.crc32(nm.encode("utf-8")))
            strata = [(i + rng.random()) / n for i in range(n)]
            rng.shuffle(strata)
            cols[nm] = [math.exp(lo + u * (hi - lo)) for u in strata]
        return [{nm: cols[nm][i] for nm in names} for i in range(n)]

    def _lhs(self, names, n, wmin, wmax, rng):
        """Her merkez icin n katmanli Latin Hypercube, log-uniform [wmin, wmax]."""
        lo, hi = math.log(wmin), math.log(wmax)
        cols = {}
        for nm in names:
            strata = [(i + rng.random()) / n for i in range(n)]
            rng.shuffle(strata)
            cols[nm] = [math.exp(lo + u * (hi - lo)) for u in strata]
        return [{nm: cols[nm][i] for nm in names} for i in range(n)]

    def _simulate(self, names, cvids, dmaps, alloc, adj, degrees, rule, beta, pr, ms, vxy, grid=None,
                  new_names=frozenset()):
        seg_count = Counter()
        self.seg_base, self.seg_new = Counter(), Counter()
        trips_log = []
        if grid is not None:
            xmin, ymax, res, rows, cols, acc = grid
        for (a, b), k in alloc.items():
            for t in range(k):
                for leg, (o, d) in (("gidis", (a, b)), ("donus", (b, a))):
                    if rule == 0:
                        path, segs, cost = self._walk_logit(cvids[o], cvids[d], dmaps[d], adj,
                                                            self.breakpoints, self.link_cache, beta, ms)
                    else:
                        path, segs, cost = self._walk(cvids[o], cvids[d], dmaps[d], adj, degrees, pr, ms)
                    reached = path[-1] == cvids[d]
                    if grid is not None:
                        cells = set()
                        for v in path:
                            x, y = vxy[v]
                            c, r = int((x - xmin) / res), int((ymax - y) / res)
                            if 0 <= r < rows and 0 <= c < cols:
                                cells.add((r, c))
                        for r, c in cells:
                            acc[r, c] += 1.0
                    us = set(segs)
                    seg_count.update(us)
                    is_new = a in new_names or b in new_names
                    (self.seg_new if is_new else self.seg_base).update(us)
                    shortest = dmaps[d].get(cvids[o], float("inf"))
                    trips_log.append({
                        "pair_origin": a, "pair_destination": b, "leg": leg, "trip_no": t,
                        "trip_type": "yeni" if is_new else "temel",
                        "origin": o, "destination": d, "reached": reached, "steps": len(path) - 1,
                        "actual_time_sec": round(cost, 2), "shortest_time_sec": round(shortest, 2),
                        "detour_ratio": round(cost / shortest, 4) if shortest > 0 else None,
                    })
        return seg_count, trips_log

    @staticmethod
    def _median(xs):
        xs = sorted(xs)
        return xs[len(xs) // 2] if xs else None

    # ------------------------------------------------------------- rasters
    def _grid(self, dem):
        ext = dem.extent()
        res = dem.rasterUnitsPerPixelX()
        rows, cols = dem.height(), dem.width()
        nt = rasterio.transform.Affine.translation(ext.xMinimum(), ext.yMaximum()) * \
            rasterio.transform.Affine.scale(res, -res)
        return ext.xMinimum(), ext.yMaximum(), res, rows, cols, nt, dem.crs()

    def _kernel(self, acc_raw, kr):
        if kr <= 0:
            out = acc_raw.copy()
        else:
            ks = 2 * kr + 1
            kern = np.zeros((ks, ks), dtype=np.float32)
            for di in range(ks):
                for dj in range(ks):
                    d = math.hypot(di - kr, dj - kr)
                    if d <= kr:
                        kern[di, dj] = math.exp(-0.5 * (d / max(kr / 2, 0.5)) ** 2)
            rows, cols = acc_raw.shape
            out = np.zeros_like(acc_raw)
            for r, c in zip(*np.nonzero(acc_raw)):
                r0, r1 = max(0, r - kr), min(rows, r + kr + 1)
                c0, c1 = max(0, c - kr), min(cols, c + kr + 1)
                out[r0:r1, c0:c1] += acc_raw[r, c] * kern[r0 - (r - kr):r1 - (r - kr), c0 - (c - kr):c1 - (c - kr)]
        if out.max() > 0:
            out = out / out.max()
        return out

    def _write_tif(self, path, data, nt, crs):
        crs_wkt = crs.toWkt() if hasattr(crs, "toWkt") else str(crs)
        with rasterio.open(path, "w", driver="GTiff", height=data.shape[0], width=data.shape[1],
                           count=1, dtype="float32", crs=crs_wkt, transform=nt, nodata=-1) as dst:
            dst.write(data.astype(np.float32), 1)

    # ---------------------------------------------------------------- main
    def _load_centers(self, layers, vxy, nv, main_nodes, st, feedback, tag, pfield=None, pvalue=None):
        out, skipped = {}, []
        for layer in layers:
            fnames = [f.name() for f in layer.fields()]
            for feat in layer.getFeatures():
                props = {f: feat[f] for f in fnames}
                name = props.get("name") or props.get("Name") or props.get("NAME") or f"{layer.name()}_{feat.id()}"
                if pfield:
                    pv = props.get(pfield)
                    pv = "" if pv is None else str(pv).strip().lower()
                    if pv != pvalue:
                        continue
                pt = feat.geometry().asPoint()
                v, d = self._nearest(pt.x(), pt.y(), vxy, main_nodes)
                v_any, d_any = self._nearest(pt.x(), pt.y(), vxy, range(nv))
                if d <= st:
                    w = props.get("weight")
                    out[name] = (v, round(d, 2), float(w) if w not in (None, "") else None)
                    feedback.pushInfo(f"  OK   [{tag}] {name:<32} baglanti={d:.2f} m")
                else:
                    reason = "izole parcaya yakin" if d_any <= st else f"{d:.1f} m uzak"
                    skipped.append({"name": name, "group": tag, "reason": reason, "dist_main_m": round(d, 2)})
                    feedback.pushInfo(f"  SKIP [{tag}] {name:<32} ({reason})")
        return out, skipped

    def _run_metrics(self, seg_count, n_trips, trips_log):
        met, smeans = self._metrics(seg_count, n_trips)
        mb, _ = self._metrics(self.seg_base, n_trips)
        mn, _ = self._metrics(self.seg_new, n_trips) if sum(self.seg_new.values()) else ({"gini": None, "top10_share": None}, {})
        ov = self._overlap(self.seg_base, self.seg_new)
        n_new = sum(1 for t in trips_log if t["trip_type"] == "yeni")
        ratios = [t["detour_ratio"] for t in trips_log if t["reached"] and t["detour_ratio"]]
        row = {"n_trips": n_trips, "n_new_trips": n_new,
               "reached_pct": round(100 * sum(t["reached"] for t in trips_log) / max(1, len(trips_log)), 2),
               "median_detour": self._median(ratios),
               "gini": met["gini"], "top10_share": met["top10_share"],
               "gini_base": mb["gini"], "gini_new": mn["gini"], **ov}
        codes = getattr(self, "_axis_codes", [])
        if codes and smeans:
            order = sorted(smeans, key=lambda k: -smeans[k])
            rank = {k: i + 1 for i, k in enumerate(order)}
            for c in codes:
                row[f"share_{c}"] = round(smeans.get(c, 0.0), 5)
                row[f"rank_{c}"] = rank.get(c)
            if len(codes) >= 2 and smeans.get(codes[1]):
                row[f"ratio_{codes[0]}_{codes[1]}"] = round(smeans.get(codes[0], 0.0) / smeans[codes[1]], 4)
        return row, smeans

    def processAlgorithm(self, parameters, context, feedback):
        rl = self.parameterAsVectorLayer(parameters, self.ROADS, context)
        cls = self.parameterAsLayerList(parameters, self.CENTERS, context)
        ncls = self.parameterAsLayerList(parameters, self.NEW_CENTERS, context) or []
        dl = self.parameterAsRasterLayer(parameters, self.DEM, context)
        n_trips = self.parameterAsInt(parameters, self.N_TRIPS, context)
        wmode = self.parameterAsEnum(parameters, self.WEIGHT_MODE, context)
        frame = self.parameterAsEnum(parameters, self.ALLOC, context)
        rule = self.parameterAsEnum(parameters, self.RULE, context)
        beta = self.parameterAsDouble(parameters, self.BETA, context)
        pr = self.parameterAsDouble(parameters, self.P_RANDOM, context)
        ms = self.parameterAsInt(parameters, self.MAX_STEPS, context)
        ctol = self.parameterAsDouble(parameters, self.CLUSTER_TOL, context)
        st = self.parameterAsDouble(parameters, self.SNAP_TOL, context)
        kr = self.parameterAsInt(parameters, self.KERNEL_R, context)
        rn = self.parameterAsString(parameters, self.RUN_NAME, context)
        sd = self.parameterAsInt(parameters, self.SEED, context)
        mode = self.parameterAsEnum(parameters, self.MODE, context)
        lhs_n = self.parameterAsInt(parameters, self.LHS_N, context)
        wmin = self.parameterAsDouble(parameters, self.W_MIN, context)
        wmax = self.parameterAsDouble(parameters, self.W_MAX, context)
        null_k = self.parameterAsInt(parameters, self.NULL_K, context)
        null_n = self.parameterAsInt(parameters, self.NULL_N, context)
        cl_r = self.parameterAsDouble(parameters, self.CLUSTER_R, context)
        pfield = (self.parameterAsString(parameters, self.PERIOD_FIELD, context) or "").strip()
        bval = (self.parameterAsString(parameters, self.BASE_VALUE, context) or "").strip().lower()
        nval = (self.parameterAsString(parameters, self.NEW_VALUE, context) or "").strip().lower()
        od = self.parameterAsString(parameters, self.OUTPUT_DIR, context)
        ax = (self.parameterAsString(parameters, self.AXIS_CODES, context) or "").strip()
        self._axis_codes = [c.strip() for c in ax.split(",") if c.strip()]

        ts = datetime.now().strftime("%Y-%m-%d %H:%M")
        tsf = datetime.now().strftime("%Y%m%d_%H%M%S")
        run_dir = os.path.join(od, f"{tsf}_{rn}")
        os.makedirs(run_dir, exist_ok=True)
        rule_txt = f"Logit (beta={beta})" if rule == 0 else f"Rastgele sapma (p={pr})"
        feedback.pushInfo("=" * 60)
        feedback.pushInfo(f"Pednelissos pedestrian simulation — {rn} | {ts} | seed={sd}")
        feedback.pushInfo(f"Kural: {rule_txt} | Mod: {self.MODE_OPTIONS[mode]} | Cerceve: {self.ALLOC_OPTIONS[frame]}")
        feedback.pushInfo("=" * 60)

        g = self._build_graph(rl, ctol, feedback)
        if g is None:
            return {}
        vxy, adj, degrees, nv, cols_used, missing_cost = g
        comp, sizes = self._components(nv, adj)
        main_id, main_size = sizes.most_common(1)[0]
        feedback.pushInfo(f"  Bilesen sayisi: {len(sizes)} | ana bilesen: {main_size} dugum "
                          f"(%{100 * main_size / nv:.1f})")
        feedback.pushInfo(f"  Kavsak (derece>=3): {sum(1 for v in degrees if degrees[v] >= 3)} | "
                          f"sokak kimligi olan segment: {len(self.seg_street)}")
        main_nodes = [v for v in range(nv) if comp.get(v) == main_id]

        period_info = None
        if pfield:
            if ncls:
                feedback.reportError("Donem alani kullanilirken 'Yeni merkezler' kutusu bos olmali (tum merkezler ilk kutudan).")
                return {}
            if not bval:
                feedback.reportError("Donem alani kullaniliyorsa 'Temel donem degeri' dolu olmali.")
                return {}
            for layer in cls:
                if pfield not in [f.name() for f in layer.fields()]:
                    feedback.reportError(f"'{pfield}' alani su katmanda yok: {layer.name()}")
                    return {}
            base, sk1 = self._load_centers(cls, vxy, nv, main_nodes, st, feedback, "temel", pfield, bval)
            newc, sk2 = ({}, [])
            if nval:
                newc, sk2 = self._load_centers(cls, vxy, nv, main_nodes, st, feedback, "yeni", pfield, nval)
            period_info = {"field": pfield, "base_value": bval, "new_value": nval or None}
            feedback.pushInfo(f"Donem alani: {pfield} | temel='{bval}' | yeni='{nval or '-'}'")
        else:
            base, sk1 = self._load_centers(cls, vxy, nv, main_nodes, st, feedback, "temel")
            newc, sk2 = self._load_centers(ncls, vxy, nv, main_nodes, st, feedback, "yeni")
        dup = set(base) & set(newc)
        if dup:
            feedback.reportError(f"Ayni isim hem temel hem yeni merkezlerde: {sorted(dup)}")
            return {}
        skipped = sk1 + sk2
        base_names, new_names = list(base.keys()), list(newc.keys())
        names = base_names + new_names
        if len(base_names) < 2:
            feedback.reportError("En az 2 bagli temel merkez gerekli!")
            return {}
        feedback.pushInfo(f"Temel: {len(base_names)} | Yeni: {len(new_names)} | Atlanan: {len(skipped)}")
        cvids = {n: (base.get(n) or newc.get(n))[0] for n in names}
        snaps = {n: (base.get(n) or newc.get(n))[1] for n in names}
        fw = {n: (base.get(n) or newc.get(n))[2] for n in names}

        rev = self._reverse(adj)
        dmaps = {}
        for n in names:
            if feedback.isCanceled():
                return {}
            dmaps[n] = self._dijkstra(cvids[n], rev)
        feedback.setProgress(10)
        n_out = n_trips // 2
        street_ids = sorted(set(self.seg_street.values()))

        params = {"n_trips_total_reference": n_trips, "allocation_frame": self.ALLOC_OPTIONS[frame],
                  "rule": self.RULE_OPTIONS[rule], "beta": beta if rule == 0 else None,
                  "p_random_junction": pr if rule == 1 else None, "max_steps": ms,
                  "cluster_tolerance_m": ctol, "center_snap_m": st, "seed": sd, "mode": self.MODE_OPTIONS[mode]}
        report = {
            "version": "1.0.0", "run_name": rn, "timestamp": ts, "parameters": params,
            "cost_fields": {"down": cols_used[0], "up": cols_used[1], "segment_id": cols_used[2] or "feature id",
                            "street_id": cols_used[3], "segments_missing_cost": missing_cost},
            "graph": {"nodes": nv, "components": len(sizes), "main_component_nodes": main_size,
                      "junctions_deg3plus": sum(1 for v in degrees if degrees[v] >= 3), "segments": len(self.all_segs)},
            "centers": {"base": base_names, "new": new_names, "connection_m": snaps, "skipped": skipped,
                        "period_split": period_info},
        }
        rpt = os.path.join(run_dir, f"report_{rn}.json")

        def set_breaks(vids):
            self.breakpoints = {v for v in degrees if degrees[v] != 2} | set(vids)
            self.link_cache = {}

        # ------------------------------------------------ LHS
        if mode == 1:
            samples = self._lhs_named(names, lhs_n, wmin, wmax, sd)
            set_breaks(cvids.values())
            rows_out = []
            for i, wset in enumerate(samples):
                if feedback.isCanceled():
                    return {}
                random.seed(sd * 100000 + i)
                alloc = self._allocate(names, wset, n_out, frozenset(new_names), frame)
                sc, tl = self._simulate(names, cvids, dmaps, alloc, adj, degrees, rule, beta, pr, ms, vxy,
                                        new_names=frozenset(new_names))
                row, smeans = self._run_metrics(sc, len(tl), tl)
                row = {"sample": i, "sim_seed": sd * 100000 + i, **row}
                row.update({f"w_{n}": round(wset[n], 4) for n in names})
                row.update({f"street_{s2}": round(smeans.get(s2, 0.0), 6) for s2 in street_ids})
                rows_out.append(row)
                feedback.setProgress(10 + int(88 * (i + 1) / len(samples)))
                if (i + 1) % 10 == 0:
                    feedback.pushInfo(f"  LHS {i + 1}/{len(samples)} | gini={row['gini']} | "
                                      f"yeni_top10={row['new_share_on_base_top10']}")
            path = os.path.join(run_dir, f"lhs_{rn}.csv")
            with open(path, "w", newline="", encoding="utf-8") as f:
                wr = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
                wr.writeheader()
                wr.writerows(rows_out)
            report["lhs"] = {"n_samples": lhs_n, "w_min": wmin, "w_max": wmax, "distribution": "log-uniform",
                             "pairing": "weights keyed by centre name (crc32) and seed", "file": os.path.basename(path)}
            with open(rpt, "w", encoding="utf-8") as f:
                json.dump(report, f, indent=2, ensure_ascii=False)
            feedback.pushInfo(f"LHS tamamlandi: {path}")
            feedback.setProgress(100)
            return {self.OUTPUT_DIR: run_dir}

        # ------------------------------------------------ null models (uniform / clustered)
        if mode in (2, 3):
            k = null_k if null_k > 0 else (len(new_names) if new_names else 7)
            excluded = set(cvids.values())
            pool = [v for v in main_nodes if v not in excluded]
            radius = None
            if mode == 3:
                if cl_r > 0:
                    radius = cl_r
                elif new_names:
                    pts = [vxy[cvids[n]] for n in new_names]
                    cx = sum(p[0] for p in pts) / len(pts)
                    cy = sum(p[1] for p in pts) / len(pts)
                    radius = max(math.hypot(p[0] - cx, p[1] - cy) for p in pts)
                else:
                    feedback.reportError("Kumelenmis kontrol icin yaricap ya da yeni merkezler gerekli!")
                    return {}
                feedback.pushInfo(f"Kume yaricapi: {radius:.1f} m | K = {k}")
            base_cv = {n: cvids[n] for n in base_names}
            base_dm = {n: dmaps[n] for n in base_names}
            weights = {n: 1.0 for n in base_names}
            rows_out = []
            r = 0
            attempts = 0
            while r < null_n:
                if feedback.isCanceled():
                    return {}
                rng = random.Random(sd * 7919 + r + 1000003 * attempts)
                anchor = None
                if mode == 2:
                    picks = rng.sample(pool, k)
                else:
                    anchor = rng.choice(pool)
                    ax, ay = vxy[anchor]
                    cand = [v for v in pool if math.hypot(vxy[v][0] - ax, vxy[v][1] - ay) <= radius]
                    if len(cand) < k:
                        attempts += 1
                        if attempts > 50 * null_n:
                            feedback.reportError("Yaricap icinde yeterli dugum bulunamiyor; yaricapi buyutun.")
                            return {}
                        continue
                    picks = rng.sample(cand, k)
                rnames = [f"rnd_{j + 1}" for j in range(k)]
                cv = dict(base_cv)
                dm = dict(base_dm)
                for nm, v in zip(rnames, picks):
                    cv[nm] = v
                    dm[nm] = self._dijkstra(v, rev)
                w = dict(weights)
                w.update({nm: 1.0 for nm in rnames})
                allnames = base_names + rnames
                set_breaks(cv.values())
                random.seed(sd * 100000 + r)
                alloc = self._allocate(allnames, w, n_out, frozenset(rnames), frame)
                sc, tl = self._simulate(allnames, cv, dm, alloc, adj, degrees, rule, beta, pr, ms, vxy,
                                        new_names=frozenset(rnames))
                row, _ = self._run_metrics(sc, len(tl), tl)
                row = {"replicate": r,
                       "anchor_xy": f"{vxy[anchor][0]:.1f},{vxy[anchor][1]:.1f}" if anchor is not None else "",
                       "random_nodes": " ".join(str(v) for v in picks),
                       "random_xy": " ".join(f"{vxy[v][0]:.1f},{vxy[v][1]:.1f}" for v in picks), **row}
                rows_out.append(row)
                r += 1
                feedback.setProgress(10 + int(88 * r / null_n))
                if r % 10 == 0:
                    feedback.pushInfo(f"  Rastgele {r}/{null_n} | gini={row['gini']} | "
                                      f"yeni_top10={row['new_share_on_base_top10']} | rho={row['spearman_base_new']}")
            prefix = "null" if mode == 2 else "nullclust"
            path = os.path.join(run_dir, f"{prefix}_{rn}.csv")
            with open(path, "w", newline="", encoding="utf-8") as f:
                wr = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
                wr.writeheader()
                wr.writerows(rows_out)
            report["null_model"] = {"type": "uniform" if mode == 2 else "clustered",
                                    "k_random_centres": k, "replicates": null_n, "weights": "equal",
                                    "cluster_radius_m": round(radius, 2) if radius else None,
                                    "sampling": "uniform over main-component network nodes" if mode == 2 else
                                    "random anchor node, then k nodes within radius (Euclidean)",
                                    "file": os.path.basename(path)}
            with open(rpt, "w", encoding="utf-8") as f:
                json.dump(report, f, indent=2, ensure_ascii=False)
            feedback.pushInfo(f"Rastgele merkez kontrolu tamamlandi: {path}")
            feedback.setProgress(100)
            return {self.OUTPUT_DIR: run_dir}

        # ------------------------------------------------ single run
        if wmode == 1:
            if any(fw[n] is None for n in names):
                feedback.reportError("Agirlikli modda tum merkezlerde 'weight' alani dolu olmali!")
                return {}
            weights = dict(fw)
        else:
            weights = {n: 1.0 for n in names}
        set_breaks(cvids.values())
        random.seed(sd)
        alloc = self._allocate(names, weights, n_out, frozenset(new_names), frame)
        n_alloc = 2 * sum(alloc.values())
        feedback.pushInfo(f"Yolculuk: {n_alloc} (temel cift gidis {n_out}) | {len(alloc)} yonlu cift")
        xmin, ymax, res, rows, cols, nt, crs = self._grid(dl)
        acc = np.zeros((rows, cols), dtype=np.float32)
        sc, trips_log = self._simulate(names, cvids, dmaps, alloc, adj, degrees, rule, beta, pr, ms, vxy,
                                       grid=(xmin, ymax, res, rows, cols, acc), new_names=frozenset(new_names))
        feedback.setProgress(90)
        n_done = len(trips_log)
        row, smeans = self._run_metrics(sc, n_done, trips_log)
        ratios = sorted(t["detour_ratio"] for t in trips_log if t["reached"] and t["detour_ratio"])
        q = lambda p_: ratios[min(len(ratios) - 1, int(p_ * len(ratios)))] if ratios else None

        self._write_tif(os.path.join(run_dir, f"count_raw_{rn}.tif"), acc, nt, crs)
        self._write_tif(os.path.join(run_dir, f"display_{rn}.tif"), self._kernel(acc, kr), nt, crs)
        with open(os.path.join(run_dir, f"segment_counts_{rn}.csv"), "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["seg_id", "street_id", "trips", "trips_base", "trips_new", "share"])
            for sid in self.all_segs:
                cnt = sc.get(sid, 0)
                w.writerow([sid, self.seg_street.get(sid, ""), cnt, self.seg_base.get(sid, 0),
                            self.seg_new.get(sid, 0), round(cnt / n_done, 6)])
        if smeans:
            with open(os.path.join(run_dir, f"street_means_{rn}.csv"), "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["street_id", "mean_share_per_segment"])
                for k2 in sorted(smeans):
                    w.writerow([k2, round(smeans[k2], 6)])
        with open(os.path.join(run_dir, f"trips_{rn}.csv"), "w", newline="", encoding="utf-8") as f:
            wr = csv.DictWriter(f, fieldnames=list(trips_log[0].keys()))
            wr.writeheader()
            wr.writerows(trips_log)

        report["centers"]["weights"] = weights
        report["parameters"]["weight_mode"] = self.WEIGHT_OPTIONS[wmode]
        report["allocation_outward"] = {f"{a} -> {b}": k for (a, b), k in alloc.items()}
        report["trips"] = {"total": n_done, "new": row["n_new_trips"], "reached_pct": row["reached_pct"],
                           "detour_ratio_p50": q(0.5), "detour_ratio_p90": q(0.9), "detour_ratio_p99": q(0.99)}
        report["network_metrics"] = {k: row[k] for k in ("gini", "top10_share", "gini_base", "gini_new",
                                                         "new_share_on_base_top10", "spearman_base_new")}
        axis_keys = [k for k in row if k.startswith(("share_", "rank_", "ratio_"))]
        report["axis_metrics"] = {k: row[k] for k in axis_keys}
        with open(rpt, "w", encoding="utf-8") as f:
            json.dump(report, f, indent=2, ensure_ascii=False)

        feedback.pushInfo(f"Yolculuk: {n_done} (yeni: {row['n_new_trips']}) | ulasan: %{row['reached_pct']} | "
                          f"sapma medyan/p90/p99: {q(0.5)} / {q(0.9)} / {q(0.99)}")
        feedback.pushInfo(f"Gini: {row['gini']} | ilk %10: {row['top10_share']} | "
                          f"yeni->temel top10: {row['new_share_on_base_top10']} | rho: {row['spearman_base_new']}")
        if axis_keys:
            feedback.pushInfo("Izlenen sokaklar: " + " | ".join(f"{k}={row[k]}" for k in axis_keys))
        if row["reached_pct"] < 100:
            feedback.pushWarning("UYARI: hedefe ulasmayan yolculuk var; Max adim'i artirin!")
        feedback.pushInfo(f"Cikti: {run_dir}")
        feedback.setProgress(100)
        return {self.OUTPUT_DIR: run_dir}

    def createInstance(self):
        return PednelissosPedSim()

    def name(self):
        return "pednelissos_pedsim"

    def displayName(self):
        return "Pednelissos pedestrian simulation"

    def group(self):
        return "Pednelissos"

    def groupId(self):
        return "pednelissos"

    def shortHelpString(self):
        return ("Pedestrian simulation between public buildings on a segmented street network. "
                "Walking times are read from cost_down/cost_up; route choice at junctions follows a logit rule "
                "(or random deviation). Modes: single run, LHS weight scan, scattered and clustered random placements. "
                "Outputs: segment counts CSV, street means CSV, trip log CSV, count and display rasters, report JSON.")

    def tr(self, s):
        return QCoreApplication.translate("Processing", s)
