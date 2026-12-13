# Code checks on artificial networks

Files: `test_networks.gpkg` (layers `two_routes`, `single_route`, `centre_O`, `centre_D`) and `test_dem_flat.tif`. CRS: EPSG:32636.

Common settings (QGIS labels in brackets): Mode **Single run** (Calisma modu: Tek kosu); Base centres **centre_O** and **centre_D** (Temel merkezler); New centres empty (Yeni merkezler); DEM `test_dem_flat.tif`; Total trips **2000** (Toplam yolculuk); Trip allocation **Equal** (Esit); Route choice rule **Logit**; Seed **1**; Node merge tolerance 0.5 m; Centre snapping distance 10 m.

Results: open `street_means_<run name>.csv` in the output folder (`mean_share_per_segment` per `street_id`) and the report JSON.

## Test 1: two routes (logit rule)

Network `two_routes`: a short route O–A–D (50 s + 50 s = 100 s), a long route O–B–D (80 s + 80 s = 160 s) and a dead end A–E. The long route takes Δt = 60 s more.

Expected share of trips on the short route: 1 / (1 + exp(−60β)).

| β | Short route (`short`) | Long route (`long`) |
|---|---|---|
| 0.003 | 0.545 | 0.455 |
| 0.01 | 0.646 | 0.354 |
| 0.1 | 0.998 | 0.002 |
| 10 | 1.000 | 0.000 |

With 2000 trips, deviations of about ±0.02 are expected from chance.

## Test 2: dead end

Same run as Test 1. Expected: share on `deadend` = **0** for every β.

## Test 3: single route

Network `single_route`. Expected: share on `only` = **1.0**; reached trips 100%.

## Test 4: trip count

Report JSON of any run above. Expected: 2 directed pairs, 500 outward trips per pair, 2000 trips in total, 100% reached.

## Test 5: reproducibility

Run Test 1 twice with seed 1 and once with seed 2. Expected: the two seed 1 runs give identical results; seed 2 differs slightly.

## Test 6: Tobler walking times (on the real network)

In the field calculator of the street network, for a few segments:

```
$length / (6 * exp(-3.5 * abs("slope_up" + 0.05)) / 3.6)
```

Expected: equal to `cost_up` (to rounding). Repeat with `slope_down` and `cost_down`. If segments are draped (3D), use the horizontal length.

## Results

Run on 2026-12-13 in QGIS 3.40.15 (Windows), 2000 trips, seed 1 unless stated.

| Test | Expected | Obtained | Date |
|---|---|---|---|
| 1, β = 0.003 | 0.545 / 0.455 | 0.534 / 0.467 | 2026-12-13 |
| 1, β = 0.01 | 0.646 / 0.354 | 0.646 / 0.355 | 2026-12-13 |
| 1, β = 0.1 | 0.998 / 0.002 | 0.997 / 0.003 | 2026-12-13 |
| 1, β = 10 | 1.000 / 0.000 | 1.000 / 0.000 | 2026-12-13 |
| 2 | 0 | 0 in every run | 2026-12-13 |
| 3 | 1.0 | 1.0, 100% reached | 2026-12-13 |
| 4 | 2000, 100% | 500 per directed pair, 2000 in total, 100% reached | 2026-12-13 |
| 5 | identical | seed 1 twice: identical segment counts; seed 2: 0.648 / 0.353 | 2026-12-13 |
| 6 | equal | | |

Detour ratio reported for Test 1 (β = 0.01): median 1.0, 90th percentile 1.6 (= 160 s / 100 s), as expected.
