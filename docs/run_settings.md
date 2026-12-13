# Run settings used in the article

All runs: logit rule unless stated; node merge tolerance 0.5 m; centre snapping distance 10 m (15 m in the residential test); maximum 20,000 steps per trip; allocation frame B (additive).

Base centres (Hellenistic, 10): agora, market building, customs building, bouleuterion, sanctuary of Apollo, northern gate, western gate, southern gate, lower city gate, military tower.
New centres (Roman, 7): bathhouse, palaestra, stoa, imperial temple, temple north of the agora, Imperial Square, heroon.

| Analysis | Centres | Total trips (base) | Seeds | Other settings |
|---|---|---|---|---|
| Hellenistic, main | 10 | 40,000 | 1 to 10 | β = 0.01, equal weights |
| Roman, main | 10 + 7 | 40,000 | 1 to 10 | β = 0.01, equal weights |
| β alternatives | 10 + 7 | 40,000 | 1 | β = 0.003; β = 0.1 |
| Random deviation rule | 10 + 7 | 40,000 | 1 | random segment with p = 0.25 |
| Without Imperial Square | 10 + 6 | 40,000 | 1 | |
| Constant total (frame A) | 10 + 7 | 40,000 | 1 | same expected shares as frame B with equal weights |
| Code check | 10 | 2,000 | 1 | β = 10: all trips follow the shortest path |
| Weight scan (LHS) | 10; 10 + 7 | 20,000 | 1 | 200 samples, log-uniform weights 0.2 to 5, seed 1 (earlier development version, same code for route choice and allocation; no batch file) |
| Scattered random placements | 10 + 7 random | 20,000 | 1 | 100 placements; streets S_01, S_02a, S_02 |
| Clustered random placements | 10 + 7 random | 20,000 | 1 | 100 placements; radius 0 (derived, 278 m) and 96 m |
| Residential districts | 14; 14 + 7 | 20,000 | 1 | four district points |

Street codes: S_01 = Northeast Southwest Axis; S_02a = northwestern section and S_02 = southeastern section of the Northwest Southeast Axis.

The exact parameters of each run are recorded in `qgis_batch/`.

## Convergence test (earlier development version)

Totals from 5,000 to 40,000 trips with ten seeds each, equal weights, β = 0.01. Criterion: coefficient of variation between seeds below 5% on the segments carrying more than 0.5% of trips (reached on 98.5% of them at 40,000 trips).

## Facade analysis

`facade_assignment.py` with BUF = 5 m, ANG = 30°, MIN = 20 m (main). Sensitivity: MIN = 10 m; BUF = 3 m and 8 m; ANG = 45°; all non-fortification facades instead of domestic and shop facades; share of shop facades instead of cut stone. Change the constants at the top of the script for each variant.
