# Pednelissos Pedestrian Movement Simulation (PedSim)

Slope-sensitive pedestrian movement simulation and spatial analysis of public buildings and street networks at ancient Pednelissos.

Release v1.0.0.

Code for the article *Roman Public Buildings and Movement at Pednelissos: A Simulation Approach* (Nadire Aslan Karakaya, in preparation).

The model simulates trips between public buildings on the documented street network of Pednelissos (Pisidia) and records the share of all trips that pass along each street segment. It compares the public buildings attributed to the Hellenistic period with those attributed to the Roman period and tests the results against building weights, route choice rules and random placements of the new buildings.

## Contents

| File | What it does |
|---|---|
| `pednelissos_pedsim.py` | QGIS Processing script: the pedestrian simulation and all robustness tests |
| `facade_assignment.py` | Standalone Python script: assigns street-facing wall pieces to streets and compares the share of cut stone with modelled flow (Spearman's rank correlation with a permutation test) |
| `tests/` | Small artificial networks with known results, used to check the code |
| `docs/run_settings.md` | Settings used for every run reported in the article |
| `docs/qgis_batch/` | QGIS batch files with the exact parameters of each run (see below) |
| `CHANGELOG.md` | Version history |

## How the model works

1. **Walking time.** Each street segment carries two walking times in seconds, `cost_up` and `cost_down`, computed beforehand from Tobler's hiking function, W = 6 exp(−3.5 × |S + 0.05|) km/h, using the horizontal length of the segment and its slope S (capped at ±0.45).
2. **Remaining time.** Before any trip, Dijkstra's algorithm gives the remaining walking time from every node to each building.
3. **Route choice.** At each junction a pedestrian considers only the segments that reduce the remaining time to its destination, so it never turns back, walks in circles or enters a dead end. It chooses among them with a logit rule: the probability of a segment relative to the best one is exp(−β Δt), where Δt is the extra time in seconds. The main analysis uses β = 0.01. A cruder random deviation rule (a random segment at a junction with probability 0.25) is included for comparison.
4. **Trips.** A given number of outward trips is divided among all directed pairs of buildings, equally or in proportion to the product of their weights; each outward trip is followed by a return trip. Each trip is counted once on every segment it passes.
5. **Outputs.** Segment counts and shares, street means, Gini coefficient and the share of the busiest 10% of segments. The share of a segment is the number of trips passing it divided by the number of trips; the busiest-10% measure is the sum of passes on the top 10% of segments divided by the sum of passes on all segments.

The simulated pedestrians do not interact, so the model is close to a stochastic traffic assignment.

### Trip allocation

* **Equal weights (main analysis).** In the base scenario (10 buildings, 90 directed pairs), 20,000 outward trips are divided as evenly as possible (222 or 223 per pair) and each is followed by a return trip: 40,000 trips. In the additive frame (B), the Roman scenario keeps these trips and gives each of its 182 new pairs 222 outward trips with returns: 40,000 + 182 × 444 = 120,808 trips.
* **Weighted (sensitivity tests).** Outward trips are divided among pairs in proportion to w_i × w_j (largest remainder method). In the LHS mode, each weight is drawn from a log-uniform distribution between 0.2 and 5 by Latin Hypercube Sampling; weights are generated from building names and the seed, so a building keeps the same weight in both scenarios.
* **Random placements (null models).** The new centres are replaced by random network nodes. Nodes used by any input centre, base or new, are excluded from the draw. In the clustered mode, the points are drawn within a given radius of a random anchor node.
* **Constant total (frame A).** The total stays fixed and the new pairs draw their share from it. With equal weights, frames A and B have the same expected shares; in practice they differ slightly because trip numbers are rounded per pair and the random draws differ (in the article's runs by at most 0.002 per segment).

## Installation

1. QGIS 3.40 (tested with 3.40.15). The script uses `numpy`, `rasterio` and, if available, `scipy`, which come with standard QGIS installations.
2. In QGIS: **Processing Toolbox > Scripts > Add Script to Toolbox**, select `pednelissos_pedsim.py`.
3. The tool appears as **Pednelissos > Pednelissos pedestrian simulation**.

### Parameter labels

The parameter labels in the QGIS dialog are in Turkish. Their meaning:

| Label | Meaning |
|---|---|
| Yol Agi | Street network |
| Temel merkezler | Base centres (Hellenistic buildings) |
| Yeni merkezler | New centres (Roman additions) |
| Dagilim cercevesi: A Sabit toplam / B Ekleme | Allocation frame: A constant total / B additive |
| Toplam yolculuk (gidis + donus) | Total trips (outward + return) |
| Yolculuk dagilimi: Esit / Agirlikli | Trip allocation: equal / weighted (field `weight`) |
| Rota secim kurali: Logit / Rastgele sapma | Route choice rule: logit / random deviation |
| Logit beta (1/sn) | Logit β (per second) |
| Rastgele sapma | Random deviation probability |
| Max adim | Maximum steps per trip |
| Ag dugum kumelenme toleransi | Node merge tolerance (m) |
| Merkez baglanti mesafesi | Centre snapping distance (m) |
| Calisma modu: Tek kosu / LHS agirlik taramasi / Rastgele merkez kontrolu / Kumelenmis rastgele merkez kontrolu | Mode: single run / LHS weight scan / random placements / clustered random placements |
| Rastgele merkez sayisi / tekrar sayisi | Random centres per placement / number of placements |
| Kume yaricapi (0 = otomatik) | Cluster radius (0 = derived from the new centres) |
| Izlenecek sokaklar | Streets to report (`street_id`; the ratio of the first two is computed) |
| Analiz adi / Seed / Cikti | Run name / seed / output folder |

### Batch files

`docs/qgis_batch/` contains the QGIS batch files (Processing > Batch, Load) used for the runs in the article: main runs (`batch_A_*`), random and clustered placements (`batch_CD_*`), sensitivity runs (`batch_E_*`), residential districts (`batch_F_*`) and code checks (`batch_I_*`, `batch_kod_kontrolleri`). They record every parameter of every run. Input paths have been replaced by placeholders (`<DATA>`, `<OUTPUT>`); the data are not included.

`facade_assignment.py` runs outside QGIS with `geopandas`, `shapely`, `numpy`, `pandas` and `scipy`; usage is given at the top of the file.

## Input data

| Input | Required fields |
|---|---|
| Street network (line layer, projected CRS) | `cost_down`, `cost_up` (seconds); optional `seg_id`, `street_id` |
| Building points (one or more point layers) | `name`; `weight` for weighted runs |
| DEM | only sets the grid of the output rasters |

### Data availability

The street network, building locations and wall data used in the article are derived from Çinici (2013) and the Pisidia Survey Project; the DEM was provided by the General Directorate of Mapping (Harita Genel Müdürlüğü). These data cannot be redistributed here. Researchers can obtain them independently from their holders (the published plans in Çinici 2013; the DEM from the General Directorate of Mapping), or from the author with the holders' permission. The `tests/` folder contains artificial data with which the code can be run and checked.

## Preparing the walking costs

1. The 5 m DEM was resampled to 1 m (bilinear) so that elevations can be read at the ends of 1 m segments; this adds no topographic detail.
2. Streets were split into 1 m segments and draped over the DEM (z values at the vertices).
3. For each segment, slope S = (z_end − z_start) / horizontal length, in the direction of digitization (`slope_down`); `slope_up` = −`slope_down`.
4. Walking speed W = 6 exp(−3.5 |S + 0.05|) km/h with S capped at ±0.45; walking time = horizontal length / (W / 3.6) s. `cost_down` is the time in the direction of digitization, `cost_up` in the opposite direction.

The script uses `cost_down` from the first to the last vertex of a segment and `cost_up` in the opposite direction.

## Checks on the article's runs

| Check | Result |
|---|---|
| Missing or zero walking costs | none: 0 of 4,052 segments in `cost_down` and in `cost_up` |
| Direction of the cost fields | the sign of `slope_down` agrees with the direction of digitization on all segments |
| Trips reaching their destination | 100% in every run, including all LHS samples and random placements |
| Effect of new centres on other trips | New centres become decision points on the network. Trips between Hellenistic buildings were identical, segment by segment, with and without the Roman centres (main runs, seeds 1 to 10), so the added decision points did not change any of these trips. |
| Shortest-path check | with β = 10 all trips follow the shortest path |

## Checking the code

The `tests/` folder contains small networks where the correct result can be worked out by hand. See `tests/EXPECTED.md` for the settings, expected values and results.

## Transparency statement

The Python code was written with Claude (Anthropic). The research design, data preparation, all simulation runs, the processing of outputs, the figures and the interpretation are the author's. The code was checked by the author on the artificial networks in `tests/`. Parameter labels, comments and log messages in the script are in Turkish; an English glossary is given above.

## Code used for the article

The runs reported in the article were made with this code (batch files in `docs/qgis_batch/`). The building weight scan (LHS, 200 samples) and the convergence test were run with an earlier development version that uses the same route choice, trip allocation and weight sampling code.

## Licence

GNU General Public License v3.0 (see `LICENSE`).

## Reference

Çinici, A. (2013) *Landscapes of Pednelissos: making of an urban settlement image in ancient Pisidia*. PhD thesis. Middle East Technical University.
