# How long is the coastline of Nova Scotia?

By [Andrew Irwin](https://github.com/AndrewIrwin) (actually Claude Opus 5.6 with prompts by Andrew)

It depends on the ruler. With a 50 km ruler, the Atlantic coast of mainland Nova Scotia is about 435 km long. With a 1 km ruler it is 1,636 km, and with a 100 m ruler it is 2,550 km.

This repository measures five sections of the coast with rulers from 50 km down to 50 m and estimates the fractal dimension of each. A smooth line has dimension 1, and a more crinkled coast has a higher one. The Atlantic mainland is more crinkled than the Bay of Fundy or Gulf of St. Lawrence coasts.

![Map of the coast sections, coast length against ruler size, and fractal dimension by section](results/nova_scotia_coast_fractal.png)

*The grey band in panel b marks rulers under 50 m, which are too fine for the data to be relied on. In panel c, the upper row for each coast covers 1–50 km and the lower row 0.1–1 km.*

## Results

### Coast length (km)

Islands and Bras d'Or Lake are excluded. Tidal river banks are included.

| Ruler | Bay of Fundy | Gulf of St. Lawrence | Atlantic mainland | Atlantic Cape Breton | Gulf of Maine | Chedabucto Bay |
|---:|---:|---:|---:|---:|---:|---:|
| 50 km | 421 | 380 | 435 | 242 | 97 | 58 |
| 20 km | 570 | 423 | 509 | 310 | 110 | 97 |
| 10 km | 720 | 525 | 743 | 369 | 155 | 125 |
| 5 km | 853 | 623 | 929 | 448 | 214 | 141 |
| 2 km | 1,006 | 821 | 1,329 | 548 | 296 | 172 |
| 1 km | 1,108 | 955 | 1,636 | 637 | 374 | 199 |
| 500 m | 1,221 | 1,101 | 1,932 | 743 | 452 | 234 |
| 200 m | 1,369 | 1,279 | 2,302 | 873 | 554 | 276 |
| 100 m | 1,463 | 1,387 | 2,550 | 947 | 640 | 298 |
| 50 m | 1,541 | 1,464 | 2,766 | 1,005 | 712 | 313 |

All 30 ruler sizes are in [`results/length_km.csv`](results/length_km.csv).

### Fractal dimension

Each cell gives the divider estimate, then the box-counting estimate.

| Scale range | Bay of Fundy | Gulf of St. Lawrence | Atlantic mainland | Atlantic Cape Breton | Gulf of Maine |
|---|---:|---:|---:|---:|---:|
| 1–50 km | 1.25 / 1.22 | 1.26 / 1.18 | 1.38 / 1.29 | 1.25 / 1.19 | 1.40 / 1.24 |
| 0.1–1 km | 1.12 / 1.12 | 1.16 / 1.17 | 1.19 / 1.20 | 1.17 / 1.17 | 1.23 / 1.23 |

More scale ranges, R² values and bootstrap intervals are in [`results/dimension.csv`](results/dimension.csv). Chedabucto Bay is too short to fit.

### What to keep in mind

- **No single dimension fits every scale.** All five coasts look smoother below 1 km than above it.
- **Tidal rivers matter.** Closing estuaries at their mouths cuts the 1 km length of the Bay of Fundy from 1,108 to 766 km, and of the Atlantic mainland from 1,636 to 1,453 km.
- **The largest rulers are rough.** At 15–50 km, only a few dozen steps or fewer span each coast.
- **The two methods differ** by up to 0.15 over 1–50 km, so treat the second decimal place with caution.

## The coast sections

| Section | From | To |
|---|---|---|
| Bay of Fundy | New Brunswick border | Cape St. Mary, the hydrographic limit of the bay |
| Gulf of Maine | Cape St. Mary | Baccaro Point |
| Atlantic mainland | Baccaro Point | Cape Canso |
| Chedabucto Bay | Cape Canso | Lennox Passage, by way of the Canso Causeway |
| Atlantic Cape Breton | Lennox Passage | Cape North |
| Gulf of St. Lawrence | Cape North | New Brunswick border, by way of the Canso Causeway |

Atlantic Cape Breton crosses the two channels into Bras d'Or Lake and follows the sea side of Boularderie Island between them.

## Method

1. **Coastline.** Coastline and tidal-river bank lines come from the Nova Scotia Topographic DataBase (1:10,000), with a point about every 6 m. The pieces are joined into one line from border to border, bridging small gaps, and cut at the headlands above.
2. **Length.** The divider method walks along the coast in straight steps of a fixed size. Each length is the average over 40 starting points.
3. **Dimension.** The divider dimension is 1 minus the slope of log length against log ruler size. The box-counting dimension comes from the number of grid squares the coast touches, averaged over random grid positions and rotations.
4. **Intervals.** The bootstrap intervals resample ten equal pieces of each coast, for the 1–10 km and 0.1–1 km ranges.

Distances use a conformal conic projection centred on the province.

### Checks

- **Provincial total.** All the provincial shoreline, with islands and Bras d'Or Lake, adds up to 13,335 km. The province's [tourism site](https://novascotia.com/) gives over 13,300 km.
- **A second source.** Federal CanVec 1:50,000 data treats most estuaries as rivers, so it is compared with the estuaries-closed coast. With a 1 km ruler the two agree within about 1.5% for the Bay of Fundy, Gulf of St. Lawrence and Atlantic mainland. The Gulf of Maine section is about 14% shorter in CanVec.

Both comparisons are in [`results/sensitivity_length_km.csv`](results/sensitivity_length_km.csv) and [`results/sensitivity_dimension.csv`](results/sensitivity_dimension.csv).

## Run it yourself

This needs Python 3.10 or later.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt

python coastline.py              # measure the included coastline (about 30 seconds)
python coastline.py --from-source   # download the government data and rebuild everything
```

The second form downloads about 140 MB into `downloads/`, which git ignores. The government data may have been updated since, so results could shift slightly. It also re-runs the estuary and CanVec comparisons.

To cut the coast somewhere else, change the coordinates in `CUTS` at the top of `coastline.py` and run it with `--from-source`.

## Files

| Path | Contents |
|---|---|
| `coastline.py` | The whole analysis |
| `data/nova_scotia_coast_sections.geojson.zip` | The six coast sections at full detail, longitude and latitude (6 MB) |
| `results/` | Tables and figure written by `coastline.py` |

## Data sources and licences

Data downloaded 24 December 2026.

- [Nova Scotia Topographic DataBase – Water Features (Line Layer)](https://data.novascotia.ca/datasets/fpca-jrmt). Contains information licensed under the [Open Government Licence – Nova Scotia](https://support.novascotia.ca/services/open-data-portal-licence). The file in `data/` is adapted from this source.
- [CanVec Series – Hydrographic Features, 1:50,000](https://open.canada.ca/data/en/dataset/9d96e8c9-22fe-4ad2-b5e8-94a6991b744b), Natural Resources Canada. Contains information licensed under the [Open Government Licence – Canada](https://open.canada.ca/en/open-government-licence-canada). Used for comparison only and not included here.

## Licence

The code is released under the [MIT License](LICENSE), © 2026 Andrew Irwin. The coastline data stays under the government licences listed above.
