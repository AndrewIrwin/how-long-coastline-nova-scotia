# How long is the coastline of Nova Scotia?

By [Andrew Irwin](https://github.com/AndrewIrwin) (actually Claude Opus 5.6 with prompts by Andrew)

It depends on the ruler. With a 50 km ruler, the Atlantic coast of mainland Nova Scotia is about 435 km long. With a 1 km ruler it is 1,636 km, and with a 100 m ruler it is 2,550 km.

This repository measures five sections of the coast with rulers from 50 km down to 50 m and estimates the fractal dimension of each. A smooth line has dimension 1, and a more crinkled coast has a higher one. The Atlantic mainland is more crinkled than the Bay of Fundy or Gulf of St. Lawrence coasts.

It then does the same for [Labrador, British Columbia and the three territories](#beyond-nova-scotia), and counts [Canada's sea islands](#canadas-sea-islands) and [Canada's lakes](#canadas-lakes) by area.

![Map of the coast sections, coast length against ruler size, and fractal dimension by section](results/nova_scotia_coast_fractal.png)

*The grey band in panel b marks rulers under 50 m, which are too fine for the data to be relied on. In panel c, the upper row for each coast covers 1–50 km and the lower row 0.1–1 km.*

## Nova Scotia: results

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

## Nova Scotia: coast sections

| Section | From | To |
|---|---|---|
| Bay of Fundy | New Brunswick border | Cape St. Mary, the hydrographic limit of the bay |
| Gulf of Maine | Cape St. Mary | Baccaro Point |
| Atlantic mainland | Baccaro Point | Cape Canso |
| Chedabucto Bay | Cape Canso | Lennox Passage, by way of the Canso Causeway |
| Atlantic Cape Breton | Lennox Passage | Cape North |
| Gulf of St. Lawrence | Cape North | New Brunswick border, by way of the Canso Causeway |

Atlantic Cape Breton crosses the two channels into Bras d'Or Lake and follows the sea side of Boularderie Island between them.

## Nova Scotia: method

1. **Coastline.** Coastline and tidal-river bank lines come from the Nova Scotia Topographic DataBase (1:10,000), with a point about every 6 m. The pieces are joined into one line from border to border, bridging small gaps, and cut at the headlands above.
2. **Length.** The divider method walks along the coast in straight steps of a fixed size. Each length is the average over 40 starting points.
3. **Dimension.** The divider dimension is 1 minus the slope of log length against log ruler size. The box-counting dimension comes from the number of grid squares the coast touches, averaged over random grid positions and rotations.
4. **Intervals.** The bootstrap intervals resample ten equal pieces of each coast, for the 1–10 km and 0.1–1 km ranges.

Distances use a conformal conic projection centred on the province.

### Checks

- **Provincial total.** All the provincial shoreline, with islands and Bras d'Or Lake, adds up to 13,335 km. The province's [tourism site](https://novascotia.com/) gives over 13,300 km.
- **A second source.** Federal CanVec 1:50,000 data treats most estuaries as rivers, so it is compared with the estuaries-closed coast. With a 1 km ruler the two agree within about 1.5% for the Bay of Fundy, Gulf of St. Lawrence and Atlantic mainland. The Gulf of Maine section is about 14% shorter in CanVec.

Both comparisons are in [`results/sensitivity_length_km.csv`](results/sensitivity_length_km.csv) and [`results/sensitivity_dimension.csv`](results/sensitivity_dimension.csv).

## Beyond Nova Scotia

![Map of the mainland coasts measured, coast length against ruler size, and fractal dimension by coast](results/canada_coast_fractal.png)

*In panel c, the upper row for each coast covers 1–50 km and the lower row 0.1–1 km.*

### Mainland coast length (km)

| Ruler | Labrador | British Columbia | Yukon | Northwest Territories | Nunavut |
|---:|---:|---:|---:|---:|---:|
| 50 km | 1,681 | 1,628 | 204 | 1,077 | 6,120 |
| 20 km | 2,602 | 2,923 | 208 | 1,333 | 7,731 |
| 10 km | 3,574 | 3,830 | 218 | 1,701 | 9,186 |
| 5 km | 4,477 | 4,748 | 237 | 1,998 | 10,840 |
| 2 km | 5,715 | 5,628 | 278 | 2,537 | 13,278 |
| 1 km | 6,505 | 6,176 | 306 | 2,985 | 15,278 |
| 500 m | 7,160 | 6,636 | 337 | 3,364 | 17,238 |
| 200 m | 7,860 | 7,132 | 361 | 3,711 | 19,654 |
| 100 m | 8,258 | 7,444 | 374 | 3,879 | 21,051 |

**These are mainland coasts only.** Vancouver Island, Haida Gwaii and the whole Arctic Archipelago are left out, and they hold most of the shoreline of British Columbia and Nunavut. The [island section](#canadas-sea-islands) covers them.

All 26 ruler sizes are in [`results/canada_length_km.csv`](results/canada_length_km.csv).

### Fractal dimension

Each cell gives the divider estimate, then the box-counting estimate.

| Scale range | Labrador | British Columbia | Yukon | Northwest Territories | Nunavut |
|---|---:|---:|---:|---:|---:|
| 1–50 km | 1.35 / 1.33 | 1.33 / 1.32 | 1.11 / 1.04 | 1.27 / 1.24 | 1.24 / 1.23 |
| 0.1–1 km | 1.10 / 1.10 | 1.08 / 1.09 | 1.08 / 1.11 | 1.11 / 1.11 | 1.14 / 1.13 |

The deeply indented coasts of Labrador and British Columbia have the highest dimensions above 1 km. Both are much smoother below 1 km. Yukon's short coast is close to a smooth line at large scales. More scale ranges, R² values and bootstrap intervals are in [`results/canada_dimension.csv`](results/canada_dimension.csv).

### How these were measured

The methods are the same as for Nova Scotia, but the data is not. These coasts come from the federal CanVec series (1:50,000), because the provincial database only covers Nova Scotia.

- **Compare with care.** CanVec is coarser and leaves out most tidal rivers. The fair comparison is with the CanVec rows for Nova Scotia in [`results/sensitivity_length_km.csv`](results/sensitivity_length_km.csv) and [`results/sensitivity_dimension.csv`](results/sensitivity_dimension.csv). On that basis the Atlantic mainland's divider dimension is 1.34 over 1–50 km and 1.18 over 0.1–1 km.
- **Nothing below 100 m.** The stored coasts are simplified by 15 m, about the accuracy of the source. This shortens them by less than 1% with a 100 m ruler.

| Coast | From | To |
|---|---|---|
| Labrador | Quebec border at Blanc-Sablon | McLelan Strait, near Cape Chidley |
| British Columbia | US border at Boundary Bay | Head of Portland Canal, at Stewart |
| Yukon | Alaska border | Northwest Territories border |
| Northwest Territories | Yukon border | Nunavut border |
| Nunavut | Northwest Territories border | Manitoba border on Hudson Bay |

British Columbia's coast crosses Point Roberts, which is in the United States, in a straight line.

## Canada's sea islands

CanVec shows **133,178 islands** in Canada's seas. Together they cover about 1.61 million km² and have 256,600 km of shoreline. Most are tiny: about two-thirds are smaller than 0.01 km² (one hectare), while the four largest hold nearly two-thirds of the area.

![Number of islands by area, and the cumulative count for each ocean](results/canada_islands_by_area.png)

| Area (km²) | Islands | Arctic | Atlantic | Pacific | Total area (km²) |
|---|---:|---:|---:|---:|---:|
| Under 0.0001 (100 m²) | 405 | 46 | 106 | 253 | 0.02 |
| 0.0001–0.001 | 29,929 | 9,206 | 10,547 | 10,176 | 17 |
| 0.001–0.01 | 58,620 | 32,120 | 13,286 | 13,214 | 216 |
| 0.01–0.1 | 31,143 | 22,084 | 5,464 | 3,595 | 1,010 |
| 0.1–1 | 9,798 | 7,180 | 1,786 | 832 | 2,990 |
| 1–10 | 2,489 | 1,790 | 502 | 197 | 7,452 |
| 10–100 | 617 | 422 | 106 | 89 | 17,673 |
| 100–1,000 | 130 | 77 | 16 | 37 | 36,717 |
| 1,000–10,000 | 30 | 23 | 2 | 5 | 92,764 |
| 10,000–100,000 | 13 | 12 | 0 | 1 | 412,280 |
| Over 100,000 | 4 | 3 | 1 | 0 | 1,041,400 |
| **All** | **133,178** | **72,963** | **31,816** | **28,399** | **1,612,518** |

Every island, with its area, perimeter, location and ocean, is in `data/canada_sea_islands.csv.gz`.

### How the count grows as islands get smaller

The number of islands larger than area *A* falls roughly as *A*<sup>−0.61</sup> between 0.01 and 1,000 km². Each tenfold drop in area gives about four times as many islands. This number–area pattern is known as Korčák's law, which [Mandelbrot (1975)](https://doi.org/10.1073/pnas.72.10.3825) linked to the fractal shape of coastlines.

It is not an exact power law. The exponent is 0.61 in the Arctic, 0.72 in the Atlantic and 0.54 in the Pacific. The curve flattens below about 0.01 km², where a 1:50,000 map leaves out many islets, so **the true number of small islands is higher than shown**. Counts above 0.01 km² (44,224 islands) are the ones to rely on.

### What counts as an island

An island here is any piece of land completely surrounded by water that CanVec labels as ocean.

- **Joined to the mainland:** Cape Breton Island is not counted, because the Canso Causeway connects it. Islands joined by other causeways are left out in the same way. Prince Edward Island is counted.
- **Rivers and lakes:** Islands in the Great Lakes, other fresh water and the St. Lawrence River are not counted. CanVec labels the St. Lawrence as river as far east as Anticosti Island (about 64.6° W), so everything upstream is out, from the Sept-Îles to Île d'Orléans.
- **Deltas:** Mackenzie Delta islands bordered by river channels are not counted.
- **Oceans:** Arctic includes Hudson, James and Ungava Bays. Atlantic includes the Gulf of St. Lawrence and Labrador.

### Checks and corrections

- **Published figures.** The Atlas of Canada lists [52,455 islands](https://www150.statcan.gc.ca/n1/pub/11-402-x/2012000/chap/geo/geo-eng.htm) with a [total area of 1,606,114 km²](https://islandstudies.com/?p=1049). The area here is within 0.4%. The count is about two and a half times higher, most likely because this map shows more small islands.
- **Large islands.** Islands over 10 km² were compared with the global GSHHG shoreline. No sizeable sea island turned out to be missing. The differences were mostly islands drawn as joined in one source and split in the other, islands tied to the shore, and islands in river deltas.
- **Mislabelled sea.** Much of New Brunswick's sea is labelled "Not Identified" in CanVec. `canada.py` adds it back, so Grand Manan and other islands there are counted.
- **Blank map sheets.** Three empty offshore map sheets looked like islands and were removed.

## Canada's lakes

CanVec shows **14.8 million lakes and ponds** in Canada, covering about 1.12 million km². About 70% of them are smaller than 0.01 km² (one hectare). The 45 largest hold nearly a quarter of the area.

![Number of lakes by area, and the cumulative count compared with sea islands](results/canada_lakes_by_area.png)

| Area (km²) | Lakes | Of these, intermittent | Total area (km²) |
|---|---:|---:|---:|
| Under 0.0001 (100 m²) | 10,729 | 3,539 | 1 |
| 0.0001–0.001 | 2,945,020 | 75,421 | 1,798 |
| 0.001–0.01 | 7,383,539 | 649,557 | 27,833 |
| 0.01–0.1 | 3,637,044 | 400,409 | 112,654 |
| 0.1–1 | 779,013 | 29,120 | 210,763 |
| 1–10 | 86,869 | 1,661 | 215,298 |
| 10–100 | 6,828 | 94 | 162,662 |
| 100–1,000 | 509 | 2 | 126,459 |
| 1,000–10,000 | 39 | 0 | 103,110 |
| Over 10,000 | 6 | 0 | 158,211 |
| **All** | **14,849,596** | **1,159,803** | **1,118,789** |

Areas are water only, without the islands in each lake. The table with shoreline lengths is [`results/canada_lakes_by_area.csv`](results/canada_lakes_by_area.csv), and the 100 largest lakes are in [`results/canada_largest_lakes.csv`](results/canada_largest_lakes.csv). The full list is too large to include.

### How the count grows as lakes get smaller

Small lakes dominate far more than small islands do. Between 1 and 1,000 km², each tenfold drop in area gives about 13 times as many lakes, compared with about four times as many islands. The curve bends for smaller lakes: between 0.01 and 1 km², each tenfold drop gives about seven times as many. The number of lakes larger than area *A* falls roughly as *A*<sup>−1.11</sup> in the first range and *A*<sup>−0.84</sup> in the second.

As with islands, a 1:50,000 map misses many of the smallest. **Counts above 0.01 km² (4.5 million lakes) are the ones to rely on.**

### What counts as a lake

A lake here is any body of water that CanVec labels "Lake" or "Reservoir", from the Great Lakes down to farm dugouts and prairie sloughs.

- **Border lakes:** Only the Canadian part of the Great Lakes and other shared lakes is counted.
- **Salt water:** A few inlets that CanVec calls lakes are included, such as Bras d'Or Lake, Lake Melville and Baker Lake.
- **Intermittent lakes:** These are dry for part of the year and are mostly on the Prairies. British Columbia's data rarely says which lakes are intermittent, so the true number is higher.
- **Unlabelled water:** CanVec labels much of the water in Alberta and New Brunswick "Not Identified". `lakes.py` counts it as lake unless it is long and narrow like a river, or is sea. Some lakes joined to rivers are lost this way, such as Grand Lake in New Brunswick.

### Joining the pieces

CanVec cuts lakes at the edge of every map sheet, so Great Bear Lake alone comes in hundreds of pieces. `lakes.py` joins pieces that meet along a sheet edge, then pieces that share the same lake ID. Polygons that appear in two provinces' files are used once.

### Checks

| Lakes | This count | Published |
|---|---:|---:|
| Over 100 km² | 554 | [565](https://open.canada.ca/data/en/dataset/e2ecb6a6-c9a7-525c-841a-0132c09295eb) |
| Over 3 km² | 28,485 | [31,752](https://en.wikipedia.org/wiki/List_of_lakes_of_Canada) |
| 0.1 km² or more | 873,264 | [about 880,000](https://en.wikipedia.org/wiki/List_of_lakes_of_Canada) |

Counting water without islands makes each lake a little smaller here, which may explain some of the difference.

## Run it yourself

This needs Python 3.10 or later.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt

python coastline.py              # measure the included coastline (about 30 seconds)
python coastline.py --from-source   # download the government data and rebuild everything

python canada.py                 # the other coasts and the islands (about a minute)
python canada.py --from-source   # rebuild those from CanVec (half an hour or more)

python lakes.py                  # redraw the lakes figure
python lakes.py --from-source    # count the lakes again from CanVec (an hour or so)
```

`coastline.py --from-source` downloads about 140 MB into `downloads/`, which git ignores. The government data may have been updated since, so results could shift slightly. It also re-runs the estuary and CanVec comparisons.

`canada.py --from-source` reads about 6 GB from the federal server, keeps only the sea polygons, and needs several gigabytes of memory. `lakes.py --from-source` reads about 7 GB and needs about 12 GB of memory.

To cut the coast somewhere else, change the coordinates in `CUTS` at the top of `coastline.py` and run it with `--from-source`.

## Files

| Path | Contents |
|---|---|
| `coastline.py` | The Nova Scotia analysis, and the measuring methods |
| `canada.py` | The other coasts and the island count |
| `lakes.py` | The lake count |
| `data/nova_scotia_coast_sections.geojson.zip` | The six Nova Scotia sections at full detail, longitude and latitude (6 MB) |
| `data/canada_coast_sections.geojson.zip` | The five other mainland coasts, simplified by 15 m (2 MB) |
| `data/canada_sea_islands.csv.gz` | One row for each sea island (1 MB) |
| `results/` | Tables and figures written by the scripts. Files starting `canada_` come from `canada.py` and `lakes.py` |

## Data sources and licences

Data downloaded 24 December 2026.

- [Nova Scotia Topographic DataBase – Water Features (Line Layer)](https://data.novascotia.ca/datasets/fpca-jrmt). Contains information licensed under the [Open Government Licence – Nova Scotia](https://support.novascotia.ca/services/open-data-portal-licence). The file in `data/` is adapted from this source.
- [CanVec Series – Hydrographic Features, 1:50,000](https://open.canada.ca/data/en/dataset/9d96e8c9-22fe-4ad2-b5e8-94a6991b744b), Natural Resources Canada. Contains information licensed under the [Open Government Licence – Canada](https://open.canada.ca/en/open-government-licence-canada). The `canada_` files in `data/` and `results/` are adapted from this source. For Nova Scotia it is used for comparison only.

## Licence

The code is released under the [MIT License](LICENSE), © 2026 Andrew Irwin. The coastline data stays under the government licences listed above.
