"""How long is the coastline of Nova Scotia?

Measures coast length against ruler size, and the fractal dimension, for five
sections of the Nova Scotia coast.

    python coastline.py                measure the coastline stored in data/
    python coastline.py --from-source  download the government data, rebuild
                                       data/, and also run the sensitivity checks

Outputs go to results/. See README.md for the method and findings.
"""
import argparse
import collections
import json
import math
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from numba import njit
from pyproj import Transformer

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data" / "nova_scotia_coast_sections.geojson.zip"
RESULTS = ROOT / "results"
DOWNLOADS = ROOT / "downloads"

NSTDB = "https://data.novascotia.ca/resource/fpca-jrmt.geojson?"
CANVEC = ("https://ftp.maps.canada.ca/pub/nrcan_rncan/vector/canvec/shp/Hydro/"
          "canvec_50K_NS_Hydro_shp.zip")
COAST = ["WACO20", "WACO25"]            # coastline, and indefinite coastline
ESTUARY = ["WACORV20", "WACORV25"]      # banks of tidal rivers
ISLANDS = ["WACOIS10", "WACOIS15"]

# Where the coast is cut (longitude, latitude)
CUTS = {
    "NB border, Fundy": (-64.275, 45.837),
    "Cape St. Mary": (-66.2125, 44.0833),
    "Baccaro Point": (-65.47, 43.45),
    "Cape Canso": (-60.98, 45.32),
    "Lennox Passage": (-61.12417, 45.57125),
    "Great Bras d'Or mouth": (-60.416, 46.318),
    "Cape North": (-60.41, 47.04),
    "NB border, Gulf": (-64.039, 45.995),
}
FITTED = ["Bay of Fundy", "Gulf of St. Lawrence", "Atlantic mainland",
          "Atlantic Cape Breton", "Gulf of Maine"]      # Chedabucto Bay is too short to fit

RULERS = np.array([50, 40, 30, 25, 20, 15, 12.5, 10, 7.5, 6, 5, 4, 3, 2.5, 2, 1.5, 1.25, 1,
                   .75, .5, .4, .3, .25, .2, .15, .1, .075, .05, .03, .02])   # km
FIT_GRID = np.geomspace(50, .05, 46)
FIT_RANGES = [(1, 50), (10, 50), (1, 10), (.1, 1)]

# Conformal conic projection in km
_T = Transformer.from_crs(
    "EPSG:4326", "+proj=lcc +lat_1=43.8 +lat_2=46.6 +lat_0=45.2 +lon_0=-62.7 "
    "+ellps=WGS84 +units=km", always_xy=True)


def project(lonlat):
    return np.column_stack(_T.transform(lonlat[:, 0], lonlat[:, 1]))


def unproject(p):
    return np.column_stack(_T.transform(p[:, 0], p[:, 1], direction="INVERSE"))


def seg_lengths(p):
    return np.hypot(*np.diff(p, axis=0).T)


def nearest(p, lonlat):
    return int(np.hypot(*(p - np.array(_T.transform(*lonlat))).T).argmin())


# ---------------------------------------------------------------- measuring

@njit(cache=True)
def _walk(x, y, start, r, step):
    """Walk dividers of width r (km) along a line from vertex `start` to one end."""
    cx, cy = x[start], y[start]
    px, py, total, i = cx, cy, 0.0, start + step
    while 0 <= i < len(x):
        ex, ey = x[i] - cx, y[i] - cy
        if ex * ex + ey * ey >= r * r:          # the line leaves the circle: step there
            dx, dy, fx, fy = x[i] - px, y[i] - py, px - cx, py - cy
            a = dx * dx + dy * dy
            b = 2 * (fx * dx + fy * dy)
            c = fx * fx + fy * fy - r * r
            t = (-b + math.sqrt(max(b * b - 4 * a * c, 0.0))) / (2 * a)
            cx, cy = px + t * dx, py + t * dy
            px, py = cx, cy
            total += r
        else:
            px, py = x[i], y[i]
            i += step
    return total + math.hypot(px - cx, py - cy)


def divider(p, rulers, starts=40):
    """Mean length by the divider method, over evenly spaced starting points."""
    p = p[np.r_[True, seg_lengths(p) > 0]]
    x, y = p[:, 0].copy(), p[:, 1].copy()
    s = np.r_[0, np.cumsum(seg_lengths(p))]
    ks = np.searchsorted(s, (np.arange(starts) + .5) / starts * s[-1])
    rows = []
    for r in rulers:
        v = np.array([_walk(x, y, k, r, 1) + _walk(x, y, k, r, -1) for k in ks])
        rows.append((r, v.mean(), v.std(ddof=1)))
    return pd.DataFrame(rows, columns=["scale_km", "value", "sd"])


def box_count(p, sizes, seed=0):
    """Mean number of boxes touching the line, over random grid shifts and rotations."""
    rng = np.random.default_rng(seed)
    s = np.r_[0, np.cumsum(seg_lengths(p))]
    rows = []
    for size in sizes:
        u = np.linspace(0, s[-1], int(s[-1] / (size / 15)) + 2)
        q = np.column_stack([np.interp(u, s, p[:, 0]), np.interp(u, s, p[:, 1])])
        counts = []
        for _ in range(24 if size > .2 else 8):
            a = rng.uniform(0, np.pi / 2)
            rot = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
            k = np.floor(q @ rot.T / size + rng.uniform(0, 1, 2)).astype(np.int64)
            counts.append(len(np.unique(k[:, 0] * 1000003 + k[:, 1])))
        rows.append((size, np.mean(counts), np.std(counts, ddof=1)))
    return pd.DataFrame(rows, columns=["scale_km", "value", "sd"])


def dimension(df, lo, hi, method):
    """Fractal dimension and R² from a power-law fit between lo and hi km."""
    d = df[(df.scale_km >= lo * .999) & (df.scale_km <= hi * 1.001)]
    x, y = np.log(d.scale_km), np.log(d.value)
    slope, icpt = np.polyfit(x, y, 1)
    r2 = 1 - ((y - slope * x - icpt) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    return (1 - slope if method == "divider" else -slope), r2


def bootstrap_interval(p, lo, hi, pieces=10, draws=3000, seed=1):
    """95% interval for the divider dimension, resampling ten equal pieces of coast."""
    s = np.r_[0, np.cumsum(seg_lengths(p))]
    cut = np.searchsorted(s, np.linspace(0, s[-1], pieces + 1))
    cut[-1] = len(p) - 1
    grid = np.geomspace(hi, lo, 12)
    m = np.array([divider(p[a:b + 1], grid, 20).value for a, b in zip(cut[:-1], cut[1:])])
    rng = np.random.default_rng(seed)
    d = [1 - np.polyfit(np.log(grid), np.log(m[rng.integers(0, pieces, pieces)].sum(0)), 1)[0]
         for _ in range(draws)]
    return np.percentile(d, [2.5, 97.5])


# ------------------------------------------------- building the coast from source

def download():
    """Fetch the provincial coast lines and the federal CanVec water file."""
    DOWNLOADS.mkdir(exist_ok=True)
    lines_file = DOWNLOADS / "nstdb_coast.json"
    if not lines_file.exists():
        feats = []
        for code in COAST + ESTUARY + ISLANDS + ["WACORVIS10", "WACORVIS15"]:
            offset = 0
            while True:
                q = urllib.parse.urlencode({
                    "$where": f"feat_code='{code}'", "$limit": 5000, "$offset": offset,
                    "$order": ":id", "$select": "the_geom,feat_code"})
                page = json.loads(urllib.request.urlopen(NSTDB + q, timeout=300).read())
                feats += page["features"]
                offset += 5000
                if len(page["features"]) < 5000:
                    break
            print("downloaded", code, len(feats))
        lines_file.write_text(json.dumps(feats))
    canvec_file = DOWNLOADS / "canvec_50K_NS_Hydro_shp.zip"
    if not canvec_file.exists():
        part = canvec_file.with_suffix(".part")
        with urllib.request.urlopen(CANVEC, timeout=300) as r, open(part, "wb") as f:
            while block := r.read(1 << 20):
                f.write(block)
        part.rename(canvec_file)
    lines = collections.defaultdict(list)
    for f in json.loads(lines_file.read_text()):
        g = f["geometry"]
        parts = g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]
        lines[f["properties"]["feat_code"]] += [np.array(c)[:, :2] for c in parts]
    return lines, canvec_file


def join_lines(raw, max_gap=6.0):
    """Join digitised pieces into continuous lines, bridging small gaps.

    The source draws the coast with water on the right. Pieces that touch are merged,
    put in that direction, then linked end to start with the least total gap.
    Returns lines, longest first (closed loops such as islands included).
    """
    from scipy.optimize import linear_sum_assignment
    from shapely.geometry import LineString
    from shapely.ops import linemerge

    raw = [np.round(project(a), 6) for a in raw if len(a) > 1]
    raw = [s for s in raw if seg_lengths(s).sum() > 0]
    directed = {(u, v) for s in raw for u, v in zip(map(tuple, s[:-1]), map(tuple, s[1:]))}
    pieces, loops = [], []
    for g in linemerge([LineString(s) for s in raw]).geoms:
        s = np.array(g.coords)
        ln = seg_lengths(s)
        forward = sum(l for a, b, l in zip(s[:-1], s[1:], ln) if (tuple(a), tuple(b)) in directed)
        s = s[::-1] if forward < ln.sum() / 2 else s
        (loops if np.hypot(*(s[0] - s[-1])) < 1e-5 else pieces).append(s)
    n = len(pieces)

    def link(pieces):
        start, end = np.array([s[0] for s in pieces]), np.array([s[-1] for s in pieces])
        gap = np.hypot(end[:, None, 0] - start[None, :, 0], end[:, None, 1] - start[None, :, 1])
        r, c = linear_sum_assignment(np.minimum(gap, max_gap) + np.eye(n) * 1e-3)
        return gap, c, np.minimum(gap[r, c], max_gap).sum()

    gap, nxt, cost = link(pieces)
    for _ in range(4):                          # reverse whole pieces if that closes gaps
        wide = [i for i in range(n) if gap[i, nxt[i]] > .3]
        changed = False
        for i in set(wide) | {int(nxt[i]) for i in wide}:
            trial = list(pieces)
            trial[i] = trial[i][::-1]
            g2, n2, c2 = link(trial)
            if c2 < cost - .3:
                pieces, gap, nxt, cost, changed = trial, g2, n2, c2, True
        if not changed:
            break
    nxt = [int(nxt[i]) if gap[i, nxt[i]] < max_gap else -1 for i in range(n)]
    print(f"  joined {n} pieces, bridging {cost:.1f} km of gaps (open ends count as {max_gap:g} km)")
    seen, out = set(), []
    for first in [i for i in range(n) if i not in set(nxt)] + list(range(n)):
        i, chain = first, []
        while i >= 0 and i not in seen:
            seen.add(i)
            chain.append(pieces[i])
            i = nxt[i]
        if chain:
            out.append(np.vstack(chain))
    return sorted(out + loops, key=lambda s: -seg_lengths(s).sum())


def cut_sections(lines, cape_breton=True):
    """Cut the joined coast at the headlands in CUTS."""
    p = lines[0]
    i = {k: nearest(p, v) for k, v in CUTS.items()}
    between = lambda a, b: p[i[a]:i[b] + 1]
    out = {
        "Bay of Fundy": between("NB border, Fundy", "Cape St. Mary"),
        "Gulf of Maine": between("Cape St. Mary", "Baccaro Point"),
        "Atlantic mainland": between("Baccaro Point", "Cape Canso"),
        "Gulf of St. Lawrence": between("Cape North", "NB border, Gulf"),
    }
    if cape_breton:
        # Skip Bras d'Or Lake: cross its two channels, using the sea side of Boularderie Island.
        out["Chedabucto Bay"] = between("Cape Canso", "Lennox Passage")
        island = next(s for s in lines[1:] if 90 < seg_lengths(s).sum() < 140
                      and -60.8 < unproject(s.mean(0)[None])[0, 0] < -60.2)
        a, b = nearest(island, (-60.2857, 46.3088)), nearest(island, (-60.3780, 46.3104))
        outer = p[i["Lennox Passage"]:i["Great Bras d'Or mouth"]]
        out["Atlantic Cape Breton"] = np.vstack([
            outer[:nearest(outer, (-60.2809, 46.3078)) + 1], island[a:b + 1],
            between("Great Bras d'Or mouth", "Cape North")])
    return out


def canvec_sections(path, reference):
    """The mainland sections again, from CanVec 1:50,000 ocean polygons."""
    import shapefile
    import shapely
    from scipy.spatial import cKDTree
    from shapely.geometry import shape

    sf = shapefile.Reader(f"{path}/canvec_50K_NS_Hydro/waterbody_2.shp")
    sea = [shapely.make_valid(shape(r.shape.__geo_interface__)) for r in sf.iterShapeRecords()
           if r.record["definit_en"] == "Ocean"]
    parts = shapely.get_parts(shapely.union_all(sea, grid_size=1e-7))
    ring = project(np.array(max(parts, key=lambda g: g.area).exterior.coords))[:-1]
    arc = lambda i, j: ring[i:j + 1] if i <= j else np.vstack([ring[i:], ring[:j + 1]])
    out = {}
    for k, ref in reference.items():
        i, j = (int(np.hypot(*(ring - e).T).argmin()) for e in (ref[0], ref[-1]))
        tree = cKDTree(ref[::50])
        out[k] = min((arc(i, j), arc(j, i)[::-1]), key=lambda q: tree.query(q[::50])[0].max())
    return out


def save_sections(sections):
    features = [{
        "type": "Feature",
        "properties": {"section": k, "length_km": round(float(seg_lengths(p).sum()), 1),
                       "source": "Nova Scotia Topographic DataBase, water features, 1:10,000"},
        "geometry": {"type": "LineString", "coordinates": unproject(p).round(6).tolist()},
    } for k, p in sections.items()]
    DATA.parent.mkdir(exist_ok=True)
    with zipfile.ZipFile(DATA, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        z.writestr("nova_scotia_coast_sections.geojson", json.dumps(
            {"type": "FeatureCollection", "features": features}, separators=(",", ":")))


def load_sections():
    with zipfile.ZipFile(DATA) as z:
        gj = json.loads(z.read("nova_scotia_coast_sections.geojson"))
    return {f["properties"]["section"]: project(np.array(f["geometry"]["coordinates"]))
            for f in gj["features"]}


def rebuild():
    """Download, rebuild data/, and measure the alternative shorelines."""
    lines, canvec_file = download()
    pick = lambda codes: [a for c in codes for a in lines[c]]
    print("coast with estuaries")
    joined = join_lines(pick(COAST + ESTUARY))
    save_sections(cut_sections(joined))
    total = sum(seg_lengths(s).sum() for s in joined) + sum(
        seg_lengths(project(a)).sum() for a in pick(ISLANDS))
    print(f"  all shoreline, with islands and Bras d'Or Lake: {total:,.0f} km")
    print("open coast (estuaries closed at the mouth)")
    open_coast = cut_sections(join_lines(pick(COAST)), cape_breton=False)
    alternatives = {"NSTDB 1:10,000, estuaries closed": open_coast,
                    "CanVec 1:50,000": canvec_sections(canvec_file, open_coast)}
    lengths, fits = [], []
    for name, sections in alternatives.items():
        for k, p in sections.items():
            lengths.append(divider(p, RULERS).assign(shoreline=name, section=k))
            d = divider(p, FIT_GRID)
            fits += [(name, k, "divider", lo, hi, *dimension(d, lo, hi, "divider"))
                     for lo, hi in FIT_RANGES]
    t = pd.concat(lengths).pivot_table(index=["shoreline", "scale_km"], columns="section",
                                       values="value").round(1).reset_index()
    t.rename(columns={"scale_km": "resolution_km"}).sort_values(
        ["shoreline", "resolution_km"], ascending=[True, False]).to_csv(
        RESULTS / "sensitivity_length_km.csv", index=False)
    pd.DataFrame(fits, columns=["shoreline", "section", "method", "from_km", "to_km", "dimension",
                                "r_squared"]).round(4).to_csv(
        RESULTS / "sensitivity_dimension.csv", index=False)


# --------------------------------------------------------------------- figure

def draw(sections, lengths, fits):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlelocation": "left", "legend.frameon": False})
    style = {"Atlantic mainland": ("#1f5fa8", "o"), "Gulf of St. Lawrence": ("#7a3e9d", "D"),
             "Bay of Fundy": ("#a8480a", "^"), "Atlantic Cape Breton": ("#0b7a75", "s"),
             "Gulf of Maine": ("#5b5b5b", "v")}
    fig = plt.figure(figsize=(9, 9.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.3, 1], width_ratios=[1.25, 1],
                          hspace=.27, wspace=.6)
    a = fig.add_subplot(gs[0, :])
    a.plot(*unproject(sections["Chedabucto Bay"][::10]).T, color="#8a8a8a", lw=.9)
    for k, (c, _) in style.items():
        a.plot(*unproject(sections[k][::8]).T, color=c, lw=.9)
    a.set(xlim=(-67.4, -59.4), ylim=(43.2, 47.9), xlabel="Longitude (°)", ylabel="Latitude (°)",
          title="a  Coast sections measured")
    a.set_aspect(1 / np.cos(np.radians(45.2)))
    a.legend([Line2D([], [], color=c, marker=m, ms=5) for c, m in style.values()]
             + [Line2D([], [], color="#8a8a8a")], [*style, "Chedabucto Bay"], loc="upper left")

    b = fig.add_subplot(gs[1, 0])
    b.axvspan(.015, .05, color="#eeeeee", lw=0, zorder=0)
    for k, (c, m) in style.items():
        b.plot(lengths.resolution_km, lengths[k], m + "-", color=c, ms=3.5, lw=.8)
    b.set(xscale="log", yscale="log", xlim=(.015, 58), ylim=(75, 4000), xlabel="Ruler size (km)",
          ylabel="Coast length (km)", title="b  Length against ruler size")
    for axis, ticks in ((b.xaxis, [.02, .05, .1, .2, .5, 1, 2, 5, 10, 20, 50]),
                        (b.yaxis, [100, 200, 500, 1000, 2000])):
        axis.set_major_locator(FixedLocator(ticks))
        axis.set_minor_locator(NullLocator())
        axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    b.tick_params(axis="x", rotation=45)

    e = fig.add_subplot(gs[1, 1])
    order = ["Bay of Fundy", "Atlantic Cape Breton", "Gulf of St. Lawrence", "Atlantic mainland",
             "Gulf of Maine"]
    get = fits.set_index(["section", "method", "from_km", "to_km"]).dimension
    for y, k in enumerate(order):
        c = style[k][0]
        for (lo, hi), dy in (((1, 50), .17), ((.1, 1), -.17)):
            v, w = get[k, "divider", lo, hi], get[k, "box", lo, hi]
            e.plot([v, w], [y + dy] * 2, color=c, lw=1.2)
            e.plot(v, y + dy, "o", color=c, ms=5.5)
            e.plot(w, y + dy, "o", mfc="white", mec=c, ms=5.5)
            if y == 4:
                e.text(max(v, w) + .015, y + dy, f"{lo:g}–{hi} km", va="center", fontsize=9)
    e.set_yticks(range(5), order)
    for label in e.get_yticklabels():
        label.set_color(style[label.get_text()][0])
    e.set(xlim=(1.08, 1.52), ylim=(-.6, 4.9), xlabel="Fractal dimension",
          title="c  Dimension by scale range")
    e.legend([Line2D([], [], marker="o", ls="", color="#444"),
              Line2D([], [], marker="o", ls="", mfc="white", mec="#444")],
             ["divider", "box"], loc="lower right")
    fig.savefig(RESULTS / "nova_scotia_coast_fractal.png", dpi=140, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Length and fractal dimension of the Nova Scotia coast")
    parser.add_argument("--from-source", action="store_true",
                        help="download the government data and rebuild data/ first")
    args = parser.parse_args()
    RESULTS.mkdir(exist_ok=True)
    if args.from_source:
        rebuild()
    sections = load_sections()

    lengths = pd.DataFrame({"resolution_km": RULERS})
    for k, p in sections.items():
        lengths[k] = divider(p, RULERS).value.round(1)
    lengths.to_csv(RESULTS / "length_km.csv", index=False)

    rows = []
    for k in FITTED:
        for method, measure in (("divider", divider), ("box", box_count)):
            d = measure(sections[k], FIT_GRID)
            for lo, hi in FIT_RANGES:
                ci = (bootstrap_interval(sections[k], lo, hi)
                      if method == "divider" and hi <= 10 else (np.nan, np.nan))
                rows.append((k, method, lo, hi, *dimension(d, lo, hi, method), *ci))
    fits = pd.DataFrame(rows, columns=["section", "method", "from_km", "to_km", "dimension",
                                       "r_squared", "ci_low", "ci_high"])
    fits.round(4).to_csv(RESULTS / "dimension.csv", index=False)
    draw(sections, lengths, fits)
    print(lengths[lengths.resolution_km.isin([50, 10, 1, .1])].to_string(index=False))
    print(fits[fits.from_km.isin([1, .1])].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
