"""Coasts of Labrador, British Columbia and the territories, and Canada's sea islands.

Uses the sea polygons in Natural Resources Canada's CanVec series (1:50,000).

    python canada.py                measure the coasts and islands stored in data/
    python canada.py --from-source  download the government data and rebuild data/ first
                                    (about 6 GB of transfer and half an hour or more)

Outputs go to results/. See README.md for the method and findings.
"""
import argparse
import io
import json
import struct
import time
import urllib.request
import zipfile

import numpy as np
import pandas as pd
from pyproj import Geod, Transformer

from coastline import (DOWNLOADS, FIT_GRID, FIT_RANGES, RESULTS, ROOT, RULERS,
                       bootstrap_interval, box_count, dimension, divider)

COASTS = ROOT / "data" / "canada_coast_sections.geojson.zip"
ISLANDS = ROOT / "data" / "canada_sea_islands.csv.gz"
CANVEC = ("https://ftp.maps.canada.ca/pub/nrcan_rncan/vector/canvec/shp/Hydro/"
          "canvec_50K_{}_Hydro_shp.zip")
PROVINCES = ["PE", "NS", "NB", "YT", "MB", "ON", "NL", "BC", "NT", "NU", "QC"]
SIMPLIFY_KM = .015      # stored coasts are simplified by 15 m, about the accuracy of the source

# Each mainland coast: one or more (start, end) legs, and a town on the coast that shows
# which way round to go. British Columbia is in two legs because Point Roberts is in the US.
SECTIONS = {
    "Labrador": ([((-57.107, 51.416), (-64.62, 60.33))], (-61.69, 56.54)),
    "British Columbia": ([((-122.757, 49.002), (-123.033, 49.002)),
                          ((-123.09, 49.002), (-130.016, 55.91))], (-126.80, 52.37)),
    "Yukon": ([((-141.0, 69.647), (-136.446, 68.8916))], (-139.1, 69.55)),
    "Northwest Territories": ([((-136.446, 68.8916), (-120.7034, 69.5633))], (-133.03, 69.45)),
    "Nunavut mainland": ([((-120.7034, 69.5633), (-94.8248, 60.0004))], (-92.08, 62.81)),
}
STYLE = {"Labrador": ("#1f5fa8", "o"), "British Columbia": ("#a8480a", "^"),
         "Nunavut mainland": ("#7a3e9d", "D"), "Northwest Territories": ("#0b7a75", "s"),
         "Yukon": ("#5b5b5b", "v")}
OCEANS = {"Arctic": "#7a3e9d", "Atlantic": "#1f5fa8", "Pacific": "#a8480a"}
GEOD = Geod(ellps="WGS84")


# --------------------------------------------------------------- download

class RemoteFile(io.RawIOBase):
    """Read-only file over HTTP range requests, so one layer can be read from a large zip."""

    def __init__(self, url):
        self.url, self.pos, self.buf, self.start = url, 0, b"", 0
        head = urllib.request.Request(url, method="HEAD")
        self.size = int(urllib.request.urlopen(head, timeout=60).headers["Content-Length"])

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = offset + (0, self.pos, self.size)[whence]
        return self.pos

    def read(self, n=-1):
        n = min(n if n >= 0 else self.size, self.size - self.pos)
        out = bytearray()
        while n > 0:
            k = self.pos - self.start
            if not 0 <= k < len(self.buf):
                self.buf, self.start, k = self._fetch(self.pos), self.pos, 0
            piece = self.buf[k:k + n]
            out += piece
            self.pos += len(piece)
            n -= len(piece)
        return bytes(out)

    def _fetch(self, pos):
        end = min(pos + (1 << 24), self.size) - 1
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={pos}-{end}"})
        for attempt in range(8):
            try:
                with urllib.request.urlopen(req, timeout=90) as r:
                    data = r.read()
                if len(data) == end - pos + 1:
                    return data
            except OSError:
                if attempt == 7:
                    raise
            time.sleep(2 * (attempt + 1))
        raise OSError(f"could not read {self.url}")


def read_labels(f, name):
    """One text column of an open .dbf file."""
    n, header, width = struct.unpack("<IHH", f.read(32)[4:12])
    fields, offset = f.read(header - 32), 1
    for i in range(0, len(fields) - 1, 32):
        size = fields[i + 16]
        if fields[i:i + 11].split(b"\0")[0].decode() == name:
            break
        offset += size
    labels = []
    while len(labels) < n:
        m = min(20000, n - len(labels))
        rows = f.read(m * width)
        labels += [rows[j * width + offset:j * width + offset + size].decode("utf8", "replace").strip()
                   for j in range(m)]
    return np.array(labels)


def download_sea(province):
    """Sea polygons of one province or territory, as rings of longitude and latitude."""
    DOWNLOADS.mkdir(exist_ok=True)
    cache = DOWNLOADS / f"canvec_sea_{province}.npz"
    if not cache.exists():
        # New Brunswick's file leaves much of its sea "Not Identified"; see new_brunswick_sea
        wanted = ["Ocean", "Not Identified"] if province == "NB" else ["Ocean"]
        xy, ring_sizes, ring_counts, label = [], [], [], []
        with zipfile.ZipFile(RemoteFile(CANVEC.format(province))) as z:
            for name in z.namelist():
                if "/waterbody" not in name or not name.endswith(".dbf"):
                    continue
                with z.open(name) as f:
                    labels = read_labels(f, "definit_en")
                if not np.isin(labels, wanted).any():
                    continue
                with z.open(name[:-4] + ".shp") as f:
                    f.read(100)
                    for this in labels:
                        body = f.read(struct.unpack(">2I", f.read(8))[1] * 2)
                        if this not in wanted or struct.unpack("<I", body[:4])[0] == 0:
                            continue
                        rings, points = struct.unpack("<2I", body[36:44])
                        first = np.frombuffer(body, "<i4", rings, 44)
                        xy.append(np.frombuffer(body, "<f8", 2 * points, 44 + 4 * rings).reshape(-1, 2))
                        ring_sizes.append(np.diff(np.r_[first, points]))
                        ring_counts.append(rings)
                        label.append(this)
        np.savez_compressed(cache, xy=np.vstack(xy), ring_sizes=np.concatenate(ring_sizes),
                            ring_counts=ring_counts, label=label)
        print("downloaded sea polygons for", province, len(label))
    return cache


def load_sea(cache):
    """Polygons and labels from a file written by download_sea."""
    import shapely
    d = np.load(cache)
    rings = np.split(d["xy"], np.cumsum(d["ring_sizes"])[:-1])
    polygons, i = [], 0
    for count in d["ring_counts"]:
        own = [r for r in rings[i:i + count] if len(r) >= 4]
        i += count
        # shapefile outer rings run clockwise, holes anticlockwise
        area = [np.sum((r[:-1, 0] - r[0, 0]) * (r[1:, 1] - r[0, 1])
                       - (r[1:, 0] - r[0, 0]) * (r[:-1, 1] - r[0, 1])) for r in own]
        outer = [r for r, a in zip(own, area) if a < 0]
        holes = [r for r, a in zip(own, area) if a > 0]
        if len(outer) == 1:
            polygons.append(shapely.Polygon(outer[0], holes))
        else:
            g = shapely.union_all([shapely.make_valid(shapely.Polygon(r)) for r in outer])
            if holes:
                g = g.difference(shapely.union_all(
                    [shapely.make_valid(shapely.Polygon(r)) for r in holes]))
            polygons.append(g)
    return np.array(polygons, dtype=object), d["label"]


def new_brunswick_sea(polygons, labels):
    """Add the unlabelled New Brunswick polygons that are really sea.

    Keeps those on the Fundy and Gulf shores that connect, polygon to polygon, to labelled sea
    or to a whole map sheet of water. This leaves out the Saint John River and inland lakes.
    """
    import shapely
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    lon, lat = shapely.get_coordinates(shapely.point_on_surface(polygons)).T
    shore = (lat < 45.25) | ((lon > -65.5) & ((lat < 45.9) | (lat > 46.1)))
    g = polygons[(labels == "Ocean") | shore]
    known = labels[(labels == "Ocean") | shore] == "Ocean"
    pairs = shapely.STRtree(g).query(g, predicate="intersects")
    group = connected_components(coo_matrix((np.ones(pairs.shape[1]), pairs), (len(g), len(g))))[1]
    known |= shapely.area(g) > .02          # square degrees, most of a map sheet
    return g[np.isin(group, group[known])]


# ------------------------------------------------------------------ rebuild

def merge_sea():
    """Join all sea polygons. Returns the outlines of the sea, and every hole in it."""
    import shapely
    sea = []
    for province in PROVINCES:
        polygons, labels = load_sea(download_sea(province))
        sea.append(new_brunswick_sea(polygons, labels) if province == "NB" else polygons)
    sea = shapely.get_parts(np.concatenate(sea))
    outline = shapely.polygons(shapely.get_exterior_ring(sea))
    parent = np.repeat(np.arange(len(sea)), shapely.get_num_interior_rings(sea))
    holes = shapely.polygons([r for p in sea for r in p.interiors])

    # Most islands sit inside a single sea polygon. Setting those holes aside makes the merge
    # far faster. Holes that have other sea polygons inside them have to stay in.
    busy = np.zeros(len(holes), bool)
    busy[shapely.STRtree(holes).query(shapely.point_on_surface(sea), predicate="within")[1]] = True
    for i in np.unique(parent[busy]):
        rings = [shapely.get_exterior_ring(h) for h in holes[busy & (parent == i)]]
        outline[i] = shapely.polygons(shapely.get_exterior_ring(sea[i]), rings)
    print(f"merging {len(sea):,} sea polygons (several minutes)")
    merged = shapely.get_parts(shapely.union_all(outline, grid_size=1e-7))
    joined = shapely.polygons([r for p in merged for r in p.interiors])
    found = np.concatenate([holes[~busy], joined])

    # Map sheets on provincial borders are in both files, so drop repeats
    key = np.column_stack([np.round(shapely.get_coordinates(shapely.centroid(found)), 5),
                           np.round(shapely.area(found) * 1e10, 1)])
    found = found[np.sort(np.unique(key, axis=0, return_index=True)[1])]
    # and anything that another sheet maps as sea
    wet = shapely.STRtree(sea).query(shapely.point_on_surface(found), predicate="within")[0]
    return [shapely.get_coordinates(p.exterior) for p in merged], np.delete(found, np.unique(wet))


def island_table(islands):
    import shapely
    equal_area = Transformer.from_crs("EPSG:4326", "+proj=cea +ellps=WGS84", always_xy=True)
    centre = shapely.get_coordinates(shapely.centroid(islands))
    rows = []
    for (lon, lat), g in zip(centre, islands):
        c = shapely.get_coordinates(g)
        x, y = equal_area.transform(c[:, 0], c[:, 1])
        x, y = x - x[0], y - y[0]
        d = np.abs(np.diff(c, axis=0))
        size = np.hypot(*d.T)
        on_grid = size[(d.min(1) < 2e-7) & (size > .003)].sum() / size.sum()
        rows.append((abs(x[:-1] @ y[1:] - x[1:] @ y[:-1]) / 2e6,
                     GEOD.line_length(c[:, 0], c[:, 1]) / 1e3, lon, lat, on_grid))
    t = pd.DataFrame(rows, columns=["area_km2", "perimeter_km", "lon", "lat", "on_grid"])
    # Blank map sheets in open water look like large islands with straight sides
    blank = (t.area_km2 > 100) & (t.on_grid > .4)
    print("dropped blank map sheets:", t[blank].round(1).values.tolist())
    t = t[~blank].sort_values("area_km2", ascending=False)
    t["ocean"] = np.select(
        [(t.lon < -120) & (t.lat < 60), (t.lat > 60.6) | ((t.lat > 51) & (t.lon < -64.6))],
        ["Pacific", "Arctic"], "Atlantic")
    return t.drop(columns="on_grid")


def cut_coast(outlines, legs, via):
    distance = lambda c, q: np.hypot((c[:, 0] - q[0]) * np.cos(np.radians(q[1])), c[:, 1] - q[1])
    parts = []
    for a, b in legs:
        ring = min(outlines, key=lambda c: distance(c, a).min() + distance(c, b).min())[:-1]
        i, j = distance(ring, a).argmin(), distance(ring, b).argmin()
        arc = lambda i, j: ring[i:j + 1] if i <= j else np.vstack([ring[i:], ring[:j + 1]])
        parts.append(min((arc(i, j), arc(j, i)[::-1]), key=lambda q: distance(q, via).min()))
    return np.vstack(parts)


def projection(lonlat):
    """Conformal conic projection in km, fitted to one stretch of coast."""
    (w, s), (e, n) = lonlat.min(0), lonlat.max(0)
    return Transformer.from_crs(
        "EPSG:4326", f"+proj=lcc +lat_1={s + (n - s) / 6} +lat_2={n - (n - s) / 6} "
        f"+lat_0={(s + n) / 2} +lon_0={(w + e) / 2} +ellps=WGS84 +units=km", always_xy=True)


def rebuild():
    import shapely
    outlines, islands = merge_sea()
    table = island_table(islands)
    for column in ("area_km2", "perimeter_km"):
        table[column] = [float(f"{v:.4g}") for v in table[column]]
    table.round({"lon": 2, "lat": 2}).to_csv(
        ISLANDS, index=False, compression={"method": "gzip", "compresslevel": 9, "mtime": 0})
    features = []
    for name, (legs, via) in SECTIONS.items():
        c = cut_coast(outlines, legs, via)
        t = projection(c)
        line = shapely.LineString(np.column_stack(t.transform(c[:, 0], c[:, 1])))
        p = shapely.get_coordinates(line.simplify(SIMPLIFY_KM, preserve_topology=False))
        back = np.column_stack(t.transform(p[:, 0], p[:, 1], direction="INVERSE")).round(5)
        features.append({
            "type": "Feature",
            "properties": {"section": name, "source": "CanVec 1:50,000, simplified by 15 m"},
            "geometry": {"type": "LineString", "coordinates": back.tolist()}})
        print(f"  {name}: {line.length:,.0f} km at full detail")
    with zipfile.ZipFile(COASTS, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        z.writestr("canada_coast_sections.geojson", json.dumps(
            {"type": "FeatureCollection", "features": features}, separators=(",", ":")))


# --------------------------------------------------------------- measuring

def load_coasts():
    with zipfile.ZipFile(COASTS) as z:
        features = json.loads(z.read("canada_coast_sections.geojson"))["features"]
    return {f["properties"]["section"]: np.array(f["geometry"]["coordinates"]) for f in features}


def measure_coasts(coasts):
    lengths, rows = pd.DataFrame({"resolution_km": RULERS[RULERS >= .1]}), []
    for name, c in coasts.items():
        p = np.column_stack(projection(c).transform(c[:, 0], c[:, 1]))
        lengths[name] = divider(p, lengths.resolution_km).value.round(1)
        for method, measure in (("divider", divider), ("box", box_count)):
            d = measure(p, FIT_GRID[FIT_GRID > .09])
            for lo, hi in FIT_RANGES:
                ci = (bootstrap_interval(p, lo, hi)
                      if method == "divider" and hi <= 10 else (np.nan, np.nan))
                rows.append((name, method, lo, hi, *dimension(d, lo, hi, method), *ci))
    fits = pd.DataFrame(rows, columns=["section", "method", "from_km", "to_km", "dimension",
                                       "r_squared", "ci_low", "ci_high"])
    lengths.to_csv(RESULTS / "canada_length_km.csv", index=False)
    fits.round(4).to_csv(RESULTS / "canada_dimension.csv", index=False)
    return lengths, fits


def count_islands(islands):
    """Number, area and shoreline of islands in tenfold area classes."""
    edges = [0, .0001, .001, .01, .1, 1, 10, 100, 1e3, 1e4, 1e5, 1e6]
    group = pd.cut(islands.area_km2, edges, right=False, labels=edges[:-1])
    t = islands.groupby([group, "ocean"], observed=False).size().unstack()
    t.insert(0, "islands", t.sum(axis=1))
    sums = islands.groupby(group, observed=False)[["area_km2", "perimeter_km"]].sum()
    t["total_area_km2"], t["shoreline_km"] = sums.area_km2.round(3), sums.perimeter_km.round(1)
    t.insert(0, "area_to_km2", edges[1:])
    t.index.name = "area_from_km2"
    t.to_csv(RESULTS / "canada_islands_by_area.csv")
    return t.reset_index()


def size_exponent(areas, lo, hi):
    """k in N(larger than A) ~ A^-k, fitted between lo and hi km²."""
    grid = np.geomspace(lo, hi, 30)
    n = len(areas) - np.searchsorted(np.sort(areas), grid)
    return -np.polyfit(np.log(grid), np.log(n), 1)[0]


# ------------------------------------------------------------------ figures

def pyplot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlelocation": "left", "legend.frameon": False})
    return plt


def plain_ticks(axis, ticks):
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,g}" if v < 1e6 else "1,000,000"))


def draw_coasts(coasts, islands, lengths, fits):
    plt = pyplot()
    from matplotlib.lines import Line2D
    canada = Transformer.from_crs("EPSG:4326", "EPSG:3979", always_xy=True)
    fig = plt.figure(figsize=(9, 9.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1], width_ratios=[1.25, 1],
                          hspace=.2, wspace=.62)
    a = fig.add_subplot(gs[0, :])
    x, y = canada.transform(islands.lon.values, islands.lat.values)
    a.plot(x / 1e3, y / 1e3, ",", color="#c4c4c4", zorder=0, rasterized=True)
    for k, (c, _) in STYLE.items():
        x, y = canada.transform(*coasts[k][::4].T)
        a.plot(np.array(x) / 1e3, np.array(y) / 1e3, color=c, lw=.9)
    a.set_aspect(1)
    a.axis("off")
    a.set_title("a  Mainland coasts measured (grey: sea islands, one dot each)")
    a.legend([Line2D([], [], color=c, marker=m, ms=5) for c, m in STYLE.values()], list(STYLE),
             loc="upper right", bbox_to_anchor=(1.1, 1))
    b = fig.add_subplot(gs[1, 0])
    for k, (c, m) in STYLE.items():
        b.plot(lengths.resolution_km, lengths[k], m + "-", color=c, ms=3.5, lw=.8)
    b.set(xscale="log", yscale="log", xlim=(.085, 58), ylim=(150, 30000),
          xlabel="Ruler size (km)", ylabel="Coast length (km)", title="b  Length against ruler size")
    plain_ticks(b.xaxis, [.1, .2, .5, 1, 2, 5, 10, 20, 50])
    plain_ticks(b.yaxis, [200, 500, 1000, 2000, 5000, 10000, 20000])
    e = fig.add_subplot(gs[1, 1])
    order = ["Yukon", "Northwest Territories", "Nunavut mainland", "British Columbia", "Labrador"]
    get = fits.set_index(["section", "method", "from_km", "to_km"]).dimension
    for i, k in enumerate(order):
        c = STYLE[k][0]
        for (lo, hi), dy in (((1, 50), .17), ((.1, 1), -.17)):
            v, w = get[k, "divider", lo, hi], get[k, "box", lo, hi]
            e.plot([v, w], [i + dy] * 2, color=c, lw=1.2)
            e.plot(v, i + dy, "o", color=c, ms=5.5)
            e.plot(w, i + dy, "o", mfc="white", mec=c, ms=5.5)
            if i == 4:
                e.text(max(v, w) + .02, i + dy, f"{lo:g}–{hi} km", va="center", fontsize=9)
    e.set_yticks(range(5), order)
    for label in e.get_yticklabels():
        label.set_color(STYLE[label.get_text()][0])
    e.set(xlim=(1.0, 1.55), ylim=(-.6, 4.9), xlabel="Fractal dimension",
          title="c  Dimension by scale range")
    e.legend([Line2D([], [], marker="o", ls="", color="#444"),
              Line2D([], [], marker="o", ls="", mfc="white", mec="#444")],
             ["divider", "box"], loc="lower right")
    fig.savefig(RESULTS / "canada_coast_fractal.png", dpi=140, bbox_inches="tight")
    plt.close(fig)


def draw_islands(islands, counts):
    plt = pyplot()
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.4), gridspec_kw={"wspace": .3})
    names = ["under 100 m²", "100–1,000 m²", "0.001–0.01", "0.01–0.1", "0.1–1", "1–10", "10–100",
             "100–1,000", "1,000–10,000", "10,000–100,000", "over 100,000"]
    y = np.arange(len(counts))[::-1]
    a.barh(y, counts.islands, color="#3b6ea5")
    for yi, n in zip(y, counts.islands):
        a.text(n * 1.15, yi, f"{n:,}", va="center", fontsize=9)
    a.set_yticks(y, names)
    a.set(xscale="log", xlim=(1, 600000), xlabel="Number of islands",
          ylabel="Area (km² unless marked)", title="a  Islands by area")
    plain_ticks(a.xaxis, [1, 100, 10000])
    for name, c, style in [("All", "black", "-")] + [
            (k, c, s) for (k, c), s in zip(OCEANS.items(), ("--", "-.", ":"))]:
        s = np.sort(islands.area_km2[(islands.ocean == name) | (name == "All")])[::-1]
        b.plot(s, np.arange(1, len(s) + 1), style, color=c, lw=1.5, label=name)
    b.set(xscale="log", yscale="log", xlim=(1e-5, 1e6), ylim=(.8, 300000), xlabel="Area A (km²)",
          ylabel="Islands of area A or larger", title="b  Cumulative count")
    plain_ticks(b.yaxis, [1, 10, 100, 1000, 10000, 100000])
    b.legend(loc="lower left")
    fig.savefig(RESULTS / "canada_islands_by_area.png", dpi=140, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Coasts beyond Nova Scotia, and Canada's sea islands")
    parser.add_argument("--from-source", action="store_true",
                        help="download the government data and rebuild data/ first")
    if parser.parse_args().from_source:
        rebuild()
    RESULTS.mkdir(exist_ok=True)
    coasts, islands = load_coasts(), pd.read_csv(ISLANDS)
    lengths, fits = measure_coasts(coasts)
    counts = count_islands(islands)
    draw_coasts(coasts, islands, lengths, fits)
    draw_islands(islands, counts)
    print(lengths.to_string(index=False))
    print(fits[fits.from_km.isin([1, .1])].round(3).to_string(index=False))
    print(counts.to_string(index=False))
    print(f"{len(islands):,} islands, {islands.area_km2.sum():,.0f} km², "
          f"{islands.perimeter_km.sum():,.0f} km of shoreline")
    for lo, hi in [(.01, 1000), (.01, 1), (1, 1000)]:
        print(f"size exponent {lo:g}-{hi:g} km²: "
              + ", ".join(f"{k} {size_exponent(islands.area_km2[(islands.ocean == k) | (k == 'All')], lo, hi):.2f}"
                          for k in ["All", *OCEANS]))


if __name__ == "__main__":
    main()
