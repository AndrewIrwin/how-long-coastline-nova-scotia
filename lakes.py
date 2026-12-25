"""Canada's lakes, counted by area.

Uses the water polygons in Natural Resources Canada's CanVec series (1:50,000).

    python lakes.py                redraw the figure from the table in results/
    python lakes.py --from-source  download the government data and count the lakes
                                   (about 7 GB of transfer and an hour or so)

Outputs go to results/. See README.md for the method and findings.
"""
import argparse
import os
import struct
import zipfile

import numpy as np
import pandas as pd
from numba import njit

from canada import CANVEC, ISLANDS, RemoteFile, plain_ticks, pyplot, size_exponent
from coastline import DOWNLOADS, RESULTS

PROVINCES = ["PE", "NS", "NB", "YT", "AB", "SK", "MB", "NL", "BC", "NT", "ON", "QC", "NU"]
KEEP = ("Lake", "Reservoir", "Not Identified")
EDGES = [0, .0001, .001, .01, .1, 1, 10, 100, 1e3, 1e4, 1e5]        # km²

# Large lakes that have no name in the data, by position (longitude, latitude)
UNNAMED = {"Lake Erie": (-81.18, 42.33), "Lake Ontario": (-78.11, 43.73),
           "Réservoir Manicouagan": (-68.62, 51.40), "Lake Claire": (-112.01, 58.59),
           "Réservoir Gouin": (-74.82, 48.54), "Lesser Slave Lake": (-115.39, 55.43),
           "Lac Seul": (-92.48, 50.40), "Lac Saint-Jean": (-72.04, 48.59)}


@njit(cache=True)
def _authalic(lat):
    e2 = 0.0066943799901413165
    e, s = np.sqrt(e2), np.sin(np.radians(lat))
    return (1 - e2) * (s / (1 - e2 * s * s) - np.log((1 - e * s) / (1 + e * s)) / (2 * e))


@njit(cache=True)
def _measure(buf, starts, keep, shape_out, seg_poly, seg_line, seg_lo, seg_hi, alberta):
    """Area, shoreline and centre of each polygon, and its edges along map-sheet lines.

    Alberta's sheets stop at the surveyed border, up to 500 m from the meridians and parallel
    (110° W, 120° W and 60° N) that its neighbours use, so those lines get a wider margin.
    """
    border, flat = (.0075, 1e-5) if alberta else (3e-7, 2e-7)
    a, e2, n_seg = 6378.137, 0.0066943799901413165, 0
    for k in range(len(starts)):
        if not keep[k]:
            continue
        o = starts[k]
        n_ring = np.frombuffer(buf[o + 36:o + 40], np.int32)[0]
        n_pt = np.frombuffer(buf[o + 40:o + 44], np.int32)[0]
        first = np.frombuffer(buf[o + 44:o + 44 + 4 * n_ring], np.int32)
        b = o + 44 + 4 * n_ring
        xy = np.frombuffer(buf[b:b + 16 * n_pt], np.float64)
        x0, y0 = xy[0], _authalic(xy[1])
        area = shore = cx = cy = 0.0
        for r in range(n_ring):
            stop = first[r + 1] if r + 1 < n_ring else n_pt
            lon, lat = xy[2 * first[r]], xy[2 * first[r] + 1]
            q = _authalic(lat)
            for i in range(first[r] + 1, stop):
                lon2, lat2 = xy[2 * i], xy[2 * i + 1]
                q2 = _authalic(lat2)
                w = (lon2 - x0) * (q - y0) - (lon - x0) * (q2 - y0)      # clockwise is positive
                area += w
                cx += w * (lon + lon2 - 2 * x0)
                cy += w * (lat + lat2 - 2 * xy[1])
                phi = np.radians((lat + lat2) / 2)
                d = 1 - e2 * np.sin(phi) ** 2
                dx = a / np.sqrt(d) * np.cos(phi) * np.radians(lon2 - lon)
                dy = a * (1 - e2) / d ** 1.5 * np.radians(lat2 - lat)
                shore += np.hypot(dx, dy)
                # edges on a quarter degree of latitude or half degree of longitude
                line = 0
                if abs(lat2 - lat) < flat and lon2 != lon:
                    m = np.round(lat * 4)
                    if abs(lat - m / 4) < (border if m == 240 else 3e-7):
                        line, u, v = int(m) * 2, lon, lon2
                elif abs(lon2 - lon) < flat and lat2 != lat:
                    m = np.round(lon * 2)
                    if abs(lon - m / 2) < (border if m == -220 or m == -240 else 3e-7):
                        line, u, v = int(m) * 2 + 1, lat, lat2
                if line != 0 and n_seg < len(seg_poly):
                    seg_poly[n_seg] = k
                    seg_line[n_seg] = line * 2 + (1 if v > u else 0)
                    seg_lo[n_seg], seg_hi[n_seg] = min(u, v), max(u, v)
                    n_seg += 1
                lon, lat, q = lon2, lat2, q2
        shape_out[k, 0] = np.radians(area) * a * a / 4
        shape_out[k, 1] = shore
        shape_out[k, 2] = x0 + cx / (3 * area) if area != 0 else x0
        shape_out[k, 3] = xy[1] + cy / (3 * area) if area != 0 else xy[1]
    return n_seg


def read_table(f, names):
    """Some text columns of an open .dbf file, as arrays of fixed-width bytes."""
    n, header, width = struct.unpack("<IHH", f.read(32)[4:12])
    fields, offset, where = f.read(header - 32), 1, {}
    for i in range(0, len(fields) - 31, 32):
        name, size = fields[i:i + 11].split(b"\0")[0].decode(), fields[i + 16]
        where[name] = slice(offset, offset + size)
        offset += size
    out = {k: [] for k in names}
    left = n
    while left:
        m = min(left, 20000)
        rows = np.frombuffer(f.read(m * width), np.uint8).reshape(m, width)
        for k in names:
            col = rows[:, where[k]]
            out[k].append(np.ascontiguousarray(col).view(f"S{col.shape[1]}").ravel().copy())
        left -= m
    return {k: np.char.strip(np.concatenate(v)) if v else np.array([], "S1") for k, v in out.items()}


def scan(province):
    """Measure every lake polygon in one province or territory, without storing outlines."""
    cache = DOWNLOADS / f"canvec_lakes_{province}.npz"
    if cache.exists():
        return cache
    polys, segs, offset = [], [], 0
    with zipfile.ZipFile(RemoteFile(CANVEC.format(province))) as z:
        for name in z.namelist():
            if "/waterbody" not in name or not name.endswith(".dbf"):
                continue
            with z.open(name) as f:
                t = read_table(f, ["feature_id", "definit_en", "perm_en", "namelk1id", "namelk1en"])
            n = len(t["definit_en"])
            keep = np.isin(t["definit_en"], [k.encode() for k in KEEP])
            shape = np.zeros((n, 4))
            with z.open(name[:-4] + ".shp") as f:
                f.read(100)
                rest, k = b"", 0
                while k < n:
                    block = f.read(1 << 27)
                    data, o, starts = rest + block, 0, []
                    while o + 8 <= len(data):
                        size = 2 * struct.unpack_from(">I", data, o + 4)[0]
                        if o + 8 + size > len(data):
                            break
                        starts.append(o + 8)
                        o += 8 + size
                    m = len(starts)
                    use = keep[k:k + m].copy()
                    size_guess = len(data) // 160 + 1000
                    sp, sl = np.empty(size_guess, np.int64), np.empty(size_guess, np.int64)
                    lo, hi = np.empty(size_guess), np.empty(size_guess)
                    buf = np.frombuffer(data, np.uint8)
                    used = _measure(buf, np.array(starts, np.int64), use, shape[k:k + m], sp, sl, lo, hi,
                                    province == "AB")
                    assert used < size_guess
                    pos = np.cumsum(keep) - 1
                    segs.append((pos[sp[:used] + k] + offset, sl[:used], lo[:used], hi[:used]))
                    rest, k = data[o:], k + m
                    if not block:
                        break
            polys.append({c: v[keep] for c, v in t.items()} | {"shape": shape[keep]})
            offset += keep.sum()
    join = lambda c: np.concatenate([p[c] for p in polys])
    np.savez_compressed(cache.with_suffix(".tmp.npz"), **{c: join(c) for c in polys[0]},
                        seg_poly=np.concatenate([s[0] for s in segs]),
                        seg_line=np.concatenate([s[1] for s in segs]),
                        seg_lo=np.concatenate([s[2] for s in segs]),
                        seg_hi=np.concatenate([s[3] for s in segs]))
    os.replace(cache.with_suffix(".tmp.npz"), cache)
    print("measured", province, offset, flush=True)
    return cache


@njit(cache=True)
def _find(parent, i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


@njit(cache=True)
def _join(parent, seam, poly, line, lo, hi, order, only):
    """Link polygons that share a stretch of a map-sheet line, from opposite sides."""
    active = np.empty(len(order), np.int64)
    n_active = 0
    last = -(1 << 60)
    for a in order:
        if only[poly[a]] == 0:
            continue
        if line[a] >> 1 != last:
            last, n_active = line[a] >> 1, 0
        m = 0
        for j in range(n_active):
            b = active[j]
            if hi[b] <= lo[a] + 1e-7:
                continue
            active[m] = b
            m += 1
            shared = min(hi[a], hi[b]) - lo[a]
            if line[b] != line[a] and shared > 1e-6:
                p, q = _find(parent, poly[a]), _find(parent, poly[b])
                parent[max(p, q)] = min(p, q)
                if (line[a] >> 1) & 1:              # a meridian
                    km = 111.2 * shared
                else:
                    km = 111.32 * shared * np.cos(np.radians((line[a] >> 2) / 4.0))
                seam[poly[a]] += km
                seam[poly[b]] += km
        active[m] = a
        n_active = m + 1


def join_sheets(d, use):
    """Group number of each polygon, and the length of its edges that are only sheet lines."""
    parent, seam = np.arange(len(use)), np.zeros(len(use))
    order = np.lexsort((d["seg_lo"], d["seg_line"] >> 1))
    _join(parent, seam, d["seg_poly"], d["seg_line"], d["seg_lo"], d["seg_hi"], order,
          use.astype(np.int8))
    while (parent != parent[parent]).any():
        parent = parent[parent]
    return parent, seam


def count_lakes():
    """Join the pieces of each lake and return one row per lake."""
    DOWNLOADS.mkdir(exist_ok=True)
    parts, offset = [], 0
    for province in PROVINCES:
        d = dict(np.load(scan(province)))
        d["seg_poly"] = d["seg_poly"] + offset
        offset += len(d["shape"])
        parts.append(d)
    names = ["feature_id", "definit_en", "perm_en", "namelk1id", "namelk1en", "shape",
             "seg_poly", "seg_line", "seg_lo", "seg_hi"]
    d = {k: np.concatenate([p[k] for p in parts]) for k in names}
    del parts
    n, (area, shore, lon, lat) = offset, d["shape"].T

    # Map sheets on provincial borders are in both files, so use each polygon once
    use = np.zeros(n, bool)
    use[np.unique(d["feature_id"], return_index=True)[1]] = True
    print(f"{n:,} polygons, {use.sum():,} without repeats")

    # "Not Identified" water is mostly lakes, but in Alberta and New Brunswick also rivers and sea.
    # Rivers are long and narrow. Sea shows up as very large bodies in the Maritimes.
    unknown = use & (d["definit_en"] == b"Not Identified")
    group, seam = join_sheets(d, unknown)
    total = np.bincount(group[unknown], area[unknown], n)
    around = np.bincount(group[unknown], np.maximum(shore - seam, 1e-9)[unknown], n)
    with np.errstate(divide="ignore", invalid="ignore"):
        river = (4 * np.pi * total / around ** 2 < .01) & (2 * total / around < .5)
        west = np.full(n, 1e9)
        np.minimum.at(west, group[unknown], lon[unknown])
        sea = (total > 300) & (west > -70) & (west < 1e9)
    drop = unknown & (river | sea)[group]
    print(f"left out as river {total[river & (total > 0)].sum():,.0f} km², "
          f"as sea {total[sea].sum():,.0f} km²")
    use &= ~drop

    # Join across map sheets, then by the unique ID of each named lake
    group, seam = join_sheets(d, use)
    names = d["namelk1en"]
    single = use & (d["namelk1id"] != b"")
    single[single] = ~np.array([x.lower().endswith((b"lakes", b"ponds")) or x.lower().startswith(b"lacs ")
                                for x in names[single]], bool)
    i = np.where(single)[0]
    _, first, inverse = np.unique(d["namelk1id"][i], return_index=True, return_inverse=True)
    for a, b in zip(group[i], group[i[first[inverse]]]):
        p, q = _find(group, a), _find(group, b)
        group[max(p, q)] = min(p, q)
    while (group != group[group]).any():
        group = group[group]

    g = group[use]
    size = np.bincount(g, area[use], n)
    ids = np.where(size > 0)[0]
    lakes = pd.DataFrame({
        "area_km2": size[ids],
        "shoreline_km": np.bincount(g, np.maximum(shore - seam, 0)[use], n)[ids],
        "lon": (np.bincount(g, (area * lon)[use], n)[ids] / size[ids]),
        "lat": (np.bincount(g, (area * lat)[use], n)[ids] / size[ids]),
        "intermittent": np.bincount(g, (area * (d["perm_en"] == b"Intermittent"))[use], n)[ids]
        > size[ids] / 2,
        "pieces": np.bincount(g, minlength=n)[ids]}, index=ids)
    big = lakes.nlargest(600, "area_km2").index
    member = use & np.isin(group, big)
    named = pd.DataFrame({"g": group[member], "a": area[member], "name": names[member]})
    named = named[named.name != b""].groupby(["g", "name"]).a.sum().reset_index()
    best = named.sort_values("a").groupby("g").name.last()
    lakes["name"] = pd.Series({k: v.decode("utf8", "replace")
                               for k, v in best.items()})
    return lakes.sort_values("area_km2", ascending=False)


def save_tables(lakes):
    group = pd.cut(lakes.area_km2, EDGES, right=False, labels=EDGES[:-1])
    t = lakes.groupby(group, observed=False).agg(
        lakes=("area_km2", "size"), intermittent=("intermittent", "sum"),
        total_area_km2=("area_km2", "sum"), shoreline_km=("shoreline_km", "sum")).round(1)
    t.insert(0, "area_to_km2", EDGES[1:])
    t.index.name = "area_from_km2"
    t.to_csv(RESULTS / "canada_lakes_by_area.csv")

    # The full list of lakes is too large for the repository, so keep the cumulative count
    grid = np.geomspace(1e-5, 1e5, 201)
    areas, lasting = np.sort(lakes.area_km2), np.sort(lakes.area_km2[~lakes.intermittent])
    pd.DataFrame({"area_km2": [float(f"{a:.6g}") for a in grid],
                  "lakes_this_large": len(areas) - np.searchsorted(areas, grid),
                  "without_intermittent": len(lasting) - np.searchsorted(lasting, grid)}
                 ).to_csv(RESULTS / "canada_lakes_cumulative.csv", index=False)

    top = lakes.head(100).copy()
    for name, (lon, lat) in UNNAMED.items():
        near = top[top.name.isna() & (np.hypot(top.lon - lon, top.lat - lat) < .3)]
        if len(near):
            top.loc[near.index[0], "name"] = name
    top[["name", "area_km2", "shoreline_km", "lon", "lat"]].round(
        {"area_km2": 1, "shoreline_km": 0, "lon": 2, "lat": 2}).to_csv(
        RESULTS / "canada_largest_lakes.csv", index=False)

    print(f"{len(lakes):,} lakes, {lakes.area_km2.sum():,.0f} km²; "
          f"{(lakes.area_km2 >= .01).sum():,} of 0.01 km² or more, "
          f"{(lakes.area_km2 > 3).sum():,} over 3 km², {(lakes.area_km2 > 100).sum():,} over 100 km²")
    for lo, hi in [(.01, 1000), (.01, 1), (1, 1000)]:
        print(f"size exponent {lo:g}-{hi:g} km²: {size_exponent(lakes.area_km2, lo, hi):.2f}")


def draw():
    plt = pyplot()
    counts = pd.read_csv(RESULTS / "canada_lakes_by_area.csv")
    curve = pd.read_csv(RESULTS / "canada_lakes_cumulative.csv")
    islands = np.sort(pd.read_csv(ISLANDS).area_km2)[::-1]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 4.4), gridspec_kw={"wspace": .32})
    names = ["under 100 m²", "100–1,000 m²", "0.001–0.01", "0.01–0.1", "0.1–1", "1–10", "10–100",
             "100–1,000", "1,000–10,000", "over 10,000"]
    y = np.arange(len(counts))[::-1]
    a.barh(y, counts.lakes, color="#3b6ea5")
    for yi, n in zip(y, counts.lakes):
        a.text(n * 1.15, yi, f"{n:,}", va="center", fontsize=9)
    a.set_yticks(y, names)
    a.set(xscale="log", xlim=(1, 2e9), xlabel="Number of lakes", ylabel="Area (km² unless marked)",
          title="a  Lakes by area")
    plain_ticks(a.xaxis, [1, 100, 10000, 1000000])
    b.plot(curve.area_km2, curve.lakes_this_large.where(curve.lakes_this_large > 0), color="#1f5fa8",
           lw=1.8, label="All lakes")
    b.plot(curve.area_km2, curve.without_intermittent.where(curve.without_intermittent > 0), "--",
           color="#a8480a", lw=1.3, label="Without intermittent lakes")
    b.plot(islands, np.arange(1, len(islands) + 1), ":", color="#444444", lw=1.6, label="Sea islands")
    b.set(xscale="log", yscale="log", xlim=(1e-5, 1e6), ylim=(.8, 3e7), xlabel="Area A (km²)",
          ylabel="Number of area A or larger", title="b  Cumulative count")
    plain_ticks(b.yaxis, [1, 100, 10000, 1000000])
    b.legend(loc="lower left")
    fig.savefig(RESULTS / "canada_lakes_by_area.png", dpi=140, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Canada's lakes, counted by area")
    parser.add_argument("--from-source", action="store_true",
                        help="download the government data and count the lakes first")
    if parser.parse_args().from_source:
        save_tables(count_lakes())
    draw()


if __name__ == "__main__":
    main()
