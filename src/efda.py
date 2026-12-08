"""Round 3 data: European Forest Disturbance Atlas v2.1.1 (Zenodo 13333034).
Fetches only the annual agent stack and the forest mask from each country zip (HTTP range requests, parallel),
crops them to the round 1 storm domains (EPSG 3035) and keeps only the years round 3 needs.
Run: python src/efda.py  ->  data/raw/efda/<storm>_<country>_{agent,mask}.tif
"""
import os
import sys
import io
import zlib
import time
import struct
import zipfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import requests
import geopandas as gpd
import rasterio
from rasterio.windows import from_bounds

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER, STORMS  # noqa: E402

URL = "https://zenodo.org/records/13333034/files/{c}.zip?download=1"
OUT = RAW / "efda"
TMP = OUT / "tmp"
COUNTRIES = {  # country file -> storms whose round 1 domain it touches
    "ireland": ["Darwin"], "slovakia": ["Tatra"], "czechia": ["Kyrill"], "austria": ["Vaia"],
    "italy": ["Vaia"], "france": ["Klaus", "Xynthia"], "germany": ["Kyrill", "Xavier", "Friederike"],
    "sweden": ["Gudrun"],
}
MEMBERS = {"agent": "disturbance_agent_1985_2023_{c}.tif", "mask": "forest_mask_{c}.tif"}
CHUNK = 16 * 2 ** 20
S = requests.Session()


def storm_year(storm):
    return int(str(STORMS[storm]["start"])[:4])


def year_range(storm):
    """Bands kept: Y-10 (at-risk lookback for the placebo baseline) to Y+1 (damage year can be Y+1)."""
    y = storm_year(storm)
    return y - 10, y + 1


class HttpFile(io.RawIOBase):
    def __init__(self, url):
        self.url = url
        self.size = int(S.head(url, allow_redirects=True, timeout=60).headers["content-length"])
        self.pos = 0

    def seekable(self):
        return True

    def readable(self):
        return True

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def tell(self):
        return self.pos

    def read(self, n=-1):
        if n < 0:
            n = self.size - self.pos
        if n == 0 or self.pos >= self.size:
            return b""
        end = min(self.pos + n, self.size) - 1
        r = get_range(self.url, self.pos, end)
        self.pos = end + 1
        return r

    def readinto(self, b):
        d = self.read(len(b))
        b[:len(d)] = d
        return len(d)


def get_range(url, a, b, tries=8):
    for k in range(tries):
        try:
            r = S.get(url, headers={"Range": f"bytes={a}-{b}"}, timeout=300, allow_redirects=True)
            if r.status_code == 206 and len(r.content) == b - a + 1:
                return r.content
            if r.status_code == 429:
                time.sleep(30 * (k + 1))
                continue
        except requests.RequestException:
            pass
        time.sleep(5 * (k + 1))
    raise RuntimeError(f"range {a}-{b} failed")


def fetch_member(c, member, dest):
    url = URL.format(c=c)
    hf = HttpFile(url)
    z = zipfile.ZipFile(hf)
    info = z.getinfo(member)
    hdr = get_range(url, info.header_offset, info.header_offset + 29)
    nlen, xlen = struct.unpack("<HH", hdr[26:30])
    start = info.header_offset + 30 + nlen + xlen
    n = info.compress_size
    parts = [(start + i, min(start + i + CHUNK, start + n) - 1) for i in range(0, n, CHUNK)]
    t = time.time()
    raw = TMP / (dest.name + ".deflate")
    with open(raw, "wb") as f:
        f.truncate(n)
    def job(p):
        d = get_range(url, *p)
        with open(raw, "r+b") as f:
            f.seek(p[0] - start)
            f.write(d)
    with ThreadPoolExecutor(8) as ex:
        list(ex.map(job, parts))
    print(f"  {member}: {n / 1e6:.0f} MB in {time.time() - t:.0f} s", flush=True)
    dec = zlib.decompressobj(-15) if info.compress_type == 8 else None
    with open(raw, "rb") as fi, open(dest, "wb") as fo:
        while True:
            buf = fi.read(CHUNK)
            if not buf:
                break
            fo.write(dec.decompress(buf) if dec else buf)
        if dec:
            fo.write(dec.flush())
    raw.unlink()
    assert dest.stat().st_size == info.file_size, "size mismatch after inflate"


def crop(src_path, storm, c, kind):
    dom = gpd.read_file(DER / f"domain_{storm}.gpkg").geometry.iloc[0]
    x0, y0, x1, y1 = gpd.GeoSeries([dom], crs=4326).to_crs(3035).total_bounds
    out = OUT / f"{storm}_{c}_{kind}.tif"
    with rasterio.open(src_path) as r:
        b = r.bounds
        x0, y0, x1, y1 = max(x0 - 1000, b.left), max(y0 - 1000, b.bottom), min(x1 + 1000, b.right), min(y1 + 1000, b.top)
        if x0 >= x1 or y0 >= y1:
            return
        w = from_bounds(x0, y0, x1, y1, r.transform).round_offsets().round_lengths()
        if kind == "agent":
            ya, yb = year_range(storm)
            bands = list(range(ya - 1985 + 1, yb - 1985 + 2))
        else:
            bands = [1]
        a = r.read(bands, window=w)
        prof = r.profile.copy()
        prof.update(width=a.shape[2], height=a.shape[1], count=len(bands), transform=r.window_transform(w),
                    compress="deflate", tiled=True, blockxsize=512, blockysize=512, interleave="band")
        with rasterio.open(out, "w", **prof) as o:
            o.write(a)
            if kind == "agent":
                o.descriptions = tuple(str(y) for y in range(ya, yb + 1))
    print(f"  {out.name}: {a.shape}", flush=True)


def main(countries=None):
    OUT.mkdir(parents=True, exist_ok=True)
    TMP.mkdir(parents=True, exist_ok=True)
    for c in countries or COUNTRIES:
        storms = COUNTRIES[c]
        if all((OUT / f"{s}_{c}_{k}.tif").exists() for s in storms for k in MEMBERS):
            continue
        print(c, flush=True)
        for kind, m in MEMBERS.items():
            dest = TMP / m.format(c=c)
            local = OUT / "zips" / f"{c}.zip"
            if local.exists():
                with zipfile.ZipFile(local) as z, z.open(m.format(c=c)) as fi, open(dest, "wb") as fo:
                    while True:
                        buf = fi.read(CHUNK)
                        if not buf:
                            break
                        fo.write(buf)
            else:
                fetch_member(c, m.format(c=c), dest)
            for s in storms:
                crop(dest, s, c, kind)
            dest.unlink()
    os._exit(0)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
