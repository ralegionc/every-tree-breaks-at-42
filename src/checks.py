"""K5: infer and check the GLCLU tree-height legend in the Landes (pre-Klaus epoch 2005).
Run: python src/checks.py  ->  data/derived/k5.json
"""
import os
import sys
import json
import numpy as np
import rasterio
from rasterio.windows import from_bounds

sys.path.insert(0, os.path.dirname(__file__))
from config import RAW, DER  # noqa: E402
from cells import decode_height  # noqa: E402

LANDES = (-1.2, 43.9, -0.3, 44.6)   # core of the Landes de Gascogne pine forest


def read(path, bb):
    with rasterio.open(path) as r:
        w = from_bounds(*bb, r.transform).round_offsets().round_lengths()
        return r.read(1, window=w)


def main():
    g = read(RAW / "glclu" / "Klaus_50N_010W.tif", LANDES)
    tc = read(RAW / "hansen" / "Klaus_treecover2000_50N_010W.tif", LANDES)
    ly = read(RAW / "hansen" / "Klaus_lossyear_50N_010W.tif", LANDES)
    n = min(g.shape[0], tc.shape[0]), min(g.shape[1], tc.shape[1])
    g, tc, ly = g[:n[0], :n[1]], tc[:n[0], :n[1]], ly[:n[0], :n[1]]
    vals, counts = np.unique(g, return_counts=True)
    top = sorted(zip(counts.tolist(), vals.tolist()), reverse=True)[:25]
    h = decode_height(g)
    tree_g = np.isfinite(h) & (h >= 5)
    # compare against Hansen forest still standing in 2005 (no loss 2001-2005)
    tree_h = (tc >= 30) & ((ly == 0) | (ly > 5))
    agree = float((tree_g == tree_h).mean())
    med = float(np.nanmedian(h[tree_g]))
    out = dict(top_values=[(v, c) for c, v in top], agreement=agree, median_height_m=med,
               share_tree_glclu=float(tree_g.mean()), share_tree_hansen=float(tree_h.mean()),
               K5_pass=bool(agree >= 0.80 and 8 <= med <= 25))
    print(json.dumps(out, indent=1))
    json.dump(out, open(DER / "k5.json", "w"), indent=1)


if __name__ == "__main__":
    main()
