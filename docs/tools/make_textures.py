"""Make the surface maps of the primaries for the page's 3D view.

    python docs/tools/make_textures.py --maps path/to/texture_maps --galib path/to/GALIB/docs/data/textures

Earth and Moon come from the equirectangular maps of my MATLAB figures, Ganymede from the
USGS Voyager–Galileo mosaic used by the GALIB page. For Jupiter only a photograph of the disc
is at hand, so its map is built from the colours along the central meridian of that photograph:
bands in latitude, the same at every longitude.
"""
import argparse
import os

import numpy as np
from PIL import Image

SIZE = (1024, 512)


def jupiter_bands(photo):
    im = np.asarray(photo.convert("RGB"), dtype=np.float64)
    lum = im.mean(axis=2)
    rows = np.where((lum > 30).sum(axis=1) > 10)[0]
    cols = np.where((lum > 30).sum(axis=0) > 10)[0]
    top, bot, left, right = rows[0], rows[-1], cols[0], cols[-1]
    cy, cx = (top + bot) / 2, (left + right) / 2
    Rv = (bot - top) / 2                      # polar radius in pixels (the disc is oblate)
    half = max(2, int(0.04 * (right - left) / 2))
    w, h = SIZE
    out = np.zeros((h, w, 3))
    for j in range(h):
        lat = np.pi / 2 - (j + 0.5) / h * np.pi
        y = cy - Rv * np.sin(lat) * 0.985     # stay inside the limb
        y0 = int(np.clip(round(y), top, bot))
        strip = im[max(top, y0 - 1):y0 + 2, int(cx) - half:int(cx) + half + 1]
        out[j] = strip.reshape(-1, 3).mean(axis=0) / max(0.35, np.cos(lat) ** 0.25)  # undo limb darkening
    out = np.clip(out, 0, 255)
    return Image.fromarray(out.astype(np.uint8), "RGB")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--maps", required=True)
    ap.add_argument("--galib", required=True)
    ap.add_argument("--out", default=os.path.join(os.path.dirname(__file__), "..", "assets", "textures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    src = {
        "earth": os.path.join(a.maps, "earth_cylindrical.png"),
        "moon": os.path.join(a.maps, "lroc_color_2k.jpg"),          # east longitude -180..180, 0 at the centre
        "ganymede": os.path.join(a.galib, "ganymede.jpg"),         # east longitude 0..360 from the left edge
    }
    for name, path in src.items():
        Image.open(path).convert("RGB").resize(SIZE, Image.LANCZOS).save(os.path.join(a.out, name + ".jpg"), quality=86)
    jupiter_bands(Image.open(os.path.join(a.maps, "jupiter.png"))).save(os.path.join(a.out, "jupiter.jpg"), quality=86)


if __name__ == "__main__":
    main()
