#!/usr/bin/env python3
"""Thicken the rendered surface-tension band inward without changing shape."""

from pathlib import Path
import sys

import numpy as np
from PIL import Image, ImageFilter


def shifted(array, dy, dx):
    out = np.zeros_like(array)
    h, w = array.shape[:2]
    ys0, ys1 = max(0, -dy), min(h, h - dy)
    xs0, xs1 = max(0, -dx), min(w, w - dx)
    yd0, yd1 = max(0, dy), min(h, h + dy)
    xd0, xd1 = max(0, dx), min(w, w + dx)
    out[yd0:yd1, xd0:xd1] = array[ys0:ys1, xs0:xs1]
    return out


def thicken(src, dst, radius=12):
    rgba = np.asarray(Image.open(src).convert("RGBA")).copy()
    rgb = rgba[..., :3]
    alpha = rgba[..., 3]
    saturation = rgb.max(axis=2).astype(np.int16) - rgb.min(axis=2).astype(np.int16)
    colored = (alpha > 32) & (saturation > 32)
    eligible = (alpha > 32) & ~colored

    filled = colored.copy()
    expanded_rgb = rgb.copy()
    offsets = []
    for dy in range(-radius, radius + 1):
        for dx in range(-radius, radius + 1):
            d2 = dx * dx + dy * dy
            if 0 < d2 <= radius * radius:
                offsets.append((d2, dy, dx))
    offsets.sort()

    for _, dy, dx in offsets:
        candidate_mask = shifted(colored, dy, dx)
        take = candidate_mask & eligible & ~filled
        if not np.any(take):
            continue
        candidate_rgb = shifted(rgb, dy, dx)
        expanded_rgb[take] = candidate_rgb[take]
        filled[take] = True

    smoothed_rgb = np.asarray(
        Image.fromarray(expanded_rgb, "RGB").filter(ImageFilter.GaussianBlur(2.0))
    )
    expanded_rgb[filled] = smoothed_rgb[filled]
    rgba[..., :3] = expanded_rgb
    dst.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(rgba, "RGBA").save(dst)


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: thicken_gamma_outline.py SOURCE_DIR DEST_DIR")
    src_dir = Path(sys.argv[1])
    dst_dir = Path(sys.argv[2])
    files = sorted(src_dir.glob("*.png"))
    if not files:
        raise SystemExit(f"no PNG files found in {src_dir}")
    for src in files:
        thicken(src, dst_dir / src.name)
    print(f"Thickened {len(files)} frame(s) into {dst_dir}")


if __name__ == "__main__":
    main()
