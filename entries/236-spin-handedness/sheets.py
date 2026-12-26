# -*- coding: utf-8 -*-
"""Entry 236, amendment 3: contact sheets for reading a galaxy's winding sense by eye (S or Z), without any imaging library.

tile()   one galaxy, background removed, arcsinh stretch, its smooth disc divided down so that arms stand out, resampled to a square
sheet()  numbered tiles on one grey-scale PNG
Every array passed in must already be in one sky orientation; mirroring is done by the caller, who keeps the key.
"""
import struct, zlib
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

FONT = {'0': '75557', '1': '26227', '2': '71747', '3': '71717', '4': '55711', '5': '74717', '6': '74757', '7': '71122', '8': '75757', '9': '75717'}


def png(path, a):
    a = np.clip(a, 0, 255).astype(np.uint8); h, w = a.shape
    ch = lambda k, d: struct.pack('>I', len(d)) + k + d + struct.pack('>I', zlib.crc32(k + d) & 0xffffffff)
    raw = b''.join(b'\0' + a[i].tobytes() for i in range(h))
    open(path, 'wb').write(b'\x89PNG\r\n\x1a\n' + ch(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 0, 0, 0, 0)) + ch(b'IDAT', zlib.compress(raw, 6)) + ch(b'IEND', b''))


def digits(n, s=3):
    out = []
    for c in str(n):
        out.append(np.array([[int(b) for b in f'{int(x):03b}'] for x in FONT[c]])); out.append(np.zeros((5, 1), int))
    return np.kron(np.hstack(out[:-1]), np.ones((s, s), int)).astype(bool)


def resample(im, size):
    n = im.shape[0]; q = (np.arange(size) + 0.5) * n / size - 0.5
    f = size / n
    if f < 1:
        im = gaussian_filter(im, 0.5 / f * 0.6)
    y, x = np.meshgrid(q, q, indexing='ij')
    return map_coordinates(im, [y, x], order=3 if f > 1 else 1, mode='nearest')


def tile(im, size=280, linear=True):
    """linear: a flux image (Legacy Survey), stretched here; otherwise an image already stretched (Euclid JPGs)"""
    im = np.nan_to_num(np.asarray(im, float)); n = im.shape[0]
    if linear:
        b = np.concatenate([im[:8].ravel(), im[-8:].ravel(), im[:, :8].ravel(), im[:, -8:].ravel()])
        im = im - np.median(b); s = 1.4826 * np.median(np.abs(b - np.median(b))) + 1e-9
        im = np.arcsinh(im / (3 * s))
    a = resample(im, size)
    smooth = gaussian_filter(a, size * 0.06); fine = gaussian_filter(a, size * 0.004) - smooth
    lo, hi = np.quantile(a, [0.02, 0.998]); base = np.clip((a - lo) / (hi - lo + 1e-9), 0, 1)
    fs = np.quantile(np.abs(fine), 0.985) + 1e-9
    return 255 * np.clip(0.55 * base + 0.38 * np.clip(fine / fs, -1, 1) * np.clip(base * 3, 0, 1) + 0.05, 0, 1)


def sheet(path, tiles, cols=5, gap=8):
    size = tiles[0].shape[0]; rows = -(-len(tiles) // cols)
    S = np.full((rows * (size + gap) + gap, cols * (size + gap) + gap), 255.0)
    for i, t in enumerate(tiles):
        y, x = gap + (i // cols) * (size + gap), gap + (i % cols) * (size + gap); t = t.copy()
        d = digits(i + 1); t[2:d.shape[0] + 8, 2:d.shape[1] + 8] = 0; t[5:5 + d.shape[0], 5:5 + d.shape[1]][d] = 255
        S[y:y + size, x:x + size] = t
    png(path, S)
