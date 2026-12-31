"""Draw a diagram from its crossing sequence. Needs numpy and pillow.
Usage: python3 figures/draw.py n file output.png [line number] [size in pixels]
       python3 figures/draw.py n file output.png [line number] [size] strip FROM TO

The first form draws the whole diagram; the colour shows how many curves a region is inside.
"strip" unrolls a part of one sector instead (FROM and TO between 0 and 1), with every curve drawn
and one in bold; the outermost region is at the top."""
import colorsys, sys
import numpy as np
from PIL import Image, ImageDraw


def layout(n, s, rounds=6000):
    """Angle of every crossing (0..1 in the sector). Each crossing is moved again and again to the
    middle of its neighbours on the adjacent levels, which keeps their order."""
    L = len(s)
    lev = np.array(s)
    pred, succ, wp, ws = (np.zeros((2, L), int) for _ in range(4))
    for a, d in enumerate((-1, 1)):
        for arr, wrap, order in ((pred, wp, range(2 * L)), (succ, ws, range(2 * L - 1, -1, -1))):
            last = {}
            for i in order:
                q = i % L
                k = last.get(s[q] + d)
                if (i >= L) == (arr is pred):
                    arr[a, q] = -1 if k is None else k % L
                    wrap[a, q] = 0 if k is None else k // L - i // L
                last[s[q]] = i
    x = np.arange(L) / L
    sets = [np.where(lev % 2 == p)[0] for p in (0, 1)]
    for _ in range(rounds):
        for q in sets:
            lo = np.where(pred[:, q] < 0, -9, x[pred[:, q]] + wp[:, q]).max(0)
            hi = np.where(succ[:, q] < 0, 9, x[succ[:, q]] + ws[:, q]).min(0)
            x[q] = (lo + hi) / 2
    return x


def radii(n):
    """Radius of levels 0..n; level j is where the j-th and (j+1)-th curves cross."""
    r = np.empty(n + 1)
    r[1:n] = np.linspace(.87, .33, n - 1)
    r[0], r[n] = .99, .2
    return r


def strands(n, s, x, t):
    """Radius of the curve in each slot (0 = outermost) at the angles t, in units of a sector."""
    R = radii(n)
    lev = np.array(s)
    out = np.empty((n, len(t)))
    for p in range(n):
        i = np.where((lev == p) | (lev == p + 1))[0]
        i = i[np.argsort(x[i], kind='stable')]
        xs = np.concatenate([x[i] + k for k in (-2, -1, 0, 1, 2)])
        ls = np.tile(lev[i], 5)
        k = np.searchsorted(xs, t, side='right') - 1
        a, b, la, lb = xs[k], xs[k + 1], ls[k], ls[k + 1]
        u = (t - a) / np.maximum(b - a, 1e-15)
        away = R[np.where(la == p, p + 1, p)]
        reach = np.full(len(t), 1. if p in (0, n - 1) else .62)
        bump = R[la] + (away - R[la]) * reach * np.sin(np.pi * u) ** .6
        out[p] = np.where(la == lb, bump, R[la] + (R[lb] - R[la]) * u)
    return out


def palette(n):
    c = [(255, 255, 255)]
    for k in range(1, n + 1):
        h, l = 285 / 360 * (n - k) / (n - 1), .73 - (.2 if k == n else 0)
        c.append(tuple(255 * v for v in colorsys.hls_to_rgb(h, l, .72)))
    return np.array(c, np.float32)


def whole(n, s, x, size):
    fine, cols, rows = 16, int(np.pi * size / n) + 1, size // 2 * 2
    pal = palette(n)
    polar = np.zeros((rows, cols, 3), np.float32)
    mid = (np.arange(rows) + .5) / rows
    r = strands(n, s, x, (np.arange(cols * fine) + .5) / (cols * fine))
    for c in range(cols):  # average the colour over the fine angles of one column
        depth = np.zeros((rows + 1, n + 1), np.int32)
        for f in range(fine):
            cut = np.searchsorted(mid, r[::-1, c * fine + f])  # from the centre outwards
            edge = np.concatenate([[0], cut, [rows]])
            ranks = np.arange(n, -1, -1)
            np.add.at(depth, (edge[:-1], ranks), 1)
            np.add.at(depth, (edge[1:], ranks), -1)
        polar[:, c] = np.cumsum(depth, 0)[:rows] @ pal / fine
    out = np.empty((size, size, 3), np.uint8)
    sub = (np.arange(3) + .5) / 3
    for y0 in range(0, size, 200):
        y1 = min(size, y0 + 200)
        acc = np.zeros((y1 - y0, size, 3), np.float32)
        for a in sub:
            for b in sub:
                yy, xx = np.meshgrid(np.arange(y0, y1) + a - size / 2, np.arange(size) + b - size / 2,
                                     indexing='ij')
                rr = np.hypot(xx, yy) / (size / 2)
                th = (np.arctan2(xx, -yy) / (2 * np.pi) * n) % 1
                q = polar[np.minimum((rr * rows).astype(int), rows - 1),
                          np.minimum((th * cols).astype(int), cols - 1)]
                q[rr >= 1] = 255
                acc += q
        out[y0:y1] = np.round(acc / 9)
    return Image.fromarray(out)


def strip(n, s, x, size, lo, hi):
    k = 2
    W, H = size * k, size * k // 2
    t = lo + (hi - lo) * (np.arange(W) + .5) / W
    r = strands(n, s, x, t)
    top, bottom = radii(n)[0] + .01, radii(n)[n] - .03
    y = (top - r) / (top - bottom) * H
    pal = palette(n).astype(np.uint8)
    img = np.stack([pal[np.searchsorted(y[:, c], np.arange(H) + .5)] for c in range(W)], 1)
    im = Image.fromarray(img)
    d = ImageDraw.Draw(im)
    # follow the curves through the crossings inside the strip
    ev = sorted((x[i] + w, s[i]) for i in range(len(s)) for w in (-1, 0, 1) if lo < x[i] + w < hi)
    at = list(range(n))
    paths = [[] for _ in range(n)]
    start = [lo] * n
    R = radii(n)

    def piece(p, a, b):
        c0, c1 = max(0, int((a - lo) / (hi - lo) * W)), min(W, int((b - lo) / (hi - lo) * W) + 1)
        return [(c + .5, y[p, c]) for c in range(c0, c1) if a <= t[c] <= b]
    for a, j in ev + [(hi, 0)]:
        for p in ((j - 1, j) if j else range(n)):
            paths[at[p]] += piece(p, start[p], a)
            if j:
                paths[at[p]].append(((a - lo) / (hi - lo) * W, (top - R[j]) / (top - bottom) * H))
            start[p] = a
        if j:
            at[j - 1], at[j] = at[j], at[j - 1]
    for q in paths:
        d.line(q, fill=(45, 40, 70), width=k)
    d.line(max(paths, key=lambda q: np.ptp([v[1] for v in q])), fill=(0, 0, 0), width=4 * k, joint='curve')
    return im.resize((size, size // 2), Image.LANCZOS)


if __name__ == '__main__':
    n, path, out = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    line = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    size = int(sys.argv[5]) if len(sys.argv) > 5 else 2400
    s = list(map(int, open(path).read().splitlines()[line - 1].split()))
    x = layout(n, s)
    if len(sys.argv) > 6 and sys.argv[6] == 'strip':
        im = strip(n, s, x, size, float(sys.argv[7]), float(sys.argv[8]))
    else:
        im = whole(n, s, x, size)
    im.save(out)
