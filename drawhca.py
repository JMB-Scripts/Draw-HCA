#!/usr/bin/env python3
"""
drawhca.py - Hydrophobic Cluster Analysis (HCA) plot from a FASTA file.

Usage
-----
    python drawhca.py myseq.fasta              # -> <seqname>.svg (one file per sequence)
    python drawhca.py myseq.fasta -f pdf       # svg | pdf | ps | eps | png
    python drawhca.py myseq.fasta -o fig.pdf   # explicit output name
    python drawhca.py myseq.fasta -c           # colored clusters

Default look: D/E red, K/R/H blue, hydrophobic residues green, prolines red
stars, cysteines in bold, clusters outlined in black.

Options: -c/--clusters (fill each cluster with its own color),
--mono COLOR (fill all clusters with one color), --plain (black letters),
--width (residues per row, 0 = single row like the original plots),
--no-flip (un-mirror the helical net).

Method (Gaboriaud et al. 1987, FEBS Lett 224:149; Callebaut et al. 1997):
the sequence is written on an alpha-helix (100 deg / residue, 3.6 res/turn),
the cylinder is cut and unrolled, and the net is duplicated so every residue
appears twice. Hydrophobic residues (V I L F M Y W) that are neighbours on the
net (i+/-1, i+/-3, i+/-4) are joined into clusters; a proline between two
residues breaks the connection, and 4 or more non-hydrophobic residues in a
row always separate clusters.
Symbols: P = star, G = diamond, T = open square, S = square with a dot.

Text stays as editable text in SVG/PDF/PS output, and each cluster is a
separate, named group (e.g. "cluster_3_fill") in SVG files.

Requires only matplotlib.
"""

import argparse
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PatchCollection  # noqa: E402
from matplotlib.patches import Circle, Polygon  # noqa: E402

# ---------------------------------------------------------------- parameters
STEP_DEG = 100.0          # rotation per residue in an alpha helix
RISE = 1.5                # axial rise per residue (A)
ARC = 4.0 / 100.0         # arc length per degree on the unrolled cylinder (A)
NEIGHBOUR_CUTOFF = 6.6    # keeps i+-1 (4.3), i+-3 (5.1), i+-4 (6.2); drops i+-2 (7.1)
R_BLOB = 1.3              # cluster envelope radius around each residue
OUTLINE = 0.22            # thickness of the black contour
NET_HEIGHT = 720.0 * ARC  # two copies of the 360 deg net
SCALE_IN = 0.085          # inches per data unit

PALETTE = [
    "#8dd3c7", "#fdb462", "#bebada", "#fb8072", "#80b1d3", "#b3de69",
    "#fccde5", "#ffed6f", "#bc80bd", "#ccebc5", "#ffffb3", "#d9d9d9",
    "#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#e5c494",
]
CYS_FONT = ["Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"]
SINGLE_COLOR = "#e0e0e0"  # isolated hydrophobic residues (with --clusters)

# residue letter colors (default)
ACIDIC, BASIC = set("DE"), set("KRH")
ACID_COLOR = "#d00000"    # D, E
BASIC_COLOR = "#0040d0"   # K, R, H
HYDRO_COLOR = "#008a00"   # V I L F M Y W (+C with --cys)
PRO_COLOR = "#d00000"     # proline star


# ---------------------------------------------------------------- FASTA
def read_fasta(path):
    records, name, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq)))
                name, seq = line[1:].strip() or "sequence", []
            else:
                seq.append(line)
    if name is None and seq:
        name = os.path.splitext(os.path.basename(path))[0]
    if name is not None:
        records.append((name, "".join(seq)))
    cleaned = []
    for name, s in records:
        s = re.sub(r"[^A-Za-z]", "", s).upper()
        if s:
            cleaned.append((name, s))
    return cleaned


def safe_name(name):
    first = name.split()[0] if name.split() else "sequence"
    return re.sub(r"[^\w.\-]+", "_", first)[:60] or "sequence"


# ---------------------------------------------------------------- geometry
def net_y(i, copy, flip):
    """Vertical position of residue i (0-based) in copy 0 or 1."""
    y = ((i * STEP_DEG) % 360.0 + 360.0 * copy) * ARC
    return NET_HEIGHT - y if flip else y


def compute_clusters(seq, hydrophobic, flip):
    """Return (point_clusters, residue_cluster_id).

    point_clusters: list of lists of (i, copy) net points joined together.
    residue_cluster_id: dict residue index -> id shared by both copies,
    used to give the same color to the two copies of one cluster.
    """
    n = len(seq)
    pts = [(i, c) for i in range(n) if seq[i] in hydrophobic for c in (0, 1)]
    index = {p: k for k, p in enumerate(pts)}
    parent = list(range(len(pts)))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    prolines = [i for i, aa in enumerate(seq) if aa == "P"]
    edges = []
    for (i, c) in pts:
        xi, yi = i * RISE, net_y(i, c, flip)
        for j in range(i + 1, min(n, i + 5)):
            if seq[j] not in hydrophobic:
                continue
            if any(i < p < j for p in prolines):
                continue
            for d in (0, 1):
                xj, yj = j * RISE, net_y(j, d, flip)
                if (xi - xj) ** 2 + (yi - yj) ** 2 <= NEIGHBOUR_CUTOFF ** 2:
                    a, b = index[(i, c)], index[(j, d)]
                    edges.append(((i, c), (j, d)))
                    parent[find(a)] = find(b)

    groups = {}
    for p, k in index.items():
        groups.setdefault(find(k), []).append(p)
    point_clusters = sorted(groups.values(), key=lambda g: min(g))

    # residue-level clusters (merge the two copies)
    rparent = {i: i for i, _ in pts}

    def rfind(a):
        while rparent[a] != a:
            rparent[a] = rparent[rparent[a]]
            a = rparent[a]
        return a

    for (i, _), (j, _) in edges:
        rparent[rfind(i)] = rfind(j)
    roots = sorted({rfind(i) for i, _ in pts}, key=lambda r: min(
        k for k in rparent if rfind(k) == r))
    rid = {r: k for k, r in enumerate(roots)}
    residue_cluster_id = {i: rid[rfind(i)] for i, _ in pts}
    return point_clusters, residue_cluster_id, edges


def row_breaks(n, width, clusters_by_residue):
    """Split the sequence in rows of ~width residues without cutting clusters.

    width <= 0 (or >= n) keeps the whole sequence on a single row, like the
    original HCA plots.
    """
    if width <= 0 or width >= n:
        return [(0, n)]
    spans = {}
    for i, cid in clusters_by_residue.items():
        lo, hi = spans.get(cid, (i, i))
        spans[cid] = (min(lo, i), max(hi, i))

    def cut_ok(b):  # a row ends before residue b
        return not any(lo < b <= hi for lo, hi in spans.values())

    starts, s = [0], 0
    while n - s > width:
        target = s + width
        best = None
        for delta in range(0, 21):
            for b in (target - delta, target + delta):
                if s + 10 < b < n and cut_ok(b):
                    best = b
                    break
            if best:
                break
        s = best or target
        starts.append(s)
    return [(a, (starts[k + 1] if k + 1 < len(starts) else n))
            for k, a in enumerate(starts)]


# ---------------------------------------------------------------- drawing
def blob_patches(coords, links, radius):
    """Circles + capsules + filled triangles approximating the HCA envelope."""
    patches = [Circle(p, radius) for p in coords]
    w = radius * 0.80
    linkset = set(links)
    for a, b in links:
        (x1, y1), (x2, y2) = coords[a], coords[b]
        dx, dy = x2 - x1, y2 - y1
        L = (dx * dx + dy * dy) ** 0.5 or 1.0
        nx, ny = -dy / L * w, dx / L * w
        patches.append(Polygon([(x1 + nx, y1 + ny), (x2 + nx, y2 + ny),
                                (x2 - nx, y2 - ny), (x1 - nx, y1 - ny)], closed=True))
    k = len(coords)
    for a in range(k):
        for b in range(a + 1, k):
            if (a, b) not in linkset:
                continue
            for c in range(b + 1, k):
                if (a, c) in linkset and (b, c) in linkset:
                    patches.append(Polygon([coords[a], coords[b], coords[c]], closed=True))
    return patches


def draw_hca(name, seq, out, args):
    hydrophobic = set("VILFMYW") | (set("C") if args.cys else set())
    n = len(seq)
    point_clusters, rcid, edges = compute_clusters(seq, hydrophobic, args.flip)
    rows = row_breaks(n, args.width, rcid)

    edge_set = set()
    for p, q in edges:
        edge_set.add((p, q))
        edge_set.add((q, p))

    max_len = max(b - a for a, b in rows)
    row_h = NET_HEIGHT + 10.0
    left, right = 6.0, 4.0
    top = 7.0
    W = left + max_len * args.dx + right
    H = top + row_h * len(rows)

    plt.rcParams.update({
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": [args.font, "Times New Roman", "Times", "DejaVu Serif"],
    })
    fig = plt.figure(figsize=(W * SCALE_IN, H * SCALE_IN))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)  # y downwards: first row on top
    ax.set_aspect("equal")
    ax.axis("off")

    fs = args.fontsize * SCALE_IN * 72  # letter size in points
    ms = 1.9 * SCALE_IN * 72           # symbol size in points

    ax.text(left, top * 0.55, f"{name}   ({n} aa)", fontsize=fs * 1.25,
            va="center", ha="left", fontweight="bold", gid="title")

    def to_xy(i, copy, row_k, a):
        x = left + (i - a) * args.dx + args.dx / 2
        y0 = top + row_k * row_h + 6.5
        return x, y0 + (NET_HEIGHT - net_y(i, copy, args.flip))  # high angle at top

    row_of = {}
    for k, (a, b) in enumerate(rows):
        for i in range(a, b):
            row_of[i] = k

    # ---- clusters
    for pc in point_clusters:
        k = row_of[pc[0][0]]
        a = rows[k][0]
        pts = [p for p in pc if row_of[p[0]] == k]
        coords = [to_xy(i, c, k, a) for i, c in pts]
        pos = {p: m for m, p in enumerate(pts)}
        links = sorted({tuple(sorted((pos[p], pos[q])))
                        for p in pts for q in pts
                        if p != q and (p, q) in edge_set})
        cid = rcid[pc[0][0]]
        if not (args.clusters or args.mono):
            color = "white"                      # default: outline only
        elif len(set(i for i, _ in pc)) == 1:
            color = SINGLE_COLOR
        elif args.mono:
            color = args.mono
        else:
            color = PALETTE[cid % len(PALETTE)]
        outline = PatchCollection(blob_patches(coords, links, R_BLOB + OUTLINE),
                                  facecolor="black", edgecolor="none", zorder=1)
        fill = PatchCollection(blob_patches(coords, links, R_BLOB),
                               facecolor=color, edgecolor="none", zorder=2)
        outline.set_gid(f"cluster_{cid + 1}_outline")
        fill.set_gid(f"cluster_{cid + 1}_fill")
        ax.add_collection(outline)
        ax.add_collection(fill)

    # ---- residues (letters or symbols), both copies
    for k, (a, b) in enumerate(rows):
        for i in range(a, b):
            aa = seq[i]
            for c in (0, 1):
                x, y = to_xy(i, c, k, a)
                gid = f"res_{i + 1}_{aa}_{c}"
                if aa == "P":
                    ax.plot(x, y, marker="*", ms=ms * 1.25, color=PRO_COLOR,
                            zorder=3, gid=gid)
                elif aa == "G":
                    ax.plot(x, y, marker="D", ms=ms * 0.6, color="black",
                            zorder=3, gid=gid)
                elif aa == "T":
                    ax.plot(x, y, marker="s", ms=ms * 0.7, mfc="none",
                            mec="black", mew=0.8, zorder=3, gid=gid)
                elif aa == "S":
                    ax.plot(x, y, marker="s", ms=ms * 0.7, mfc="none",
                            mec="black", mew=0.8, zorder=3, gid=gid)
                    ax.plot(x, y, marker="o", ms=ms * 0.15, color="black",
                            zorder=3, gid=gid + "_dot")
                else:
                    if args.plain:
                        color = "black"
                    elif aa in ACIDIC:
                        color = ACID_COLOR
                    elif aa in BASIC:
                        color = BASIC_COLOR
                    elif aa in hydrophobic:
                        color = HYDRO_COLOR
                    else:
                        color = "black"
                    cys = aa == "C"   # like drawhca: C in Helvetica bold
                    ax.text(x, y, aa, fontsize=fs * (0.9 if cys else 1.0),
                            ha="center", va="center_baseline",
                            color=color, zorder=3, gid=gid,
                            fontfamily=CYS_FONT if cys else None,
                            fontweight="bold" if cys or args.bold else "normal")

        # numbering above the row, every 10 residues
        ytop = top + k * row_h + 6.5
        for i in range(a, b):
            if (i + 1) % 10 == 0:
                x = left + (i - a) * args.dx + args.dx / 2
                ax.plot([x, x], [ytop - 3.1, ytop - 1.9], color="black", lw=1.6,
                        solid_capstyle="butt", zorder=3, gid=f"tick_{i + 1}")
                ax.text(x, ytop - 4.4, str(i + 1), fontsize=fs * 0.9,
                        ha="center", va="center", color="black", gid=f"num_{i + 1}")

    fig.savefig(out)
    plt.close(fig)
    n_clusters = len({rcid[i] for i in rcid
                      if sum(1 for j in rcid if rcid[j] == rcid[i]) > 1})
    print(f"{name}: {n} aa, {n_clusters} clusters -> {out}")


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description="Draw an HCA plot from a FASTA file.")
    ap.add_argument("fasta", help="FASTA file (one or several sequences)")
    ap.add_argument("-o", "--output",
                    help="output file (extension sets the format); with several "
                         "sequences the sequence name is appended")
    ap.add_argument("-f", "--format", default="svg",
                    choices=["svg", "pdf", "ps", "eps", "png"],
                    help="output format when -o is not given (default: svg)")
    ap.add_argument("-w", "--width", type=int, default=0,
                    help="residues per row (0 = one single row, default: 0)")
    ap.add_argument("--dx", type=float, default=0.8,
                    help="horizontal spacing between residues in the drawing "
                         "(default 0.8, compact like the original drawhca; "
                         "1.5 = true helix rise, much wider). Clusters are "
                         "not affected.")
    ap.add_argument("--font", default="Times New Roman",
                    help="font for the letters (default: Times New Roman, "
                         "as in the original drawhca)")
    ap.add_argument("--fontsize", type=float, default=2.2,
                    help="letter size in drawing units (default 2.2)")
    ap.add_argument("--bold", action="store_true",
                    help="hydrophobic residues and other letters in bold")
    ap.add_argument("--cys",action="store_true", help="count Cys as hydrophobic")
    ap.add_argument("-c", "--clusters", action="store_true",
                    help="fill each cluster with a different color")
    ap.add_argument("--mono", metavar="COLOR",
                    help="fill all clusters with one color, e.g. '#9ecae1'")
    ap.add_argument("--plain", action="store_true",
                    help="black letters (no acid/base/hydrophobic colors)")
    ap.add_argument("--no-flip", dest="flip", action="store_false",
                    help="do not mirror the helical net vertically "
                         "(mirrored, publication-style layout is the default)")
    args = ap.parse_args()

    records = read_fasta(args.fasta)
    if not records:
        sys.exit(f"No sequence found in {args.fasta}")

    for name, seq in records:
        if args.output:
            root, ext = os.path.splitext(args.output)
            ext = ext or "." + args.format
            out = (root + ext) if len(records) == 1 else f"{root}_{safe_name(name)}{ext}"
        else:
            out = f"{safe_name(name)}.{args.format}"
        draw_hca(name, seq, out, args)


if __name__ == "__main__":
    main()
