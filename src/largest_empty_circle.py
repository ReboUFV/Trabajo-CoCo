"""P4. Largest empty circle with centre in an axis-aligned window W.

Interface
    largest_empty_circle(voronoi, points, window)     -> (center, radius)  O(n)
    largest_empty_circle_bruteforce(points, window)   -> (center, radius)  O(n^4)
    plot_largest_empty_circle(voronoi, points, window, result, ax=None)
"""
import math
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
from .delaunay_triangulation import circumcenter
from .voronoi import clip, default_window, dist2, edge_in_window


def largest_empty_circle(voronoi, points, window):
    """Find x in W maximising min_{p in S} ||x - p|| using the Voronoi diagram.

    window = (xmin, xmax, ymin, ymax), an axis-aligned rectangle containing S.
    Runs in O(n) time once the Voronoi diagram is available.
    """
    best_center = None
    best_r2 = -1.0

    # 1. Voronoi vertices inside W and edge/ray intersections with boundary of W
    for k, e in enumerate(voronoi["edges"]):
        piece = edge_in_window(voronoi, k, window)
        if piece is None:
            continue
        site = e["sites"][0]
        for pt in piece:
            r2 = dist2(pt, site)
            if r2 > best_r2:
                best_center, best_r2 = pt, r2

    # 2. The 4 corners of W
    xmin, xmax, ymin, ymax = window
    for corner in ((xmin, ymin), (xmin, ymax), (xmax, ymin), (xmax, ymax)):
        r2 = min(dist2(corner, p) for p in points)
        if r2 > best_r2:
            best_center, best_r2 = corner, r2

    return best_center, math.sqrt(best_r2)


def largest_empty_circle_bruteforce(points, window):
    """Exact reference without Voronoi (for small-n validation). O(n^4)."""
    n = len(points)
    xmin, xmax, ymin, ymax = window
    candidates = [(xmin, ymin), (xmin, ymax), (xmax, ymin), (xmax, ymax)]

    for i in range(n):
        ax, ay = points[i]
        for j in range(i + 1, n):
            bx, by = points[j]
            mid = (0.5 * (ax + bx), 0.5 * (ay + by))
            perp = (-(by - ay), bx - ax)
            hits = clip(mid, perp, -float("inf"), float("inf"), window)
            if hits is not None:
                candidates.extend(hits)

            for k in range(j + 1, n):
                try:
                    cc = circumcenter(points[i], points[j], points[k])
                except ValueError:
                    continue
                if xmin <= cc[0] <= xmax and ymin <= cc[1] <= ymax:
                    candidates.append(cc)

    best = max(candidates, key=lambda c: min(dist2(c, p) for p in points))
    radius = math.sqrt(min(dist2(best, p) for p in points))
    return best, radius


def plot_largest_empty_circle(voronoi, points, window, result, ax=None):
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 6))

    xmin, xmax, ymin, ymax = window
    for k in range(len(voronoi["edges"])):
        piece = edge_in_window(voronoi, k, window)
        if piece is not None:
            P, Q = piece
            ax.plot([P[0], Q[0]], [P[1], Q[1]], color="lightgray", lw=0.9, zorder=1)

    ax.add_patch(Rectangle((xmin, ymin), xmax - xmin, ymax - ymin,
                           fill=False, ec="black", lw=1.4, zorder=2, label="Window W"))
    ax.scatter(*zip(*points), s=18, color="black", zorder=4, label="Sites")

    center, radius = result
    ax.scatter([center[0]], [center[1]], s=45, color="red", zorder=5, label="LEC centre")
    ax.add_patch(Circle(center, radius, fill=True, fc="red", alpha=0.15,
                        ec="red", lw=1.8, zorder=3))

    pad = 0.15 * max(xmax - xmin, ymax - ymin, 1.0)
    ax.set_xlim(xmin - pad, xmax + pad)
    ax.set_ylim(ymin - pad, ymax + pad)
    ax.set_aspect("equal")
    ax.set_title("P4: Largest empty circle in W")
    ax.legend(loc="best", fontsize=8)
    return ax


if __name__ == "__main__":
    from .delaunay_triangulation import TriangleMesh, initial_triangulation, lawson_flip
    from .voronoi import build_voronoi

    # Los 9 puntos de las figuras 2 a 5 del informe, con su triangulación inicial
    points = [(0, 0), (2, 6), (3, 3), (4, 1), (5, 8), (6, 5), (7, 2), (9, 7), (10, 0)]

    mesh = TriangleMesh()
    for t in initial_triangulation(points):
        mesh.add_triangle(*t)

    lawson_flip(mesh)
    voronoi = build_voronoi(mesh)

    # Ventana W = [0, 10] x [0, 8] (la de la figura 5 del informe)
    window = (0, 10, 0, 8)
    res = largest_empty_circle(voronoi, points, window)
    ref = largest_empty_circle_bruteforce(points, window)
    print("Voronoi:", res, "  Bruteforce:", ref)
    assert abs(res[1] - ref[1]) < 1e-9

    plot_largest_empty_circle(voronoi, points, window, res)
    plt.show()