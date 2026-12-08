"""P3. Nearest-neighbour query via the Voronoi diagram.

Interface
    nearest_neighbor(voronoi, q)              -> (site, distance)   O(n) worst
    nearest_neighbor_bruteforce(points, q)    -> (site, distance)   O(n)
    plot_nearest_neighbor(voronoi, points, q, result, window=None, ax=None)
"""
import math
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from .voronoi import default_window, dist2, edge_in_window


def nearest_neighbor(voronoi, q):
    """Greedy walk across adjacent Voronoi cells until reaching the cell of q."""
    curr = next(iter(voronoi["cells"]))
    curr_d = dist2(curr, q)

    while True:
        best, best_d = curr, curr_d
        for k in voronoi["cells"][curr]:
            s1, s2 = voronoi["edges"][k]["sites"]
            nb = s2 if s1 == curr else s1
            d = dist2(nb, q)
            if d < best_d:
                best, best_d = nb, d
        if best == curr:
            return curr, math.sqrt(curr_d)
        curr, curr_d = best, best_d


def nearest_neighbor_bruteforce(points, q):
    """Linear scan over all sites. O(n)."""
    best = min(points, key=lambda p: dist2(p, q))
    return best, math.sqrt(dist2(best, q))


def plot_nearest_neighbor(voronoi, points, q, result, window=None, ax=None):
    if window is None:
        window = default_window(points + [q])
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 6))

    for k in range(len(voronoi["edges"])):
        piece = edge_in_window(voronoi, k, window)
        if piece is not None:
            P, Q = piece
            ax.plot([P[0], Q[0]], [P[1], Q[1]], color="lightgray", lw=0.9, zorder=1)

    ax.scatter(*zip(*points), s=18, color="black", zorder=3, label="Sites")
    site, dist = result
    ax.scatter([q[0]], [q[1]], s=50, color="red", marker="x", zorder=5, label="Query q")
    ax.scatter([site[0]], [site[1]], s=45, color="tab:blue", zorder=5, label="Nearest site")
    ax.plot([q[0], site[0]], [q[1], site[1]], color="tab:blue", lw=1.8, zorder=4)
    ax.add_patch(Circle(q, dist, fill=False, ec="tab:blue", ls="--", lw=1.2, zorder=2))

    xmin, xmax, ymin, ymax = window
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal")
    ax.set_title("P3: Nearest-neighbour query")
    ax.legend(loc="best", fontsize=8)
    return ax


if __name__ == "__main__":
    from .delaunay_triangulation import TriangleMesh, lawson_flip
    from .voronoi import build_voronoi

    # 6 puntos y una triangulación inicial válida a mano
    A, B, C, D, E, F = (0, 0), (10, 0), (11, 8), (2, 9), (5, 4), (8, 4)
    points = [A, B, C, D, E, F]

    mesh = TriangleMesh()
    for t in [(A, B, E), (C, D, E), (D, A, E), (B, C, F), (C, E, F), (E, B, F)]:
        mesh.add_triangle(*t)

    lawson_flip(mesh)
    voronoi = build_voronoi(mesh)

    q = (4.5, 6.0)
    res = nearest_neighbor(voronoi, q)
    ref = nearest_neighbor_bruteforce(points, q)
    print("Voronoi:", res, "  Bruteforce:", ref)
    assert abs(res[1] - ref[1]) < 1e-9

    plot_nearest_neighbor(voronoi, points, q, res)
    plt.show()