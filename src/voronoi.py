# Part III: Voronoi diagram from the Delaunay triangulation

import matplotlib.pyplot as plt

from .delaunay_triangulation import orient, circumcenter


def edge_key(p, q):
    """Undirected edge as (smaller, larger)."""
    if p < q:
        return (p, q)
    return (q, p)


# ---------------------------------------------------------------
# Construction
# ---------------------------------------------------------------

def build_voronoi(mesh):
    """Builds the Voronoi diagram from a Delaunay mesh.

    Returns a dictionary:
      vertices: vertices[t] = circumcentre of triangle t
      edges:    finite   {"sites": (p, q), "start": t1, "end": t2, "infinite": False}
                infinite {"sites": (p, q), "start": t, "direction": (dx, dy), "infinite": True}
      cells:    site p -> list of edge numbers of its cell
    """
    triangles = mesh.triangles

    # 1. One Voronoi vertex per triangle
    vertices = []
    for tri in triangles:
        a, b, c = tri["vertices"]
        vertices.append(circumcenter(a, b, c))

    # 2. Edge -> triangles that contain it (p, q kept in CCW order)
    edge_to_tris = {}
    for t in range(len(triangles)):
        a, b, c = triangles[t]["vertices"]
        for p, q in [(a, b), (b, c), (c, a)]:
            e = edge_key(p, q)
            if e not in edge_to_tris:
                edge_to_tris[e] = []
            edge_to_tris[e].append((t, p, q))

    # 3. One Voronoi edge per Delaunay edge
    edges = []
    cells = {}
    for e in edge_to_tris:
        tris = edge_to_tris[e]
        if len(tris) == 2:
            # interior edge -> segment between the two circumcentres
            new_edge = {"sites": e, "start": tris[0][0], "end": tris[1][0], "infinite": False}
        else:
            # hull edge -> ray towards the outside (right of p -> q)
            t, p, q = tris[0]
            dx = q[0] - p[0]
            dy = q[1] - p[1]
            new_edge = {"sites": e, "start": t, "direction": (dy, -dx), "infinite": True}

        edges.append(new_edge)
        k = len(edges) - 1
        for site in e:
            if site not in cells:
                cells[site] = []
            cells[site].append(k)

    return {"vertices": vertices, "edges": edges, "cells": cells}


# ---------------------------------------------------------------
# Clipping to a rectangular window
# ---------------------------------------------------------------

def clip(A, d, t_in, t_out, window):
    """Clips A + t*d, t in [t_in, t_out], to the window. Returns (P, Q) or None."""
    xmin, xmax, ymin, ymax = window
    conditions = [
        (-d[0], A[0] - xmin),    # x >= xmin
        ( d[0], xmax - A[0]),    # x <= xmax
        (-d[1], A[1] - ymin),    # y >= ymin
        ( d[1], ymax - A[1]),    # y <= ymax
    ]
    for coef, limit in conditions:
        if coef == 0:
            if limit < 0:
                return None
        elif coef > 0:
            t_out = min(t_out, limit / coef)
        else:
            t_in = max(t_in, limit / coef)

    if t_in > t_out:
        return None
    P = (A[0] + t_in * d[0], A[1] + t_in * d[1])
    Q = (A[0] + t_out * d[0], A[1] + t_out * d[1])
    return P, Q


def edge_in_window(voronoi, k, window):
    """Part of edge k inside the window (or None)."""
    e = voronoi["edges"][k]
    A = voronoi["vertices"][e["start"]]
    if e["infinite"]:
        return clip(A, e["direction"], 0, float("inf"), window)
    B = voronoi["vertices"][e["end"]]
    d = (B[0] - A[0], B[1] - A[1])
    return clip(A, d, 0, 1, window)


def default_window(points, margin=0.3):
    """Bounding box of the points, 30 % larger."""
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    mx = (max(xs) - min(xs)) * margin + 1
    my = (max(ys) - min(ys)) * margin + 1
    return (min(xs) - mx, max(xs) + mx, min(ys) - my, max(ys) + my)


# ---------------------------------------------------------------
# Verification
# ---------------------------------------------------------------

def dist2(p, q):
    return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2


def verify_voronoi(mesh, voronoi, points, tol=1e-9):
    """Each circumcentre is equidistant from its triangle and no site is closer."""
    triangles = mesh.triangles
    assert len(voronoi["vertices"]) == len(triangles)

    for t in range(len(triangles)):
        a, b, c = triangles[t]["vertices"]
        v = voronoi["vertices"][t]
        r = dist2(v, a)
        scale = max(1, r)
        assert abs(dist2(v, b) - r) <= tol * scale
        assert abs(dist2(v, c) - r) <= tol * scale
        for p in points:
            assert dist2(v, p) >= r - tol * scale

    assert len(voronoi["cells"]) == len(points)
    return True


# ---------------------------------------------------------------
# Figure: Delaunay + Voronoi
# ---------------------------------------------------------------

def draw_delaunay_voronoi(mesh, voronoi, points, window=None, filename=None):
    if window is None:
        window = default_window(points)

    plt.figure(figsize=(7, 7))

    for tri in mesh.triangles:
        a, b, c = tri["vertices"]
        plt.plot([a[0], b[0], c[0], a[0]], [a[1], b[1], c[1], a[1]],
                 color="tab:blue", linewidth=1)

    for k in range(len(voronoi["edges"])):
        piece = edge_in_window(voronoi, k, window)
        if piece is not None:
            P, Q = piece
            plt.plot([P[0], Q[0]], [P[1], Q[1]], color="tab:red", linewidth=1.2)

    xmin, xmax, ymin, ymax = window
    inside = [v for v in voronoi["vertices"] if xmin <= v[0] <= xmax and ymin <= v[1] <= ymax]
    plt.plot([v[0] for v in inside], [v[1] for v in inside], "s", color="tab:red", markersize=4)

    plt.plot([p[0] for p in points], [p[1] for p in points], "ko", markersize=5)
    plt.plot([xmin, xmax, xmax, xmin, xmin], [ymin, ymin, ymax, ymax, ymin],
             "k--", linewidth=0.5)

    plt.plot([], [], color="tab:blue", label="Delaunay")
    plt.plot([], [], color="tab:red", label="Voronoi")
    plt.legend(loc="upper right")
    plt.title("Delaunay triangulation and Voronoi diagram")
    plt.axis("equal")
    if filename:
        plt.savefig(filename, dpi=150, bbox_inches="tight")
    plt.show()


if __name__ == "__main__":
    from .delaunay_triangulation import TriangleMesh, initial_triangulation, lawson_flip

    # The 9 points used in Figures 2 to 5 of the report
    points = [(0, 0), (2, 6), (3, 3), (4, 1), (5, 8), (6, 5), (7, 2), (9, 7), (10, 0)]

    # Initial triangulation (not Delaunay yet), then Lawson's flips
    mesh = TriangleMesh()
    for t in initial_triangulation(points):
        mesh.add_triangle(*t)

    flips, tests = lawson_flip(mesh)
    print("Flips:", flips, " In-circle tests:", tests)

    voronoi = build_voronoi(mesh)
    print("Voronoi vertices:", len(voronoi["vertices"]))
    print("Voronoi edges:", len(voronoi["edges"]))
    print("Correct:", verify_voronoi(mesh, voronoi, points))

    draw_delaunay_voronoi(mesh, voronoi, points, filename="delaunay_voronoi.png")
