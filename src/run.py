"""Run the whole project on a new set of points read from a text file.

Usage (from the repository root):
    python -m src.run data/example_points.txt
    python -m src.run data/example_points.txt 4.5 6

Input format: one point per line, "x y" (separated by spaces or a comma).
Empty lines and lines starting with # are ignored.
The two optional numbers are the query point q for P3
(by default, the centre of the bounding box of the points).
"""
import sys

import matplotlib.pyplot as plt

from .delaunay_triangulation import (TriangleMesh, initial_triangulation, lawson_flip,
                                     plot_triangulation_flips, verify_delaunay, verify_triangulation)
from .voronoi import build_voronoi, draw_delaunay_voronoi, verify_voronoi
from .closest_pair_and_mst import closest_pair, euclidean_mst, draw_part4
from .nearest_neighbor import nearest_neighbor, plot_nearest_neighbor
from .largest_empty_circle import largest_empty_circle, plot_largest_empty_circle


def read_points(filename):
    """Reads the points of the file. Integers stay integers (exact predicates)."""
    points = []
    with open(filename, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line == "" or line.startswith("#"):
                continue
            x, y = line.replace(",", " ").split()
            # Keep integers as int so that orient and incircle are exact
            x = float(x) if "." in x else int(x)
            y = float(y) if "." in y else int(y)
            points.append((x, y))
    return points


def main():
    if len(sys.argv) not in (2, 4):
        print("Usage: python -m src.run points.txt [qx qy]")
        return

    points = read_points(sys.argv[1])
    print("Points read:", len(points))

    # 1. Initial triangulation (and its figure with the flips)
    mesh = TriangleMesh()
    for t in initial_triangulation(points):
        mesh.add_triangle(*t)
    verify_triangulation(mesh, points)
    # The flips figure has one panel per flip, so it is only drawn for small sets
    if len(points) <= 12:
        plot_triangulation_flips(points, "delaunay_flips.png")

    # 2. Lawson's flips
    flips, tests = lawson_flip(mesh)
    verify_triangulation(mesh, points)
    verify_delaunay(mesh, points)
    print("Delaunay triangulation correct. Flips:", flips, " In-circle tests:", tests)

    # 3. Voronoi diagram
    voronoi = build_voronoi(mesh)
    verify_voronoi(mesh, voronoi, points)
    draw_delaunay_voronoi(mesh, voronoi, points, filename="delaunay_voronoi.png")

    # 4. P1 and P2
    closest = closest_pair(mesh)
    tree_edges, total_length = euclidean_mst(mesh)
    print("P1 closest pair:", closest[0], closest[1], " distance:", round(closest[2], 4))
    print("P2 MST:", len(tree_edges), "edges, total length:", round(total_length, 4))
    draw_part4(mesh, closest, tree_edges, filename="part4.png")

    # 5. P3 (query point from the command line or centre of the points)
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    if len(sys.argv) == 4:
        q = (float(sys.argv[2]), float(sys.argv[3]))
    else:
        q = ((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2)
    site, dist = nearest_neighbor(voronoi, q)
    print("P3 query", q, "-> nearest site:", site, " distance:", round(dist, 4))
    ax = plot_nearest_neighbor(voronoi, points, q, (site, dist))
    ax.figure.savefig("p3_nearest_neighbor.png", dpi=150, bbox_inches="tight")

    # 6. P4 with the bounding box of the points as window W
    window = (min(xs), max(xs), min(ys), max(ys))
    center, radius = largest_empty_circle(voronoi, points, window)
    print("P4 window", window, "-> centre:", center, " radius:", round(radius, 4))
    ax = plot_largest_empty_circle(voronoi, points, window, (center, radius))
    ax.figure.savefig("p4_largest_empty_circle.png", dpi=150, bbox_inches="tight")

    print("Figures saved in the current folder.")
    plt.show()


if __name__ == "__main__":
    main()
