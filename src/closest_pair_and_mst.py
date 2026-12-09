# Part IV: P1 (closest pair) and P2 (Euclidean minimum spanning tree)

import math

import matplotlib.pyplot as plt

from .delaunay_triangulation import make_edge


# ---------------------------------------------------------------
# Shared functions
# ---------------------------------------------------------------

def squared_distance(p, q):
    """Squared Euclidean distance.

    We do not need the square root to know which distance is smaller.
    With integer coordinates the result is an exact integer.
    """
    dx = p[0] - q[0]
    dy = p[1] - q[1]
    return dx * dx + dy * dy


def closest_pair_bruteforce(points):
    best, best_d = None, None
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            d = squared_distance(points[i], points[j])
            if best_d is None or d < best_d:
                best, best_d = (i, j), d
    return best, math.sqrt(best_d)


def emst_bruteforce(points):
    """Prim on the complete graph; returns only the total length."""
    n = len(points)
    in_tree = [False] * n
    dist = [float("inf")] * n
    dist[0] = 0
    total = 0.0
    for _ in range(n):
        u = min((i for i in range(n) if not in_tree[i]), key=lambda i: dist[i])
        in_tree[u] = True
        total += math.sqrt(dist[u])
        for v in range(n):
            if not in_tree[v]:
                d = squared_distance(points[u], points[v])
                if d < dist[v]:
                    dist[v] = d
    return total


def delaunay_edges(mesh):
    """Returns the edges of the triangulation, each one only once.

    Each edge is a pair of points: ((x1, y1), (x2, y2)).
    An interior edge belongs to two triangles. make_edge always writes it
    in the same order, so the set does not store it twice.
    """
    edges = set()
    for triangle in mesh.triangles:
        a, b, c = triangle["vertices"]
        for p, q in [(a, b), (b, c), (c, a)]:
            edges.add(make_edge(p, q))

    # We do not sort here: sorting costs O(n log n) and P1 does not need it
    return list(edges)


# ---------------------------------------------------------------
# P1. Closest pair
# ---------------------------------------------------------------

def closest_pair(mesh):
    """Returns (p, q, distance), where p and q are the closest pair.

    `mesh` must ALREADY be Delaunay (after lawson_flip).

    Idea: the closest pair is always joined by a Delaunay edge,
    so it is enough to check the edges (there are at most 3n - 6).
    """
    edges = delaunay_edges(mesh)
    if len(edges) == 0:
        raise ValueError("The triangulation has no edges.")

    best_edge = None
    best_squared = None

    for p, q in edges:
        current_squared = squared_distance(p, q)

        if best_squared is None or current_squared < best_squared:
            best_squared = current_squared
            best_edge = (p, q)

    p, q = best_edge
    # The square root is computed only once, at the end
    return p, q, math.sqrt(best_squared)


# ---------------------------------------------------------------
# P2. Euclidean minimum spanning tree (Kruskal)
# ---------------------------------------------------------------

class UnionFind:
    """Keeps track of which points are already connected.

    Each group is a tree and its root works as the "name" of the group.
    """

    def __init__(self, points):
        # At the beginning each point is its own group
        self.parent = {}
        self.size = {}
        for p in points:
            self.parent[p] = p
            self.size[p] = 1

    def find(self, x):
        """Returns the root of the group of x."""
        root = x
        while self.parent[root] != root:
            root = self.parent[root]

        # Path compression: hang the visited nodes directly from the root
        while self.parent[x] != root:
            next_node = self.parent[x]
            self.parent[x] = root
            x = next_node

        return root

    def union(self, a, b):
        """Joins the groups of a and b. Returns False if they were the same."""
        root_a = self.find(a)
        root_b = self.find(b)

        if root_a == root_b:
            return False

        # Hang the small group from the big one to keep the tree short
        if self.size[root_a] < self.size[root_b]:
            root_a, root_b = root_b, root_a

        self.parent[root_b] = root_a
        self.size[root_a] += self.size[root_b]
        return True


def euclidean_mst(mesh):
    """Returns (tree_edges, total_length).

    `mesh` must ALREADY be Delaunay (after lawson_flip).

    Kruskal: go through the edges from shortest to longest and keep one
    only if it joins two different groups (that is, it makes no cycle).
    """
    # 1. Collect the points (each one only once)
    points = set()
    for triangle in mesh.triangles:
        for p in triangle["vertices"]:
            points.add(p)
    n = len(points)

    # 2. Prepare the candidate edges with their squared length
    candidates = []
    for p, q in delaunay_edges(mesh):
        weight = squared_distance(p, q)
        candidates.append((weight, p, q))

    # 3. Sort them from shortest to longest
    candidates.sort()

    # 4. Add the edges that do not make cycles
    groups = UnionFind(points)
    tree_edges = []
    total_length = 0.0

    for weight, p, q in candidates:
        if groups.union(p, q):
            tree_edges.append((p, q))
            total_length += math.sqrt(weight)

            # A tree with n vertices has exactly n - 1 edges
            if len(tree_edges) == n - 1:
                break

    if len(tree_edges) != n - 1:
        raise ValueError("The edges do not connect all the points.")

    return tree_edges, total_length


# ---------------------------------------------------------------
# Figure
# ---------------------------------------------------------------

def draw_part4(mesh, closest, tree_edges, filename=None):
    p, q, distance = closest
    figure, (left, right) = plt.subplots(1, 2, figsize=(12, 6))

    # In both plots, the triangulation in the background and the points
    for axis in (left, right):
        for a, b in delaunay_edges(mesh):
            axis.plot([a[0], b[0]], [a[1], b[1]], color="lightgray")
            axis.plot([a[0], b[0]], [a[1], b[1]], "ko", markersize=4)
        axis.set_aspect("equal")

    left.plot([p[0], q[0]], [p[1], q[1]], color="red", linewidth=3)
    left.set_title(f"P1: closest pair (d = {distance:.2f})")

    for a, b in tree_edges:
        right.plot([a[0], b[0]], [a[1], b[1]], color="blue", linewidth=2)
    right.set_title("P2: Euclidean minimum spanning tree")

    if filename:
        plt.savefig(filename, dpi=150, bbox_inches="tight")
    plt.show()


if __name__ == "__main__":
    from .delaunay_triangulation import TriangleMesh, initial_triangulation, lawson_flip

    # The 9 points used in Figures 2 to 5 of the report
    points = [(0, 0), (2, 6), (3, 3), (4, 1), (5, 8), (6, 5), (7, 2), (9, 7), (10, 0)]
    mesh = TriangleMesh()
    for t in initial_triangulation(points):
        mesh.add_triangle(*t)
    lawson_flip(mesh)

    closest = closest_pair(mesh)
    print("P1:", closest)

    tree_edges, total_length = euclidean_mst(mesh)
    print("P2 edges:", tree_edges)
    print("P2 total length:", total_length)

    draw_part4(mesh, closest, tree_edges, filename="part4.png")
