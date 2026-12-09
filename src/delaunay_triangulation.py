from collections import deque
# --- Provided geometric functions ---

def orient(a, b, c):
    ax, ay = a
    bx, by = b
    cx, cy = c
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)

def lift(p):
    x, y = p
    return (x, y, x*x + y*y)

def incircle(a, b, c, d):
    A, B, C, D = (lift(p) for p in (a, b, c, d))
    ux, uy, uz = (A[i] - D[i] for i in range(3))
    vx, vy, vz = (B[i] - D[i] for i in range(3))
    wx, wy, wz = (C[i] - D[i] for i in range(3))
    return (ux * (vy*wz - vz*wy)
            - uy * (vx*wz - vz*wx)
            + uz * (vx*wy - vy*wx))

def circumcenter(a, b, c):
    ax, ay = a
    ux, uy = b[0] - ax, b[1] - ay
    vx, vy = c[0] - ax, c[1] - ay
    det = ux * vy - uy * vx
    if det == 0:
        raise ValueError("Los puntos son colineales.")
    u2 = ux * ux + uy * uy
    v2 = vx * vx + vy * vy
    d = 2 * det
    ox = (u2 * vy - v2 * uy) / d
    oy = (v2 * ux - u2 * vx) / d
    return (ax + ox, ay + oy)


# --- Data structure for the triangulation ---

class TriangleMesh:
    def __init__(self):
        
        self.triangles = []
        self.edge_to_tris = {}   # edge -> indices of the triangles that contain it

    def _add_edges(self, t_idx):
        # Adds the 3 edges of triangle t_idx to the dictionary
        a, b, c = self.triangles[t_idx]['vertices']
        for p, q in ((a, b), (b, c), (c, a)):
            self.edge_to_tris.setdefault(make_edge(p, q), []).append(t_idx)

    def _remove_edges(self, t_idx):
        # Removes the 3 edges of triangle t_idx from the dictionary
        a, b, c = self.triangles[t_idx]['vertices']
        for p, q in ((a, b), (b, c), (c, a)):
            e = make_edge(p, q)
            self.edge_to_tris[e].remove(t_idx)
            if not self.edge_to_tris[e]:
                del self.edge_to_tris[e]

    def add_triangle(self, v1, v2, v3, n1=None, n2=None, n3=None):
        # Ensure positive orientation using orient()
        if orient(v1, v2, v3) < 0:
            v2, v3 = v3, v2
            n2, n3 = n3, n2
            
        tri = {
            'vertices': (v1, v2, v3),
            'neighbors': [n1, n2, n3]  # n_i is opposite vertex v_i
        }
        self.triangles.append(tri)
        self._add_edges(len(self.triangles) - 1)
        return len(self.triangles) - 1

    def find_adjacent_triangles(self, edge):
        
        # O(1): looks up the dictionary instead of scanning all the triangles
        return list(self.edge_to_tris.get(make_edge(*edge), []))

    def get_opposite_vertices(self, t_idx1, t_idx2):
        
        t1 = self.triangles[t_idx1]
        t2 = self.triangles[t_idx2]
        
        shared = set(t1['vertices']).intersection(set(t2['vertices']))
        if len(shared) != 2:
            return None # They do not share a valid edge
            
        op1 = [v for v in t1['vertices'] if v not in shared][0]
        op2 = [v for v in t2['vertices'] if v not in shared][0]
        return (op1, op2)

    def flip_diagonal(self, t_idx1, t_idx2):
        
        shared = set(self.triangles[t_idx1]['vertices']).intersection(
                   set(self.triangles[t_idx2]['vertices']))
        if len(shared) != 2:
            raise ValueError("Los triángulos no comparten una arista válida para hacer flip.")
            
        v1, v2 = list(shared)
        op = self.get_opposite_vertices(t_idx1, t_idx2)
        if not op:
            return False
        u1, u2 = op
        
        # Rebuild the two triangles with the new diagonal (u1, u2)
        # T1 becomes (v1, u2, u1) and T2 (v2, u1, u2), keeping the orientation
        t1_verts = (v1, u2, u1) if orient(v1, u2, u1) > 0 else (v1, u1, u2)
        t2_verts = (v2, u1, u2) if orient(v2, u1, u2) > 0 else (v2, u2, u1)
        
        # Update the adjacencies: remove the old edges and add the new ones
        self._remove_edges(t_idx1)
        self._remove_edges(t_idx2)
        self.triangles[t_idx1]['vertices'] = t1_verts
        self.triangles[t_idx2]['vertices'] = t2_verts
        self._add_edges(t_idx1)
        self._add_edges(t_idx2)
        
        return True
    
    
    


def initial_triangulation(points):
    """Triangulate the convex hull, then insert the remaining points."""
    if len(points) < 3:
        return []
    pts = sorted(set(points))
    lower = []
    for p in pts:
        while len(lower) >= 2 and orient(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)

    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and orient(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)

    hull = lower[:-1] + upper[:-1]
    hull_set = set(hull)

    triangles = []
    for i in range(1, len(hull) - 1):
        triangles.append((hull[0], hull[i], hull[i + 1]))

    for p in pts:
        if p in hull_set:
            continue

        for idx, (a, b, c) in enumerate(triangles):
            if orient(a, b, p) >= 0 and orient(b, c, p) >= 0 and orient(c, a, p) >= 0:
                on_edge = None
                for u, v in ((a, b), (b, c), (c, a)):
                    if orient(u, v, p) == 0:
                        on_edge = (u, v)
                        break

                if on_edge is not None:
                    u, v = on_edge
                    to_split = [i for i, t in enumerate(triangles) if u in t and v in t]
                    for i in reversed(to_split):
                        t = triangles.pop(i)
                        opp = [w for w in t if w != u and w != v][0]
                        t1 = (u, p, opp) if orient(u, p, opp) > 0 else (p, u, opp)
                        t2 = (p, v, opp) if orient(p, v, opp) > 0 else (v, p, opp)
                        triangles.append(t1)
                        triangles.append(t2)
                else:
                    triangles.pop(idx)
                    triangles.append((a, b, p))
                    triangles.append((b, c, p))
                    triangles.append((c, a, p))
                break

    return triangles


def plot_triangulation_flips(points, filename="delaunay_flips.png"):
    import matplotlib.pyplot as plt

    def get_all_edges(mesh):
        edges = set()
        for tri in mesh.triangles:
            a, b, c = tri['vertices']
            for u, v in ((a, b), (b, c), (c, a)):
                edges.add((u, v) if u < v else (v, u))
        return edges

    def is_illegal(mesh, edge):
        adj = mesh.find_adjacent_triangles(edge)
        if len(adj) != 2:
            return False
        t1, t2 = adj
        a, b, c = mesh.triangles[t1]['vertices']
        _, op2 = mesh.get_opposite_vertices(t1, t2)
        return incircle(a, b, c, op2) > 0


    mesh = TriangleMesh()
    for a, b, c in initial_triangulation(points):
        mesh.add_triangle(a, b, c)

    steps = []
    illegal_init = [e for e in get_all_edges(mesh) if is_illegal(mesh, e)]
    steps.append(("Initial Triangulation", [t['vertices'] for t in mesh.triangles], illegal_init, None))

    # The flips are done by lawson_flip; history stores the mesh after each flip
    history = []
    flip_count, incircle_tests = lawson_flip(mesh, history)
    print("Flips performed:", flip_count)
    print("In-circle tests:", incircle_tests)

    for i, (tris, new_edge) in enumerate(history):
        step_mesh = TriangleMesh()
        for a, b, c in tris:
            step_mesh.add_triangle(a, b, c)
        remaining_illegal = [e for e in get_all_edges(step_mesh) if is_illegal(step_mesh, e)]
        steps.append((f"After Flip {i + 1}", tris, remaining_illegal, new_edge))

    _, last_tris, _, last_new = steps[-1]
    steps[-1] = (f"Final Delaunay ({flip_count} flips)", last_tris, [], last_new)

    # Axis limits from the points (with a small margin)
    xs_all = [p[0] for p in points]
    ys_all = [p[1] for p in points]
    margin = 0.1 * max(max(xs_all) - min(xs_all), max(ys_all) - min(ys_all), 1)

    # 3. Draw all the steps in a single figure
    fig, axes = plt.subplots(1, len(steps), figsize=(4 * len(steps), 4.2))
    if len(steps) == 1:
        axes = [axes]

    for ax, (title, tris, illegal_edges, new_edge) in zip(axes, steps):
        for a, b, c in tris:
            xs = [a[0], b[0], c[0], a[0]]
            ys = [a[1], b[1], c[1], a[1]]
            ax.plot(xs, ys, color="#2c3e50", linewidth=1.4, zorder=1)

        for idx, (u, v) in enumerate(illegal_edges):
            ax.plot([u[0], v[0]], [u[1], v[1]], color="#e74c3c", linestyle="--",
                    linewidth=2.5, zorder=2, label="Illegal edge" if idx == 0 else None)

        if new_edge is not None:
            u, v = new_edge
            ax.plot([u[0], v[0]], [u[1], v[1]], color="#27ae60",
                    linewidth=2.8, zorder=3, label="Flipped edge")

        ax.scatter([p[0] for p in points], [p[1] for p in points],
                   color="#1f4e78", s=50, zorder=4)

        ax.set_title(title, fontsize=11, fontweight="bold")
        ax.set_aspect("equal")
        ax.set_xlim(min(xs_all) - margin, max(xs_all) + margin)
        ax.set_ylim(min(ys_all) - margin, max(ys_all) + margin)
        ax.grid(True, linestyle=":", alpha=0.4)
        if illegal_edges or new_edge is not None:
            ax.legend(loc="lower right", fontsize=8)

    plt.tight_layout()
    plt.savefig(filename, dpi=150)
    plt.show()


def make_edge(p1, p2):
    #returns an inderected edge in consistent order
    if p1<p2:
        return (p1, p2)
    else:
        return (p2, p1)
    #helps when storing the edges in the mesh to ensure that the set never treats 
    #the same edge as two separate items - in a mesh (p1, p2) is the same as 
    #(p2,p1)
    

    


    

def lawson_flip(mesh, history=None):
    #use lawsons flip edge algorihthm to be able to do initial trianglemesh
    queue=deque()
    in_queue=set()
    flips=0
    incircle_tests=0
    
    #all initial interior edges in the queue
    for triangle in mesh.triangles:
        v1, v2, v3 = triangle["vertices"]
        triangle_edges=[(v1,v2), (v2, v3), (v1, v3)]
        
        for raw_edge in triangle_edges:
            edge= make_edge(raw_edge[0], raw_edge[1])
            adjacent= mesh.find_adjacent_triangles(edge)
            
            #only the interior edges can be flipped
            if len(adjacent)==2 and edge not in in_queue:
                queue.append(edge)
                in_queue.add(edge)
                
    while len(queue)>0:
        edge=queue.popleft()
        in_queue.remove(edge)
        
        #verify that the edge stiñll exists and is shared by two
        #triangles
        adjacent=mesh.find_adjacent_triangles(edge)
        if len(adjacent)!=2:
            continue
        
        t1=adjacent[0]
        t2=adjacent[1]
        v_a, v_b = edge[0], edge[1]
        
        #get two opposite edges
        opposite=mesh.get_opposite_vertices(t1, t2)
        if opposite is None:
            continue
        u1, u2=opposite
        
        
        #make sure 4 points form strictly convex equilateral
        side_u = orient(v_a, v_b, u1) * orient(v_a, v_b, u2)
        side_v = orient(u1, u2, v_a) * orient(u1, u2, v_b)
        if side_u >= 0 or side_v >= 0:
            continue
        if orient(v_a, v_b, u1) > 0:
            test_val = incircle(v_a, v_b, u1, u2)
        else:
            test_val = incircle(v_b, v_a, u1, u2)
        incircle_tests += 1
        
        #If u2 lies strictly inside the circumcircle, flip the edge
        if test_val > 0:
            mesh.flip_diagonal(t1, t2)
            flips += 1
            
            #if a history list is given, save a copy of the mesh and the new edge
            if history is not None:
                history.append(([t["vertices"] for t in mesh.triangles], make_edge(u1, u2)))
            
            #re put back into queue the 4 points if they are interior
            quad_edges=[(v_a, u1),(u1, v_b),(v_b, u2),(u2, v_a)]
            
            for orig_quad_edge in quad_edges:
                clean_edge= make_edge(orig_quad_edge[0], orig_quad_edge[1]) #sorts teh tuples 
                                                    #(smaller, larger) so that when reading two tuples
                                                    #inverted treats them as the same rather than two
                                                    #different edges [(0,0), (1, 1) and (1, 1), (0, 0) 
                                                    #are the same when looking at edges but not for python]

                if len(mesh.find_adjacent_triangles(clean_edge))==2 and clean_edge not in in_queue:
                    queue.append(clean_edge)
                    in_queue.add(clean_edge)
                
    return flips, incircle_tests

        
def verify_triangulation(mesh, points):
    #verify that the representation of the triangulation is consistent
    used = set()
    total_area = 0
    for idx, triangle in enumerate(mesh.triangles):
        a, b, c = triangle["vertices"]
        assert orient(a, b, c) > 0 #every triangle is stored counter-clockwise
        total_area += orient(a, b, c)
        used.update((a, b, c))
        for p, q in ((a, b), (b, c), (c, a)):
            assert idx in mesh.edge_to_tris[make_edge(p, q)] #the dictionary knows the edge
            
    assert used == set(points) #every point is a vertex (and there are no others)
    
    for edge, tris in mesh.edge_to_tris.items():
        assert 1 <= len(tris) <= 2 #an edge belongs to 1 (border) or 2 (interior) triangles
    
    #the triangles cover the convex hull: their areas add up to the area of the hull
    pts = sorted(set(points))
    lower = []
    for p in pts:
        while len(lower) >= 2 and orient(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and orient(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]
    hull_area = sum(orient(hull[0], hull[i], hull[i + 1]) for i in range(1, len(hull) - 1))
    assert total_area == hull_area
    
    return True

        
def verify_delaunay(mesh, points):
    #verify no point lies inside circumcircle of other triangles
    for triangle in mesh.triangles:
        a, b, c = triangle["vertices"]
        
        #make sure points are counter-clockwise order
        if orient(a, b, c) < 0:
            b, c = c, b
            
        for p in points:
            if p!= a and p!=b and p!=c:
                assert incircle(a, b, c, p) <=0 #point p is inside circumcircle of a, b, c
                
    return True


if __name__ == "__main__":
    # Four points forming a diamond where (3, 1)-(-3, 1) is an illegal diagonal
    pts = [(0, 0), (3, 1), (0, 2), (-3, 1)]
    mesh = TriangleMesh()
    mesh.add_triangle((3, 1), (0, 2), (-3, 1))
    mesh.add_triangle((3, 1), (-3, 1), (0, 0))

    verify_triangulation(mesh, pts)
    flips, tests = lawson_flip(mesh)
    verify_triangulation(mesh, pts)
    verify_delaunay(mesh, pts)

    print("Flips performed:", flips)
    print("In-circle tests:", tests)
    print("Final triangles:", mesh.triangles)

    # Example with 8 well-spaced points that produces exactly 3 very clear flips
    sample_points = [
        (18, 71), (50, 57), (31, 18), (69, 13),
        (44, 32), (91, 73), (70, 90), (45, 76)
    ]
    plot_triangulation_flips(sample_points, "delaunay_flips.png")
