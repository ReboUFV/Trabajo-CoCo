from collections import deque
# --- Funciones geométricas proporcionadas ---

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


# --- Estructura de Datos para la Triangulación ---

class TriangleMesh:
    def __init__(self):
        
        self.triangles = []

    def add_triangle(self, v1, v2, v3, n1=None, n2=None, n3=None):
        # Asegurar orientación positiva usando orient()
        if orient(v1, v2, v3) < 0:
            v2, v3 = v3, v2
            n2, n3 = n3, n2
            
        tri = {
            'vertices': (v1, v2, v3),
            'neighbors': [n1, n2, n3]  # n_i es opuesto al vértice v_i
        }
        self.triangles.append(tri)
        return len(self.triangles) - 1

    def find_adjacent_triangles(self, edge):
        
        v_a, v_b = edge
        adjacent_indices = []
        for idx, tri in enumerate(self.triangles):
            verts = tri['vertices']
            if v_a in verts and v_b in verts:
                adjacent_indices.append(idx)
        return adjacent_indices

    def get_opposite_vertices(self, t_idx1, t_idx2):
        
        t1 = self.triangles[t_idx1]
        t2 = self.triangles[t_idx2]
        
        shared = set(t1['vertices']).intersection(set(t2['vertices']))
        if len(shared) != 2:
            return None # No comparten una arista válida
            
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
        
        # Reconstruir los dos triángulos con la nueva diagonal (u1, u2)
        # T1 pasa a tener (v1, u2, u1) y T2 (v2, u1, u2) manteniendo orientación
        t1_verts = (v1, u2, u1) if orient(v1, u2, u1) > 0 else (v1, u1, u2)
        t2_verts = (v2, u1, u2) if orient(v2, u1, u2) > 0 else (v2, u2, u1)
        
        self.triangles[t_idx1]['vertices'] = t1_verts
        self.triangles[t_idx2]['vertices'] = t2_verts
        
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

    for p in points:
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


def make_edge(p1, p2):
    #returns an inderected edge in consistent order
    if p1<p2:
        return (p1, p2)
    else:
        return (p2, p1)
    #helps when storing the edges in the mesh to ensure that the set never treats 
    #the same edge as two separate items - en un mesh (p1, p2) es lo mismo que 
    #(p2,p1)
    

    


    

def lawson_flip(mesh):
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

    flips, tests = lawson_flip(mesh)
    verify_delaunay(mesh, pts)

    print("Flips performed:", flips)
    print("In-circle tests:", tests)
    print("Final triangles:", mesh.triangles)
