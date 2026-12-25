"""Surfaces and quantity methods for the method cases of run.py: each method's forces against the
slope of its energy, and its Hessian against the change of its forces. See README.md."""
import math

# A direction for every free vertex, in Evolver's terms
DIRECTION = ("sin(3*vv.id+1)", "cos(5*vv.id)", "sin(7*vv.id+2)", "cos(4*vv.id+3)")


def coords(dim):
    """Evolver's names of the coordinates; in four dimensions w would be a command."""
    return "xyz" if dim <= 3 else [f"x{k + 1}" for k in range(dim)]


def _numbered(head, vertices, edges, faces=()):
    text = head + "vertices\n" + "\n".join(vertices) + "\nedges\n" + "\n".join(edges) + "\n"
    return text + ("faces\n" + "\n".join(faces) + "\n" if faces else "")


def _faces(triangles):
    """Edges and facets for triangles given by vertex numbers."""
    edges, lines = {}, []

    def edge(a, b):
        if (b, a) in edges:
            return -edges[b, a]
        if (a, b) not in edges:
            edges[a, b] = len(edges) + 1
            lines.append(f"{edges[a, b]} {a} {b}")
        return edges[a, b]
    faces = [f"{i} " + " ".join(str(edge(t[j], t[(j + 1) % 3])) for j in range(3))
             for i, t in enumerate(triangles, 1)]
    return lines, faces


def sheet(head, n=4):
    """A curved square of n x n squares with its rim fixed."""
    number, vertices, triangles = {}, [], []
    for i in range(n + 1):
        for j in range(n + 1):
            number[i, j] = len(number) + 1
            x, y = i / n, j / n
            z = 0.25 * math.sin(math.pi * x) * math.sin(math.pi * y) + 0.05 * x * y
            rim = i in (0, n) or j in (0, n)
            vertices.append(f"{number[i, j]} {x:.6g} {y:.6g} {z:.6g}{' fixed' if rim else ''}")
    for i in range(n):
        for j in range(n):
            a, b, c, d = number[i, j], number[i + 1, j], number[i + 1, j + 1], number[i, j + 1]
            triangles += [(a, b, c), (a, c, d)] if (i + j) % 2 else [(a, b, d), (b, c, d)]
    return _numbered(head, vertices, *_faces(triangles))


# The triangles of an icosahedron, by corner
BALL = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4),
        (11, 10, 2), (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8),
        (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]


def ball(head):
    """An icosahedron with lumps, all free. A weak spring to the origin keeps the Hessian
    regular, since moving the whole surface changes nothing else."""
    p = (1 + 5 ** .5) / 2
    corners = [(-1, p, 0), (1, p, 0), (-1, -p, 0), (1, -p, 0), (0, -1, p), (0, 1, p),
               (0, -1, -p), (0, 1, -p), (p, 0, -1), (p, 0, 1), (-p, 0, -1), (-p, 0, 1)]
    vertices = []
    for k, c in enumerate(corners):
        r = (1 + 0.15 * math.sin(3 * k + 1)) / math.sqrt(sum(v * v for v in c))
        vertices.append(f"{k + 1} " + " ".join(f"{v * r:.6g}" for v in c))
    spring = ("quantity spring energy method vertex_scalar_integral global\n"
              "scalar_integrand: 0.5*(x^2+y^2+z^2)\n")
    return _numbered(head + spring, vertices,
                     *_faces([tuple(v + 1 for v in t) for t in BALL]))


def simplex_ball(head):
    """The ball in the simplex model: facets as lists of vertices."""
    text = ball(head)
    start, _, rest = text.partition("vertices\n")
    vertices = rest.partition("edges\n")[0]
    return ("simplex_representation\n" + start + "vertices\n" + vertices + "faces\n"
            + "\n".join(f"{i} {a + 1} {b + 1} {c + 1}" for i, (a, b, c) in enumerate(BALL, 1)) + "\n")


# Constraints whose energies are vector fields integrated along the edges on them, one edge on
# both. Their vertices are not on the constraints, so the formulas are never used.
EDGE_ENERGY = ("constraint 1\nformula: x^2+y^2+z^2 = 100\nenergy:\ne1: y*z+1\ne2: x^2\ne3: x*y\n"
               "constraint 2\nformula: x = 10\nenergy:\ne1: z^2\ne2: x*z\ne3: 1+y\n")


def simplex_edged_ball(head):
    """The simplex ball with some edges on a constraint with an energy integral, so that edges add
    to the energy. In the simplex model edges carry only constraint and quantity integrals; a
    density on them is ignored."""
    return simplex_ball(head + EDGE_ENERGY).replace(
        "faces\n", "edges\n1 1 12 constraint 1\n2 12 6 constraint 1\n3 6 1 constraint 1\n"
        "4 2 9 constraints 1 2\nfaces\n")


def simplex_curve(head, n=8):
    """A wavy space curve in the simplex model (surface dimension 1), its ends fixed."""
    vertices = [f"{k + 1} {k / n:.6g} {0.3 * math.sin(2 * k / n + 0.5):.6g} {0.2 * math.cos(3 * k / n):.6g}"
                + (" fixed" if k in (0, n) else "") for k in range(n + 1)]
    return ("simplex_representation\nsurface_dimension 1\n" + head + "vertices\n" + "\n".join(vertices)
            + "\nfaces\n" + "\n".join(f"{k} {k} {k + 1}" for k in range(1, n + 1)) + "\n")


def curve(head, n=8):
    """An open space curve with its ends fixed."""
    vertices = [f"{k + 1} {k / n:.6g} {0.3 * math.sin(3 * k / n):.6g} "
                f"{0.2 * (k / n) ** 2 + 0.1 * math.sin(5 * k / n):.6g}" + (" fixed" if k in (0, n) else "")
                for k in range(n + 1)]
    return _numbered("string\n" + head, vertices, [f"{k} {k} {k + 1}" for k in range(1, n + 1)])


def plane_curve(head, n=8):
    """An open curve in the plane, above the x axis, with its ends fixed."""
    vertices = [f"{k + 1} {k / n:.6g} {1 + 0.3 * math.sin(3 * k / n) + 0.1 * (k / n) ** 2:.6g}"
                + (" fixed" if k in (0, n) else "") for k in range(n + 1)]
    return _numbered("string\nspace_dimension 2\n" + head, vertices,
                     [f"{k} {k} {k + 1}" for k in range(1, n + 1)])


def circle(head, n=10):
    """A closed curve on a convex circular constraint, for gap_energy."""
    vertices = []
    for k in range(n):
        t = 2 * math.pi * k / n * (1 + 0.1 * math.sin(k))
        vertices.append(f"{k + 1} {math.cos(t):.12f} {math.sin(t):.12f} 0 constraint 1")
    return _numbered("string\ngap_constant 1.5\nconstraint 1 convex\nformula: x^2+y^2 = 1\n" + head,
                     vertices, [f"{k} {k} {k % n + 1} constraint 1" for k in range(1, n + 1)])


def torus_layers(head, n=3):
    """Two wavy layers across the unit cube of a torus, the body between them. Edges run from
    a corner of the grid to the next one in x, y or both, so their wraps are + or *."""
    def vertex(layer, i, j):
        return layer * n * n + (i % n) * n + j % n + 1
    vertices = []
    for layer, base in ((0, 0.3), (1, 0.7)):
        for i in range(n):
            for j in range(n):
                x, y = i / n, j / n
                z = base + 0.06 * math.sin(2 * math.pi * x + layer) * math.cos(2 * math.pi * y + 1)
                vertices.append(f"{vertex(layer, i, j)} {x:.6g} {y:.6g} {z:.6g}")
    edges = []

    def edge(layer, i, j, di, dj):
        wraps = ("+" if di and i == n - 1 else "*") + " " + ("+" if dj and j == n - 1 else "*")
        edges.append(f"{len(edges) + 1} {vertex(layer, i, j)} {vertex(layer, i + di, j + dj)} "
                     f"{wraps} *")
        return len(edges)
    h, v, d = {}, {}, {}
    for layer in (0, 1):
        for i in range(n):
            for j in range(n):
                h[layer, i, j] = edge(layer, i, j, 1, 0)
                v[layer, i, j] = edge(layer, i, j, 0, 1)
                d[layer, i, j] = edge(layer, i, j, 1, 1)
    faces, body = [], []
    for layer in (0, 1):
        for i in range(n):
            for j in range(n):
                for loop in ((h[layer, i, j], v[layer, (i + 1) % n, j], -d[layer, i, j]),
                             (d[layer, i, j], -h[layer, i, (j + 1) % n], -v[layer, i, j])):
                    faces.append(f"{len(faces) + 1} " + " ".join(map(str, loop)))
                    body.append(len(faces) if layer else -len(faces))
    return ("torus\nperiods\n1 0 0\n0 1 0\n0 0 1\n" + head + "vertices\n" + "\n".join(vertices)
            + "\nedges\n" + "\n".join(edges) + "\nfaces\n" + "\n".join(faces)
            + "\nbodies\n1 " + " ".join(map(str, body)) + "\n")


def torus_curve(head, n=8):
    """A wavy curve across the unit square of a torus in the plane."""
    vertices = [f"{k + 1} {k / n:.6g} {0.5 + 0.1 * math.sin(2 * math.pi * k / n + 1):.6g}"
                for k in range(n)]
    edges = [f"{k + 1} {k + 1} {(k + 1) % n + 1} {'+' if k == n - 1 else '*'} *" for k in range(n)]
    return ("string\nspace_dimension 2\ntorus\nperiods\n1 0\n0 1\n" + head + "vertices\n"
            + "\n".join(vertices) + "\nedges\n" + "\n".join(edges) + "\n")


def unit_ball(head):
    """The icosahedron on the unit sphere, its vertices on a constraint that keeps them there."""
    p = (1 + 5 ** .5) / 2
    corners = [(-1, p, 0), (1, p, 0), (-1, -p, 0), (1, -p, 0), (0, -1, p), (0, 1, p),
               (0, -1, -p), (0, 1, -p), (p, 0, -1), (p, 0, 1), (-p, 0, -1), (-p, 0, 1)]
    vertices = []
    for k, c in enumerate(corners):
        # turned a little away from the symmetric places, which are critical points
        c = (c[0] + 0.1 * math.sin(3 * k), c[1] + 0.1 * math.cos(2 * k), c[2] + 0.07 * k / 12)
        r = math.sqrt(sum(v * v for v in c))
        vertices.append(f"{k + 1} " + " ".join(f"{v / r:.15f}" for v in c) + " constraint 1")
    return _numbered("constraint 1\nformula: x^2+y^2+z^2 = 1\n" + head, vertices,
                     *_faces([tuple(v + 1 for v in t) for t in BALL]))


def sphere_curve(head, n=8, radius=2):
    """An open curve on a sphere of radius 2, wandering north of the equator, its ends fixed."""
    vertices = []
    for k in range(n + 1):
        lon, lat = 1.5 * k / n, 0.4 + 0.25 * math.sin(3 * k / n) + 0.1 * (k / n) ** 2
        x = (radius * math.cos(lat) * math.cos(lon), radius * math.cos(lat) * math.sin(lon),
             radius * math.sin(lat))
        vertices.append(f"{k + 1} " + " ".join(f"{v:.15f}" for v in x) + " constraint 1"
                        + (" fixed" if k in (0, n) else ""))
    return _numbered(f"string\nconstraint 1\nformula: x^2+y^2+z^2 = {radius ** 2}\n" + head, vertices,
                     [f"{k} {k} {k + 1} constraint 1" for k in range(1, n + 1)])


def sheet_4d(head, n=3):
    """The curved sheet in four dimensions, its fourth coordinate another bump."""
    text = sheet(head, n)
    start, _, rest = text.partition("vertices\n")
    vertices, _, after = rest.partition("edges\n")
    lines = []
    for line in vertices.splitlines():
        parts = line.split()
        x, y = float(parts[1]), float(parts[2])
        parts.insert(4, f"{0.15 * math.sin(2 * x + 1) * y * (1 - y) * x * (1 - x) * 4:.6g}")
        lines.append(" ".join(parts))
    return "space_dimension 4\n" + start + "vertices\n" + "\n".join(lines) + "\nedges\n" + after



# The built-in symmetry groups: the text that declares one, its action on a point as Evolver
# encodes its elements, the codes to search when composing, and elements for vertices to start
# in. Parameters are set away from their defaults. rotate and flip_rotate turn clockwise.
def _torus_code(a=0, b=0, c=0):
    return (a & 31) | ((b & 31) << 6) | ((c & 31) << 12)


def _field(w, i):
    f = (w >> (6 * i)) & 31
    return f - 32 if f & 16 else f


def _turn(p, angle):
    c, s = math.cos(angle), math.sin(angle)
    return [c * p[0] - s * p[1], s * p[0] + c * p[1], *p[2:]]


def _rotate(n, power, flip=False):
    def act(w, p):
        q = _turn(p, -2 * math.pi * power * w / n)
        return [q[0], q[1], -q[2] if flip and w % 2 else q[2]]
    return act


def _cube(w, p):
    q = [p[i] * (-1 if w >> i & 1 else 1) for i in range(3)]
    for _ in range((w >> 3) & 3):
        q = [q[2], q[0], q[1]]
    return [q[1], q[0], q[2]] if w & 32 else q


def _cubelat(w, p):
    q = _cube(w & 63, p)
    return [q[i] + _field(w >> 6, i) for i in range(3)]


def _xyz(w, p):
    w = ((-2 * w if w < 0 else w) + 1) % 3 - 1
    return [p[2], p[0], p[1]] if w == 1 else [p[1], p[2], p[0]] if w == -1 else list(p)


def _screw(w, p):
    q = _turn(p, math.radians(50) * w)
    return [q[0], q[1], p[2] + 1.5 * w]


def _quarter_turn(w, p):
    q = [p[0] + _field(w, 0), p[1] + _field(w, 1)]
    for _ in range(_field(w, 2) % 4):
        q = [-q[1], q[0]]
    return [q[0], q[1], p[2] + 1.7 * _field(w, 2)]


_TRANSLATIONS = [_torus_code(a, b, c) for a in range(-3, 4) for b in range(-3, 4)
                 for c in range(-3, 4)]
SYMMETRY = {
    "rotate": ("parameter rotation_order = 6\n", _rotate(6, 1), range(-3, 3), [0, 1, -1, 2, 3]),
    "rotate_power": ("parameter rotation_order = 5\nparameter generator_power = 2\n",
                     _rotate(5, 2), range(-2, 3), [0, 1, -2, 2]),
    "flip_rotate": ("parameter rotation_order = 6\n", _rotate(6, 1, True), range(-3, 3),
                    [0, 1, -1, 2, 3]),
    "cubocta": ("", _cube, [w for w in range(64) if (w >> 3) & 3 != 3], [0, 5, 14, 43, 50, 7, 33]),
    "xyz": ("", _xyz, range(-1, 2), [0, 1, -1]),
    "cubelat": ("", _cubelat, [pg + (t << 6) for t in _TRANSLATIONS for pg in range(64)
                               if (pg >> 3) & 3 != 3],
                [0, 5 + (_torus_code(1, 0, 0) << 6), 43, 14 + (_torus_code(0, -1, 1) << 6), 33]),
    "central_symmetry": ("", lambda w, p: [-c for c in p] if w else list(p), [0, 1], [0, 1]),
    "screw_symmetry": ("parameter screw_height = 1.5\nparameter screw_angle = 50\n", _screw,
                       range(-4, 5), [0, 1, -1, 2]),
    "quarter_turn": ("parameter quarter_turn_period = 1.7\n", _quarter_turn,
                     [_torus_code(a, b, c) for a in range(-4, 5) for b in range(-4, 5)
                      for c in range(-7, 8)],
                     [0, _torus_code(0, 0, 1), _torus_code(1, 0, -1), _torus_code(0, -1, 2),
                      _torus_code(1, 1, 0), _torus_code(-1, 0, 3)]),
}
# Points to tell elements apart; none is fixed by any element but the identity
_PROBES = [(0.31, 0.52, 0.73), (-0.47, 0.19, 0.61), (0.23, -0.71, -0.37)]


def _same(p, q):
    return max(abs(a - b) for a, b in zip(p, q)) < 1e-9


def symmetry_code(group, mapping):
    """The code of the element of group that acts on points as mapping does."""
    act, codes = SYMMETRY[group][1], SYMMETRY[group][2]
    want = [mapping(p) for p in _PROBES]
    for c in codes:
        if all(_same(act(c, p), q) for p, q in zip(_PROBES, want)):
            return c
    raise ValueError(f"no element of {group} found")


def symmetric_sheet(group):
    """The curved sheet, moved away from the axes and planes of the groups, with each vertex
    kept in a frame of its own: vertex v at h_v^-1 of its place and edge u -> v wrapped by
    h_u^-1 h_v. Every facet is then a copy of the sheet's own, moved by an element of the group,
    so the energy of area, for one, is that of the plain sheet; the forces and the Hessian come
    through the pullbacks of the group."""
    declare, act, _, starts = SYMMETRY[group]
    offset = (0.37, 0.21, 0.29)

    def make(head):
        text = sheet(head)
        start, _, rest = text.partition("vertices\n")
        vertices, _, rest = rest.partition("edges\n")
        edges, _, faces = rest.partition("faces\n")
        frame, lines = {}, []
        for line in vertices.splitlines():
            parts = line.split()
            v = int(parts[0])
            frame[v] = h = starts[(3 * v + v // 4) % len(starts)]
            place = [float(c) + o for c, o in zip(parts[1:4], offset)]
            inverse = _code(group, (h,))
            parts[1:4] = [f"{c:.15g}" for c in act(inverse, place)]
            lines.append(" ".join(parts))
        wrapped = []
        for line in edges.splitlines():
            k, a, b = map(int, line.split()[:3])
            code = _code(group, (frame[a], frame[b]))
            wrapped.append(f"{k} {a} {b} wrap {code}")
        return (declare + start + f'symmetry_group "{group.replace("_power", "")}"\n'
                + "vertices\n" + "\n".join(lines) + "\nedges\n" + "\n".join(wrapped)
                + "\nfaces\n" + faces)
    return make


_CODES = {}


def _code(group, pair):
    """The code of h^-1 for pair (h,), or of h_u^-1 h_v for pair (h_u, h_v)."""
    if (group, pair) not in _CODES:
        act = SYMMETRY[group][1]
        if len(pair) == 1:
            _CODES[group, pair] = symmetry_code(group, lambda p: _undo(act, pair[0], p))
        else:
            _CODES[group, pair] = symmetry_code(group, lambda p: _undo(act, pair[0], act(pair[1], p)))
    return _CODES[group, pair]


def _undo(act, h, p):
    """h^-1 applied to p, the element being one of the group's isometries."""
    # Every element here is affine: p -> L p + t with L orthogonal, so h^-1(p) = L^T (p - t).
    t = act(h, [0.0, 0.0, 0.0])
    cols = [[a - b for a, b in zip(act(h, e), t)] for e in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
    d = [a - b for a, b in zip(p, t)]
    return [sum(cols[i][j] * d[j] for j in range(3)) for i in range(3)]


SURFACES = {"sheet": (sheet, 3), "ball": (ball, 3), "curve": (curve, 3),
            "plane_curve": (plane_curve, 2), "circle": (circle, 3),
            "torus_layers": (torus_layers, 3), "torus_curve": (torus_curve, 2),
            "simplex_ball": (simplex_ball, 3), "unit_ball": (unit_ball, 3),
            "simplex_edged_ball": (simplex_edged_ball, 3), "simplex_curve": (simplex_curve, 3),
            "sphere_curve": (sphere_curve, 3), "sheet_4d": (sheet_4d, 4),
            **{f"sym_{g}": (symmetric_sheet(g), 3) for g in SYMMETRY}}

# The elastic methods read these facet attributes. The unstrained shape of a facet is its
# starting shape made 10% smaller.
ELASTIC_ATTRIBUTES = """define facet attribute poisson_ratio real
define facet attribute form_factors real[3]
define facet attribute SVK_lambda real
define facet attribute SVK_mu real
define facet attribute SVK_alpha real
define facet attribute SVK_theta real
define facet attribute neo_lambda real
define facet attribute neo_mu real
define facet attribute elastic_coeff real[6]
define facet attribute elastic_basis real[2][2]
"""


def _side_dot(a, b):
    def side(k, c):
        return f"(ff.vertex[{k + 1}].{c}-ff.vertex[1].{c})"
    return "(" + "+".join(f"{side(a, c)}*{side(b, c)}" for c in "xyz") + ")"


ELASTIC_SETUP = (
    "foreach facet ff do { ff.poisson_ratio := 0.3; "
    f"ff.form_factors[1] := 0.81*{_side_dot(1, 1)}; ff.form_factors[2] := 0.81*{_side_dot(1, 2)}; "
    f"ff.form_factors[3] := 0.81*{_side_dot(2, 2)}; "
    "ff.SVK_lambda := 1.2; ff.SVK_mu := 0.8; ff.SVK_alpha := 0.1; ff.SVK_theta := 0.2; "
    "ff.neo_lambda := 1.2; ff.neo_mu := 0.8; ff.elastic_coeff[1] := 2; ff.elastic_coeff[2] := 0.7; "
    "ff.elastic_coeff[3] := 0.1; ff.elastic_coeff[4] := 1.5; ff.elastic_coeff[5] := 0.2; "
    "ff.elastic_coeff[6] := 0.9; ff.elastic_basis[1][1] := 1; ff.elastic_basis[1][2] := 0; "
    "ff.elastic_basis[2][1] := 0.3; ff.elastic_basis[2][2] := 1 }\nrecalc\n")
ELASTIC = ["linear_elastic", "linear_elastic_B", "general_linear_elastic", "relaxed_elastic",
           "relaxed_elastic1", "relaxed_elastic2", "relaxed_elastic_A", "relaxed_elastic1_A",
           "relaxed_elastic2_A", "dirichlet_elastic", "SVK_elastic", "neo_hookean"]
CURVATURE = ["dihedral_hooke", "mean_curvature_integral", "mean_curvature_integral_A",
             "gauss_curvature_integral", "star_gauss_curvature"]
HOOKE = ["hooke_energy", "hooke2_energy", "hooke3_energy"]
MARK = ("define edge attribute sqcurve_string_mark integer\n",
        "set edge sqcurve_string_mark 1 where id % 3 != 0\nrecalc\n")
H_ZERO = "parameter h_zero = 0.4\n"
# Methods without a Hessian, for which hessian must stop with an error
NO_HESSIAN = {"gauss_curvature_integral", "sqcurve2_string", "gap_energy", "square_curvature"}


def _method(name, head="", setup=""):
    return (head + f"quantity probe energy method {name} global\n", setup)


# name: (surface, text before the vertices, commands after loading, method or built-in energy)
CASES = {
    **{f"sheet_{m}": ("sheet", *_method(m), m) for m in HOOKE + CURVATURE},
    **{f"sheet_{m}": ("sheet", *_method(m, ELASTIC_ATTRIBUTES, ELASTIC_SETUP), m) for m in ELASTIC},
    **{f"ball_{m}": ("ball", *_method(m), m)
       for m in ["hooke_energy", "hooke3_energy", "sq_gauss_curvature", "circle_willmore"]
       + CURVATURE},
    **{f"ball_{m}": ("ball", *_method(m, ELASTIC_ATTRIBUTES, ELASTIC_SETUP), m) for m in ELASTIC},
    # Rest lengths are the lengths when first evaluated; stretched, the edges are not at rest.
    **{f"ball_{m}_stretched": ("ball", *_method(m, "", "recalc\nset vertex x 1.1*x\n"
                                                    "set vertex y 1.1*y\nset vertex z 1.1*z\nrecalc\n"), m)
       for m in HOOKE},
    **{f"ball_square_curvature_{mode or 'plain'}": ("ball", "square_curvature 1\n",
                                                    (f"{mode} on\n" if mode else "") + "recalc\n",
                                                    "square_curvature")
       for mode in ("", "kusner", "conf_edge", "normal_curvature", "effective_area")},
    **{f"curve_{m}": ("curve", *_method(m), m)
       for m in HOOKE + ["sqcurve_string", "sqcurve3_string"]},
    "curve_sqcurve_string_marked": ("curve", *_method("sqcurve_string_marked", *MARK),
                                    "sqcurve_string_marked"),
    **{f"plane_curve_{m}{'_h_zero' if h else ''}": ("plane_curve", *_method(m, h), m)
       for m in ["sqcurve_string", "sqcurve2_string", "sqcurve3_string", "sq_mean_curv_cyl",
                 "sq_gaussian_curv_cyl"] for h in ("", H_ZERO)},
    "plane_curve_sqcurve_string_marked": ("plane_curve", *_method("sqcurve_string_marked", *MARK),
                                          "sqcurve_string_marked"),
    # Methods for curves in the plane, on a space curve: refused, or right
    **{f"curve_{m}": ("curve", *_method(m), m) for m in ["sqcurve2_string", "sq_mean_curv_cyl"]},
    "circle_gap_energy": ("circle", *_method("gap_energy"), "gap_energy"),
}
# Integral methods, in every model they allow. Sliding a midpoint or an inner point of a
# Lagrange element along the surface hardly changes such an integral, which makes the Hessian
# nearly singular, so these surfaces get a spring to the origin like the ball's, but stronger.
MODELS = {"linear": "", "quadratic": "quadratic\n", "lagrange2": "lagrange 2\n",
          "lagrange3": "lagrange 3\n"}
INTEGRALS = {
    "edge_scalar_integral": "scalar_integrand: x^2+y*z+0.3*x*y*z\n",
    "edge_vector_integral": "vector_integrand:\nq1: y*z\nq2: x^2\nq3: x*y*z+z^2\n",
    "edge_general_integral": "scalar_integrand: (1+x^2+y*z)*sqrt(x4^2+x5^2+x6^2)\n",
    "facet_scalar_integral": "scalar_integrand: x^2+y*z+0.3*x*y*z\n",
    "facet_vector_integral": "vector_integrand:\nq1: y*z\nq2: x^2\nq3: x*y*z+z^2\n",
    "facet_2form_integral": "form_integrand:\nq1: x*y\nq2: z^2\nq3: x+y*z\n",
    "facet_general_integral": "scalar_integrand: (1+x^2+y*z)*sqrt(x4^2+x5^2+x6^2)\n",
}
STIFF = ("quantity stiff energy method vertex_scalar_integral global\n"
         "scalar_integrand: 2*(x^2+y^2+z^2)\n")
STIFF_2D = STIFF.replace("+z^2", "")
CASES.update({
    **{f"curve_{m}_{model}": ("curve", STIFF + f"quantity probe energy method {m} global\n"
                              + INTEGRALS[m], MODELS[model] + "recalc\n", m)
       for m in INTEGRALS if m.startswith("edge") for model in MODELS},
    **{f"{s}_{m}_{model}": (s, (STIFF if s == "sheet" else "")
                            + f"quantity probe energy method {m} global\n" + INTEGRALS[m],
                            MODELS[model] + "recalc\n", m)
       for s in ("sheet", "ball") for m in INTEGRALS if m.startswith("facet") for model in MODELS
       # facet_2form_integral is refused in the quadratic model, as its manual entry says
       if (m, model) != ("facet_2form_integral", "quadratic")},
    **{f"torus_layers_facet_torus_volume_{model}":
       ("torus_layers", STIFF + "quantity probe energy method facet_torus_volume global\n",
        MODELS[model] + "recalc\n", "facet_torus_volume") for model in MODELS},
    **{f"torus_curve_edge_torus_area_{model}":
       ("torus_curve", STIFF_2D + "quantity probe energy method edge_torus_area global\n",
        MODELS[model] + "recalc\n", "edge_torus_area") for model in MODELS},
    **{f"plane_curve_edge_area_{model}":
       ("plane_curve", STIFF_2D + "quantity probe energy method edge_area global\n",
        MODELS[model] + "recalc\n", "edge_area") for model in MODELS},
    # In the simplex model; Lagrange order 2 and 3 use lagrange_k_vector_integral()
    **{f"simplex_ball_simplex_k_vector_integral_{model}":
       ("simplex_ball", "quantity probe energy method simplex_k_vector_integral global\n"
        "k_vector_order 2\n" + INTEGRALS["facet_vector_integral"], MODELS[model] + "recalc\n",
        "simplex_k_vector_integral") for model in ("linear", "lagrange2", "lagrange3")},
})
# Methods no test evaluated before (second edition of the testing gaps, target 1)
STAR = ["star_sq_mean_curvature", "star_eff_area_sq_mean_curvature", "star_normal_sq_mean_curvature",
        "star_perp_sq_mean_curvature"]
FORM_SQ = "form_integrand:\nq1: x*y+1\nq2: z^2+0.5\nq3: x+y*z\n"
HI_D = "scalar_integrand: (1+x1^2+x2*x3)*sqrt(x4^2+x5^2+x6^2)\n"
HI_D_4D = "scalar_integrand: (1+x1^2+x2*x4)*sqrt(x5^2+x6^2+x7^2+x8^2+x9^2+x10^2)\n"
CASES.update({
    # On the sheet, star_normal_sq_mean_curvature divides by F.N, which is near 0 at the rim,
    # where the area gradient lies nearly in the sheet; the manual warns of this.
    **{f"{s}_{m}": (s, *_method(m), m) for s in ("ball", "sheet") for m in STAR
       if (s, m) != ("sheet", "star_normal_sq_mean_curvature")},
    # h_zero, prescribed mean curvature, is used by these two only
    **{f"ball_{m}_h_zero": ("ball", *_method(m, H_ZERO), m) for m in STAR[2:]},
    **{f"{s}_{m}_{model}": (s, (STIFF if s == "sheet" else "") + f"quantity probe energy method {m} global\n",
                            MODELS[model] + "recalc\n", m)
       for s in ("sheet", "ball") for m in ("facet_area_u", "density_facet_area_u")
       for model in ("linear", "quadratic")},
    **{f"{s}_area_square": (s, *_method("area_square"), "area_square") for s in ("sheet", "ball")},
    "ball_wulff_energy": ("ball", *_method("wulff_energy", 'wulff "OCTA.WLF"\n'), "wulff_energy"),
    "unit_ball_spherical_area": ("unit_ball", *_method("spherical_area"), "spherical_area"),
    "unit_ball_johndust": ("unit_ball", *_method("johndust"), "johndust"),
    **{f"sphere_curve_{m}": ("sphere_curve", *_method(m), m)
       for m in ("spherical_arc_length", "spherical_arc_area_n", "spherical_arc_area_s")},
    **{f"plane_curve_circular_arc_area_{model}":
       ("plane_curve", STIFF_2D + "quantity probe energy method circular_arc_area global\n",
        MODELS[model] + "recalc\n", "circular_arc_area") for model in ("linear", "quadratic")},
    "sheet_facet_2form_sq_integral": ("sheet", "quantity probe energy method facet_2form_sq_integral "
                                      "global\n" + FORM_SQ, "", "facet_2form_sq_integral"),
    **{f"sheet_facet_general_hi_d_integral_{model}":
       ("sheet", STIFF + "quantity probe energy method facet_general_hi_d_integral global\n" + HI_D,
        MODELS[model] + "recalc\n", "facet_general_hi_d_integral") for model in ("linear", "quadratic")},
    "sheet_4d_facet_general_hi_d_integral": (
        "sheet_4d", "quantity probe energy method facet_general_hi_d_integral global\n" + HI_D_4D,
        "", "facet_general_hi_d_integral"),
    "simplex_ball_simplex_vector_integral": (
        "simplex_ball", "quantity probe energy method simplex_vector_integral global\n"
        + INTEGRALS["facet_vector_integral"], "", "simplex_vector_integral"),
    "sheet_bouzidi": ("sheet", *_method("bouzidi"), "bouzidi"),
    # The simplex model's own energies and forces, without named quantities. hessian converts
    # the surface to named quantities first: the model's own Hessian code cannot be reached.
    # A free curve's Hessian is nearly singular along it, so the curve gets the spring.
    **{f"{s}_area": (s, STIFF if s == "simplex_curve" else "", "", "area")
       for s in ("simplex_ball", "simplex_edged_ball", "simplex_curve")},
})
# The sheet in each built-in symmetry group: area, in both models, and methods that see the
# vertices of an edge, of a facet, and around a vertex.
CASES.update({
    **{f"sym_{g}_area_{model}": (f"sym_{g}", STIFF if model == "quadratic" else "",
                                 MODELS[model] + "recalc\n", "area")
       for g in SYMMETRY for model in ("linear", "quadratic")},
    **{f"sym_{g}_{m}": (f"sym_{g}", f"quantity probe energy method {m} global\n"
                        + INTEGRALS.get(m, ""), "", m)
       for g in SYMMETRY for m in ("edge_length", "facet_vector_integral", "mean_curvature_integral")},
})
# Integrands using element values that stay put as the vertices move: attributes, indexed
# attributes, density, original, colors and constraint flags (third edition of the testing
# gaps, target 3). Values that move with the vertices are warned about; see run.py.
ELEMENT_VALUES = ("define facet attribute fa real[2]\ndefine vertex attribute va real[3]\n"
                  "define edge attribute ea integer[2]\nboundary 1 parameters 1\n"
                  "x1: p1\nx2: 0\nx3: 100\nconstraint 1\nformula: z = 100\n")
ELEMENT_SETUP = ("set facet fa[2] 1+0.1*id\nset vertex va[3] 2-0.05*id\nset edge ea[1] 3+id\n"
                 "set facet density 1+0.02*id\nset edge density 1+0.03*id\n"
                 "set facet color 2\nset facet backcolor 4\n")
ELEMENT_INTEGRALS = {
    "facet_scalar_integral": "scalar_integrand: (fa[2]+0.1*original+0.2*density+0.01*color"
                             "+0.02*backcolor+0.3*fixed)*z^2+x*y\n",
    "vertex_scalar_integral": "scalar_integrand: (va[3]+0.5*(on_constraint 1)+0.4*(on_boundary 1)"
                              "+0.3*(hit_constraint 1)+0.2*fixed)*z^2+x\n",
    "edge_scalar_integral": "scalar_integrand: (ea[1]+0.2*density+0.3*(on_constraint 1))*z^2+x*y\n",
    "edge_vector_integral": "vector_integrand:\nq1: ea[1]*y*z\nq2: x^2\nq3: (1+density)*x*y\n",
    "facet_vector_integral": "vector_integrand:\nq1: fa[2]*y*z\nq2: (1+original)*x^2\n"
                             "q3: density*x*y*z\n",
}
CASES.update({
    f"sheet_{m}_element_values_{model}": (
        "sheet", ELEMENT_VALUES + STIFF + f"quantity probe energy method {m} global\n"
        + ELEMENT_INTEGRALS[m], MODELS[model] + ELEMENT_SETUP + "recalc\n", m)
    for m in ELEMENT_INTEGRALS for model in ("linear", "quadratic", "lagrange2")
})
NO_HESSIAN |= {"area_square", "wulff_energy", "spherical_area", "johndust", "facet_2form_sq_integral"}
# Cases without a Hessian, beyond the methods in NO_HESSIAN: simplex_k_vector_integral has one
# only in the Lagrange model.
NO_HESSIAN_CASES = {"simplex_ball_simplex_k_vector_integral_linear"}
# Steps for differences; 1e-6 if not given. On the circle the vertices leave the constraint a
# little, which makes the error of the difference proportional to the step.
# Surfaces on a sphere about the origin; see script.
RADIAL = {"unit_ball", "sphere_curve"}
STEPS = {"circle": 1e-5, "unit_ball": 1e-5, "sphere_curve": 1e-6}
# Cases that must be refused, with the error: methods for curves in the plane on a space
# curve, and sq_gaussian_curv_cyl, which was never written.
REFUSED = {"curve_sqcurve2_string": 6122, "curve_sq_mean_curv_cyl": 6122, "sheet_bouzidi": 6120,
           "plane_curve_sq_gaussian_curv_cyl": 6123, "plane_curve_sq_gaussian_curv_cyl_h_zero": 6123}
# gap_energy is for vertices on the constraint, so they move along it. On the spheres, the
# direction is the position crossed with the usual one, so tangent to the sphere.
_A = DIRECTION
_TANGENT = (f"vv.y*{_A[2]}-vv.z*{_A[1]}", f"vv.z*{_A[0]}-vv.x*{_A[2]}", f"vv.x*{_A[1]}-vv.y*{_A[0]}")
DIRECTIONS = {"circle": ("-vv.y*sin(3*vv.id+1)", "vv.x*sin(3*vv.id+1)", "0"),
              "unit_ball": _TANGENT, "sphere_curve": _TANGENT}


def script(setup, dim, direction, h, eps, radial=False):
    """Forces at the start, the energy a little way either side along direction, and the forces
    a little way either side along the step of hessian. Lines start with @@. With radial, the
    vertices are on a sphere about the origin, onto which hessian projects its step along the
    radius; the step itself, tangent to the sphere at the start, is then recovered exactly, and the start and the step
    are shown too."""
    free = "foreach vertex vv where not fixed do"
    numbers = " ".join(["%.17g"] * dim)
    COORDS = coords(dim)

    def show(tag):
        return (f'{free} printf "@@{tag} %d {numbers}\\n",vv.id,'
                + ",".join(f"vv.v_force[{k + 1}]" for k in range(dim)) + "\n")

    def put(value):
        return f"{free} {{ " + " ".join(f"vv.{COORDS[k]} := {value(k)};" for k in range(dim)) + " }\n"
    size = max(dim, 3)
    return (f"define vertex attribute x0 real[{size}]\ndefine vertex attribute sd real[{size}]\n" + setup
            + f"{free} {{ " + " ".join(f"vv.x0[{k + 1}] := vv.{COORDS[k]};" for k in range(dim)) + " }\n"
            + "hessian_normal off\nm 0\ng\n" + show("F0")
            + f'{free} printf "@@D %d {numbers}\\n",vv.id,' + ",".join(direction[:dim]) + "\n"
            + put(lambda k: f"vv.x0[{k + 1}]+{h}*({direction[k]})")
            + 'recalc\nprintf "@@EP %.17g\\n",total_energy\n'
            + put(lambda k: f"vv.x0[{k + 1}]-{h}*({direction[k]})")
            + 'recalc\nprintf "@@EM %.17g\\n",total_energy\n'
            + put(lambda k: f"vv.x0[{k + 1}]") + 'recalc\nprintf "@@HESSIAN\\n"\nhessian\n'
            + 'printf "@@STEPPED\\n"\n'
            + (f"{free} {{ " + "step_scale := (" + "+".join(f"vv.x0[{k + 1}]^2" for k in range(dim)) + ")/("
               + "+".join(f"vv.{COORDS[k]}*vv.x0[{k + 1}]" for k in range(dim)) + "); "
               if radial else f"{free} {{ ")
            + " ".join(f"vv.sd[{k + 1}] := vv.{COORDS[k]}{'*step_scale' if radial else ''}-vv.x0[{k + 1}];"
                       for k in range(dim)) + " }\n"
            + (f'{free} printf "@@X %d {numbers} {numbers}\\n",vv.id,'
               + ",".join([f"vv.x0[{k + 1}]" for k in range(dim)] + [f"vv.sd[{k + 1}]" for k in range(dim)])
               + "\n" if radial else "")
            + put(lambda k: f"vv.x0[{k + 1}]+{eps}*vv.sd[{k + 1}]") + "g\n" + show("FP")
            + put(lambda k: f"vv.x0[{k + 1}]-{eps}*vv.sd[{k + 1}]") + "g\n" + show("FM"))


# Eigenvalues with linear_metric, which makes them approximate those of the smooth problem:
# for normal motion of a flat unit square film with its rim fixed, those of -Laplace,
# pi^2*(j^2+k^2); for a straight string of length 1 with its ends fixed, (k*pi)^2. The rim
# edges are fixed as well, so that their midpoints are. Quadratic and Lagrange order 2 must give
# exactly the eigenvalues of P2 finite elements on the same triangulation, computed
# independently with the consistent mass matrix; order 3 must lie above the smooth ones and
# at least twice as close to them.
FIX_RIM = ("foreach edge ee where (ee.vertex[1].x == ee.vertex[2].x and (ee.vertex[1].x == 0 "
           "or ee.vertex[1].x == 1)) or (ee.vertex[1].y == ee.vertex[2].y and "
           "(ee.vertex[1].y == 0 or ee.vertex[1].y == 1)) do fix ee\n")


def line(head, n=2):
    """A straight string from (0,0) to (1,0) with its ends fixed."""
    return _numbered("string\nspace_dimension 2\n" + head,
                     [f"{k + 1} {k / n:.6g} 0" + (" fixed" if k in (0, n) else "") for k in range(n + 1)],
                     [f"{k} {k} {k + 1}" for k in range(1, n + 1)])


EIGEN = {  # name: (datafile, commands before the model changes, smooth, P2 on this mesh)
    "film": (sheet("", 2), "set vertex z 0\n" + FIX_RIM,
             [math.pi ** 2 * s for s in (2, 5, 5, 8)],
             [19.9413346435, 57.3110700087, 57.3110700087, 120.0]),
    "string": (line(""), "", [(math.pi * k) ** 2 for k in (1, 2, 3)],
               [9.943846796, 40.0, 128.72281987]),
}
EIGEN_MODELS = {"quadratic": "quadratic\n", "lagrange2": "lagrange 2\n", "lagrange3": "lagrange 3\n"}
