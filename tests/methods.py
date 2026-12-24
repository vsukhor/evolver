"""Surfaces and quantity methods for the method cases of run.py: each method's forces against the
slope of its energy, and its Hessian against the change of its forces. See README.md."""
import math

# A direction for every free vertex, in Evolver's terms
DIRECTION = ("sin(3*vv.id+1)", "cos(5*vv.id)", "sin(7*vv.id+2)")
COORDS = "xyz"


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


def ball(head):
    """An icosahedron with lumps, all free. A weak spring to the origin keeps the Hessian
    regular, since moving the whole surface changes nothing else."""
    p = (1 + 5 ** .5) / 2
    corners = [(-1, p, 0), (1, p, 0), (-1, -p, 0), (1, -p, 0), (0, -1, p), (0, 1, p),
               (0, -1, -p), (0, 1, -p), (p, 0, -1), (p, 0, 1), (-p, 0, -1), (-p, 0, 1)]
    triangles = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4),
                 (11, 10, 2), (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8),
                 (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    vertices = []
    for k, c in enumerate(corners):
        r = (1 + 0.15 * math.sin(3 * k + 1)) / math.sqrt(sum(v * v for v in c))
        vertices.append(f"{k + 1} " + " ".join(f"{v * r:.6g}" for v in c))
    spring = ("quantity spring energy method vertex_scalar_integral global\n"
              "scalar_integrand: 0.5*(x^2+y^2+z^2)\n")
    return _numbered(head + spring, vertices,
                     *_faces([tuple(v + 1 for v in t) for t in triangles]))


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


SURFACES = {"sheet": (sheet, 3), "ball": (ball, 3), "curve": (curve, 3),
            "plane_curve": (plane_curve, 2), "circle": (circle, 3)}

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
# Steps for differences; 1e-6 if not given. On the circle the vertices leave the constraint a
# little, which makes the error of the difference proportional to the step.
STEPS = {"circle": 1e-5}
# Cases that must be refused, with the error: methods for curves in the plane on a space
# curve, and sq_gaussian_curv_cyl, which was never written.
REFUSED = {"curve_sqcurve2_string": 6122, "curve_sq_mean_curv_cyl": 6122,
           "plane_curve_sq_gaussian_curv_cyl": 6123, "plane_curve_sq_gaussian_curv_cyl_h_zero": 6123}
# gap_energy is for vertices on the constraint, so they move along it.
DIRECTIONS = {"circle": ("-vv.y*sin(3*vv.id+1)", "vv.x*sin(3*vv.id+1)", "0")}


def script(setup, dim, direction, h, eps):
    """Forces at the start, the energy a little way either side along direction, and the forces
    a little way either side along the step of hessian. Lines start with @@."""
    free = "foreach vertex vv where not fixed do"
    numbers = " ".join(["%.17g"] * dim)

    def show(tag):
        return (f'{free} printf "@@{tag} %d {numbers}\\n",vv.id,'
                + ",".join(f"vv.v_force[{k + 1}]" for k in range(dim)) + "\n")

    def put(value):
        return f"{free} {{ " + " ".join(f"vv.{COORDS[k]} := {value(k)};" for k in range(dim)) + " }\n"
    return ("define vertex attribute x0 real[3]\ndefine vertex attribute sd real[3]\n" + setup
            + f"{free} {{ " + " ".join(f"vv.x0[{k + 1}] := vv.{COORDS[k]};" for k in range(dim)) + " }\n"
            + "hessian_normal off\nm 0\ng\n" + show("F0")
            + f'{free} printf "@@D %d {numbers}\\n",vv.id,' + ",".join(direction[:dim]) + "\n"
            + put(lambda k: f"vv.x0[{k + 1}]+{h}*{direction[k]}")
            + 'recalc\nprintf "@@EP %.17g\\n",total_energy\n'
            + put(lambda k: f"vv.x0[{k + 1}]-{h}*{direction[k]}")
            + 'recalc\nprintf "@@EM %.17g\\n",total_energy\n'
            + put(lambda k: f"vv.x0[{k + 1}]") + 'recalc\nprintf "@@HESSIAN\\n"\nhessian\n'
            + 'printf "@@STEPPED\\n"\n'
            + f"{free} {{ " + " ".join(f"vv.sd[{k + 1}] := vv.{COORDS[k]}-vv.x0[{k + 1}];"
                                       for k in range(dim)) + " }\n"
            + put(lambda k: f"vv.x0[{k + 1}]+{eps}*vv.sd[{k + 1}]") + "g\n" + show("FP")
            + put(lambda k: f"vv.x0[{k + 1}]-{eps}*vv.sd[{k + 1}]") + "g\n" + show("FM"))
