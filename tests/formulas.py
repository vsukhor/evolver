"""Formulas for the derivative cases: Evolver's text, the same in Python, and the points to
try, if not POINTS. See README.md."""
import math

POINTS = [(.81, .63, .57), (.47, .92, 1.13)]
PP, QQ = 1.7, -.6
DEFINITIONS = f"""parameter pp = {PP}
parameter qq = {QQ}
parameter one = 1
parameter two = 2
define aa real[3] = {{-1,2.5,4}}
define vertex attribute at real
method_instance mref method vertex_scalar_integral modulus 0.8
scalar_integrand: 0
quantity qref info_only modulus 1.5 method mref
quantity qt info_only method vertex_scalar_integral
scalar_integrand: 0
"""
# Commands at the start of the read section. An info_only quantity takes no target in a
# datafile, and a fixed one would need some vertex to move.
SETTINGS = "qt.target := 2.5\nqt.volconst := 0.75\nqt.tolerance := 0.002\n"
ZERO, NEGATIVE = (0, .63, .57), (-.5, .7, .8)

FORMULAS = {
    "algebra": [
        ("x+2*y-3*z", "x+2*y-3*z"), ("x*y*z", "x*y*z"), ("x/y/z", "x/y/z"),
        ("(x+y)/(z-2*x)", "(x+y)/(z-2*x)"), ("2/x-y/3", "2/x-y/3"),
        ("x^3*y^2-z^-2", "x**3*y**2-z**-2"), ("-(x-y)^4", "-(x-y)**4"),
        ("sqr(x*y+z)", "(x*y+z)**2"), ("sqrt(x*y+z)", "sqrt(x*y+z)"),
        ("1/sqrt(x^2+y^2+z^2)", "1/sqrt(x*x+y*y+z*z)")],
    "power": [
        ("x**2.5+y^(1/3)", "x**2.5+y**(1/3)"), ("(x+y)^z", "(x+y)**z"), ("2^(x*z)", "2**(x*z)"),
        ("(x*y)^(z*x)", "(x*y)**(z*x)"),
        ("x^two*y+z", "x*x*y+z", [ZERO, NEGATIVE]), ("(x*y)^one+z*z", "x*y+z*z", [ZERO, NEGATIVE]),
        ("x^(two+1)*y", "x**3*y", [ZERO, NEGATIVE]),
        ("(x*y+z)^(-1)", "1/(x*y+z)"), ("x*(y+2*z)^-1", "x/(y+2*z)"),
        ("(x+y*z)^(-one)", "1/(x+y*z)")],
    "functions": [
        ("sin(x*y)*cos(z)", "sin(x*y)*cos(z)"), ("tan(x*y+z/4)", "tan(x*y+z/4)"),
        ("asin(x*y/2)", "asin(x*y/2)"), ("acos(x*z/2)", "acos(x*z/2)"),
        ("atan(x*y-z)", "atan(x*y-z)"), ("atan2(x*y,z-3*x)", "atan2(x*y,z-3*x)"),
        ("sinh(x*y)", "sinh(x*y)"), ("cosh(x-y*z)", "cosh(x-y*z)"),
        ("tanh(x*y*z)", "tanh(x*y*z)"), ("asinh(x*y)", "asinh(x*y)"),
        ("acosh(1.5+x*y)", "acosh(1.5+x*y)"), ("atanh(x*y/2)", "atanh(x*y/2)"),
        ("exp(x*y-z)", "exp(x*y-z)"), ("log(x*y+z^2)", "log(x*y+z*z)"),
        ("(x*y)/(1+exp(z))-log(cosh(x-y))", "(x*y)/(1+exp(z))-log(cosh(x-y))")],
    "choices": [
        ("abs(x-3*y*z)", "abs(x-3*y*z)"), ("abs(x*y*z)", "abs(x*y*z)"),
        ("minimum(x*y,z*z)", "min(x*y,z*z)"), ("maximum(x*y,z*z)", "max(x*y,z*z)"),
        ("maximum(z*z,x*y)", "max(z*z,x*y)"),
        ("ceil(x*9)*x*y", "ceil(x*9)*x*y"), ("floor(y*9)*y*z", "floor(y*9)*y*z"),
        ("(7*x*x) % 2", "(7*x*x) % 2"), ("(5*x*y) imod 3 + x*z", "floor(5*x*y) % 3 + x*z"),
        ("(7*x) idiv 2 * x*y", "int(7*x/2)*x*y"),
        ("(x>y) ? x*x*y : y*y*z", "x*x*y if x > y else y*y*z"),
        ("(x<y) ? x*x*y : y*y*z", "x*x*y if x < y else y*y*z"),
        ("x>y ? x*x : (y>z ? y^3 : z^3)", "x*x if x > y else (y**3 if y > z else z**3)"),
        ("(x>=y and z<9)*x*y", "(x >= y and z < 9)*x*y"),
        ("(x<=y or z>9)*x*y", "(x <= y or z > 9)*x*y"),
        ("(not (x<=y))*x*z", "(not x <= y)*x*z"), ("(x!=y)*z*z+(x==x)*z*x", "z*z+z*x")],
    "elliptic": [
        ("ellipticK(x*y)", "F(pi/2,x*y)", [*POINTS, ZERO, NEGATIVE]),
        ("ellipticE(x*y)", "E(pi/2,x*y)", [*POINTS, ZERO, NEGATIVE]),
        ("incompleteEllipticF(z,x*y)", "F(z,x*y)", [*POINTS, ZERO, NEGATIVE, (.5, .6, 2.5)]),
        ("incompleteEllipticE(z,x*y)", "E(z,x*y)", [*POINTS, ZERO, NEGATIVE, (.5, .6, 2.5)])],
    "names": [
        ("pp*x^2*y+qq*z*x", "PP*x*x*y+QQ*z*x"), ("sin(pp*x+qq*y)", "sin(PP*x+QQ*y)"),
        ("at*x*y+at^2*z*z", ".7*x*y+.49*z*z"), ("aa[2]*x*y*z+aa[1]*z^2", "2.5*x*y*z-z*z"),
        ("x1*x2^2*x3", "x*y*y*z"), ("pi*x*y+e*z*z", "pi*x*y+e*z*z")],
    "indexed": [
        ("x[1]*x[2]^2", "x*y*y"), ("x[one]*x[one+1]*x[3]", "x*y*z")],
    # Values that do not depend on the coordinates: their derivatives are 0.
    "constants": [
        ("x*y*mref.modulus+qref.modulus*z*z", ".8*x*y+1.5*z*z"),
        ("qt.target*x+qt.volconst*y*y", "2.5*x+.75*y*y"), ("1000*qt.tolerance*x*z", "2*x*z"),
        ("string_curve_tolerance*x*y+ps_labelsize*z^3", "2*x*y+3*z**3")],
    # The functions compiled into Evolver, in userfunc.c.
    "built_in": [
        ("usr1*x", "16/(4+x*x+y*y+z*z)**2*x"), ("usr2*y+usr1", "(x*x+y*z+z**3)*y+16/(4+x*x+y*y+z*z)**2"),
        ("usr2^2", "(x*x+y*z+z**3)**2")],
}

# Fixed elements whose attributes the formulas of group "elements" use. They are not
# the vertex the formula is for, so these attributes are constants too. Elements are numbered
# in order when loaded, so "@k" stands for the k-th of these vertices or edges. Facets,
# lengths, areas and valences cannot be used in an integrand.
REFERENCE = {
    "vertices": "@1 .25 .5 0 fixed\n@2 1.25 .5 0 fixed\n@3 .25 2.5 0 fixed\n",
    "edges": "@1 @1 @2 fixed tension 0\n@2 @2 @3 fixed tension 0\n@3 @3 @1 fixed tension 0\n",
}
ELEMENTS = [
    ("vertex[@1].x*x*y", ".25*x*y"), ("vertex[@3].y^2*sin(x*y)", "6.25*sin(x*y)"),
    ("edge[@2].x*y*z+edge[@2].y*x*x", "-y*z+2*x*x"), ("edge[@3].z*x+edge[@1].x*z*z", "z*z"),
    ("vertex[@2].fixed*x*x*y", "x*x*y"),
    ("vertex[@1].x*vertex[@2].x*x+vertex[@3].y*y*z", ".3125*x+2.5*y*z")]
# Elements reached through another one, as in edge[3].vertex[2]
SUBTYPES = [("edge[@2].vertex[2].y*x*z", "2.5*x*z"), ("vertex[@1].edge[1].x*y*y", "y*y")]

# Functions defined in Evolver, for the formulas of group "calls", and the same in Python.
FUNCTIONS = """
function real product(real uu, real vv) { return uu^2*sin(vv); }
function real constant(real uu) { return 3; }
function real renamed(real uu, real vv)
{ local ss, tt; ss := uu*vv; tt := ss + uu/vv; ss := tt*tt - ss; return ss; }
function real assigned(real uu, real vv)
{ local ss; ss := uu; ss += vv*uu; ss *= vv + 2; ss -= uu*uu; ss /= 1 + vv*vv; return ss; }
function real branch(real uu, real vv)
{ if uu > vv then return uu*uu*vv; if uu*vv > 9 then { return 0; } else { vv := vv^3; };
  return vv*uu; }
function real power_sum(real uu, integer nn)
{ local ss, tt, kk; ss := 0; tt := 1;
  for ( kk := 0 ; kk < nn ; kk++ ) { tt *= uu; ss += tt/(kk+1); }; return ss; }
function real newton_root(real uu)
{ local rr, kk; rr := uu; kk := 0; while ( kk < 40 ) do { rr := (rr + uu/rr)/2; kk += 1; };
  return rr; }
function real jumps(real uu)
{ local kk, ss; ss := uu; for ( kk := 0 ; kk < 9 ; kk++ )
  { if kk < 3 then continue; ss *= uu + kk; if kk == 5 then break; }; return ss; }
function real do_loop(real uu)
{ local ss; ss := uu; do { ss := ss*uu + 1; if ss > 50 then break; } while ( ss < 4 ); return ss; }
function real factorial_like(real uu, integer nn)
{ if nn <= 0 then return uu; return (uu + nn)*factorial_like(uu*uu, nn - 1); }
function real matrix(real uu, real vv)
{ local mm; define mm real[2][3]; local ii; for ( ii := 1 ; ii <= 3 ; ii += 1 )
  { mm[1][ii] := uu^ii; mm[2][ii] := vv*ii; mm[2][ii] += uu; }; return mm[1][3]*mm[2][2] + mm[1][1]; }
function real sized(real uu, integer nn)
{ local mm; define mm real[nn]; local ii; mm[1] := uu; ii := 2;
  while ( ii <= nn ) do { mm[ii] := mm[ii-1]*uu + ii; ii += 1; }; return mm[nn]; }
function real parts(real uu, real vv)
{ local mm; define mm real[2][2]; local kk; define kk integer[2]; mm := uu; mm[2] *= vv;
  mm[1][2]++; kk := 2.7; kk[1] += uu; return mm[1][2]*mm[2][1]*kk[2] + kk[1]*uu; }
function real repeated(real uu) { local ss; ss := uu; { ss := ss*uu + 1; } 3; return ss; }
function real nested(real uu, real vv) { return product(uu, renamed(uu, vv)) + pp*product(vv, uu); }
function real globals_read(real uu) { return aa[2]*uu^2 + qq*uu; }
function real counted(real uu) { calls += 1; return uu*uu*uu; }
function real no_return(real uu) { uu := uu*uu; }
"""


def product(u, v):
    return u ** 2 * math.sin(v)


def renamed(u, v):
    return (u * v + u / v) ** 2 - u * v


def assigned(u, v):
    return ((u + v * u) * (v + 2) - u * u) / (1 + v * v)


def branch(u, v):
    return u * u * v if u > v else v ** 3 * u


def power_sum(u, n):
    return sum(u ** (k + 1) / (k + 1) for k in range(n))


def jumps(u):
    return u * (u + 3) * (u + 4) * (u + 5)


def do_loop(u):
    s = u
    while True:
        s = s * u + 1
        if s > 50 or not s < 4:
            return s


def factorial_like(u, n):
    return u if n <= 0 else (u + n) * factorial_like(u * u, n - 1)


def matrix(u, v):
    return u ** 3 * (2 * v + u) + u


def parts(u, v):
    return (u + 1) * u * v * 2 + (2 + math.floor(u)) * u


def repeated(u):
    return ((u * u + 1) * u + 1) * u + 1


def sized(u, n):
    s = u
    for i in range(2, n + 1):
        s = s * u + i
    return s


CALLS = [
    ("product(x*y,z)", "product(x*y,z)"), ("x*product(x*y,product(x,z))-z*z",
                                           "x*product(x*y,product(x,z))-z*z"),
    ("constant(x*y)*x*y", "3*x*y"), ("product(pp,2)*x*y+z^2", "product(PP,2)*x*y+z*z"),
    ("renamed(x+z,y)", "renamed(x+z,y)"), ("assigned(x*z,y)", "assigned(x*z,y)"),
    ("branch(x,y*z)", "branch(x,y*z)"), ("branch(x-1,y)", "branch(x-1,y)"),
    ("power_sum(x*y,5)+y*z", "power_sum(x*y,5)+y*z"), ("newton_root(x*y+z)", "sqrt(x*y+z)"),
    ("jumps(x*y)", "jumps(x*y)"), ("do_loop(x+y*z)", "do_loop(x+y*z)"),
    ("factorial_like(x*y*z,3)", "factorial_like(x*y*z,3)"), ("matrix(x*y,z)", "matrix(x*y,z)"),
    ("sized(x*y+z,4)", "sized(x*y+z,4)"), ("parts(x*y,z)", "parts(x*y,z)"),
    ("repeated(x*y)+z", "repeated(x*y)+z"),
    ("nested(x,y*z)", "product(x,renamed(x,y*z))+PP*product(y*z,x)"),
    ("globals_read(x*y)*z", "(2.5*(x*y)**2+QQ*x*y)*z"), ("counted(x*z)*y", "(x*z)**3*y"),
    ("no_return(x*y)*z", "(x*y)**2*z")]

# Groups whose quantities are defined by command after the surface is loaded: functions only
# exist then, and in a datafile "length" and "area" are not attributes.
COMMAND_GROUPS = {"calls": CALLS, "elements": ELEMENTS, "subtypes": SUBTYPES}


def simpson(f, end, steps=200):
    h = end / steps
    return h / 3 * sum((1 if i in (0, steps) else 4 if i % 2 else 2) * f(i * h)
                       for i in range(steps + 1))


NAMES = {**{k: v for k, v in vars(math).items() if k[0] != "_"}, "PP": PP, "QQ": QQ,
         **{f.__name__: f for f in (product, renamed, assigned, branch, power_sum, jumps, do_loop,
                                    factorial_like, matrix, sized, parts,
                                    repeated)},
         "F": lambda phi, m: simpson(lambda t: 1 / math.sqrt(1 - m * math.sin(t) ** 2), phi),
         "E": lambda phi, m: simpson(lambda t: math.sqrt(1 - m * math.sin(t) ** 2), phi)}


def derivatives(python, point):
    """Gradient and Hessian by central differences of sixth order."""
    code = compile(python, python, "eval")

    def value(p):
        return eval(code, {**NAMES, "x": p[0], "y": p[1], "z": p[2]})

    def slope(f, i, h=2e-3):
        def at(p):
            f1, f2, f3 = (f([*p[:i], p[i] + k * h, *p[i + 1:]]) - f([*p[:i], p[i] - k * h, *p[i + 1:]])
                          for k in (1, 2, 3))
            return (45 * f1 - 9 * f2 + f3) / (60 * h)
        return at

    slopes = [slope(value, i) for i in range(3)]
    return ([s(list(point)) for s in slopes],
            [[slope(s, j)(list(point)) for j in range(3)] for s in slopes])


def solve(matrix, right):
    n = len(right)
    rows = [[*row, r] for row, r in zip(matrix, right)]
    for i in range(n):
        k = max(range(i, n), key=lambda k: abs(rows[k][i]))
        rows[i], rows[k] = rows[k], rows[i]
        for k in range(n):
            if k != i:
                t = rows[k][i] / rows[i][i]
                rows[k] = [u - t * v for u, v in zip(rows[k], rows[i])]
    return [rows[i][n] / rows[i][i] for i in range(n)]


def gradient_hessian(f, point, h=2e-3):
    """Gradient and Hessian of f, a function of a list of any length, by central differences
    of sixth order."""
    def slope(g, i):
        def at(p):
            def moved(k):
                return g([*p[:i], p[i] + k * h, *p[i + 1:]]) - g([*p[:i], p[i] - k * h, *p[i + 1:]])
            return (45 * moved(1) - 9 * moved(2) + moved(3)) / (60 * h)
        return at
    slopes = [slope(f, i) for i in range(len(point))]
    return ([s(list(point)) for s in slopes],
            [[slope(s, j)(list(point)) for j in range(len(point))] for s in slopes])


# Compound quantities: an energy that is a formula in the values of method instances, as
# Evolver's text and the same in Python, with m1 and m2 for the values.
COMPOUND = [
    ("m1.value", "m1"), ("m1.value^2/2", "m1**2/2"), ("sin(m2.value)", "sin(m2)"),
    ("m1.value*m2.value", "m1*m2"), ("(m1.value+m2.value)^2/4", "(m1+m2)**2/4"),
    ("m1.value^2/2+sin(m2.value)+m1.value*m2.value", "m1**2/2+sin(m2)+m1*m2")]
