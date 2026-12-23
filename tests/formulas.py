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
"""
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
        ("x^(two+1)*y", "x**3*y", [ZERO, NEGATIVE])],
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
}


def simpson(f, end, steps=200):
    h = end / steps
    return h / 3 * sum((1 if i in (0, steps) else 4 if i % 2 else 2) * f(i * h)
                       for i in range(steps + 1))


NAMES = {**{k: v for k, v in vars(math).items() if k[0] != "_"}, "PP": PP, "QQ": QQ,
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
    rows = [[*row, r] for row, r in zip(matrix, right)]
    for i in range(3):
        k = max(range(i, 3), key=lambda k: abs(rows[k][i]))
        rows[i], rows[k] = rows[k], rows[i]
        for k in range(3):
            if k != i:
                t = rows[k][i] / rows[i][i]
                rows[k] = [u - t * v for u, v in zip(rows[k], rows[i])]
    return [rows[i][3] / rows[i][i] for i in range(3)]
