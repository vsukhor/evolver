"""Small surfaces for the editing and popping cases, and a check of a surface that shares no
code with Evolver. See README.md."""
import collections, math, re


class Builder:
    """Collects vertices, edges and faces, and writes them as a datafile."""

    def __init__(self, head=""):
        self.head, self.points, self.edges, self.faces, self.bodies = head, [], [], [], []
        self.index = {}

    def point(self, *xyz, more="fixed"):
        self.points.append((xyz, more))
        return len(self.points)

    def edge(self, a, b, more=""):
        """Number of the edge from a to b, negative if it is stored the other way."""
        if (b, a) in self.index:
            return -self.index[b, a]
        if (a, b) not in self.index:
            self.edges.append((a, b, more))
            self.index[a, b] = len(self.edges)
        return self.index[a, b]

    def face(self, corners, more="", rim=""):
        """rim goes on edges that do not exist yet."""
        sides = [self.edge(a, b, rim) for a, b in zip(corners, corners[1:] + corners[:1])]
        self.faces.append((sides, more))
        return len(self.faces)

    def text(self):
        def rows(items):
            return "".join(f"{i} {item}\n" for i, item in enumerate(items, 1))

        def words(values):
            return " ".join(map(str, values))

        text = self.head + "vertices\n" + rows(f"{words(p)} {more}" for p, more in self.points)
        text += "edges\n" + rows(f"{a} {b} {more}" for a, b, more in self.edges)
        text += "faces\n" + rows(f"{words(sides)} {more}" for sides, more in self.faces)
        if self.bodies:
            text += "bodies\n" + rows(words(b) for b in self.bodies)
        return text


def cone(solid):
    """Films from the centre to each edge of a polyhedron, and a body behind each face. All
    films meet at one vertex, the last one."""
    points, faces = solid
    b = Builder()
    for p in points:
        b.point(*p)
    centre = b.point(0, 0, 0, more="")
    films = {}
    for face in faces:
        body = [b.face(list(face), "fixed", "fixed")]
        for x, y in zip(face, face[1:] + face[:1]):
            if (x, y) in films:
                body.append(-films[x, y])
            else:
                films[y, x] = b.face([centre, y, x])
                body.append(films[y, x])
        b.bodies.append(body)
    return b.text()


CUBE = ([(x, y, z) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)],
        [[1, 2, 4, 3], [5, 7, 8, 6], [1, 5, 6, 2], [3, 4, 8, 7], [1, 3, 7, 5], [2, 6, 8, 4]])
TETRAHEDRON = ([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)],
               [[1, 2, 3], [1, 3, 4], [1, 4, 2], [2, 4, 3]])
OCTAHEDRON = ([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
              [[1, 3, 5], [3, 2, 5], [2, 4, 5], [4, 1, 5],
               [3, 1, 6], [2, 3, 6], [4, 2, 6], [1, 4, 6]])


def prism(n, height=1.0):
    angles = [2 * math.pi * k / n for k in range(n)]
    points = [(math.cos(a), math.sin(a), z) for z in (-height, height) for a in angles]
    sides = [[k + 1, (k + 1) % n + 1, (k + 1) % n + 1 + n, k + 1 + n] for k in range(n)]
    return points, [list(range(n, 0, -1)), list(range(n + 1, 2 * n + 1)), *sides]


def book(n):
    """n films on one edge, edge 1, with a body between each two."""
    b = Builder()
    low, high = b.point(0, 0, -1), b.point(0, 0, 1)
    b.edge(low, high)
    rim = [[b.point(math.cos(a), math.sin(a), z) for z in (-1, 1)]
           for a in (2 * math.pi * k / n for k in range(n))]
    for down, up in rim:
        b.face([low, high, up, down], "", "fixed")
    for k in range(n):
        (d1, u1), (d2, u2) = rim[k], rim[(k + 1) % n]
        shell = [b.face(f, "fixed", "fixed") for f in
                 ([high, u1, u2], [low, d2, d1], [d1, d2, u2, u1])]
        b.bodies.append(shell + [-(k + 1), (k + 1) % n + 1])
    return b.text()


def capped_films(feet, tops):
    """Two films from vertex 7 on the floor z = 0, each a fan over feet[k], tops[k], feet[k+1]
    (points 1-4 on the floor, 5-6 above), closed into a body by a fixed cap; each body is open
    only on the floor."""
    b = Builder("constraint 1\nformula: z = 0\n")
    for p in feet:
        b.point(*p, more="fixed constraint 1")
    for p in tops:
        b.point(*p)
    centre = b.point(0, 0, 0, more="constraint 1")
    for k in range(1, 5):
        b.edge(centre, k, "constraint 1")
    for first, top in ((1, 5), (3, 6)):
        film = [b.face([centre, first, top], "", "fixed"), b.face([centre, top, first + 1], "", "fixed")]
        b.bodies.append(film + [b.face([first, first + 1, top], "fixed", "fixed")])
    return b.text()

def on_sphere(angle, z=0.0):
    a, r = math.radians(angle), math.sqrt(1 - z * z)
    return math.cos(a) * r, math.sin(a) * r, z


def wall_cone(points, arcs, walls="", centre=()):
    """Films from the origin, the last vertex, to arcs between points; a point is its position
    and the constraints it is on, which the edge to it is on as well."""
    def on(constraints):
        return "constraint " + ",".join(map(str, constraints)) if constraints else ""

    b = Builder(walls)
    for p, constraints in points:
        b.point(*p, more="fixed " + on(constraints))
    c = b.point(0, 0, 0, more=on(centre))
    for i, (_, constraints) in enumerate(points, 1):
        b.edge(c, i, on(constraints))
    for x, y in arcs:
        b.face([c, x, y], "", "fixed")
    return b.text()


def prism_pair(flip=False, turn=0, bodies=(True, True)):
    """Two triangular prisms, 0.1 apart, and the area and volumes to expect if facet 1 of the
    first is merged with facet 9 of the second, which faces it. flip and turn change the
    orientation and first vertex of facet 9."""
    b = Builder()
    for side in (-1, 1):
        points = [b.point(side * x, math.cos(a) * (1.1 if side > 0 else 1), math.sin(a), more="")
                  for x in (1.05, 0.05) for a in map(math.radians, (90, 200, 320))]
        far, near = points[:3], points[3:]
        facing = near if side < 0 else near[::-1]
        if side > 0:
            facing = facing[turn:] + facing[:turn]
            if flip:
                facing = facing[::-1]
        body = [b.face(facing) * (-1 if flip and side > 0 else 1),
                b.face(far[::-1] if side < 0 else far)]
        for i in range(3):
            j = (i + 1) % 3
            quad = [far[i], far[j], near[j], near[i]][::-side]
            body += [b.face([quad[0], quad[1], quad[2]]), b.face([quad[0], quad[2], quad[3]])]
        b.bodies.append(body)
    corners = [[b.edges[abs(s) - 1][s < 0] for s in sides] for sides, _ in b.faces]
    shells, wanted = b.bodies, {}
    b.bodies = [body for body, keep in zip(b.bodies, bodies) if keep]
    for first, kept, moved in ((1, (4, 5, 6), (10, 11, 12)), (9, (10, 11, 12), (4, 5, 6))):
        where = [p for p, _ in b.points]
        for k, m in zip(kept, moved):
            where[m - 1] = where[k - 1]
        area = sum(triangle(*(where[v - 1] for v in c))[0]
                   for i, c in enumerate(corners, 1) if i != 10 - first)
        volume = sum(math.copysign(1, f) * triangle(*(where[v - 1] for v in corners[abs(f) - 1]))[1]
                     for body, keep in zip(shells, bodies) if keep for f in body)
        wanted[first] = area, volume
    return b.text(), wanted


def triangle(p, q, r):
    """Area, and volume of the cone from the origin."""
    u, w = [b - a for a, b in zip(p, q)], [b - a for a, b in zip(p, r)]
    normal = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
    return math.sqrt(sum(x * x for x in normal)) / 2, sum(x * y for x, y in zip(normal, p)) / 6


def wheel(n):
    """String model: n fixed spokes in a ring, meeting at the last vertex."""
    b = Builder("space_dimension 2\nstring\n")
    for k in range(n):
        b.point(math.cos(2 * math.pi * k / n), math.sin(2 * math.pi * k / n))
    hub = b.point(0, 0, more="")
    for k in range(1, n + 1):
        b.edge(hub, k)
    for k in range(n):
        b.face([hub, k + 1, (k + 1) % n + 1], "", "fixed")
        b.bodies.append([k + 1])
    return b.text()



def odd4(lift=0.5, gap=45):
    """A solid for cone(): four triple points on the equator of the unit sphere, with two cells
    of two sides (from 0 to gap degrees, and from 180 to 180+gap) and two of four. Popping the
    centre of its cone needs the ODD4CONE case."""
    def unit(p):
        r = math.sqrt(sum(c * c for c in p))
        return tuple(c / r for c in p)

    corners = [on_sphere(0), on_sphere(gap), on_sphere(180), on_sphere(180 + gap)]
    bends = [unit(on_sphere(a, z)) for a in (gap / 2, 180 + gap / 2) for z in (lift, -lift)]
    return corners + bends, [[6, 2, 5, 1], [8, 4, 7, 3], [1, 5, 2, 3, 7, 4], [4, 8, 3, 2, 6, 1]]


def two_films(angle, n=4, inner=""):
    """Two films from fixed wires at height 1/tan(angle/2) down to one line of n edges on the
    floor z = 0, where they meet at the given angle (degrees); inner goes on their other edges.
    Their area is 4/sin(angle/2)."""
    b = Builder("constraint 1\nformula: z = 0\n")
    h = 1 / math.tan(math.radians(angle / 2))
    xs = [-1 + 2 * k / n for k in range(n + 1)]
    floor = [b.point(x, 0, 0, more="fixed constraint 1" if k in (0, n) else "constraint 1")
             for k, x in enumerate(xs)]
    tops = [[b.point(x, s, h) for x in xs] for s in (-1, 1)]
    for k in range(n):
        b.edge(floor[k], floor[k + 1], "constraint 1")
    for top in tops:
        for k in range(n):
            b.edge(top[k], top[k + 1], "fixed")
        b.edge(floor[0], top[0], "fixed")
        b.edge(floor[n], top[n], "fixed")
    for s, top in zip((1, -1), tops):
        for k in range(n):
            q = [floor[k], floor[k + 1], top[k + 1], top[k]][::s]
            b.face(q[:3], "", inner)
            b.face([q[0], q[2], q[3]], "", inner)
    return b.text()


def string_polygon(n, facet="", rim="", body=True, head="space_dimension 2\nstring\n"):
    """String model: a regular n-gon on the unit circle, one facet, in a body if body."""
    b = Builder(head)
    corners = [b.point(math.cos(2 * math.pi * k / n), math.sin(2 * math.pi * k / n), more="")
               for k in range(n)]
    f = b.face(corners, facet, rim)
    if body:
        b.bodies.append([f])
    return b.text()


def string_pair():
    """String model: two unit squares side by side, a body each, with vertices of their own on
    the side they share: 2 and 3 of the first, 5 and 8 of the second. Vertices 1-4 and 5-8 go
    round them from the bottom left."""
    b = Builder("space_dimension 2\nstring\n")
    for x in (0, 1):
        corners = [b.point(x + dx, dy, more="") for dx, dy in ((0, 0), (1, 0), (1, 1), (0, 1))]
        b.bodies.append([b.face(corners)])
    return b.text()


def string_wall(angles, cells=False, bodies=False):
    """String model: edges from vertex 1, on the wall y = 0, out to fixed vertices on the unit
    circle at the given angles (degrees from the wall). With cells, fixed chords close a facet
    between each two neighbouring edges; with bodies, each facet is a body."""
    b = Builder("space_dimension 2\nstring\nconstraint 1\nformula: y = 0\n")
    centre = b.point(0, 0, more="constraint 1")
    ends = [b.point(math.cos(math.radians(a)), math.sin(math.radians(a))) for a in angles]
    for end in ends:
        b.edge(centre, end)
    for p, q in zip(ends, ends[1:]) if cells else ():
        f = b.face([centre, p, q], "", "fixed")
        if bodies:
            b.bodies.append([f])
    return b.text()


def wheel_shared_body(n=4):
    """wheel(n) with cells 1 and 3 in one body, body 1."""
    head, _, rows = wheel(n).partition("bodies\n")
    others = [row.split()[1] for row in rows.split("\n") if row and row.split()[0] not in "13"]
    return head + "bodies\n1 1 3\n" + "".join(f"{i} {f}\n" for i, f in enumerate(others, 2))

# Prints the whole surface for read_surface().
LISTING = r"""
printf "@@SURFACE\n"
recalc
foreach vertex vv do { printf "@@V %d",vv.id; for ( inx := 1 ; inx <= space_dimension ; inx += 1 )
  printf " %.17g",vv.x[inx]; printf "\n" }
foreach edge ee do printf "@@E %d %d %d %d\n",ee.id,ee.vertex[1].id,ee.vertex[2].id,ee.valence
foreach facet ff do { printf "@@F %d %d %d",ff.id,ff.frontbody,ff.backbody;
  foreach ff.edge ee do printf " %d",ee.oid; printf "\n" }
foreach body bb do printf "@@B %d %.17g\n",bb.id,bb.volume
printf "@@SIZE %.17g\n",total_area
"""


class Surface:
    """What LISTING printed, with sizes and faults worked out from the vertices, edges and
    facets alone. Films and strings of the linear model only."""

    def __init__(self, out, floor=False):
        """floor: bodies may be open where they meet the plane z = 0, which adds nothing to
        their volume."""
        out = out.rpartition("@@SURFACE\n")[2]

        def rows(kind):
            return [[float(x) for x in row.split()] for row in re.findall(rf"@@{kind} (.*)", out)]

        self.points = {int(v[0]): v[1:] for v in rows("V")}
        self.edges = {int(e[0]): (int(e[1]), int(e[2])) for e in rows("E")}
        self.facets = {int(f[0]): [int(x) for x in f[1:]] for f in rows("F")}
        self.volumes = {int(b[0]): b[1] for b in rows("B")}
        self.faults = []
        flat = all(len(p) == 2 for p in self.points.values())
        if not self.points or not rows("SIZE"):
            self.faults.append("could not be read")
        self.valence = collections.Counter({e: 0 for e in self.edges})
        volumes, rims = collections.Counter(), collections.defaultdict(collections.Counter)
        area = 0.0
        facets, open_bodies = collections.Counter(), set()
        for f, (front, back, *sides) in self.facets.items():
            ends = [self.edges[abs(s)][::1 if s > 0 else -1] for s in sides]
            gaps = sum(a[1] != b[0] for a, b in zip(ends, ends[1:] + ends[:1]))
            if flat and gaps == 1 and ends[-1][1] != ends[0][0]:
                # A string facet may end on a wall: one chain, open between its last and first
                # vertices. It has no area, so neither has a body it bounds.
                open_bodies.update((front, back))
                for s in sides:
                    self.valence[abs(s)] += 1
                continue
            if gaps:
                self.faults.append(f"facet {f} is not closed")
                continue
            corners = [a for a, _ in ends]
            facets[frozenset(corners)] += 1
            if len(set(corners)) < len(corners):
                self.faults.append(f"facet {f} has a vertex twice")
            where = [self.points[v] for v in corners]
            if flat:
                size = sum(p[0] * q[1] - q[0] * p[1]
                           for p, q in zip(where, where[1:] + where[:1])) / 2
            else:
                more, size = triangle(*where)
                area += more
            for s in sides:
                self.valence[abs(s)] += 1
            for body, sign in ((front, 1), (back, -1)):
                volumes[body] += sign * size
                if front != back:
                    for s in sides:
                        rims[body][abs(s)] += sign * math.copysign(1, s)
        if flat:
            area = sum(math.dist(self.points[a], self.points[b]) for a, b in self.edges.values())
        ends = collections.Counter(frozenset(e) for e in self.edges.values())
        if any(len(e) == 1 for e in ends):
            self.faults.append("an edge is a loop")
        if any(n > 1 for n in ends.values()):
            self.faults.append("two edges have the same ends")
        if not flat and any(n > 1 for n in facets.values()):
            self.faults.append("two facets have the same vertices")
        for b, volume in self.volumes.items():
            if b in open_bodies:
                continue
            if not flat and not floor and any(rims[b].values()):
                self.faults.append(f"body {b} is open")
            elif abs(volumes[b] - volume) > 1e-9:
                self.faults.append(f"body {b} has volume {volumes[b]:.9g}, not {volume:.9g}")
        if rows("SIZE") and abs(rows("SIZE")[0][0] - area) > 1e-9:
            self.faults.append(f"the size is {area:.9g}, not {rows('SIZE')[0][0]:.9g}")
        for e in rows("E"):
            if self.valence[int(e[0])] != e[3]:
                self.faults.append(f"edge {e[0]:g} has {self.valence[int(e[0])]} facets, not {e[3]:g}")
        if set(self.points) - {v for e in self.edges.values() for v in e}:
            self.faults.append("a vertex has no edges")
        self.size, self.volume = area, sum(self.volumes.values())
        self.spokes = collections.Counter(v for e in self.edges.values() for v in e)

    @property
    def euler(self):
        """1 for the foams here, whatever happens inside; a neck or a split changes it."""
        return (len(self.points) - len(self.edges) + len(self.facets)
                - (len(self.volumes) if len(next(iter(self.points.values()), ())) > 2 else 0))
