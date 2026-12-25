"""Broken datafiles: each is fe/cube.fe with one mistake, or something that is not a datafile.

Evolver must not crash on any of them. It either refuses the file with an error, or loads it
with a warning (for example, a vertex with too few coordinates). `BROKEN` maps a name to
(text, the first ERROR or WARNING number expected, whether the file loads).
"""

from pathlib import Path

CUBE = (Path(__file__).resolve().parent.parent / "fe" / "cube.fe").read_text()


def _sub(old, new):
    assert old in CUBE, old
    return CUBE.replace(old, new, 1)


_BOUNDARY = "boundary 1 parameters 1\nx1: p1\nx2: 0\nx3: 0\n"

BROKEN = {
    # vertices
    "vertex_missing_coord": (_sub("2  1.0 0.0 0.0", "2  1.0 0.0"), 1127, True),
    "vertex_duplicate_id": (_sub("3  1.0 1.0 0.0", "2  1.0 1.0 0.0"), 1117, False),
    "vertex_negative_id": (_sub("3  1.0 1.0 0.0", "-3  1.0 1.0 0.0"), 2103, False),
    "vertex_huge_id": (_sub("8  0.0 1.0 1.0", "800000000  0.0 1.0 1.0"), 1132, False),
    "vertex_text_coord": (_sub("2  1.0 0.0 0.0", "2  1.0 abc 0.0"), 2381, False),
    "unknown_attribute": (_sub("2  1.0 0.0 0.0", "2  1.0 0.0 0.0 frobnicate 3"), 2105, False),
    "bad_constraint_ref": (_sub("2  1.0 0.0 0.0", "2  1.0 0.0 0.0 constraint 7"), 1125, False),
    "bad_boundary_ref": (_sub("2  1.0 0.0 0.0", "2  1.0 0.0 0.0 boundary 7"), 1123, False),
    # edges
    "edge_unknown_vertex": (_sub("5   5 6", "5   5 66"), 1132, False),
    "edge_one_vertex": (_sub("5   5 6", "5   5"), 1131, False),
    "edge_same_vertex": (_sub("5   5 6", "5   5 5"), 2112, False),
    "edge_duplicate_id": (_sub("6   6 7", "5   6 7"), 1130, False),
    # faces
    "face_unknown_edge": (_sub("5   5  6  7   8", "5   5  6  7   88"), 1157, False),
    "face_open_loop": (_sub("5   5  6  7   8", "5   5  6  7"), 1159, False),
    "face_wrong_orientation": (_sub("5   5  6  7   8", "5   5  6  -7   8"), 2112, False),
    "face_zero_edge": (_sub("5   5  6  7   8", "5   5  6  0   8"), 1157, False),
    "face_no_edges": (_sub("5   5  6  7   8", "5"), 1158, False),
    # bodies
    "body_unknown_face": (_sub("1   1 2 3 4 5 6  volume 1", "1   1 2 3 4 5 66  volume 1"), 1189, False),
    "body_no_faces": (_sub("1   1 2 3 4 5 6  volume 1", "1   volume 1"), 1190, True),
    "body_duplicate_face": (_sub("1   1 2 3 4 5 6  volume 1", "1   1 2 3 4 5 5  volume 1"), 8745, True),
    # the top of the file
    "unknown_section": ("frobnicate\n" + CUBE, 1106, False),
    "misspelt_section": (CUBE.replace("vertices", "verticesX", 1), 1106, False),
    "bad_top_expression": ("parameter pp = 1 + \n" + CUBE, 1351, False),
    "unknown_quantity_method": ("quantity qq energy method no_such_method\n" + CUBE, 1559, False),
    "dimension_too_big": ("space_dimension 100\n" + CUBE, 1061, False),
    "attribute_bad_type": ("define vertex attribute aa frob\n" + CUBE, 1068, False),
    "attribute_bad_dim": ("define vertex attribute aa real[-2]\n" + CUBE, 1070, False),
    # arrays: only real, integer and string arrays work
    "array_uint": ("define ga uint[2]\n" + CUBE, 6135, False),
    "array_attribute_uint": ("define vertex attribute va uint[2]\n" + CUBE, 6135, False),
    "array_attribute_vertex_type": ("define edge attribute ea vertex_type[2]\n" + CUBE, 6135, False),
    "string_array_number": ('define gs string[2] = {"a",3}\n' + CUBE, 2540, False),
    "constraint_no_formula": ("constraint 1\n" + CUBE, 1691, False),
    # boundaries
    **{f"boundary_{name}": (head + CUBE, code, False) for name, head, code in [
        ("no_number", "boundary parameters 1\nx1: p1\nx2: 0\nx3: 0\n", 1679),
        ("number_twice", 2 * _BOUNDARY, 2120),
        ("name_twice", 2 * _BOUNDARY.replace("1 param", "wall param"), 2121),
        ("no_parameters_keyword", _BOUNDARY.replace("parameters ", ""), 1683),
        ("negative_parameter_count", _BOUNDARY.replace("parameters 1", "parameters -1"), 1684),
        ("word_parameter_count", _BOUNDARY.replace("parameters 1", "parameters x"), 1684),
        ("huge_parameter_count", _BOUNDARY.replace("parameters 1", "parameters 100000"), 1685),
        ("content_rank_missing", _BOUNDARY.replace("parameters 1", "parameters 1 content_rank"), 3467),
        ("coordinates_out_of_order", _BOUNDARY.replace("x2: 0\nx3: 0", "x3: 0\nx2: 0"), 1686),
        ("bad_coordinate", _BOUNDARY.replace("x2: 0", "x2: +"), 1686),
        ("bad_energy", _BOUNDARY + "energy\ne1: +\n", 1367),
        ("no_energy_components", _BOUNDARY + "energy\n", 5932),
        ("bad_content", _BOUNDARY + "content\nc1: +\n", 1378),
        ("two_content_components", _BOUNDARY + "content\nc1: 0\nc2: 0\n", 1449)]},
    "torus_no_periods": ("torus\n" + CUBE, 1133, True),
    "periods_short": ("torus\nperiods\n1 0 0\n0 1 0\n" + CUBE, 3903, False),
    # not datafiles at all
    "unterminated_comment": (CUBE.replace("/* one body, defined by its oriented faces */", "/* one body"),
                             2205, False),
    "nul_byte": (CUBE.replace("faces", "fa\0ces", 1), 2110, True),
    "binary_garbage": ("".join(chr(i % 256) for i in range(3000)), 1110, True),
    "empty": ("// nothing\n", 1110, True),
}
