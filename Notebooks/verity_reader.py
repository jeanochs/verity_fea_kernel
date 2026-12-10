#!/usr/bin/env python3

# Verily - A algebraically-derived finite element framework in Python
# Copyright (C) 2026  Jalani Ziad Eanochs
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Affero General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Affero General Public License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""
verity_reader.py -- read Verity results files (output_version 1) into NumPy.

Provenance: Written by Claude (Anthropic) from Jay's output-format schema
(`verity_output_format_scheme.txt`) and an example results file
(`solution_coarse_mesh_1.vty`), to give Verily a quick path from Verity's
native results format to VTU/Exodus for viewing in VisIt/ParaView. Tested
only against that one example file (a single-step 2D Poisson solve with line
and triangle elements); multi-step, dead-element, and elemental-nodal paths
follow the schema but have not been exercised. The element-type table
(`ELEMENT_TYPES`) is deliberately incomplete and must stay in sync with
Verity's documented element enum.

Usage:
    python verity_reader.py results.vty                 # summary + validation
    python verity_reader.py results.vty --vtu out       # out_0000.vtu, ... (one per step)
    python verity_reader.py results.vty --plot          # quick matplotlib look (2D)
    python verity_reader.py results.vty --elem-base 1   # connectivity is 1-indexed

Only NumPy is required. If `meshio` is installed it is used for --vtu/--exo
output (meshio also gives Exodus: --exo out.e, needs netCDF4); otherwise a
small built-in ASCII VTU writer is used.

Provenance: Written by Claude (Anthropic) from Jay's Verity output-format
schema and an example results file, for use as the Python-side reader and
converter until the C reader exists. Edits made by Jay after the fact, if any,
should be noted here.

Format rules this reader follows (from the schema):
  * Lines starting with '#' at column 0 are comments; nothing else is.
  * A mesh block at step k applies to every later step until a new one appears;
    a solution block at step k pairs with the most recent mesh at step <= k.
  * Dead elements (alive flag 0) keep zero-filled solution rows whose values
    are undefined -- they are returned as NaN here so they cannot be mistaken
    for real zeros.
  * nan / inf are accepted in data.
"""
import argparse
import sys
from dataclasses import dataclass, field

import numpy as np

# --------------------------------------------------------------------------
# Element-type table.  ONE source of truth: keep this in sync with Verity's
# documented enum.  id -> (name, nodes_per_element, VTK cell id, meshio name)
# Only the types seen so far are filled in; add rows as you add elements.
# --------------------------------------------------------------------------
ELEMENT_TYPES = {
    0: ("line",     2, 3, "line"),
    3: ("triangle", 3, 5, "triangle"),
    6: ("quad", 4, 9, "quad"),
}


class VerityFormatError(Exception):
    pass


@dataclass
class Mesh:
    step: int = 0
    time: float = 0.0
    node_ids: np.ndarray = None          # (N,)   ids as written
    coords: np.ndarray = None            # (N,3)
    elem_ids: np.ndarray = None          # (E,)
    alive: np.ndarray = None             # (E,) bool
    elem_types: np.ndarray = None        # (E,) int
    elem_nodes: list = None              # E arrays of node ids (as written)
    region_elems: dict = field(default_factory=dict)
    region_nodes: dict = field(default_factory=dict)
    _row_of: dict = None                 # node id -> row in coords

    def node_rows(self, ids):
        """Map node ids to row indices into coords."""
        return np.array([self._row_of[int(i)] for i in ids], dtype=np.int64)


@dataclass
class Field:
    name: str
    location: str                        # nodal | elemental | elemental-nodal
    ncomp: int
    ids: np.ndarray                      # (R,)
    values: np.ndarray                   # (R, ncomp) or (R, nodes_per_elem*ncomp)


@dataclass
class Step:
    index: int
    time: float
    mesh: Mesh = None                    # mesh in effect at this step
    fields: dict = field(default_factory=dict)


@dataclass
class Results:
    header: dict
    steps: list


# --------------------------------------------------------------------------
# Line reader: skips comments/blank lines, supports one-line pushback.
# --------------------------------------------------------------------------
class Lines:
    def __init__(self, path):
        self.f = open(path, "r")
        self.lineno = 0
        self._back = None

    def next(self):
        if self._back is not None:
            line, self._back = self._back, None
            return line
        for raw in self.f:                      # file iteration = getline-style,
            self.lineno += 1                    # so long region rows are fine
            if raw.startswith("#") or not raw.strip():
                continue
            return raw.strip()
        return None                             # EOF

    def push(self, line):
        self._back = line

    def fail(self, msg):
        raise VerityFormatError(f"line {self.lineno}: {msg}")


def _parse_bool(s):
    return s.strip().lower() in ("1", "true", "yes")


def _floats(tokens):
    return [float(t) for t in tokens]           # float() accepts nan / inf


# --------------------------------------------------------------------------
# Section parsers
# --------------------------------------------------------------------------
def _read_until_end(L):
    """Yield stripped lines until '>>> End'."""
    while True:
        line = L.next()
        if line is None:
            L.fail("unexpected EOF inside block (missing '>>> End')")
        if line.startswith(">>> End") and not line.startswith((">>> EndStep", ">>> EndFile")):
            return
        yield line


def _parse_header(L):
    hdr = {}
    for line in _read_until_end(L):
        key, _, val = line.partition(":")
        hdr[key.strip()] = val.strip()
    hdr["output_version"] = int(hdr.get("output_version", 1))
    hdr["time_steps"] = int(hdr.get("time_steps", 1))
    hdr["dim"] = int(hdr.get("dim", 3))
    hdr["mesh_only"] = _parse_bool(hdr.get("mesh_only", "0"))
    return hdr


def _parse_nodes(L, mesh):
    rows = [l.split() for l in _read_until_end(L)]
    mesh.node_ids = np.array([int(r[0]) for r in rows], dtype=np.int64)
    mesh.coords = np.array([_floats(r[1:4]) for r in rows], dtype=np.float64)
    mesh._row_of = {int(i): k for k, i in enumerate(mesh.node_ids)}


def _parse_elements(L, mesh):
    ids, alive, types, nodes = [], [], [], []
    for line in _read_until_end(L):
        t = line.split()
        ids.append(int(t[0]))
        alive.append(t[1] == "1")
        types.append(int(t[2]))
        nodes.append(np.array(t[3:], dtype=np.int64))
    mesh.elem_ids = np.array(ids, dtype=np.int64)
    mesh.alive = np.array(alive, dtype=bool)
    mesh.elem_types = np.array(types, dtype=np.int64)
    mesh.elem_nodes = nodes


def _parse_regions(L):
    out = {}
    for line in _read_until_end(L):
        t = line.split()
        name, n = t[0], int(t[1])
        members = np.array(t[2:], dtype=np.int64)
        if len(members) != n:
            L.fail(f"region '{name}' declares {n} members but lists {len(members)}")
        out[name] = members
    return out


def _parse_mesh_block(L, tag, prev):
    """'>>> Mesh:<step>:<time>' ... '>>> EndStep'.  Omitted sections carry over."""
    _, step, time = tag.split(":")
    mesh = Mesh(step=int(step), time=float(time))
    if prev is not None:                         # carry forward unchanged parts
        for a in ("node_ids", "coords", "elem_ids", "alive", "elem_types",
                  "elem_nodes", "region_elems", "region_nodes", "_row_of"):
            setattr(mesh, a, getattr(prev, a))
    while True:
        line = L.next()
        if line is None:
            L.fail("unexpected EOF inside Mesh block")
        if line.startswith(">>> EndStep"):
            return mesh
        if line.startswith(">>> Nodes"):
            _parse_nodes(L, mesh)
        elif line.startswith(">>> Elements"):
            _parse_elements(L, mesh)
        elif line.startswith(">>> Regions_Elements"):
            mesh.region_elems = _parse_regions(L)
        elif line.startswith(">>> Regions_Node"):
            mesh.region_nodes = _parse_regions(L)
        elif ":" in line and not line.startswith(">>>"):
            pass                                  # nodes:/elements:/regions: counts
        else:
            L.fail(f"unexpected line in Mesh block: {line!r}")


def _parse_solution_block(L, tag, mesh):
    """'>>> Solution:<step>:<time>' ... '>>> EndStep'."""
    _, step, time = tag.split(":")
    st = Step(index=int(step), time=float(time), mesh=mesh)
    while True:
        line = L.next()
        if line is None:
            L.fail("unexpected EOF inside Solution block")
        if line.startswith(">>> EndStep"):
            return st
        if not line.startswith(">>> Data"):
            L.fail(f"expected '>>> Data', got {line!r}")
        # one Data block may hold one or more '@field' sections
        line = L.next()
        while line is not None and line.startswith("@"):
            name, loc, nrows, ncomp = line[1:].split(":")
            nrows, ncomp = int(nrows), int(ncomp)
            ids, vals = [], []
            for _ in range(nrows):
                t = L.next().split()
                ids.append(int(t[0]))
                vals.append(_floats(t[1:]))
            width = {len(v) for v in vals}
            if len(width) > 1:
                L.fail(f"field '{name}': ragged row widths {sorted(width)}")
            st.fields[name] = Field(name, loc, ncomp,
                                    np.array(ids, dtype=np.int64),
                                    np.array(vals, dtype=np.float64).reshape(nrows, -1))
            line = L.next()
        if line is None or not line.startswith(">>> End"):
            L.fail("expected '>>> End' after field rows")


def read(path):
    L = Lines(path)
    header, steps, mesh = None, [], None
    while True:
        line = L.next()
        if line is None:
            L.fail("unexpected EOF (no '>>> EndFile')")
        if line.startswith(">>> EndFile"):
            break
        if line.startswith(">>> Header"):
            header = _parse_header(L)
        elif line.startswith(">>> Mesh:"):
            mesh = _parse_mesh_block(L, line[4:].strip(), mesh)
            steps.append(Step(index=mesh.step, time=mesh.time, mesh=mesh))
        elif line.startswith(">>> Solution:"):
            if mesh is None:
                L.fail("Solution block before any Mesh block")
            st = _parse_solution_block(L, line[4:].strip(), mesh)
            # attach to the matching mesh step if one exists, else new step
            for s in steps:
                if s.index == st.index:
                    s.fields.update(st.fields)
                    s.mesh = mesh
                    break
            else:
                steps.append(st)
        else:
            L.fail(f"unexpected top-level line: {line!r}")
    if header is None:
        raise VerityFormatError("no Header block")
    # Pair each step with the most recent mesh at step <= k.
    latest = None
    for s in sorted(steps, key=lambda s: s.index):
        if s.mesh is not None and s.mesh.step == s.index:
            latest = s.mesh
        else:
            s.mesh = latest
    steps.sort(key=lambda s: s.index)
    return Results(header, steps)


# --------------------------------------------------------------------------
# Validation
# --------------------------------------------------------------------------
def validate(res, elem_base=0):
    """Return a list of human-readable problems (empty = clean)."""
    bad = []
    if res.header["mesh_only"] is False and not any(s.fields for s in res.steps):
        bad.append("mesh_only is false but no solution fields were found")
    seen = set()
    for s in res.steps:
        m = s.mesh
        if m is None or id(m) in seen:
            continue
        seen.add(id(m))
        tag = f"mesh@step{m.step}"
        nn = len(m.node_ids)
        ids = set(int(i) for i in m.node_ids)
        if len(ids) != nn:
            bad.append(f"{tag}: duplicate node ids")
        for eid, et, nd in zip(m.elem_ids, m.elem_types, m.elem_nodes):
            if int(et) not in ELEMENT_TYPES:
                bad.append(f"{tag}: element {eid} has unknown type {et}")
                continue
            if len(nd) != ELEMENT_TYPES[int(et)][1]:
                bad.append(f"{tag}: element {eid} type {et} lists {len(nd)} nodes, "
                           f"expected {ELEMENT_TYPES[int(et)][1]}")
            missing = [int(n) - elem_base for n in nd if int(n) - elem_base not in ids]
            if missing:
                bad.append(f"{tag}: element {eid} references nonexistent node(s) {missing}")
        for rname, members in m.region_nodes.items():
            miss = [int(n) for n in members if int(n) not in ids]
            if miss:
                bad.append(f"{tag}: node region '{rname}' references nonexistent node(s) {miss}")
        eids = set(int(i) for i in m.elem_ids)
        for rname, members in m.region_elems.items():
            miss = [int(n) for n in members if int(n) not in eids]
            if miss:
                bad.append(f"{tag}: element region '{rname}' references nonexistent element(s) {miss}")
    return bad


# --------------------------------------------------------------------------
# Conversion helpers
# --------------------------------------------------------------------------
def _cells_by_type(m, elem_base):
    """Group alive elements by type -> {type_id: (rows (n,k) into coords, elem index array)}."""
    out = {}
    for e, (et, nd, al) in enumerate(zip(m.elem_types, m.elem_nodes, m.alive)):
        if not al:
            continue
        rows = m.node_rows(nd - elem_base)
        out.setdefault(int(et), ([], []))
        out[int(et)][0].append(rows)
        out[int(et)][1].append(e)
    return {t: (np.array(r), np.array(i)) for t, (r, i) in out.items()}


def _point_and_cell_data(step, elem_base, order):
    """order: {type_id: elem index array} in the cell output order."""
    m = step.mesh
    pdata, cdata = {}, {}
    row_of_elem = {int(i): k for k, i in enumerate(m.elem_ids)}
    for name, f in step.fields.items():
        if f.location == "nodal":
            arr = np.full((len(m.node_ids), f.values.shape[1]), np.nan)
            arr[m.node_rows(f.ids)] = f.values
            pdata[name] = arr[:, 0] if arr.shape[1] == 1 else arr
        elif f.location == "elemental":
            arr = np.full((len(m.elem_ids), f.values.shape[1]), np.nan)
            arr[[row_of_elem[int(i)] for i in f.ids]] = f.values
            arr[~m.alive] = np.nan               # dead rows are undefined
            cdata[name] = arr
        else:
            print(f"  note: skipping '{name}' ({f.location}); no direct VTK mapping",
                  file=sys.stderr)
    return pdata, cdata


def write_vtu_ascii(path, step, elem_base=0):
    """Minimal ASCII VTU writer (linear/quadratic cell ids from ELEMENT_TYPES)."""
    m = step.mesh
    groups = _cells_by_type(m, elem_base)
    order = {t: idx for t, (_, idx) in groups.items()}
    pdata, cdata = _point_and_cell_data(step, elem_base, order)
    conn, offs, types, elem_order, off = [], [], [], [], 0
    for t, (rows, idx) in sorted(groups.items()):
        for r, e in zip(rows, idx):
            conn.extend(int(x) for x in r)
            off += len(r)
            offs.append(off)
            types.append(ELEMENT_TYPES[t][2])
            elem_order.append(e)

    def arr(name, a, ncomp=1, typ="Float64"):
        flat = " ".join(f"{x:.17g}" if typ == "Float64" else str(int(x))
                        for x in np.asarray(a).ravel())
        return (f'<DataArray type="{typ}" Name="{name}" NumberOfComponents="{ncomp}" '
                f'format="ascii">{flat}</DataArray>')

    with open(path, "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="1.0">\n')
        f.write(f'<UnstructuredGrid><Piece NumberOfPoints="{len(m.coords)}" '
                f'NumberOfCells="{len(types)}">\n')
        f.write("<PointData>\n")
        for n, a in pdata.items():
            f.write(arr(n, a, 1 if a.ndim == 1 else a.shape[1]) + "\n")
        f.write("</PointData>\n<CellData>\n")
        for n, a in cdata.items():
            f.write(arr(n, a[elem_order], a.shape[1]) + "\n")
        f.write("</CellData>\n<Points>\n" + arr("coords", m.coords, 3) + "\n</Points>\n<Cells>\n")
        f.write(arr("connectivity", conn, 1, "Int64") + "\n")
        f.write(arr("offsets", offs, 1, "Int64") + "\n")
        f.write(arr("types", types, 1, "UInt8") + "\n")
        f.write("</Cells>\n</Piece></UnstructuredGrid></VTKFile>\n")


def to_meshio(step, elem_base=0):
    import meshio
    m = step.mesh
    groups = _cells_by_type(m, elem_base)
    cells = [(ELEMENT_TYPES[t][3], rows) for t, (rows, _) in sorted(groups.items())]
    order = {t: idx for t, (_, idx) in groups.items()}
    pdata, cdata = _point_and_cell_data(step, elem_base, order)
    cell_data = {n: [a[idx] for _, (_, idx) in sorted(groups.items())] for n, a in cdata.items()}
    return meshio.Mesh(m.coords, cells, point_data=pdata, cell_data=cell_data)


def export(res, prefix, elem_base, exo=False):
    try:
        import meshio                             # noqa: F401
        have = True
    except ImportError:
        have = False
    if exo and not have:
        sys.exit("Exodus output needs meshio (+ netCDF4); neither is installed.")
    for s in res.steps:
        if s.mesh is None:
            continue
        stem = f"{prefix}_{s.index:04d}"
        if exo:
            to_meshio(s, elem_base).write(stem + ".e")
            print("wrote", stem + ".e")
        elif have:
            to_meshio(s, elem_base).write(stem + ".vtu")
            print("wrote", stem + ".vtu (meshio)")
        else:
            write_vtu_ascii(stem + ".vtu", s, elem_base)
            print("wrote", stem + ".vtu (built-in writer)")


def plot(res, elem_base):
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    s = res.steps[-1]
    m = s.mesh
    tris = [m.node_rows(nd - elem_base) for et, nd, al in
            zip(m.elem_types, m.elem_nodes, m.alive)
            if al and int(et) == 3]
    if not tris or not s.fields:
        sys.exit("nothing plottable (needs triangles and a nodal field)")
    name, f = next((n, f) for n, f in s.fields.items() if f.location == "nodal")
    z = np.full(len(m.node_ids), np.nan)
    z[m.node_rows(f.ids)] = f.values[:, 0]
    tri = mtri.Triangulation(m.coords[:, 0], m.coords[:, 1], np.array(tris))
    plt.tricontourf(tri, z, 20)
    plt.colorbar(label=name)
    plt.gca().set_aspect("equal")
    plt.title(f"{name}  (step {s.index}, t={s.time})")
    plt.show()


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path")
    ap.add_argument("--elem-base", type=int, default=0,
                    help="index base of element connectivity (schema says 0)")
    ap.add_argument("--vtu", metavar="PREFIX", help="write PREFIX_<step>.vtu per step")
    ap.add_argument("--exo", metavar="PREFIX", help="write PREFIX_<step>.e (needs meshio+netCDF4)")
    ap.add_argument("--plot", action="store_true")
    a = ap.parse_args()

    res = read(a.path)
    h = res.header
    print(f"format v{h['output_version']}, dim={h['dim']}, mesh_only={h['mesh_only']}, "
          f"steps={len(res.steps)} (header says {h['time_steps']})")
    for s in res.steps:
        m = s.mesh
        print(f"  step {s.index} t={s.time}: {len(m.node_ids)} nodes, "
              f"{len(m.elem_ids)} elements ({int(m.alive.sum())} alive), "
              f"regions elem={list(m.region_elems)} node={list(m.region_nodes)}, "
              f"fields={ {n: (f.location, f.ncomp) for n, f in s.fields.items()} }")
    problems = validate(res, a.elem_base)
    if problems:
        print(f"\n{len(problems)} validation problem(s):")
        for p in problems[:20]:
            print("  -", p)
        if len(problems) > 20:
            print(f"  ... and {len(problems) - 20} more")
    else:
        print("validation: clean")
    if a.vtu:
        export(res, a.vtu, a.elem_base)
    if a.exo:
        export(res, a.exo, a.elem_base, exo=True)
    if a.plot:
        plot(res, a.elem_base)


if __name__ == "__main__":
    main()
