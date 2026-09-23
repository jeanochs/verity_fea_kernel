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
This file uses the symbolic equations from `element_listing.py` to define actual element objects for usage in solver loops.
It will also help when attempting to design test cases for element kernel functions.

Provenance: Mostly written by Claude (Anthropic), extending the original
Linear_Line_Element pattern to the full Line/Tria/Quad x Linear/Quadratic/Cubic
element ladder, with some edits made by Jay after the fact.

Node ordering convention (consistent across the whole codebase, C and Python):
nodes passed to each element's constructor are ordered by topological type,
not raw geometric position:

    [vertex nodes, boundary/edge nodes, surface/face nodes, volume/interior nodes]

Concretely:
  - Linear elements (Tria order 1, Quad order 1): all nodes are vertices, so
    this reduces to plain vertex order.
  - Quadratic elements (Tria order 2, Quad order 2): vertices first, then
    edge midside nodes, then (for Quad order 2) the single face-center node.
  - Cubic elements (Tria order 3, Quad order 3): vertices first, then edge
    nodes (two per edge, since cubic has two interior points per edge), then
    interior/surface nodes.

This ordering must match the indexing baked into `element_listing.py`'s
`*_ele_table` / `*_ele_shp_func` dictionaries -- get it wrong and `shp_func`,
`shp_grad`, `jac`, and `iso_to_phys` will all silently evaluate against the
wrong physical node without raising an error.
"""

import element_listing as ekern # namespacing to prevent name collisions
import numpy
import sympy as sp

from element_listing import l_, e_
from dataclasses import dataclass
from numpy import sqrt


@dataclass
class Node:
    x: float
    y: float
    z: float


def _arc_dist(a: Node, b: Node) -> float:
    """Straight-line distance from node a to node b.

    Used to build the isoparametric position of each line-element node as its
    distance along the edge from node1 (a vertex, per the ordering convention).
    This makes the line Jacobian equal to half the physical edge length for a
    straight edge anywhere in space, not just edges lying on a ray through the
    origin. Assumes straight edges; curved edges need the tangent-norm form.
    """
    return sqrt((b.x - a.x)**2 + (b.y - a.y)**2 + (b.z - a.z)**2)


# ---------------------------------------------------------------------------
# Line Elements
# ---------------------------------------------------------------------------
# All line elements share the same evaluation pattern: a single isoparametric
# coordinate `l`, a scalar Jacobian, and nodal "position" values built from
# each Node's arc-length distance from node1 along the (straight) edge.
# NOTE: this previously used radial distance from the origin, which only gives
# the correct Jacobian for edges lying on a ray through the origin (e.g. y = 0).

class Linear_Line_Element:
    order = 1

    def __init__(self, node1: Node, node2: Node):
        self.l1 = 0.0  # node1 is the arc-length origin
        self.l2 = _arc_dist(node1, node2)

        self.n1 = node1
        self.n2 = node2
        self.nodes = [node1, node2]


    def shp_func(self, idx, l) -> float:
        func = ekern.line_ele_shp_func[self.order][idx]
        result = func.evalf(subs={ekern.l: l})
        return float(result)

    def shp_grad(self, idx, l) -> numpy.ndarray:
        func = ekern.line_ele_shp_grad[self.order][idx]
        result = func.evalf(subs={ekern.l: l})
        return result

    def jac(self, l) -> numpy.ndarray:
        func = ekern.line_ele_jac[self.order]
        result = func.evalf(subs={ekern.l: l, l_[0]: self.l1, l_[1]: self.l2})
        return result

    def iso_to_phys(self, l) -> tuple:
        nodes = [self.n1, self.n2]
        x = sum(self.shp_func(i, l)*nodes[i].x for i in range(len(nodes)))
        y = sum(self.shp_func(i, l)*nodes[i].y for i in range(len(nodes)))
        z = sum(self.shp_func(i, l)*nodes[i].z for i in range(len(nodes)))
        return (x, y, z)


class Quadratic_Line_Element:
    order = 2

    def __init__(self, node1: Node, node2: Node, node3: Node):
        self.l1 = 0.0  # node1 is the arc-length origin
        self.l2 = _arc_dist(node1, node2)
        self.l3 = _arc_dist(node1, node3)

        self.n1 = node1
        self.n2 = node2
        self.n3 = node3
        self.nodes = [node1, node2, node3]


    def shp_func(self, idx, l) -> float:
        func = ekern.line_ele_shp_func[self.order][idx]
        result = func.evalf(subs={ekern.l: l})
        return float(result)

    def shp_grad(self, idx, l) -> numpy.ndarray:
        func = ekern.line_ele_shp_grad[self.order][idx]
        result = func.evalf(subs={ekern.l: l})
        return result

    def jac(self, l) -> numpy.ndarray:
        func = ekern.line_ele_jac[self.order]
        result = func.evalf(subs={
            ekern.l: l,
            l_[0]: self.l1, l_[1]: self.l2, l_[2]: self.l3
        })
        return result

    def iso_to_phys(self, l) -> tuple:
        nodes = [self.n1, self.n2, self.n3]
        x = sum(self.shp_func(i, l)*nodes[i].x for i in range(len(nodes)))
        y = sum(self.shp_func(i, l)*nodes[i].y for i in range(len(nodes)))
        z = sum(self.shp_func(i, l)*nodes[i].z for i in range(len(nodes)))
        return (x, y, z)


class Cubic_Line_Element:
    order = 3

    def __init__(self, node1: Node, node2: Node, node3: Node, node4: Node):
        self.l1 = 0.0  # node1 is the arc-length origin
        self.l2 = _arc_dist(node1, node2)
        self.l3 = _arc_dist(node1, node3)
        self.l4 = _arc_dist(node1, node4)

        self.n1 = node1
        self.n2 = node2
        self.n3 = node3
        self.n4 = node4
        self.nodes = [node1, node2, node3, node4]


    def shp_func(self, idx, l) -> float:
        func = ekern.line_ele_shp_func[self.order][idx]
        result = func.evalf(subs={ekern.l: l})
        return float(result)

    def shp_grad(self, idx, l) -> numpy.ndarray:
        func = ekern.line_ele_shp_grad[self.order][idx]
        result = func.evalf(subs={ekern.l: l})
        return result

    def jac(self, l) -> numpy.ndarray:
        func = ekern.line_ele_jac[self.order]
        result = func.evalf(subs={
            ekern.l: l,
            l_[0]: self.l1, l_[1]: self.l2, l_[2]: self.l3, l_[3]: self.l4
        })
        return result

    def iso_to_phys(self, l) -> tuple:
        nodes = [self.n1, self.n2, self.n3, self.n4]
        x = sum(self.shp_func(i, l)*nodes[i].x for i in range(len(nodes)))
        y = sum(self.shp_func(i, l)*nodes[i].y for i in range(len(nodes)))
        z = sum(self.shp_func(i, l)*nodes[i].z for i in range(len(nodes)))
        return (x, y, z)


# ---------------------------------------------------------------------------
# Triangular Elements
# ---------------------------------------------------------------------------
# Triangular elements are 2D: the Jacobian is a full 2x2 matrix, so `jac`
# substitutes each node's x-coordinate into l_[i] and y-coordinate into
# e_[i], per the isoparametric map used in element_listing.py.

class Linear_Tria_Element:
    order = 1
    n_nodes = 3

    def __init__(self, node1: Node, node2: Node, node3: Node):
        self.nodes = [node1, node2, node3]

        # Human addition (Jalani)
        # Calculate the 2D projection here, then put into a list
        self.l_list = []
        self.e_list = []

        for node in self.nodes:
            # Signed planar coordinates (sqrt(x**2) = |x| would mirror
            # any mesh with negative coordinates). Assumes the mesh lies in z = 0.
            self.l_list.append(node.x)
            self.e_list.append(node.y)

    def shp_func(self, idx, L1, L2) -> float:
        func = ekern.tria_ele_shp_func[self.order][idx]
        result = func.evalf(subs={ekern.L1: L1, ekern.L2: L2})
        return float(result)

    def shp_grad(self, idx, L1, L2) -> numpy.ndarray:
        func = ekern.tria_ele_shp_grad[self.order][idx]
        result = func.evalf(subs={ekern.L1: L1, ekern.L2: L2})
        return result

    def jac(self, L1, L2) -> numpy.ndarray:
        func = ekern.tria_ele_jac[self.order]
        subs = {ekern.L1: L1, ekern.L2: L2}
        for i in range(self.n_nodes):
            subs[l_[i]] = self.l_list[i]
            subs[e_[i]] = self.e_list[i]
        result = func.evalf(subs=subs)
        result = numpy.array(result.tolist(), dtype = float)

        return result

    def iso_to_phys(self, L1, L2) -> tuple:
        x = sum(self.shp_func(i, L1, L2)*self.nodes[i].x for i in range(self.n_nodes))
        y = sum(self.shp_func(i, L1, L2)*self.nodes[i].y for i in range(self.n_nodes))
        z = sum(self.shp_func(i, L1, L2)*self.nodes[i].z for i in range(self.n_nodes))
        return (x, y, z)


class Quadratic_Tria_Element:
    order = 2
    n_nodes = 6

    def __init__(self, node1: Node, node2: Node, node3: Node,
                 node4: Node, node5: Node, node6: Node):
        self.nodes = [node1, node2, node3, node4, node5, node6]

        # Human addition (Jalani)
        # Calculate the 2D projection here, then put into a list
        self.l_list = []
        self.e_list = []

        for node in self.nodes:
            # Signed planar coordinates (sqrt(x**2) = |x| would mirror
            # any mesh with negative coordinates). Assumes the mesh lies in z = 0.
            self.l_list.append(node.x)
            self.e_list.append(node.y)

    def shp_func(self, idx, L1, L2) -> float:
        func = ekern.tria_ele_shp_func[self.order][idx]
        result = func.evalf(subs={ekern.L1: L1, ekern.L2: L2})
        return float(result)

    def shp_grad(self, idx, L1, L2) -> numpy.ndarray:
        func = ekern.tria_ele_shp_grad[self.order][idx]
        result = func.evalf(subs={ekern.L1: L1, ekern.L2: L2})
        return result

    def jac(self, L1, L2) -> numpy.ndarray:
        func = ekern.tria_ele_jac[self.order]
        subs = {ekern.L1: L1, ekern.L2: L2}
        for i in range(self.n_nodes):
            subs[l_[i]] = self.l_list[i]
            subs[e_[i]] = self.e_list[i]
        result = func.evalf(subs=subs)
        result = numpy.array(result.tolist(), dtype = float)
        return result

    def iso_to_phys(self, L1, L2) -> tuple:
        x = sum(self.shp_func(i, L1, L2)*self.nodes[i].x for i in range(self.n_nodes))
        y = sum(self.shp_func(i, L1, L2)*self.nodes[i].y for i in range(self.n_nodes))
        z = sum(self.shp_func(i, L1, L2)*self.nodes[i].z for i in range(self.n_nodes))
        return (x, y, z)


class Cubic_Tria_Element:
    order = 3
    n_nodes = 10

    def __init__(self, node1: Node, node2: Node, node3: Node, node4: Node,
                 node5: Node, node6: Node, node7: Node, node8: Node,
                 node9: Node, node10: Node):
        self.nodes = [node1, node2, node3, node4, node5,
                      node6, node7, node8, node9, node10]

        # Human addition (Jalani)
        # Calculate the 2D projection here, then put into a list
        self.l_list = []
        self.e_list = []

        for node in self.nodes:
            # Signed planar coordinates (sqrt(x**2) = |x| would mirror
            # any mesh with negative coordinates). Assumes the mesh lies in z = 0.
            self.l_list.append(node.x)
            self.e_list.append(node.y)

    def shp_func(self, idx, L1, L2) -> float:
        func = ekern.tria_ele_shp_func[self.order][idx]
        result = func.evalf(subs={ekern.L1: L1, ekern.L2: L2})
        return float(result)

    def shp_grad(self, idx, L1, L2) -> numpy.ndarray:
        func = ekern.tria_ele_shp_grad[self.order][idx]
        result = func.evalf(subs={ekern.L1: L1, ekern.L2: L2})
        return result

    def jac(self, L1, L2) -> numpy.ndarray:
        func = ekern.tria_ele_jac[self.order]
        subs = {ekern.L1: L1, ekern.L2: L2}
        for i in range(self.n_nodes):
            subs[l_[i]] = self.l_list[i]
            subs[e_[i]] = self.e_list[i]
        result = func.evalf(subs=subs)
        result = numpy.array(result.tolist(), dtype = float)
        return result

    def iso_to_phys(self, L1, L2) -> tuple:
        x = sum(self.shp_func(i, L1, L2)*self.nodes[i].x for i in range(self.n_nodes))
        y = sum(self.shp_func(i, L1, L2)*self.nodes[i].y for i in range(self.n_nodes))
        z = sum(self.shp_func(i, L1, L2)*self.nodes[i].z for i in range(self.n_nodes))
        return (x, y, z)


# ---------------------------------------------------------------------------
# Quadrilateral Elements
# ---------------------------------------------------------------------------
# Same story as the triangles, but in (Q1, Q2) isoparametric coordinates.

class Linear_Quad_Element:
    order = 1
    n_nodes = 4

    def __init__(self, node1: Node, node2: Node, node3: Node, node4: Node):
        self.nodes = [node1, node2, node3, node4]

        # Human addition (Jalani)
        # Calculate the 2D projection here, then put into a list
        self.l_list = []
        self.e_list = []

        for node in self.nodes:
            # Signed planar coordinates (sqrt(x**2) = |x| would mirror
            # any mesh with negative coordinates). Assumes the mesh lies in z = 0.
            self.l_list.append(node.x)
            self.e_list.append(node.y)

    def shp_func(self, idx, Q1, Q2) -> float:
        func = ekern.quad_ele_shp_func[self.order][idx]
        result = func.evalf(subs={ekern.Q1: Q1, ekern.Q2: Q2})
        return float(result)

    def shp_grad(self, idx, Q1, Q2) -> numpy.ndarray:
        func = ekern.quad_ele_shp_grad[self.order][idx]
        result = func.evalf(subs={ekern.Q1: Q1, ekern.Q2: Q2})
        return result

    def jac(self, Q1, Q2) -> numpy.ndarray:
        func = ekern.quad_ele_jac[self.order]
        subs = {ekern.Q1: Q1, ekern.Q2: Q2}
        for i in range(self.n_nodes):
            subs[l_[i]] = self.l_list[i]
            subs[e_[i]] = self.e_list[i]
        result = func.evalf(subs=subs)
        result = numpy.array(result.tolist(), dtype = float)

        return result

    def iso_to_phys(self, Q1, Q2) -> tuple:
        x = sum(self.shp_func(i, Q1, Q2)*self.nodes[i].x for i in range(self.n_nodes))
        y = sum(self.shp_func(i, Q1, Q2)*self.nodes[i].y for i in range(self.n_nodes))
        z = sum(self.shp_func(i, Q1, Q2)*self.nodes[i].z for i in range(self.n_nodes))
        return (x, y, z)


class Quadratic_Quad_Element:
    order = 2
    n_nodes = 9

    def __init__(self, node1: Node, node2: Node, node3: Node, node4: Node,
                 node5: Node, node6: Node, node7: Node, node8: Node,
                 node9: Node):
        self.nodes = [node1, node2, node3, node4, node5,
                      node6, node7, node8, node9]

        # Human addition (Jalani)
        # Calculate the 2D projection here, then put into a list
        self.l_list = []
        self.e_list = []

        for node in self.nodes:
            # Signed planar coordinates (sqrt(x**2) = |x| would mirror
            # any mesh with negative coordinates). Assumes the mesh lies in z = 0.
            self.l_list.append(node.x)
            self.e_list.append(node.y)

    def shp_func(self, idx, Q1, Q2) -> float:
        func = ekern.quad_ele_shp_func[self.order][idx]
        result = func.evalf(subs={ekern.Q1: Q1, ekern.Q2: Q2})
        return float(result)

    def shp_grad(self, idx, Q1, Q2) -> numpy.ndarray:
        func = ekern.quad_ele_shp_grad[self.order][idx]
        result = func.evalf(subs={ekern.Q1: Q1, ekern.Q2: Q2})
        return result

    def jac(self, Q1, Q2) -> numpy.ndarray:
        func = ekern.quad_ele_jac[self.order]
        subs = {ekern.Q1: Q1, ekern.Q2: Q2}
        for i in range(self.n_nodes):
            subs[l_[i]] = self.l_list[i]
            subs[e_[i]] = self.e_list[i]
        result = func.evalf(subs=subs)
        result = numpy.array(result.tolist(), dtype = float)
        return result

    def iso_to_phys(self, Q1, Q2) -> tuple:
        x = sum(self.shp_func(i, Q1, Q2)*self.nodes[i].x for i in range(self.n_nodes))
        y = sum(self.shp_func(i, Q1, Q2)*self.nodes[i].y for i in range(self.n_nodes))
        z = sum(self.shp_func(i, Q1, Q2)*self.nodes[i].z for i in range(self.n_nodes))
        return (x, y, z)


class Cubic_Quad_Element:
    order = 3
    n_nodes = 16

    def __init__(self, node1: Node, node2: Node, node3: Node, node4: Node,
                 node5: Node, node6: Node, node7: Node, node8: Node,
                 node9: Node, node10: Node, node11: Node, node12: Node,
                 node13: Node, node14: Node, node15: Node, node16: Node):
        self.nodes = [node1, node2, node3, node4, node5, node6, node7, node8,
                      node9, node10, node11, node12, node13, node14, node15,
                      node16]

        # Human addition (Jalani)
        # Calculate the 2D projection here, then put into a list
        self.l_list = []
        self.e_list = []

        for node in self.nodes:
            # Signed planar coordinates (sqrt(x**2) = |x| would mirror
            # any mesh with negative coordinates). Assumes the mesh lies in z = 0.
            self.l_list.append(node.x)
            self.e_list.append(node.y)

    def shp_func(self, idx, Q1, Q2) -> float:
        func = ekern.quad_ele_shp_func[self.order][idx]
        result = func.evalf(subs={ekern.Q1: Q1, ekern.Q2: Q2})
        return float(result)

    def shp_grad(self, idx, Q1, Q2) -> numpy.ndarray:
        func = ekern.quad_ele_shp_grad[self.order][idx]
        result = func.evalf(subs={ekern.Q1: Q1, ekern.Q2: Q2})
        return result

    def jac(self, Q1, Q2) -> numpy.ndarray:
        func = ekern.quad_ele_jac[self.order]
        subs = {ekern.Q1: Q1, ekern.Q2: Q2}
        for i in range(self.n_nodes):
            subs[l_[i]] = self.l_list[i]
            subs[e_[i]] = self.e_list[i]
        result = func.evalf(subs=subs)
        result = numpy.array(result.tolist(), dtype = float)
        return result

    def iso_to_phys(self, Q1, Q2) -> tuple:
        x = sum(self.shp_func(i, Q1, Q2)*self.nodes[i].x for i in range(self.n_nodes))
        y = sum(self.shp_func(i, Q1, Q2)*self.nodes[i].y for i in range(self.n_nodes))
        z = sum(self.shp_func(i, Q1, Q2)*self.nodes[i].z for i in range(self.n_nodes))
        return (x, y, z)

