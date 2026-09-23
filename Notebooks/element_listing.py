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


# Element Listing file
# This file contains shape functions and whatnot for the elements

import sympy as sp
from sympy import Rational as Frac

# Define the variables to use
l = sp.Symbol(r"\lambda")
e = sp.Symbol(r"\epsilon")

# Triangular (barycentric) coordinates
L1, L2 = sp.symbols("L_1 L_2")
Q1, Q2 = sp.symbols("Q_1 Q_2")

e_ = [sp.Symbol(f"\\epsilon_{i}") for i in range(1, 16 + 1)]
l_ = [sp.Symbol(f"\\lambda_{i}") for i in range(1, 16 + 1)]

# Function names, by element
line_ele_shp_func_name = {
    1: [sp.Symbol(f"N_{{{i}}}^{{L1}}({l})") for i in range(1, 2 + 1)],
    2: [sp.Symbol(f"N_{{{i}}}^{{L2}}({l})") for i in range(1, 3 + 1)],
    3: [sp.Symbol(f"N_{{{i}}}^{{L3}}({l})") for i in range(1, 4 + 1)],
}

tria_ele_shp_func_name = {
    1: [sp.Symbol(f"N_{{{i}}}^{{T1}}({L1}, {L2})") for i in range(1, 3 + 1)],
    2: [sp.Symbol(f"N_{{{i}}}^{{T2}}({L1}, {L2})") for i in range(1, 6 + 1)],
    3: [sp.Symbol(f"N_{{{i}}}^{{T3}}({L1}, {L2})") for i in range(1, 10 + 1)],
}

quad_ele_shp_func_name = {
    1: [sp.Symbol(f"N_{{{i}}}^{{Q1}}({Q1}, {Q2})") for i in range(1, 4 + 1)],
    2: [sp.Symbol(f"N_{{{i}}}^{{Q2}}({Q1}, {Q2})") for i in range(1, 9 + 1)],
    3: [sp.Symbol(f"N_{{{i}}}^{{Q3}}({Q1}, {Q2})") for i in range(1, 16 + 1)],
}

line_ele_shp_grad_name = {
    1: [sp.Symbol(f"\nabla N_{{{i}}}^{{L1}}({l})") for i in range(1, 2 + 1)],
    2: [sp.Symbol(f"\nabla N_{{{i}}}^{{L2}}({l})") for i in range(1, 3 + 1)],
    3: [sp.Symbol(f"\nabla N_{{{i}}}^{{L3}}({l})") for i in range(1, 4 + 1)],
}

tria_ele_shp_grad_name = {
    1: [sp.Symbol(f"\nabla N_{{{i}}}^{{T1}}({L1}, {L2})") for i in range(1, 3 + 1)],
    2: [sp.Symbol(f"\nabla N_{{{i}}}^{{T2}}({L1}, {L2})") for i in range(1, 6 + 1)],
    3: [sp.Symbol(f"\nabla N_{{{i}}}^{{T3}}({L1}, {L2})") for i in range(1, 10 + 1)],
}

quad_ele_shp_grad_name = {
    1: [sp.Symbol(f"\nabla N_{{{i}}}^{{Q1}}({Q1}, {Q2})") for i in range(1, 4 + 1)],
    2: [sp.Symbol(f"\nabla N_{{{i}}}^{{Q2}}({Q1}, {Q2})") for i in range(1, 9 + 1)],
    3: [sp.Symbol(f"\nabla N_{{{i}}}^{{Q3}}({Q1}, {Q2})") for i in range(1, 16 + 1)],
}

line_ele_jac_name = {
    1: sp.Symbol(f"J^{{L1}}({l})"),
    2: sp.Symbol(f"J^{{L2}}({l})"),
    3: sp.Symbol(f"J^{{L3}}({l})")
}

tria_ele_jac_name = {
    1: sp.MatrixSymbol(f"J^{{T1}}({L1}, {L2})", 2, 2),
    2: sp.MatrixSymbol(f"J^{{T2}}({L1}, {L2})", 2, 2),
    3: sp.MatrixSymbol(f"J^{{T3}}({L1}, {L2})", 2, 2)
}

quad_ele_jac_name = {
    1: sp.MatrixSymbol(f"J^{{Q1}}({Q1}, {Q2})", 2, 2),
    2: sp.MatrixSymbol(f"J^{{Q2}}({Q1}, {Q2})", 2, 2),
    3: sp.MatrixSymbol(f"J^{{Q3}}({Q1}, {Q2})", 2, 2)
}

line_ele_shp_func = {
    1: [
        Frac(1, 2)*(1 - l),
        Frac(1, 2)*(l + 1)
        ],
    2: [
        Frac(1, 2)*l*(l - 1),
        Frac(1, 2)*l*(l + 1),
        1 - l**2
        ],
    3: [
        Frac(-9, 16)*l**3 + Frac(9, 16)*l**2 + Frac(1, 16)*l - Frac(1, 16),
        Frac(9, 16)*l**3 + Frac(9, 16)*l**2 - Frac(1, 16)*l - Frac(1, 16),
        Frac(27, 16)*l**3 - Frac(9, 16)*l**2 - Frac(27, 16)*l + Frac(9, 16),
        Frac(-27, 16)*l**3 - Frac(9, 16)*l**2 + Frac(27, 16)*l + Frac(9, 16)
        ]
}

tria_ele_shp_func = {
    1: [
        L1,
        L2,
        1 - L1 - L2
        ],
    2: [
        L1*(2*L1 - 1),
        L2*(2*L2 - 1),
        (1 - L1 - L2)*(2*(1 - L1 - L2) - 1),
        4*L1*L2,
        4*L2*(1 - L1 - L2),
        4*L1*(1 - L1 - L2)
        ],
    3: [
        Frac(9, 2)*L1*(L1 - Frac(1, 3))*(L1 - Frac(2, 3)),
        Frac(9, 2)*L2*(L2 - Frac(1, 3))*(L2 - Frac(2, 3)),
        Frac(9, 2)*(1 - L1 - L2)*((1 - L1 - L2) - Frac(1, 3))*((1 - L1 - L2) - Frac(2, 3)),
        Frac(27, 2)*L1*L2*(L1 - Frac(1, 3)),
        Frac(27, 2)*L1*L2*(L2 - Frac(1, 3)),
        Frac(27, 2)*L2*(1 - L1 - L2)*(L2 - Frac(1, 3)),
        Frac(27, 2)*L2*(1 - L1 - L2)*((1 - L1 - L2) - Frac(1, 3)),
        Frac(27, 2)*L1*(1 - L1 - L2)*((1 - L1 - L2) - Frac(1, 3)),
        Frac(27, 2)*L1*(1 - L1 - L2)*(L1 - Frac(1, 3)),
        27*L1*L2*(1 - L1 - L2)
        ]
}

# Quad Elements are constructed as a tensor product of the line elements
# The below tables relate the index of the quad shape function to the two indices of the line element's shape function
quad_ele_table = {
    1: {
        1: (1, 1),
        2: (2, 1),
        3: (2, 2),
        4: (1, 2)
        },
    2: {
        1: (1, 1),
        2: (2, 1),
        3: (2, 2),
        4: (1, 2),
        5: (3, 1),
        6: (2, 3),
        7: (3, 2),
        8: (1, 3),
        9: (3, 3)
        },
    3: {
        1: (1, 1),
        2: (2, 1),
        3: (2, 2),
        4: (1, 2),
        5: (3, 1),
        6: (4, 1),
        7: (2, 3),
        8: (2, 4),
        9: (4, 2),
        10: (3, 2),
        11: (1, 4),
        12: (1, 3),
        13: (3, 3),
        14: (4, 3),
        15: (4, 4),
        16: (3, 4)
        }
}


# Shape functions generated here
# Will just spell it out since list comprehension is too complicated here
quad_ele_shp_func = {
    1: [],
    2: [],
    3: []
    }

# Populating by order
for o in range(1, 4):
    for i, j in quad_ele_table[o].values():
        line_shp_1 = line_ele_shp_func[o][i - 1].subs(l, Q1)
        line_shp_2 = line_ele_shp_func[o][j - 1].subs(l, Q2)
        quad_ele_shp_func[o].append(line_shp_1*line_shp_2)

# All Shape functions have been generated now.
# From this, the Shape function derivatve/gradient, isoprametric-to-physical, and Jacobian can be derived

# Shape Function Gradient
line_ele_shp_grad = {
    1: [],
    2: [],
    3: []
}

# Shape Function Gradient
tria_ele_shp_grad = {
    1: [],
    2: [],
    3: []
}

quad_ele_shp_grad = {
    1: [],
    2: [],
    3: []
}

for order, listing in line_ele_shp_func.items():
    for func in listing:
        # Calculate the derivative
        shp_derv = sp.diff(func, l)
        line_ele_shp_grad[order].append(sp.Matrix([shp_derv]))

for order, listing in tria_ele_shp_func.items():
    for func in listing:
        # Calculate the derivative
        shp_derv_1 = sp.diff(func, L1)
        shp_derv_2 = sp.diff(func, L2)
        tria_ele_shp_grad[order].append(sp.Matrix([[shp_derv_1], [shp_derv_2]]))

for order, listing in quad_ele_shp_func.items():
    for func in listing:
        # Calculate the derivative
        shp_derv_1 = sp.diff(func, Q1)
        shp_derv_2 = sp.diff(func, Q2)
        quad_ele_shp_grad[order].append(sp.Matrix([[shp_derv_1], [shp_derv_2]]))

# Finally, derive the Jacobian
line_ele_jac = {
    1: 0,
    2: 0,
    3: 0
}

tria_ele_jac = {
    1: 0,
    2: 0,
    3: 0
}

quad_ele_jac = {
    1: 0,
    2: 0,
    3: 0
}

for order, listing in line_ele_shp_func.items():
    iso_equ = sum([sp.diff(listing[i], l)*l_[i] for i in range(order + 1)])
    line_ele_jac[order] = iso_equ

for order, listing in tria_ele_shp_func.items():
    tria_num = sum(range((order + 1) + 1))
    t11 = sum([sp.diff(listing[i], L1)*l_[i] for i in range(tria_num)])
    t12 = sum([sp.diff(listing[i], L1)*e_[i] for i in range(tria_num)])
    t21 = sum([sp.diff(listing[i], L2)*l_[i] for i in range(tria_num)])
    t22 = sum([sp.diff(listing[i], L2)*e_[i] for i in range(tria_num)])

    tria_ele_jac[order] = sp.Matrix([[t11, t12], [t21, t22]])

for order, listing in quad_ele_shp_func.items():
    squr_num = (order + 1)**2
    t11 = sum([sp.diff(listing[i], Q1)*l_[i] for i in range(squr_num)])
    t12 = sum([sp.diff(listing[i], Q1)*e_[i] for i in range(squr_num)])
    t21 = sum([sp.diff(listing[i], Q2)*l_[i] for i in range(squr_num)])
    t22 = sum([sp.diff(listing[i], Q2)*e_[i] for i in range(squr_num)])

    quad_ele_jac[order] = sp.Matrix([[t11, t12], [t21, t22]])
