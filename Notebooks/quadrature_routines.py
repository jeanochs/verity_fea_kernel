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
Quadrature Routines

"""

import numpy as np

rectilinear_1d_tables = { # Organized by number of Gauss points, functions will reference based on order
    # (p, w)
    1: [ (0, 2) ],
    2: [
        (1/np.sqrt(3), 1),
        (-1/np.sqrt(3), 1)
    ],
    3: [
        (0, 8/9),
        (np.sqrt(3/5), 5/9),
        (-np.sqrt(3/5), 5/9)
    ],
    4: [
        (-0.3399810435848563, (18 + np.sqrt(30))/36),
        (0.3399810435848563, (18 + np.sqrt(30))/36),
        (-0.8611363115940526, (18 - np.sqrt(30))/36),
        (0.8611363115940526, (18 - np.sqrt(30))/36)
    ],
    5: [
        (0, 128/225),
        (-0.538469310105683, (322 + 13*np.sqrt(70))/900),
        (0.538469310105683, (322 + 13*np.sqrt(70))/900),
        (-0.906179845938664, (322 - 13*np.sqrt(70))/900),
        (0.906179845938664, (322 - 13*np.sqrt(70))/900)
    ]
}

triangular_tables = { # Organized directly by order, from Dunavant
    # (p1, p2, w)
    1: [
        (0.333333333, 0.333333333, 1)
    ],
    2: [
        (0.16666667, 0.16666667, 0.333333333),
        (0.66666667, 0.16666667, 0.333333333),
        (0.16666667, 0.66666667, 0.333333333)
    ],
    3: [
        (0.3333333333, 0.3333333333, -0.5625),
        (0.6, 0.2, 0.52083333),
        (0.2, 0.6, 0.52083333),
        (0.2, 0.2, 0.52083333),
    ],
    4: [
        (0.1081030182, 0.4459484909, 0.2233815897),
        (0.4459484909, 0.1081030182, 0.2233815897),
        (0.4459484909, 0.4459484909, 0.2233815897),
        (0.81684757298, 0.0915762135, 0.109951744),
        (0.0915762135, 0.0915762135, 0.109951744),
        (0.0915762135, 0.81684757298, 0.109951744)
    ],
    5: [
        (0.1012865073, 0.1012865073, 0.1259391805),
        (0.7974269853, 0.1012865073, 0.1259391805),
        (0.1012865073, 0.7974269853, 0.1259391805), 
        (0.4701420641, 0.0597158717, 0.1323941528),                   
        (0.4701420641, 0.4701420641, 0.1323941528),                   
        (0.0597158717, 0.4701420641, 0.1323941528),                   
        (0.3333333333, 0.3333333333, 0.225)
    ]
}

def quad_rectilinear_1D(integrand_func, element_1D, order: int) -> float:
    # Calculate the number of points needed
    if (order > 5): raise Exception("Order must be 5 or less.")
    num_gauss_points = np.floor((order + 2)/2)
    quad_list = rectilinear_1d_tables[num_gauss_points]
    result = 0
    for i in range(len(quad_list)):
        weight = quad_list[i][1]
        point = quad_list[i][0]
        jac_det = abs(element_1D.jac(point))
        result += weight*integrand_func(point)*jac_det

    return result

def quad_triangular(integrand_func, element_tria_2D, order: int) -> float:
    if (order > 5): raise Exception("Order must be 5 or less.")
    quad_list = triangular_tables[order]
    result = 0
    for i in range(len(quad_list)):
        weight = quad_list[i][2]
        p1 = quad_list[i][0]
        p2 = quad_list[i][1]
        jac_det = abs(np.linalg.det(element_tria_2D.jac(p1, p2)))
        result_m = 0.5*weight*integrand_func((p1, p2))*jac_det

        # Isolate the one value
        result += result_m

    return result

def quad_rectilinear_2D(integrand_func, element_2D, order: int) -> float:
    if (order > 5): raise Exception("Order must be 5 or less.")
    num_gauss_points = np.floor((order + 2)/2)
    quad_list = rectilinear_1d_tables[num_gauss_points]
    result = 0
    for i in range(len(quad_list)):
        w1 = quad_list[i][1]
        p1 = quad_list[i][0]

        for j in range(len(quad_list)):
            w2 = quad_list[j][1]
            p2 = quad_list[j][0]

            jac_det = np.linalg.det(element_2D.jac(p1, p2))

            result += w1*w2*integrand_func((p1, p2))*jac_det

    return result

