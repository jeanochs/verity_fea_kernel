/*
 * Verity - A first-principles finite element analysis solver
 * Copyright (C) 2026  Jalani Ziad Eanochs
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Affero General Public License as published
 * by the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Affero General Public License for more details.
 *
 * You should have received a copy of the GNU Affero General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */


// Internal file that contains the quadrature subroutines
#include <stdlib.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_permutation.h>
#include <math.h>

#include "secondary.h"

// Array length equals the highest order provided
// Up to Order 5
#define ORDER_MAX 5

/* Quadrature Tables Here
 * - 1D Rectalinear Quadrature Tables
 * The dimension of each array is [<number of points>][2];
 * the latter dimension is 2 because each entry is {<gauss point>, <weight>}
 * Due to the fact that Gauss-Legendre rules exactly evalute polynomials of order 2(num_gauss_points) - 1 or less, note that some of the arrays are copied.
 *
 * - 2D Triangular Quadrature Tables
 * These are pulled from Dunavant's 1985 paper "High Degree Efficient Symmetrical Gaussian Quadrature Rules for the Triangle."
 * Because these rules are symmetric, the nodes count does not increment by 1, but are instead directly grouped by which polynomial order (and below) that they exactly integrate.
 */

// 1D Rectalinear Section
struct Sec_Internal_Quad_Rect_1D {
    const size_t num_points;
    const double* points;
    const double* weights;

};

static const double _linear1_points[1] = {0};
static const double _linear2_points[2] = {-0.57735027, 0.57735027};
static const double _linear3_points[3] = {0, -0.77459667, 0.77459667};

static const double _linear1_weights[1] = {2};
static const double _linear2_weights[2] = {1, 1};
static const double _linear3_weights[3] = {0.8888889, 0.5555556, 0.5555556};

// NOTE: The index of each struct gives the number of points/weights in each struct
static const struct Sec_Internal_Quad_Rect_1D linear_quad_table[ORDER_MAX] = {
    {1, _linear1_points, _linear1_weights },
    {2, _linear2_points, _linear2_weights },
    {2, _linear2_points, _linear2_weights },
    {3, _linear3_points, _linear3_weights },
    {3, _linear3_points, _linear3_weights },

};

// 2D Triangular Section
struct Sec_Internal_Quad_Tria_2D {
    const size_t num_points;
    const double (*points)[2];
    const double* weights;
};

static const double _tria1_points[1][2] = {
    {0.3333333333, 0.33333333}
};


static const double _tria3_points[3][2] = {
    {0.1666667, 0.1666667},
    {0.6666667, 0.1666667},
    {0.1666667, 0.6666667}
};

static const double _tria4_points[4][2] = {
    {0.33333333, 0.33333333},
    {0.6, 0.2},
    {0.2, 0.2},
    {0.2, 0.2}
};

static const double _tria6_points[6][2] = {
    {0.1081030182, 0.4459484909},
    {0.4459484909, 0.1081030182},
    {0.4459484909, 0.4459484909},
    {0.81684757298, 0.0915762135},
    {0.0915762135, 0.0915762135},
    {0.0915762135, 0.81684757298}
};

static const double _tria7_points[7][2] = {
    {0.1012865073, 0.1012865073},
    {0.7974269853, 0.1012865073},
    {0.1012865073, 0.7974269853},
    {0.4701420641, 0.0597158717},
    {0.4701420641, 0.4701420641},
    {0.0597158717, 0.4701420641},
    {0.3333333333, 0.3333333333}
};

static const double _tria1_weights[1] = {
    1
};

static const double _tria3_weights[3] = {
    0.1666667,
    0.1666667,
    0.1666667
};

static const double _tria4_weights[4] = {
    -0.5625,
    0.52083333,
    0.52083333,
    0.52083333
};

static const double _tria6_weights[6] = {
    0.2233815897,
    0.2233815897,
    0.2233815897,
    0.109951744,
    0.109951744,
    0.109951744
};

static const double _tria7_weights[7] = {
    0.1259391805,
    0.1259391805,
    0.1259391805, 
    0.1329341528,                   
    0.1329341528,                   
    0.1329341528,                   
    0.225
};

static const struct Sec_Internal_Quad_Tria_2D tria_quad_table[ORDER_MAX] = {
    {1, _tria1_points, _tria1_weights},
    {3, _tria3_points, _tria3_weights},
    {4, _tria4_points, _tria4_weights},
    {6, _tria6_points, _tria6_weights},
    {7, _tria7_points, _tria7_weights}
};


// Individual subroutines
// Note that the `integrand_params` field can take a NULL pointer
static double quad_rectilinear_1D(double (*integrand) (double, void*), void* integrand_params, struct Sec_Element* e, enum Sec_Integration_Order ord) {
    double result = 0;

    int num_gauss_points = linear_quad_table[ord].num_points;
    for (int i = 0; i < num_gauss_points; i++) {
        double p = linear_quad_table[num_gauss_points].points[i];
        double w = linear_quad_table[num_gauss_points].weights[i];

        // Get the Jacobian
        Sec_FlatArray jac = e->jacobian(e, p);
        double jac_deter = fabs(jac.flat_array[0]);

        // Get the physical point from the isoparametric point
        double p_phy = e->x_iso(e, p);

        // Evaluate the integrand at the given points
        result += w*integrand(p, integrand_params)*jac_deter;

    }

    return result;

}

// The element is needed in this function to get a Jacobian
static double quad_triangular_2D(double (*integrand) (double, double, void*), void* integrand_params, struct Sec_Element* e, enum Sec_Integration_Order ord) {
    double result = 0;

    size_t num_gauss_points = tria_quad_table[ord].num_points;

    for (int i = 0; i < num_gauss_points; i++) {
        double w = tria_quad_table[ord].weights[i];
        double p_i = tria_quad_table[ord].points[i][0];
        double p_j = tria_quad_table[ord].points[i][1];

        Sec_FlatArray jac = e->jacobian(e, p_i, p_j);
        double n0 = jac.flat_array[0];
        double n1 = jac.flat_array[1];
        double n2 = jac.flat_array[2];
        double n3 = jac.flat_array[3];
        double det = n0*n3 - n1*n2;

        // Get the physical point from the isoparametric point
        // Not using anymore, I think
        double p_i_phy = e->x_iso(e, p_i, p_j);
        double p_j_phy = e->y_iso(e, p_i, p_j);

        result += 0.5*w*integrand(p_i, p_j, integrand_params)*fabs(det);


    }

    return result;

}

static double quad_rectilinear_2D(double (*integrand) (double, double, void*), void* integrand_params, struct Sec_Element* e, size_t num_gauss_points) {
    double result = 0;

    // Check 
    for (int i = 0; i < num_gauss_points; i++) {
        // TODO: Don't really like the minus 1, need to change the entire order choosing scheme (mentioned in points (2) and (5) in the notes document).
        double p_i = linear_quad_table[num_gauss_points - 1].points[i];
        double w_i = linear_quad_table[num_gauss_points - 1].weights[i];

        for (int j = 0; j < num_gauss_points; j++) {
            double p_j = linear_quad_table[num_gauss_points - 1].points[j];
            double w_j = linear_quad_table[num_gauss_points - 1].weights[j];

            Sec_FlatArray jac = e->jacobian(e, p_i, p_j);
            double n0 = jac.flat_array[0];
            double n1 = jac.flat_array[1];
            double n2 = jac.flat_array[2];
            double n3 = jac.flat_array[3];
            double det = n0*n3 - n1*n2;

            // Get the physical point from the isoparametric point
            // Not using anymore, I think
            double p_i_phy = e->x_iso(e, p_i, p_j);
            double p_j_phy = e->y_iso(e, p_i, p_j);

            result += w_i*w_j*integrand(p_i, p_j, integrand_params)*det;


        }

    }

    return result;

}

static double quad_2D(double (*integrand) (double, double, void*), void* integrand_params, struct Sec_Element* e, size_t num_gauss_points) {
    double result = 0;

    // Switch table that depends upon element type
    switch (e->type) {
        case SEC_ELE_LINEAR_TRIA:
        case SEC_ELE_QUADRATIC_TRIA:
        case SEC_ELE_CUBIC_TRIA:
            // TODO: VERY broken Gauss point selection here.
            // Note that, if any other number other than 0 or 1 is passed to the main function, that the triangular subroutine would freak out since it designed for an enum. REALLY HAVE TO TAKE CARE OF THIS.
            result = quad_triangular_2D(integrand, integrand_params, e, num_gauss_points);
            break;

        case SEC_ELE_LINEAR_QUAD:
        case SEC_ELE_QUADRATIC_QUAD:
        case SEC_ELE_CUBIC_QUAD:
            result = quad_rectilinear_2D(integrand, integrand_params, e, num_gauss_points);
            break;

        default:
            // Need an error condition here
            return 0;
    }

    return result;

}

