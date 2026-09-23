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

#include <stdlib.h>
#include <stdio.h>
#include <check.h>
#include <math.h>

#include "secondary.h"

// Include the quadrature subroutines directly since they are static functions
#include "../src/quadrature_subroutines.c"

#define TOL 1e-3

struct Sec_Element* line_ele = NULL;
struct Sec_Element* tria_ele = NULL;
struct Sec_Element* quad_ele = NULL;
Function_Field* func_x = NULL;
FObj_2D* func_xy = NULL;

double func_x_1D(double x, void* params) {
    return 3*pow(x, 3) - 1.7*(x*x) + 4;
}

double func_xy_2D(double x, double y, void* params) {
    return (x + y)*(x + y);
}

void create_test_elements() {
    // Allocate space for the elements
    struct Sec_Element* tmp1 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp2 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp3 = malloc(sizeof(struct Sec_Element));

    if (!tmp1 || !tmp2 || !tmp3) return;

    line_ele = tmp1;
    tria_ele = tmp2;
    quad_ele = tmp3;

    // Set nodes here
    struct Sec_Node n1_obj_line_ele = {1, 0, 0, 0};
    struct Sec_Node n2_obj_line_ele = {2, 5, 0, 0};
    struct Sec_Node nde_list_line_ele[2] = {
        n1_obj_line_ele,
        n2_obj_line_ele,
    };

    struct Sec_Node n1_obj_tria_ele = {3, 0, 0, 0};
    struct Sec_Node n2_obj_tria_ele = {4, 3, 0, 0};
    struct Sec_Node n3_obj_tria_ele = {5, 0, 5, 0};
    struct Sec_Node nde_list_tria_ele[3] = {
        n1_obj_tria_ele,
        n2_obj_tria_ele,
        n3_obj_tria_ele 
    };

    struct Sec_Node n1_obj_quad_ele = {6, 0, 0, 0};
    struct Sec_Node n2_obj_quad_ele = {7, 3, 0, 0};
    struct Sec_Node n3_obj_quad_ele = {8, 3, 5, 0};
    struct Sec_Node n4_obj_quad_ele = {9, 0, 5, 0};
    struct Sec_Node nde_list_quad_ele[4] = {
        n1_obj_quad_ele,
        n2_obj_quad_ele,
        n3_obj_quad_ele,
        n4_obj_quad_ele 
    };

    // Create the elements
    create_element(line_ele, SEC_ELE_LINEAR_LINE, nde_list_line_ele, 2);
    create_element(tria_ele, SEC_ELE_LINEAR_TRIA, nde_list_tria_ele, 3);
    create_element(quad_ele, SEC_ELE_LINEAR_QUAD, nde_list_quad_ele, 4);

}

void create_func_objs() {
    Function_Field* tmp1 = malloc(sizeof(Function_Field));
    FObj_2D* tmp2 = malloc(sizeof(FObj_2D));

    if (!tmp1 || !tmp2 ) return;

    func_x = tmp1;
    func_xy = tmp2;

    // Setup the function objects
    // create_function_field(func_x, -10, 10, 1000, func_x_1D);
    // create_function_field_2D(func_xy, -10, 10, 1000, func_xy_2D);

}

START_TEST(quadrature_test_1D) {
    double result = quad_rectilinear_1D(func_x_1D, NULL, line_ele, SEC_INT_ORDER_5);

    ck_assert_float_eq_tol(result, 417.91666667, TOL);

}
END_TEST

START_TEST(quadrature_test_tria) {
    double result = quad_triangular_2D(func_xy_2D, NULL, tria_ele, SEC_INT_ORDER_5);

    ck_assert_float_eq_tol(result, 61.25, TOL);

}
END_TEST

START_TEST(quadrature_test_2D) {
    double result = quad_rectilinear_2D(func_xy_2D, NULL, quad_ele, SEC_INT_ORDER_5);

    ck_assert_float_eq_tol(result, 282.5, TOL);

}
END_TEST

Suite* main_quadrature_suite() {
    Suite* s = suite_create("Core: Quadrature Routines Test");
    TCase* tc = tcase_create("Main");
    tcase_add_test(tc, quadrature_test_1D);
    tcase_add_test(tc, quadrature_test_tria);
    tcase_add_test(tc, quadrature_test_2D);

    suite_add_tcase(s, tc);

    return s;
}

int main() {
    // Initialize the solver, then create elements and function objects
    init_solver();
    create_test_elements();
    create_func_objs();

    // Create the test suite and run tests
    Suite* s = main_quadrature_suite();
    SRunner* sr = srunner_create(s);
    srunner_run_all(sr, CK_NORMAL);
    int failures = srunner_ntests_failed(sr);
    srunner_free(sr);

    // Free up all resources and de-initialize the solver
    free(line_ele);
    free(tria_ele);
    free(quad_ele);
    line_ele = NULL;
    tria_ele = NULL;
    quad_ele = NULL;

    // free_function_field(func_x);
    // free_function_field_2D(func_xy);
    free(func_x);
    free(func_xy);
    func_x = NULL;
    func_xy = NULL;
    deinit_solver();

    return (failures == 0) ? EXIT_SUCCESS: EXIT_FAILURE;

}

