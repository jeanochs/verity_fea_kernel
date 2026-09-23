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

// Set the global integration order to order 5
#define INT_ORDER_DEF SEC_INT_ORDER_5

// Import the Poisson Solver source directly to get the static functions
#include "../src/poisson_solver.c"

#define TOL 1e-5
#define PI (atan(1.0)*4)

struct Sec_Element* obj_ele = NULL;
struct Sec_Element* obj_ele_bound = NULL;
struct Sec_Element* obj_ele_lin = NULL;
struct Sec_Element* obj_ele_bound_lin = NULL;
FObj_2D* obj_func = NULL;
FObj_2D* bound_func = NULL;
FObj_2D* alpha_func = NULL;
FObj_2D* beta_func = NULL;

double obj_func_ptr(double x, double y) {
    return pow(sin((x + y)), 2);
}

double bound_func_ptr(double x, double y) {
    return x*x;
}

double return_num_2(double x, double y) {
    return 2;
}

double return_num_1(double x, double y) {
    return 1;
}

// Method of Manufactured Solutions: Function Definition Section
// This section defines the functions that will be passed into Verity's various functions to allow for the solution to this problem
double main_sol_field(double x, double y) {
    double t1 = sin(PI*x);
    double t2 = sin(PI*y);

    return t1*t2;

}

double gradient_func_top_region_field(double x, double y) {
    double t1 = sin(PI*x);
    double t2 = cos(PI*y);

    return PI*t1*t2;

}

double driving_func_field(double x, double y) {
    double t1 = 2*(PI*PI);
    double t2 = sin(PI*x);
    double t3 = sin(PI*y);

    return t1*t2*t3;

}


void create_test_elements() {
    // Allocate space for the elements
    struct Sec_Element* tmp1 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp2 = malloc(sizeof(struct Sec_Element));
    struct Sec_Element* tmp3 = malloc(sizeof(struct Sec_Element));

    if (!tmp1 || !tmp2 || !tmp3) return;

    obj_ele = tmp1;
    obj_ele_lin = tmp3;
    obj_ele_bound = tmp2;

    // Set nodes here
    struct Sec_Node n1_obj_ele = {1, 3, 0, 0};
    struct Sec_Node n2_obj_ele = {2, 0, 2, 0};
    struct Sec_Node n3_obj_ele = {3, 0, 0, 0};
    struct Sec_Node n4_obj_ele = {4, 1, 1, 0};
    struct Sec_Node n5_obj_ele = {5, 0, 1, 0};
    struct Sec_Node n6_obj_ele = {6, 1, 0, 0};
    struct Sec_Node nde_list_obj_ele[6] = {
        n1_obj_ele,
        n2_obj_ele,
        n3_obj_ele,
        n4_obj_ele,
        n5_obj_ele,
        n6_obj_ele
    };

    struct Sec_Node n1_obj_ele_bound = {7, 0, 0, 0};
    struct Sec_Node n2_obj_ele_bound = {8, 3, 0, 0};
    struct Sec_Node n3_obj_ele_bound = {9, 0.5, 0, 0};
    struct Sec_Node nde_list_obj_ele_bound[3] = {
        n1_obj_ele_bound,
        n2_obj_ele_bound,
        n3_obj_ele_bound
    };

    struct Sec_Node n1_obj_ele_lin = {7, 3, 3, 0};
    struct Sec_Node n2_obj_ele_lin = {8, 1.5, 4.5, 0};
    struct Sec_Node n3_obj_ele_lin = {9, 0.5, 3.5, 0};
    struct Sec_Node nde_list_obj_ele_lin[3] = {
        n1_obj_ele_lin,
        n2_obj_ele_lin,
        n3_obj_ele_lin
    };

    // Create the elements
    create_element(obj_ele, SEC_ELE_QUADRATIC_TRIA, nde_list_obj_ele, 6);
    create_element(obj_ele_bound, SEC_ELE_QUADRATIC_LINE, nde_list_obj_ele_bound, 3);

    create_element(obj_ele_lin, SEC_ELE_LINEAR_TRIA, nde_list_obj_ele_lin, 3);

}

void create_func_objs() {
    FObj_2D* tmp1 = malloc(sizeof(FObj_2D));
    FObj_2D* tmp2 = malloc(sizeof(FObj_2D));
    FObj_2D* tmp3 = malloc(sizeof(FObj_2D));
    FObj_2D* tmp4 = malloc(sizeof(FObj_2D));

    if (!tmp1 || !tmp2 || !tmp3 || !tmp4) return;

    obj_func = tmp2;
    bound_func = tmp1;
    alpha_func = tmp3;
    beta_func = tmp4;

    // Setup the function objects
    create_function_field_2D(obj_func, 0, 7, 5000, obj_func_ptr);
    create_function_field_2D(bound_func, -10, 10, 1000, bound_func_ptr);
    create_function_field_2D(alpha_func, -10, 10, 1000, return_num_2);
    create_function_field_2D(beta_func, -10, 10, 1000, return_num_1);

}

START_TEST(K_ij_integrand) {
    struct Sec_Internal_Poisson_Integrand_K_ij_Params integrand_params = {obj_ele, 1, 1};
    double res = integrand_K_ij(1.5, 2.3, &integrand_params);

    ck_assert_float_eq_tol(res, 16.810, TOL);

}
END_TEST

START_TEST(F_i_integrand) {
    struct Sec_Internal_Poisson_Integrand_F_i_Params integrand_params = {obj_ele_lin, obj_func, 1};
    double res = integrand_F_i(1.5, 2.3, &integrand_params);

    ck_assert_float_eq_tol(res, 1.55720786, TOL);

}
END_TEST

START_TEST(K_ij_bound_integrand) {
    struct Sec_Internal_Poisson_Integrand_Boundary_K_ij_Params integrand_params = {obj_ele_bound, alpha_func, beta_func, 0, 1};
    double res = integrand_boundary_K_ij(1.5, &integrand_params);

    ck_assert_float_eq_tol(res, 1.40625, TOL);


}
END_TEST

START_TEST(F_i_bound_integrand) {
    struct Sec_Internal_Poisson_Integrand_Boundary_F_i_Params integrand_params = {obj_ele_bound, beta_func, bound_func, 0};
    double res = integrand_boundary_F_i(1.5, &integrand_params);

    ck_assert_float_eq_tol(res, 0.84375, TOL);


}
END_TEST

START_TEST(K_ij_element) {
    gsl_matrix* receiving_matrix = gsl_matrix_alloc(6, 6);
    Poisson_K_ij(obj_ele, receiving_matrix, INT_ORDER_DEF);
    gsl_matrix_free(receiving_matrix);

    printf("Done.\n");



}
END_TEST

START_TEST(F_i_element) {
    gsl_vector* receiving_vector = gsl_vector_alloc(3);
    Poisson_F_i(obj_ele_lin, obj_func, receiving_vector, INT_ORDER_DEF);

    gsl_vector_free(receiving_vector);

    printf("Done.\n");


}
END_TEST

START_TEST(K_ij_bound_element) {
    gsl_matrix* receiving_matrix = gsl_matrix_alloc(3, 3);
    Poisson_K_ij_boundary(obj_ele_bound, alpha_func, beta_func, receiving_matrix, INT_ORDER_DEF);

    gsl_matrix_free(receiving_matrix);

    printf("Done.\n");


}
END_TEST

START_TEST(F_i_bound_element) {
    gsl_vector* receiving_vector = gsl_vector_alloc(3);
    Poisson_F_i_boundary(obj_ele_bound, bound_func, beta_func, receiving_vector, INT_ORDER_DEF);

    gsl_vector_free(receiving_vector);

    printf("Done.\n");


}
END_TEST

START_TEST(full_poisson_solve_coarse) {
    struct Sec_Mesh m_coarse;
    struct Sec_Mesh_Region r_coarse;

    // First, load the mesh
    FILE* mesh_file = fopen("test_meshes/poisson_solve_test_coarse.msh", "r");
    FILE* output_file = fopen("solution_vector_file.bin", "wb");
    FILE* log_file = fopen("log_file.txt", "w");
    if (!mesh_file || !output_file || !log_file) ck_abort_msg("Couldn't open mesh file. Please check.");
    parse_msh4(mesh_file, "poisson_solve_coarse", &m_coarse, &r_coarse);

    full_mesh_info(&m_coarse, &r_coarse, log_file);

    // Now, set up the boundary conditions
    struct Sec_BC_Def top_bc = create_bc_neumann("top", &gradient_func_top_region_field);
    struct Sec_BC_Def bottom_bc = create_bc_dirichlet("bottom", &main_sol_field);
    struct Sec_BC_Def right_bc = create_bc_dirichlet("right", &main_sol_field);
    struct Sec_BC_Def left_bc = create_bc_dirichlet("left", &main_sol_field);

    struct Sec_BC_Def bc_listing[4] = {top_bc, bottom_bc, right_bc, left_bc};

    // Allocate the Poisson Setup
    FObj_2D driving_func;
    create_function_field_2D(&driving_func, -5, 5, 5000, driving_func_field);
    struct Sec_Poisson_Setup setup_params = {driving_func, 4, bc_listing};

    // Allocate the solution vector
    gsl_vector* sol_vector = gsl_vector_alloc(m_coarse.num_nodes);

    // Solve!
    solve_poisson_2d(&m_coarse, &r_coarse, INT_ORDER_DEF, &setup_params, sol_vector);

    gsl_vector_fwrite(output_file, sol_vector);

    // Free up the boundary condition definitions
    for (int i = 0; i < 4; i++) {
        free_bc_def(&bc_listing[i]);
    }

    // Free up the driving function object
    free_function_field_2D(&driving_func);

    // Free up the mesh and mesh region objects
    free_mesh_object(&m_coarse);
    free_mesh_region_object(&r_coarse);

    // Free up the solution vector
    gsl_vector_free(sol_vector);

    // Close all file descriptors
    fclose(mesh_file);
    fclose(output_file);
    fclose(log_file);

    printf("Done.\n");



}
END_TEST

// Create the main testing suite
Suite* main_integrand_suite() {
    Suite* s = suite_create("Core: Integrand Tests");
    TCase* tc = tcase_create("Main");
    tcase_add_test(tc, K_ij_integrand);
    tcase_add_test(tc, F_i_integrand);
    tcase_add_test(tc, K_ij_bound_integrand);
    tcase_add_test(tc, F_i_bound_integrand);

    suite_add_tcase(s, tc);

    return s;

}

Suite* main_local_element_suite() {
    Suite* s = suite_create("Core: Local Element Matrices");
    TCase* tc = tcase_create("Main");
    tcase_add_test(tc, K_ij_element);
    tcase_add_test(tc, F_i_element);
    tcase_add_test(tc, K_ij_bound_element);
    tcase_add_test(tc, F_i_bound_element);

    suite_add_tcase(s, tc);

    return s;

}

Suite* full_poisson_solve_suite() {
    Suite* s = suite_create("The Poission Equation, Full Solve");
    TCase* tc = tcase_create("Main");
    tcase_add_test(tc, full_poisson_solve_coarse);

    suite_add_tcase(s, tc);

    return s;

}

int main() {
    init_solver();
    create_test_elements();
    create_func_objs();

    // Initialize and start running the tests
    Suite* s1 = main_integrand_suite();
    Suite* s2 = main_local_element_suite();
    Suite* s3 = full_poisson_solve_suite();
    SRunner* sr = srunner_create(s1);
    srunner_add_suite(sr, s2);
    srunner_add_suite(sr, s3);
    srunner_set_fork_status(sr, CK_NOFORK);
    srunner_run_all(sr, CK_NORMAL);
    int failures = srunner_ntests_failed(sr);
    srunner_free(sr);

    // Finally, free up those elements
    free(obj_ele);
    free(obj_ele_lin);
    free(obj_ele_bound);
    obj_ele = NULL;
    obj_ele_lin = NULL;
    obj_ele_bound = NULL;

    // Free the underlying object first, then the pointer space next
    free_function_field_2D(bound_func);
    free_function_field_2D(alpha_func);
    free_function_field_2D(beta_func);
    free_function_field_2D(obj_func);
    free(obj_func);
    free(bound_func);
    free(alpha_func);
    free(beta_func);

    obj_func = NULL;
    bound_func = NULL;
    alpha_func = NULL;
    beta_func = NULL;

    deinit_solver();

    return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;

}



