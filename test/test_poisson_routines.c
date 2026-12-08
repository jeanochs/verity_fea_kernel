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

// Set the global integration order to order 4
#define INT_ORDER_DEF SEC_INT_ORDER_4

// Import the Poisson Solver source directly to get the static functions
#include "../src/poisson_solver.c"

#define TOL 1e-5
#define PI (atan(1.0)*4)


struct Sec_Element* obj_ele = NULL;
struct Sec_Element* obj_ele_bound = NULL;
struct Sec_Element* obj_ele_lin = NULL;
struct Sec_Element* obj_ele_bound_lin = NULL;
FObj* obj_func = NULL;
FObj* bound_func = NULL;
FObj* alpha_func = NULL;
FObj* beta_func = NULL;

// Alpha and beta functions used specifically for the creation of the function objects for the second coarse mesh test
char* alpha_func_expr = "2*(x + y)";
char* beta_func_expr = "4*x + 3*y";

// Method of Manufactured Solutions: Function Definition Section
// This section defines the functions that will be passed into Verity's various functions to allow for the solution to this problem
// Given that they are equation strings, I will organize them into static arrays
char* ms_1_array[3] = {
    "sin(3.14159265*x)*sin(3.14159265*y)", // Main Solution Field
    "3.14159265*sin(3.14159265*x)*cos(3.14159265*y)", // Gradient Function, Top Side
    "2*(3.14159265^2)*sin(3.14159265*x)*sin(3.14159265*y)" // Driving Function 
};

// Robin condition specifically for the first manufactured solution
// TODO: Whenever the Function Object is able to compose other objecs from previously instatiated objects, be sure to change this long expression
char* ms_1_robin_bottom = "\
(2*(x + y)) * sin(3.14159265*x)*sin(3.14159265*y) \
+ (4*x + 3*y) * -3.14159265*sin(3.14159265*x)*cos(3.14159265*y)";

char* global_var_list[2] = {"x", "y"};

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

double gradient_func_bottom_region_field(double x, double y) {
    double t1 = sin(PI*x);
    double t2 = cos(PI*y);

    return -PI*t1*t2;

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
    struct Sec_Node n1_obj_ele = {1, 1, 3, 0, 0};
    struct Sec_Node n2_obj_ele = {2, 2, 0, 2, 0};
    struct Sec_Node n3_obj_ele = {3, 3, 0, 0, 0};
    struct Sec_Node n4_obj_ele = {4, 4, 1, 1, 0};
    struct Sec_Node n5_obj_ele = {5, 5, 0, 1, 0};
    struct Sec_Node n6_obj_ele = {6, 6, 1, 0, 0};
    struct Sec_Node nde_list_obj_ele[6] = {
        n1_obj_ele,
        n2_obj_ele,
        n3_obj_ele,
        n4_obj_ele,
        n5_obj_ele,
        n6_obj_ele
    };

    struct Sec_Node n1_obj_ele_bound = {7, 7, 0, 0, 0};
    struct Sec_Node n2_obj_ele_bound = {8, 8, 3, 0, 0};
    struct Sec_Node n3_obj_ele_bound = {9, 9, 0.5, 0, 0};
    struct Sec_Node nde_list_obj_ele_bound[3] = {
        n1_obj_ele_bound,
        n2_obj_ele_bound,
        n3_obj_ele_bound
    };

    struct Sec_Node n1_obj_ele_lin = {7, 7, 3, 3, 0};
    struct Sec_Node n2_obj_ele_lin = {8, 8, 1.5, 4.5, 0};
    struct Sec_Node n3_obj_ele_lin = {9, 9, 0.5, 3.5, 0};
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
    FObj* tmp1 = malloc(sizeof(FObj));
    FObj* tmp2 = malloc(sizeof(FObj));
    FObj* tmp3 = malloc(sizeof(FObj));
    FObj* tmp4 = malloc(sizeof(FObj));

    if (!tmp1 || !tmp2 || !tmp3 || !tmp4) return;

    obj_func = tmp2;
    bound_func = tmp1;
    alpha_func = tmp3;
    beta_func = tmp4;

    // Setup the function objects
    char* var_list_1[1] = {"x"};
    char* var_list_2[2] = {"x", "y"};
    parse_equ_string(obj_func, "(sin(x + y))^2", 2, var_list_2); 
    parse_equ_string(bound_func, "x^2", 1, var_list_1); 
    parse_equ_string(alpha_func, "2", 0, NULL); 
    parse_equ_string(beta_func, "1", 0, NULL); 

}

// Answer Arrays for Local Assembly Tests
double K_ij_local_answers[36] = {
3.45926062e-001,  5.04805771e-126,  1.76111213e-001,
       -1.82407577e-001,  1.82407577e-001, -5.22037275e-001,
        5.04805771e-126,  4.50000001e-001,  1.50000000e-001,
       -1.33333334e-001, -6.00000001e-001,  1.33333334e-001,
        1.76111213e-001,  1.50000000e-001,  1.07733417e+000,
        7.51117444e-002, -5.41778411e-001, -9.36778717e-001,
       -1.82407577e-001, -1.33333334e-001,  7.51117444e-002,
        3.90659357e+000, -1.63992690e+000, -2.02603750e+000,
        1.82407577e-001, -6.00000001e-001, -5.41778411e-001,
       -1.63992690e+000,  2.83992690e+000, -2.40629167e-001,
       -5.22037275e-001,  1.33333334e-001, -9.36778717e-001,
       -2.02603750e+000, -2.40629167e-001,  3.59214933e+000
};

double F_i_local_answers[6] = {0.04312196, -0.02424519, -0.10812881, 0.73489194, 0.44907692, 0.61992262 };
double K_ij_boundary_local_answers[9] = { 0.05163978, -0.20655911, -0.10327956, -0.20655911, 1.60083312, 0.929516, -0.10327956, 0.929516, 3.21749096};
double F_i_boundary_local_answers[3] = { -0.75652275,  5.95664839,  3.80008376 };

// Full Answer Array and Verily Mapping
// Note that this answer array comes from Verily, where its mesh mapping is different from Gmsh's numbering.
// The first array simply maps the Verily node index to the Gmsh/Verity node index, while the second array are the actual solution numbers from Verily. 
// Note also that Gmsh node counts are 1-indexed.
int node_mapping[25][2] = {
    // Verily - Verity
    { 0, 1 },
    { 1, 5 },
    { 2, 6 },
    { 3, 7 },
    { 4, 2 },
    { 5, 16 },
    { 6, 17 },
    { 7, 20 },
    { 8, 23 },
    { 9, 8 },
    { 10, 15 },
    { 11, 18 },
    { 12, 21 },
    { 13, 24 },
    { 14, 9 },
    { 15, 14 },
    { 16, 19 },
    { 17, 22 },
    { 18, 25 },
    { 19, 10 },
    { 20, 4 },
    { 21, 13 },
    { 22, 12 },
    { 23, 11 }, 
    { 24, 3 }

};

// Answers from Verily for the Dirichlet/Neumann only conditions
double full_poisson_solve_answers_1[25] = {
    0.00000000e+00, 0.00000000e+00, 0.00000000e+00, 0.00000000e+00,
    0.00000000e+00, 0.00000000e+00, 4.73306049e-01, 6.79272080e-01,
    4.87329740e-01, 8.65956056e-17, 0.00000000e+00, 6.86565666e-01,
    9.69320639e-01, 6.84260728e-01, 1.22464680e-16, 0.00000000e+00,
    5.16504082e-01, 7.14011481e-01, 4.93260638e-01, 8.65956056e-17,
    0.00000000e+00, 7.96530292e-02, 8.98286700e-02, 4.73838942e-02,
    1.49975978e-32
};

// Answers from Verily with all three BCs applied
double full_poisson_solve_answers_2[25] = {
    0.00000000e+00, 4.67758127e-02, 8.76990904e-02, 7.72494304e-02,
    0.00000000e+00, 0.00000000e+00, 4.98834313e-01, 7.21150278e-01,
    5.21026191e-01, 8.65956056e-17, 0.00000000e+00, 7.00024714e-01,
    9.89909625e-01, 6.99918903e-01, 1.22464680e-16, 0.00000000e+00,
    5.24223023e-01, 7.25372003e-01, 5.01607901e-01, 8.65956056e-17,
    0.00000000e+00, 8.57092249e-02, 9.86155694e-02, 5.37542508e-02,
    1.49975978e-32
};




// The evaluation point for the integrands
double eval_p[2] = {1.5, 2.3};

START_TEST(K_ij_integrand) {
    struct Sec_Internal_Poisson_Integrand_K_ij_Params integrand_params = {obj_ele, 1, 1};
    double res = integrand_K_ij(eval_p[0], eval_p[1], &integrand_params);

    ck_assert_float_eq_tol(res, 16.810, TOL);

}
END_TEST

START_TEST(F_i_integrand) {
    struct Sec_Internal_Poisson_Integrand_F_i_Params integrand_params = {obj_ele, obj_func, 1};
    double res = integrand_F_i(eval_p[0], eval_p[1], &integrand_params);

    ck_assert_float_eq_tol(res, 7.05053988, TOL);

}
END_TEST

START_TEST(K_ij_bound_integrand) {
    struct Sec_Internal_Poisson_Integrand_Boundary_K_ij_Params integrand_params = {obj_ele_bound, alpha_func, beta_func, 0, 1};
    double res = integrand_boundary_K_ij(eval_p[0], &integrand_params);

    ck_assert_float_eq_tol(res, 1.40625, TOL);


}
END_TEST

START_TEST(F_i_bound_integrand) {
    struct Sec_Internal_Poisson_Integrand_Boundary_F_i_Params integrand_params = {obj_ele_bound, beta_func, bound_func, 0};
    double res = integrand_boundary_F_i(eval_p[0], &integrand_params);

    ck_assert_float_eq_tol(res, 9.375, TOL);


}
END_TEST

START_TEST(K_ij_element) {
    gsl_matrix* receiving_matrix = gsl_matrix_alloc(6, 6);
    Poisson_K_ij(obj_ele, receiving_matrix, INT_ORDER_DEF);

    // Before checking, copy into local array 
    double answer_array[36];
    memcpy(answer_array, receiving_matrix->data, 36*sizeof(double));

    // Free matrix object
    gsl_matrix_free(receiving_matrix);

    // Now do the actual assertions
    for (int i = 0; i < 36; i++) {
        ck_assert_float_eq_tol(answer_array[i], K_ij_local_answers[i], TOL);

    }


}
END_TEST

START_TEST(F_i_element) {
    gsl_vector* receiving_vector = gsl_vector_alloc(6);
    Poisson_F_i(obj_ele, obj_func, receiving_vector, INT_ORDER_DEF);

    // Before checking, copy into local array 
    double answer_array[6];
    memcpy(answer_array, receiving_vector->data, 6*sizeof(double));

    gsl_vector_free(receiving_vector);

    for (int i = 0; i < 6; i++) {
        ck_assert_float_eq_tol(answer_array[i], F_i_local_answers[i], TOL);

    }


}
END_TEST

START_TEST(K_ij_bound_element) {
    gsl_matrix* receiving_matrix = gsl_matrix_alloc(3, 3);
    Poisson_K_ij_boundary(obj_ele_bound, alpha_func, beta_func, receiving_matrix, INT_ORDER_DEF);

    // Before checking, copy into local array 
    double answer_array[9];
    memcpy(answer_array, receiving_matrix->data, 9*sizeof(double));

    gsl_matrix_free(receiving_matrix);

    for (int i = 0; i < 9; i++) {
        ck_assert_float_eq_tol(answer_array[i], K_ij_boundary_local_answers[i], TOL);

    }


}
END_TEST

START_TEST(F_i_bound_element) {
    gsl_vector* receiving_vector = gsl_vector_alloc(3);
    Poisson_F_i_boundary(obj_ele_bound, bound_func, beta_func, receiving_vector, INT_ORDER_DEF);

    // Before checking, copy into local array 
    double answer_array[3];
    memcpy(answer_array, receiving_vector->data, 3*sizeof(double));

    gsl_vector_free(receiving_vector);

    for (int i = 0; i < 3; i++) {
        ck_assert_float_eq_tol(answer_array[i], F_i_boundary_local_answers[i], TOL);

    }

}
END_TEST

START_TEST(full_poisson_solve_coarse_1) { // This test only uses Neumann and Dirichlet conditions
    struct Sec_Mesh m_coarse;
    struct Sec_Mesh_Region r_coarse;
    struct Sec_Solution_Fields sol_data_coarse;
    memset(&sol_data_coarse, 0, sizeof(struct Sec_Solution_Fields));

    // First, load the mesh
    FILE* mesh_file = fopen("test_meshes/poisson_solve_test_coarse.msh", "r");
    FILE* output_file = fopen("solution_coarse_mesh_1.vty", "w");
    if (!mesh_file) ck_abort_msg("Couldn't open mesh file. Please check.");
    if (!output_file) ck_abort_msg("Couldn't open output file. Please check.");
    parse_msh4(mesh_file, "poisson_solve_coarse", &m_coarse, &r_coarse);

    // Create the Function Objects here
    FObj main_field, grad_norm;
    parse_equ_string(&main_field, ms_1_array[0], 2, global_var_list);
    parse_equ_string(&grad_norm, ms_1_array[1], 2, global_var_list);

    // Now, set up the boundary conditions
    struct Sec_BC_Def top_bc = create_bc_neumann("top", &grad_norm);
    struct Sec_BC_Def bottom_bc = create_bc_dirichlet("bottom", &main_field);
    struct Sec_BC_Def right_bc = create_bc_dirichlet("right", &main_field);
    struct Sec_BC_Def left_bc = create_bc_dirichlet("left", &main_field);

    struct Sec_BC_Def bc_listing[4] = {top_bc, bottom_bc, right_bc, left_bc};

    // Allocate the Poisson Setup
    FObj driving_func;
    parse_equ_string(&driving_func, ms_1_array[2], 2, global_var_list);
    struct Sec_Poisson_Setup setup_params = {driving_func, 4, bc_listing};

    // Solve!
    solve_poisson_2d(&m_coarse, &r_coarse, INT_ORDER_DEF, &setup_params, &sol_data_coarse);

    // Write out the output file
    write_verity_file(output_file, "Poisson Solve: Test 1, Coarse Mesh", &m_coarse, &r_coarse, &sol_data_coarse);

    // Copy the array into a solution array to compare
    double answer_array[25];
    memcpy(answer_array, sol_data_coarse.nodal_fields[0].data, 25*sizeof(double));

    // Free up the boundary condition definitions
    for (int i = 0; i < 4; i++) {
        free_bc_def(&bc_listing[i]);
    }

    // Free up the driving function object
    fobj_free(&driving_func);

    // Free up the other objects
    fobj_free(&main_field);
    fobj_free(&grad_norm);

    // Free up the mesh and mesh region objects
    free_mesh_object(&m_coarse);
    free_mesh_region_object(&r_coarse);

    // Free up the solution data struct
    free_solution_field_full(&sol_data_coarse);

    // Close all file descriptors
    fclose(mesh_file);
    fclose(output_file);

    // With everything cleaned up, check the answers
    for (int i = 0; i < 25; i++) {
        int verily_node_id = node_mapping[i][0];
        int verity_node_id = node_mapping[i][1] - 1; // Gmsh nodes are 1-indexed

        ck_assert_float_eq_tol(full_poisson_solve_answers_1[verily_node_id],
                answer_array[verity_node_id], TOL);
    }


}
END_TEST

START_TEST(full_poisson_solve_coarse_2) { // This test uses all three boundary conditions
    struct Sec_Mesh m_coarse;
    struct Sec_Mesh_Region r_coarse;
    struct Sec_Solution_Fields sol_data_coarse;
    memset(&sol_data_coarse, 0, sizeof(struct Sec_Solution_Fields));

    // First, load the mesh
    FILE* mesh_file = fopen("test_meshes/poisson_solve_test_coarse.msh", "r");
    FILE* output_file = fopen("solution_coarse_mesh_2.vty", "w");
    if (!mesh_file) ck_abort_msg("Couldn't open mesh file. Please check.");
    if (!output_file) ck_abort_msg("Couldn't open output file. Please check.");
    parse_msh4(mesh_file, "poisson_solve_coarse", &m_coarse, &r_coarse);

    // Create the Function Objects here
    FObj main_field, grad_norm, alpha_func, beta_func, robin_norm;
    parse_equ_string(&main_field, ms_1_array[0], 2, global_var_list);
    parse_equ_string(&grad_norm, ms_1_array[1], 2, global_var_list);
    parse_equ_string(&alpha_func, alpha_func_expr, 2, global_var_list);
    parse_equ_string(&beta_func, beta_func_expr, 2, global_var_list);
    parse_equ_string(&robin_norm, ms_1_robin_bottom, 2, global_var_list);

    // Now, set up the boundary conditions
    struct Sec_BC_Def top_bc = create_bc_neumann("top", &grad_norm);
    struct Sec_BC_Def bottom_bc = create_bc_robin("bottom", &alpha_func, &beta_func, &robin_norm);
    struct Sec_BC_Def right_bc = create_bc_dirichlet("right", &main_field);
    struct Sec_BC_Def left_bc = create_bc_dirichlet("left", &main_field);

    struct Sec_BC_Def bc_listing[4] = {top_bc, bottom_bc, right_bc, left_bc};

    // Allocate the Poisson Setup
    FObj driving_func;
    parse_equ_string(&driving_func, ms_1_array[2], 2, global_var_list);
    struct Sec_Poisson_Setup setup_params = {driving_func, 4, bc_listing};

    // Solve!
    solve_poisson_2d(&m_coarse, &r_coarse, INT_ORDER_DEF, &setup_params, &sol_data_coarse);

    // Write out the output file
    write_verity_file(output_file, "Poisson Solve: Test 1, Coarse Mesh", &m_coarse, &r_coarse, &sol_data_coarse);

    // Copy the array into a solution array to compare
    double answer_array[25];
    memcpy(answer_array, sol_data_coarse.nodal_fields[0].data, 25*sizeof(double));

    // Free up the boundary condition definitions
    for (int i = 0; i < 4; i++) {
        free_bc_def(&bc_listing[i]);
    }

    // Free up the driving function object
    fobj_free(&driving_func);

    // Free up the other objects
    fobj_free(&main_field);
    fobj_free(&grad_norm);
    fobj_free(&alpha_func);
    fobj_free(&beta_func);
    fobj_free(&robin_norm);

    // Free up the mesh and mesh region objects
    free_mesh_object(&m_coarse);
    free_mesh_region_object(&r_coarse);

    // Free up the solution data struct
    free_solution_field_full(&sol_data_coarse);

    // Close all file descriptors
    fclose(mesh_file);
    fclose(output_file);

    // With everything cleaned up, check the answers
    for (int i = 0; i < 25; i++) {
        int verily_node_id = node_mapping[i][0];
        int verity_node_id = node_mapping[i][1] - 1; // Gmsh nodes are 1-indexed

        ck_assert_float_eq_tol(full_poisson_solve_answers_2[verily_node_id],
                answer_array[verity_node_id], TOL);
    }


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
    tcase_add_test(tc, full_poisson_solve_coarse_1);
    tcase_add_test(tc, full_poisson_solve_coarse_2);

    suite_add_tcase(s, tc);

    return s;

}

int main() {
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
    fobj_free(bound_func);
    fobj_free(alpha_func);
    fobj_free(beta_func);
    fobj_free(obj_func);
    free(obj_func);
    free(bound_func);
    free(alpha_func);
    free(beta_func);

    obj_func = NULL;
    bound_func = NULL;
    alpha_func = NULL;
    beta_func = NULL;


    return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;

}



