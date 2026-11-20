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

#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_cblas.h>
#include <gsl/gsl_permutation.h>
#include <string.h>
#include <stdbool.h>

#include "secondary.h"

#include "quadrature_subroutines.c"

// Integrand parameter structures here
struct Sec_Internal_Poisson_Integrand_K_ij_Params {
    const struct Sec_Element* element;
    const int i;
    const int j;

};

struct Sec_Internal_Poisson_Integrand_F_i_Params {
    const struct Sec_Element* element;
    const FObj* driving_func;
    const int i;

};

struct Sec_Internal_Poisson_Integrand_Boundary_K_ij_Params {
    const struct Sec_Element* element;
    const FObj *alpha, *beta;
    const int i;
    const int j;

};

struct Sec_Internal_Poisson_Integrand_Boundary_F_i_Params {
    const struct Sec_Element* element;
    const FObj* beta;
    const FObj* gradient_normal;
    const int i;

};

// Integrands here
static double integrand_K_ij(const double x1, const double x2, const void* integrand_params) {
    double result = 0;

    // Cast to the correct struct type
    struct Sec_Internal_Poisson_Integrand_K_ij_Params* p = (struct Sec_Internal_Poisson_Integrand_K_ij_Params*)integrand_params;

    const struct Sec_Element* e = p->element;

    Sec_FlatArray gradNi_arr = e->shape_derv[p->i](x1, x2);
    Sec_FlatArray gradNj_arr = e->shape_derv[p->j](x1, x2);
    Sec_FlatArray t2_arr = e->jacobian_inv(e, x1, x2);

    // Produce vector and matrix views to interface with BLAS
    gsl_vector_view gradNi = gsl_vector_view_array(gradNi_arr.flat_array, gradNi_arr.row_count);
    gsl_vector_view gradNj = gsl_vector_view_array(gradNj_arr.flat_array, gradNj_arr.row_count);
    gsl_matrix_view t2 = gsl_matrix_view_array(t2_arr.flat_array, t2_arr.row_count, t2_arr.column_count);

    // Zeroed vector views to receive results
    double temp_arr1[2] = {0};
    double temp_arr2[2] = {0};
    gsl_vector_view phy_gradNi = gsl_vector_view_array(temp_arr1, 2);
    gsl_vector_view phy_gradNj = gsl_vector_view_array(temp_arr2, 2);

    // Now, calculate the full physical gradient
    gsl_blas_dgemv(CblasNoTrans, 1, &t2.matrix, &gradNi.vector, 0, &phy_gradNi.vector);
    gsl_blas_dgemv(CblasNoTrans, 1, &t2.matrix, &gradNj.vector, 0, &phy_gradNj.vector);

    // Finally multiply the vectors to get the result
    gsl_blas_ddot(&phy_gradNi.vector, &phy_gradNj.vector, &result);


    return result;

}

static double integrand_F_i(const double x1, const double x2, const void* integrand_params) {
    double result = 0;

    // Cast to the correct struct type
    struct Sec_Internal_Poisson_Integrand_F_i_Params* p = (struct Sec_Internal_Poisson_Integrand_F_i_Params*)integrand_params;

    const struct Sec_Element* e = p->element;

    double Ni = e->shape_func[p->i](x1, x2);
    double f_value;

    // Get the physical points here
    double x1_phy = e->x_iso(e, x1, x2);
    double x2_phy = e->y_iso(e, x1, x2);

    FObj_Pair var_list[2] = {
        {"x", x1_phy},
        {"y", x2_phy}
    };

    p->driving_func->eval(p->driving_func, 2, var_list, &f_value);

    result = Ni*f_value;

    return result;

}

static double integrand_boundary_K_ij(const double x1, const void* integrand_params) {
    double result = 0;

    // Cast to the correct struct type
    struct Sec_Internal_Poisson_Integrand_Boundary_K_ij_Params* p = (struct Sec_Internal_Poisson_Integrand_Boundary_K_ij_Params*)integrand_params;

    const struct Sec_Element* e = p->element;

    // Get the physical variables for the line element
    double x_phy = e->x_iso(e, x1);
    double y_phy = e->y_iso(e, x1);

    double alpha_value, beta_value;
    FObj_Pair var_list[2] = {
        {"x", x_phy},
        {"y", y_phy}
    };

    p->alpha->eval(p->alpha, 2, var_list, &alpha_value);
    p->beta->eval(p->beta, 2, var_list, &beta_value);

    double Ni = e->shape_func[p->i](x1);
    double Nj = e->shape_func[p->j](x1);

    result = (alpha_value/beta_value)*Ni*Nj;

    return result;

}

static double integrand_boundary_F_i(const double x1, const void* integrand_params) {
    double result = 0;

    // Cast to the correct struct type
    struct Sec_Internal_Poisson_Integrand_Boundary_F_i_Params* p = (struct Sec_Internal_Poisson_Integrand_Boundary_F_i_Params*)integrand_params;

    const struct Sec_Element* e = p->element;

    // Get the physical variables for the line element
    double x_phy = e->x_iso(e, x1);
    double y_phy = e->y_iso(e, x1);

    double beta_value, grad_value;
    FObj_Pair var_list[2] = {
        {"x", x_phy},
        {"y", y_phy}
    };

    p->gradient_normal->eval(p->gradient_normal, 2, var_list, &grad_value);
    p->beta->eval(p->beta, 2, var_list, &beta_value);

    double Ni = e->shape_func[p->i](x1);

    result = grad_value*Ni/beta_value;

    return result;

} 


// Element-Wise Assembly Functions
void Poisson_K_ij(const struct Sec_Element* element, gsl_matrix* local_matrix, enum Sec_Integration_Order ord) {
    // The flat array of elements will be copied into the local gsl_matrix's data field. 
    // Is more efficient to returning another matrix
    // Fixed array here - upper limit set to 70, 64 (upper limit - number of nodes for order 3 quad element plus 6)
    double matrix_flat[FLAT_ARRAY_STORAGE] = {0};

    // Now, since the shape functions are indexed in matrix format (ij indexing), the double loop will be employed here, then added into the flat array above
    // This is row-major, so the array storage is `matrix_flat[i*num_of_nodes + j]`
    for (int i = 0; i < element->num_of_nodes; i++) {
        for (int j = 0; j < element->num_of_nodes; j++) {
            double K_ij = 0;

            // Integrate across the element
            struct Sec_Internal_Poisson_Integrand_K_ij_Params params = {element, i, j};

            K_ij = quad_2D(&integrand_K_ij, &params, element, ord);

            // Add to the flat array
            matrix_flat[i*element->num_of_nodes + j] = K_ij;
        
        }

    }

    // After populating, copy the flat array's data to the matrix
    memcpy(local_matrix->data, matrix_flat, (element->num_of_nodes*element->num_of_nodes)*sizeof(double));

}

void Poisson_F_i(const struct Sec_Element* element, const FObj* driving_func, gsl_vector* local_vector, enum Sec_Integration_Order ord) {
    // The flat array of elements will be copied into the local gsl_matrix's data field. 
    // Is more efficient to returning another matrix
    // Fixed array here - upper limit set to 70, 64 (upper limit - number of nodes for order 3 quad element plus 6)
    double vector_flat[FLAT_ARRAY_STORAGE] = {0};

    for (int i = 0; i < element->num_of_nodes; i++) {
        double F_i = 0;

        // Integrate across the element
        struct Sec_Internal_Poisson_Integrand_F_i_Params params = {element, driving_func, i};

        F_i = quad_2D(&integrand_F_i, &params, element, ord);

        vector_flat[i] = F_i;
    }

    // After populating, copy the flat array's data to the matrix
    memcpy(local_vector->data, vector_flat, element->num_of_nodes*sizeof(double));

}

void Poisson_K_ij_boundary(const struct Sec_Element* element, const FObj* alpha, const FObj* beta, gsl_matrix* local_matrix, enum Sec_Integration_Order ord) {
    // The flat array of elements will be copied into the local gsl_matrix's data field. 
    // Is more efficient to returning another matrix
    // Fixed array here - upper limit set to 70, 64 (upper limit - number of nodes for order 3 quad element plus 6)
    double matrix_flat[FLAT_ARRAY_STORAGE] = {0};

    for (int i = 0; i < element->num_of_nodes; i++) {
        for (int j = 0; j < element->num_of_nodes; j++) {
            double K_ij = 0;

            // Integrate across the element
            struct Sec_Internal_Poisson_Integrand_Boundary_K_ij_Params params = {element, alpha, beta, i, j};

            K_ij = quad_rectilinear_1D(&integrand_boundary_K_ij, &params, element, ord);

            // Add to the flat array
            matrix_flat[i*element->num_of_nodes + j] = K_ij;

        }
    }

    // After populating, copy the flat array's data to the matrix
    memcpy(local_matrix->data, matrix_flat, (element->num_of_nodes*element->num_of_nodes)*sizeof(double));

}

void Poisson_F_i_boundary(const struct Sec_Element* element, const FObj* gradient_normal, const FObj* beta, gsl_vector* local_vector, enum Sec_Integration_Order ord) {
    double vector_flat[FLAT_ARRAY_STORAGE] = {0};

    for (int i = 0; i < element->num_of_nodes; i++) {
        double F_i = 0;

        // Integrate across the element
        const struct Sec_Internal_Poisson_Integrand_Boundary_F_i_Params params = {element, beta, gradient_normal, i};

        F_i = quad_rectilinear_1D(&integrand_boundary_F_i, &params, element, ord);

        vector_flat[i] = F_i;

    }

    // After populating, copy the flat array's data to the matrix
    memcpy(local_vector->data, vector_flat, element->num_of_nodes*sizeof(double));

}



int solve_poisson_2d(const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, enum Sec_Integration_Order ord, const struct Sec_Poisson_Setup* data, struct Sec_Solution_Fields* sol_data) {
    // Pre-solve checks
    // 1. Check if the mesh is 2D
    if (m->dimension != SEC_DIM_TWO) {
        fprintf(stderr, "Solver error: The mesh must be two-dimensional.\n");
        return 1;
    }

    // 2. Check if all provided boundary conditions are found in the mesh region object
    for (struct Sec_BC_Def* bc_ptr = data->bc_list; bc_ptr < data->bc_list + data->num_bcs; bc_ptr++) {
        // Iterate through each of the mesh regions and check for a match
        bool match_found = false;
        bool search_exhausted = false;
        while (!match_found) {
            // Ran first. If control comes back to this after the loop, it will be true, and an error will be triggered.
            if (search_exhausted) {
                fprintf(stderr, "Solver error: One of the provided boundary condition regions (region name: %s) could not be found in the provided mesh region. Please check.\n", bc_ptr->region_name);
                return 1;

            }

            for (struct Sec_Region_Def* reg_ptr = r->region_list; reg_ptr < r->region_list + r->num_regions; reg_ptr++) {
                if (!strcmp(bc_ptr->region_name, reg_ptr->region_name)) {
                    match_found = true;
                    break;
                }

            }

            // Loop exited, no match found, set flag.
            search_exhausted = true;
        }

    }

    // 3. Give a warning if only Neumann conditions are found
    // NOTE: Thought about interleaving this with the earlier loop, but did it this way for legibility over a slight performance boost.
    bool neumann_only = true;
    for (struct Sec_BC_Def* bc_ptr = data->bc_list; bc_ptr < data->bc_list + data->num_bcs; bc_ptr++) {
        if (bc_ptr->bc_type != SEC_BC_NEUMANN) {
            neumann_only = false; // Just need at least one condition that is NOT Neumann
            break;
        }
    }

    // Warn if that flag was never reset
    if (neumann_only) {
        fprintf(stdout, "Solver warning: All boundary conditions provided are Neumann. This may result in a singular linear system.\n");
    }

    // Solver pre-checks complete.
    // Now running the main solver loop.
    // This is where the math starts to happen.

    // Initializing the global matrix, vector, and solution vector
    gsl_matrix* K_global = gsl_matrix_calloc(m->num_nodes, m->num_nodes);
    gsl_vector* F_global = gsl_vector_calloc(m->num_nodes);
    gsl_vector* solution_vector = gsl_vector_calloc(m->num_nodes);

    // Solver loop begins here
    // Main Domain Loop Here
    for (int i = 0; i < m->num_surface_ele; i++) {
        int ele_idx = m->surface_indices[i];
        struct Sec_Element e = m->element_list[ele_idx];

        // Allocate the local matrix and vector based upon element type
        gsl_matrix* K_local = gsl_matrix_alloc(e.num_of_nodes, e.num_of_nodes);
        gsl_vector* F_local = gsl_vector_alloc(e.num_of_nodes);

        Poisson_K_ij(&e, K_local, ord);
        Poisson_F_i(&e, &data->driving_func, F_local, ord);

        // Scatter the matrices
        int start_idx = m->mesh_conn.offsets[ele_idx];
        int end_idx = m->mesh_conn.offsets[ele_idx + 1];

        for (int j = start_idx; j < end_idx; j++) {
            int j_local = j - start_idx;
            int j_global = m->mesh_conn.connectivity[j] - 1;

            // Set the global F-vector component
            double F_value = gsl_vector_get(F_local, j_local);

            // Get the value pointer, and add the new value
            double* F_global_value = gsl_vector_ptr(F_global, j_global);
            *F_global_value += F_value;

            for (int k = start_idx; k < end_idx; k++) {
                int k_local = k - start_idx;
                int k_global = m->mesh_conn.connectivity[k] - 1;

                // Set the global K-matrix component
                double K_value = gsl_matrix_get(K_local, j_local, k_local);

                // Get the value pointer, and add the new value
                double* K_global_value = gsl_matrix_ptr(K_global, j_global, k_global);
                *K_global_value += K_value;

            }
        }

        // Free up the working matrices/vectors
        // TODO: Another bad free. May need to add this to function scope and just zero out everything everytime. 
        // Or utilize views to prevent allocating stuff all of the time (<-- may do this). 
        gsl_matrix_free(K_local);
        gsl_vector_free(F_local);

    }

    // Boundary elements handled here
    // Neumann/Robin first; they don't directly manipulate the solution space
    for (int i = 0; i < m->num_bound_ele; i++) {
        int ele_idx = m->boundary_indices[i];
        struct Sec_Region_Def* msh_reg = r->ele_to_region[ele_idx];
        if (!msh_reg) continue; // This is a NULL pointer, so no region exists for this element

        // Allocate the working matrices and vectors, and get the connectivity chart
        struct Sec_Element e = m->element_list[ele_idx];
        gsl_matrix* K_bound_local = gsl_matrix_alloc(e.num_of_nodes, e.num_of_nodes);
        gsl_vector* F_bound_local = gsl_vector_alloc(e.num_of_nodes);

        
        // Iterate through the defined BCs to match the region name
        // Note that the boundary conditions will have been checked already by this point (TODO: This needs to be done)
        struct Sec_BC_Def bc_def;
        for (struct Sec_BC_Def* ptr = data->bc_list; ptr < (data->bc_list + data->num_bcs); ptr++) {
            bool name_match = !strcmp(msh_reg->region_name, ptr->region_name);
            bool bc_match = (ptr->bc_type == SEC_BC_NEUMANN) || (ptr->bc_type == SEC_BC_ROBIN);
            bool dirichlet_bc_match = ptr->bc_type == SEC_BC_DIRICHLET;
            if (name_match && bc_match) { // Match found
                bc_def = *ptr;
                break;
            }
            else if (name_match && dirichlet_bc_match) { // Dirichlet match found, pass through later on down
                bc_def = *ptr;
                break;
            }

        }

        // Now, check the type and perform the proper math
        switch (bc_def.bc_type) {
            case SEC_BC_DIRICHLET:
                // If this region is a Dirichlet region, ignore it since Dirchlet BC are considered at the nodes
                // This break just has the condition pass through and move on while still freeing the boundary matrices
                break;

            case SEC_BC_NEUMANN: {
                Poisson_F_i_boundary(&e, &bc_def.boundary_func, &bc_def.beta, F_bound_local, ord); // Note that the beta field needs to be equal to 1

                // Scatter the matrices
                int start_idx = m->mesh_conn.offsets[ele_idx];
                int end_idx = m->mesh_conn.offsets[ele_idx + 1];

                for (int j = start_idx; j < end_idx; j++) {
                    int j_local = j - start_idx;
                    int j_global = m->mesh_conn.connectivity[j] - 1;

                    // Set the global F-vector component
                    double F_value = gsl_vector_get(F_bound_local, j_local);

                    // Get the value pointer, and add the new value
                    double* F_global_value = gsl_vector_ptr(F_global, j_global);
                    *F_global_value += F_value;
                }
                break;
             }
            // Note that the Robin boundary condition affects both sides of the equation. 
            // Here, beta can be arbitrary.
            case SEC_BC_ROBIN: {
                Poisson_K_ij_boundary(&e, &bc_def.alpha, &bc_def.beta, K_bound_local, ord);
                Poisson_F_i_boundary(&e, &bc_def.boundary_func, &bc_def.beta, F_bound_local, ord);

                // Scatter the matrices
                int start_idx = m->mesh_conn.offsets[ele_idx];
                int end_idx = m->mesh_conn.offsets[ele_idx + 1];

                for (int j = start_idx; j < end_idx; j++) {
                    int j_local = j - start_idx;
                    int j_global = m->mesh_conn.connectivity[j] - 1;

                    // Set the global F-vector component
                    double F_value = gsl_vector_get(F_bound_local, j_local);

                    // Get the value pointer, and add the new value
                    double* F_global_value = gsl_vector_ptr(F_global, j_global);
                    *F_global_value += F_value;

                    for (int k = start_idx; k < end_idx; k++) {
                        int k_local = k - start_idx;
                        int k_global = m->mesh_conn.connectivity[k] - 1;

                        // Set the global K-matrix component
                        double K_value = gsl_matrix_get(K_bound_local, j_local, k_local);

                        // Get the value pointer, and add the new value
                        double* K_global_value = gsl_matrix_ptr(K_global, j_global, k_global);
                        *K_global_value += K_value;

                    }
                }
                break;
           }

            default:
                // This condition is only triggered if some weird value is passed
                // This is a very hard error, since Dirichlet BCs are passed through.
                // TODO: Need an informative error condition here
                return 1;
        }

        gsl_matrix_free(K_bound_local);
        gsl_vector_free(F_bound_local);


    }

    // Okay. Neumann and Robin are handled.
    // Now, Dirichlet needs to be handled; this is done by directly manipulating the solution space.
    // Dirichlet is handlded on the nodes.
    for (int i = 0; i < m->num_nodes; i++) {
        int nde_idx = m->node_list[i].node_id - 1; // Remeber to subtract by one here. Node IDs are 1-indexed
        struct Sec_Region_Def* msh_reg = r->node_to_region[nde_idx];
        if (!msh_reg) continue; // This is a NULL pointer, so no region exists for this node.
                            
        // Get the node
        struct Sec_Node nde = m->node_list[nde_idx];

        // Iterate through the defined BCs to match the region name
        // Note that the boundary conditions will have been checked already by this point
        bool found_match = false;
        struct Sec_BC_Def bc_def;
        for (struct Sec_BC_Def* ptr = data->bc_list; ptr < (data->bc_list + data->num_bcs); ptr++) {
            bool name_match = !strcmp(msh_reg->region_name, ptr->region_name);
            bool bc_match = ptr->bc_type == SEC_BC_DIRICHLET;
            if (name_match && bc_match) { // Match found
                bc_def = *ptr;
                found_match = true;
                break;
            }
        }

        if (!found_match) { // No match was found, so control exited the loop until here
            continue;
        }

        // Evaluate the boundary condition at the node coordinates
        double essential_value;
        FObj_Pair var_list[2] = {
            {"x", nde.x},
            {"y", nde.y}
        };

        bc_def.boundary_func.eval(&bc_def.boundary_func, 2, var_list, &essential_value);

        // With this value, perform the substituions
        // Remember, before zeroing out the i-th row and column, first subtract the i-th member of the right side by the known value times the corresponding coefficient in the i-th column of the left side.
        // NOTE: May need to rephrase this statement above.

        // Get the column view and perform the subtraction
        // Note that I am actually modifying the main matrix with these views, but because the column (and row) is zeroed out anyway, it should not result in unwanted side effects.
        gsl_vector_view essential_column = gsl_matrix_column(K_global, nde_idx);
        gsl_vector_view essential_row = gsl_matrix_row(K_global, nde_idx);
        gsl_vector_scale(&essential_column.vector, essential_value);
        gsl_vector_sub(F_global, &essential_column.vector);

        // Zero out the row and column, and leave the (i-th, i-th) matrix entry equal to 1
        gsl_vector_set_zero(&essential_column.vector);
        gsl_vector_set_zero(&essential_row.vector);
        gsl_matrix_set(K_global, nde_idx, nde_idx, 1);
        gsl_vector_set(F_global, nde_idx, essential_value);

    }

    // Alright!!! All calculations and boundary conditions have been taken care of. 
    // Invoke the linear solver and run LU.
    gsl_permutation* p = gsl_permutation_alloc(m->num_nodes);
    int s;
    gsl_linalg_LU_decomp(K_global, p, &s);
    gsl_linalg_LU_solve(K_global, p, F_global, solution_vector);

    // Populate the field data struct now
    sol_data->num_time_steps = 1;
    sol_data->time_step_size = 0;

    // TODO: Write in the NULL guard
    // This is a static solve, so no time step (0), number of values equals the number of nodes, and the number of value components is 1 (scalar).
    struct Sec_Solution_Data indiv_data;
    populate_solution_data(&indiv_data, "test", 0, 1, m->num_nodes, 1);

    // Okay, copy over data into the solution vector
    memcpy(indiv_data.data, solution_vector->data, sizeof(double)*m->num_nodes);

    // Add to the overall field data
    // TODO: Write in the NULL guard
    add_solution_data_to_fields(indiv_data, sol_data, SEC_ADD_NODAL_F);


    // Free Up global matrix and vector, and the permutation struct
    gsl_permutation_free(p);
    gsl_matrix_free(K_global);
    gsl_vector_free(F_global);
    gsl_vector_free(solution_vector);


    // Done.


    return 0;

}

