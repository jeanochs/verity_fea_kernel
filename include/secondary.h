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

#ifndef SECONDARY_H
#define SECONDARY_H

#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_matrix.h>

#include "fobj.h"

// Maximum number of nodes the Sec_Element object can support
#define MAX_NODE_COUNT 64 // This is good up to the third order hexahedral element and below

// This macro defines the size of the flat static arrays that store the results during local element matrix/vector assembly
// This also defines the storage for the FlatArray object
#define FLAT_ARRAY_STORAGE 70

enum Sec_Dimension {
    SEC_DIM_ZERO,
    SEC_DIM_ONE,
    SEC_DIM_TWO,
    SEC_DIM_THREE
};

enum Sec_Element_Type {
    // 1D Elements
    // Line Elements
    SEC_ELE_LINEAR_LINE,
    SEC_ELE_QUADRATIC_LINE,
    SEC_ELE_CUBIC_LINE,

    // 2D Elements
    // Triangular Elements
    SEC_ELE_LINEAR_TRIA,
    SEC_ELE_QUADRATIC_TRIA,
    SEC_ELE_CUBIC_TRIA,

    // Quadrangular (rectangular) elements
    SEC_ELE_LINEAR_QUAD,
    SEC_ELE_QUADRATIC_QUAD,
    SEC_ELE_CUBIC_QUAD,

};

enum Sec_Integration_Order {
    SEC_INT_ORDER_1,
    SEC_INT_ORDER_2,
    SEC_INT_ORDER_3,
    SEC_INT_ORDER_4,
    SEC_INT_ORDER_5
};

typedef struct {
    size_t mem_count, row_count, column_count;
    double flat_array[FLAT_ARRAY_STORAGE];

} Sec_FlatArray;

struct Sec_Node {
    uint32_t node_id;
    double x, y, z;

};

struct Sec_Element {
    // Metadata
    enum Sec_Element_Type type;
    enum Sec_Dimension dim;

    // Node and Shape Function Arrays
    uint16_t num_of_nodes, num_vertex_nodes, num_boundary_nodes, num_face_nodes, num_volume_nodes;
    struct Sec_Node node_list[MAX_NODE_COUNT];
    double (*shape_func[MAX_NODE_COUNT]) (const double, ...);
    Sec_FlatArray (*shape_derv[MAX_NODE_COUNT]) (const double, ...);

    // Jacobian and Isoparametric-to-Physical Utility Functions
    Sec_FlatArray (*jacobian) (const struct Sec_Element*, const double, ...);
    Sec_FlatArray (*jacobian_inv) (const struct Sec_Element*, const double, ...);
    double (*x_iso) (const struct Sec_Element*, const double, ...);
    double (*y_iso) (const struct Sec_Element*, const double, ...);
    double (*z_iso) (const struct Sec_Element*, const double, ...);


};

struct Sec_Mesh_Topology {
    size_t num_elements, num_conn_mem;
    uint16_t* connectivity;
    uint32_t* offsets; // Offset length is number of elements + 1

};

struct Sec_Mesh_Metadata {
    char mesh_format[60];
    char org_mesh_file[600];

};

struct Sec_Mesh {
     size_t num_nodes, num_bound_ele, num_surface_ele, num_volume_ele;
     enum Sec_Dimension dimension;
     struct Sec_Node* node_list;
     struct Sec_Element* element_list;
     uint32_t* boundary_indices;
     uint32_t* surface_indices;
     uint32_t* volume_indices;
     struct Sec_Mesh_Topology mesh_conn;
     struct Sec_Mesh_Metadata metadata;

};

struct Sec_Region_Def {
    uint16_t region_id;
    char region_name[127];

};

struct Sec_Mesh_Region {
    size_t num_regions;
    struct Sec_Region_Def* region_list;
    struct Sec_Region_Def** node_to_region;
    struct Sec_Region_Def** ele_to_region;

};

// Solution Data Structs
typedef double* Transient_Vector_Array;
struct Sec_Solution_Data {
    size_t num_time_steps, num_comp, num_values;
    double time_step_size;
    char field_name[60];
    Transient_Vector_Array data; // Indexing data[time_step][value_index][comp_index] - Stored as a flat array

};

struct Sec_Solution_Fields {
    size_t num_ele_f, num_nodal_f, num_ele_nodal_f;
    size_t num_time_steps;
    double time_step_size;
    struct Sec_Solution_Data* nodal_fields;
    struct Sec_Solution_Data* elemental_fields;
    struct Sec_Solution_Data* elemental_nodal_fields;

};

// Enum to add the solution data to the struct
enum Sec_Solution_Add_Type {
    SEC_ADD_NODAL_F,
    SEC_ADD_ELE_F,
    SEC_ADD_ELE_NODAL_F
};

// Boundary Condition Struct
enum Sec_BC_Type {
    SEC_BC_DIRICHLET,
    SEC_BC_NEUMANN,
    SEC_BC_ROBIN
};

struct Sec_BC_Def {
    enum Sec_BC_Type bc_type;
    char region_name[127];
    FObj alpha, beta;
    FObj boundary_func;
};


/* Solver Routine Structs
 *
 */
struct Sec_Poisson_Setup {
    FObj driving_func;
    size_t num_bcs;
    struct Sec_BC_Def* bc_list;

};



// Element Creation Routines
void create_element(struct Sec_Element* e, enum Sec_Element_Type ele_type, const struct Sec_Node node_list[], const size_t size);

// Solution Data Addition Functions
int add_solution_data_to_fields(const struct Sec_Solution_Data data, struct Sec_Solution_Fields* fields, enum Sec_Solution_Add_Type f_type);
int populate_solution_data(struct Sec_Solution_Data* data, char* field_name, double time_step_size, size_t num_time_steps, size_t num_values, size_t num_comp);
void free_solution_data(struct Sec_Solution_Data* d);
void free_solution_field_full(struct Sec_Solution_Fields* f);

// Freeing Functions
void free_mesh_object(struct Sec_Mesh* m);
void free_mesh_region_object(struct Sec_Mesh_Region* r);
void free_bc_def(struct Sec_BC_Def* bc_def);

// Parsing Routines
int parse_msh4(FILE* mesh_file, const char* mesh_name, struct Sec_Mesh* m, struct Sec_Mesh_Region* r);
int full_mesh_info(const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, FILE* output_stream);
int output_verity_file(const char* output_filename, const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, gsl_vector* solution_vector);
int write_verity_file(FILE* output_file, char* solver_details, const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, const struct Sec_Solution_Fields* s);

// Boundary Condition Creation Routines
struct Sec_BC_Def create_bc_dirichlet(const char* region_name, char* equ_str, int var_list_count, char** var_list);
struct Sec_BC_Def create_bc_neumann(const char* region_name, char* equ_str, int var_list_count, char** var_list);
struct Sec_BC_Def create_bc_robin(const char* region_name, 
        char* alpha_equ_str, int alpha_var_list_count, char** alpha_var_list,
        char* beta_equ_str, int beta_var_list_count, char** beta_var_list,
        char* gradient_equ_str, int gradient_var_list_count, char** gradient_var_list);


inline int return_solution_data_value(const struct Sec_Solution_Data* d, double* return_val, size_t tstep_idx, size_t value_idx, size_t value_comp_idx) {
    // Check bounds 
    bool time_step_bound = (tstep_idx >= 0) || (tstep_idx < d->num_time_steps);
    bool value_bound = (value_idx >= 0) || (value_idx < d->num_values);
    bool value_comp_bound = (value_comp_idx >= 0) || (value_comp_idx < d->num_comp);

    if (!time_step_bound || !value_bound || !value_comp_bound) return 1;

    // Return the value
    size_t return_idx = tstep_idx*(d->num_values*d->num_comp) + value_idx*(d->num_comp) + value_comp_idx;
    *return_val = d->data[return_idx];

    return 0;

}

// Solver Routines Section
/* Section 1: The Poisson Equation
 */
int solve_poisson_2d(const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, enum Sec_Integration_Order ord, const struct Sec_Poisson_Setup* data, struct Sec_Solution_Fields* sol_data);

#endif /* SECONDARY_H */
