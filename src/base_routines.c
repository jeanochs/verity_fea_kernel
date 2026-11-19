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
#include <string.h>
#include <stdbool.h>

#include "secondary.h"

#include "element_kernel_gen.c"

// Scratchpad struct used by the Verity output function.
// Is simply designed to record a mesh region name, number of IDs, whether it be elements or nodes, and the ID list itself.
struct Sec_Internal_Mesh_Region_Holder {
    char region_name[127];
    int num_of_entities;
    int* entity_id_list;
};

// Node Count by Element
// The arrays give the node counts (vertex, boundary, face, volume), indexed by the Element Type enums
size_t node_count_by_element[][4] = {
    {2, 0, 0, 0},
    {2, 1, 0, 0},
    {2, 2, 0, 0},

    {3, 0, 0, 0},
    {3, 3, 0, 0},
    {3, 6, 1, 0},

    {4, 0, 0, 0},
    {4, 4, 1, 0},
    {4, 8, 4, 0}

};

// Element Creation Routine
// This function takes an (ideally) empty Element object, the type of element, and an array of nodes and the array size.
// The function returns nothing, but populates the passed elemtn struct
void create_element(struct Sec_Element* e, enum Sec_Element_Type ele_type, const struct Sec_Node node_list[], const size_t size) {
    e->type = ele_type;

    // Set the dimension
    switch (ele_type) {
        case SEC_ELE_LINEAR_LINE:
        case SEC_ELE_QUADRATIC_LINE:
        case SEC_ELE_CUBIC_LINE:
            e->dim = SEC_DIM_ONE;
            break;

        case SEC_ELE_LINEAR_TRIA:
        case SEC_ELE_QUADRATIC_TRIA:
        case SEC_ELE_CUBIC_TRIA:
        case SEC_ELE_LINEAR_QUAD:
        case SEC_ELE_QUADRATIC_QUAD:
        case SEC_ELE_CUBIC_QUAD:
            e->dim = SEC_DIM_TWO;
            break;

    }

    // Set the node count up now
    e->num_vertex_nodes = node_count_by_element[ele_type][0];
    e->num_boundary_nodes = node_count_by_element[ele_type][1];
    e->num_face_nodes = node_count_by_element[ele_type][2];
    e->num_volume_nodes = node_count_by_element[ele_type][3];

    e->num_of_nodes = e->num_vertex_nodes + e->num_boundary_nodes + e->num_face_nodes + e->num_volume_nodes;

    // Assign the nodes
    for (int i = 0; i < size; i++) {
        e->node_list[i] = node_list[i];
    }

    // Assign shape functions, shape function gradients, and Jacobians and their inverses based upon element case
    switch (ele_type) {
        case SEC_ELE_LINEAR_LINE:
            e->shape_func[0] = &N0_o1_line;
            e->shape_func[1] = &N1_o1_line;

            e->shape_derv[0] = &gradN0_o1_line;
            e->shape_derv[1] = &gradN1_o1_line;

            e->jacobian = &J_o1_line;
            e->jacobian_inv = &Jinv_o1_line;
            break;
        case SEC_ELE_QUADRATIC_LINE:
            e->shape_func[0] = N0_o2_line;
            e->shape_func[1] = N1_o2_line;
            e->shape_func[2] = N2_o2_line;

            e->shape_derv[0] = gradN0_o2_line;
            e->shape_derv[1] = gradN1_o2_line;
            e->shape_derv[2] = gradN2_o2_line;

            e->jacobian = J_o2_line;
            e->jacobian_inv = Jinv_o2_line;
            break;
        case SEC_ELE_CUBIC_LINE:
            e->shape_func[0] = N0_o3_line;
            e->shape_func[1] = N1_o3_line;
            e->shape_func[2] = N2_o3_line;
            e->shape_func[3] = N3_o3_line;

            e->shape_derv[0] = gradN0_o3_line;
            e->shape_derv[1] = gradN1_o3_line;
            e->shape_derv[2] = gradN2_o3_line;
            e->shape_derv[3] = gradN3_o3_line;

            e->jacobian = J_o3_line;
            e->jacobian_inv = Jinv_o3_line;
            break;
        case SEC_ELE_LINEAR_TRIA:
            e->shape_func[0] = N0_o1_tria;
            e->shape_func[1] = N1_o1_tria;
            e->shape_func[2] = N2_o1_tria;

            e->shape_derv[0] = gradN0_o1_tria;
            e->shape_derv[1] = gradN1_o1_tria;
            e->shape_derv[2] = gradN2_o1_tria;

            e->jacobian = J_o1_tria;
            e->jacobian_inv = Jinv_o1_tria;
            break;
        case SEC_ELE_QUADRATIC_TRIA:
            e->shape_func[0] = N0_o2_tria;
            e->shape_func[1] = N1_o2_tria;
            e->shape_func[2] = N2_o2_tria;
            e->shape_func[3] = N3_o2_tria;
            e->shape_func[4] = N4_o2_tria;
            e->shape_func[5] = N5_o2_tria;

            e->shape_derv[0] = gradN0_o2_tria;
            e->shape_derv[1] = gradN1_o2_tria;
            e->shape_derv[2] = gradN2_o2_tria;
            e->shape_derv[3] = gradN3_o2_tria;
            e->shape_derv[4] = gradN4_o2_tria;
            e->shape_derv[5] = gradN5_o2_tria;

            e->jacobian = J_o2_tria;
            e->jacobian_inv = Jinv_o2_tria;
            break;
        case SEC_ELE_CUBIC_TRIA:
            e->shape_func[0] = N0_o3_tria;
            e->shape_func[1] = N1_o3_tria;
            e->shape_func[2] = N2_o3_tria;
            e->shape_func[3] = N3_o3_tria;
            e->shape_func[4] = N4_o3_tria;
            e->shape_func[5] = N5_o3_tria;
            e->shape_func[6] = N6_o3_tria;
            e->shape_func[7] = N7_o3_tria;
            e->shape_func[8] = N8_o3_tria;
            e->shape_func[9] = N9_o3_tria;

            e->shape_derv[0] = gradN0_o3_tria;
            e->shape_derv[1] = gradN1_o3_tria;
            e->shape_derv[2] = gradN2_o3_tria;
            e->shape_derv[3] = gradN3_o3_tria;
            e->shape_derv[4] = gradN4_o3_tria;
            e->shape_derv[5] = gradN5_o3_tria;
            e->shape_derv[6] = gradN6_o3_tria;
            e->shape_derv[7] = gradN7_o3_tria;
            e->shape_derv[8] = gradN8_o3_tria;
            e->shape_derv[9] = gradN9_o3_tria;

            e->jacobian = J_o3_tria;
            e->jacobian_inv = Jinv_o3_tria;
            break;
        case SEC_ELE_LINEAR_QUAD:
            e->shape_func[0] = N0_o1_quad;
            e->shape_func[1] = N1_o1_quad;
            e->shape_func[2] = N2_o1_quad;
            e->shape_func[3] = N3_o1_quad;

            e->shape_derv[0] = gradN0_o1_quad;
            e->shape_derv[1] = gradN1_o1_quad;
            e->shape_derv[2] = gradN2_o1_quad;
            e->shape_derv[3] = gradN3_o1_quad;

            e->jacobian = J_o1_quad;
            e->jacobian_inv = Jinv_o1_quad;
            break;
        case SEC_ELE_QUADRATIC_QUAD:
            e->shape_func[0] = N0_o2_quad;
            e->shape_func[1] = N1_o2_quad;
            e->shape_func[2] = N2_o2_quad;
            e->shape_func[3] = N3_o2_quad;
            e->shape_func[4] = N4_o2_quad;
            e->shape_func[5] = N5_o2_quad;
            e->shape_func[6] = N6_o2_quad;
            e->shape_func[7] = N7_o2_quad;
            e->shape_func[8] = N8_o2_quad;

            e->shape_derv[0] = gradN0_o2_quad;
            e->shape_derv[1] = gradN1_o2_quad;
            e->shape_derv[2] = gradN2_o2_quad;
            e->shape_derv[3] = gradN3_o2_quad;
            e->shape_derv[4] = gradN4_o2_quad;
            e->shape_derv[5] = gradN5_o2_quad;
            e->shape_derv[6] = gradN6_o2_quad;
            e->shape_derv[7] = gradN7_o2_quad;
            e->shape_derv[8] = gradN8_o2_quad;

            e->jacobian = J_o2_quad;
            e->jacobian_inv = Jinv_o2_quad;
            break;
        case SEC_ELE_CUBIC_QUAD:
            e->shape_func[0] = N0_o3_quad;
            e->shape_func[1] = N1_o3_quad;
            e->shape_func[2] = N2_o3_quad;
            e->shape_func[3] = N3_o3_quad;
            e->shape_func[4] = N4_o3_quad;
            e->shape_func[5] = N5_o3_quad;
            e->shape_func[6] = N6_o3_quad;
            e->shape_func[7] = N7_o3_quad;
            e->shape_func[8] = N8_o3_quad;
            e->shape_func[9] = N9_o3_quad;
            e->shape_func[10] = N10_o3_quad;
            e->shape_func[11] = N11_o3_quad;
            e->shape_func[12] = N12_o3_quad;
            e->shape_func[13] = N13_o3_quad;
            e->shape_func[14] = N14_o3_quad;
            e->shape_func[15] = N15_o3_quad;

            e->shape_derv[0] = gradN0_o3_quad;
            e->shape_derv[1] = gradN1_o3_quad;
            e->shape_derv[2] = gradN2_o3_quad;
            e->shape_derv[3] = gradN3_o3_quad;
            e->shape_derv[4] = gradN4_o3_quad;
            e->shape_derv[5] = gradN5_o3_quad;
            e->shape_derv[6] = gradN6_o3_quad;
            e->shape_derv[7] = gradN7_o3_quad;
            e->shape_derv[8] = gradN8_o3_quad;
            e->shape_derv[9] = gradN9_o3_quad;
            e->shape_derv[10] = gradN10_o3_quad;
            e->shape_derv[11] = gradN11_o3_quad;
            e->shape_derv[12] = gradN12_o3_quad;
            e->shape_derv[13] = gradN13_o3_quad;
            e->shape_derv[14] = gradN14_o3_quad;
            e->shape_derv[15] = gradN15_o3_quad;

            e->jacobian = J_o3_quad;
            e->jacobian_inv = Jinv_o3_quad;
            break;
        default:
            fprintf(stderr, "Passed an unknown or unimplemented element type. Aborting element creation.\n");
            return;
            break;

    }

    // Assign the isoparametric functions
    e->x_iso = x_iso_general;
    e->y_iso = y_iso_general;
    e->z_iso = z_iso_general;

}

// TODO: These need to be refitted as soon as the Function Object is updated to perform analytical evalutions.
// TODO: Further work; this has been refitted, but I don't like the sig. I need Function Object to implement move mechanics so I can just pass the FObj directly in this function. For now, the analytic arguments will be passed through.
// Or at very least, they need to be changed to at least allow the range to be chosen. (Which I probably am not going to do because that make the function sigs clunky.)
struct Sec_BC_Def create_bc_dirichlet(const char* region_name, char* equ_str, int var_list_count, char** var_list) {
    struct Sec_BC_Def bc_def;

    bc_def.bc_type = SEC_BC_DIRICHLET;
    strcpy(bc_def.region_name, region_name);

    // Create the Function Objects
    FObj alpha, beta, boundary_func;

    // Parse the equations
    // TODO: When it is supported, replace alpha and beta with constant objects
    // TODO: Also, just use an assert here if that works out fine. Will ignore for now
    int status;
    status = parse_equ_string(&alpha, "1", 0, NULL);
    status = parse_equ_string(&beta, "0", 0, NULL);
    status = parse_equ_string(&boundary_func, equ_str, var_list_count, var_list);

    bc_def.alpha = alpha;
    bc_def.beta = beta;
    bc_def.boundary_func = boundary_func;

    return bc_def;

}

struct Sec_BC_Def create_bc_neumann(const char* region_name, char* equ_str, int var_list_count, char** var_list) {
    struct Sec_BC_Def bc_def;

    bc_def.bc_type = SEC_BC_NEUMANN;
    strcpy(bc_def.region_name, region_name);

    // Create the Function Objects
    FObj alpha, beta, boundary_func;

    // Parse the equations
    // TODO: When it is supported, replace alpha and beta with constant objects
    // TODO: Also, just use an assert here if that works out fine. Will ignore for now
    int status;
    status = parse_equ_string(&alpha, "0", 0, NULL);
    status = parse_equ_string(&beta, "1", 0, NULL);
    status = parse_equ_string(&boundary_func, equ_str, var_list_count, var_list);

    bc_def.alpha = alpha;
    bc_def.beta = beta;
    bc_def.boundary_func = boundary_func;

    return bc_def;

}

// TODO: Definitely need to get those move semantics, this func sig is about to be painful.
struct Sec_BC_Def create_bc_robin(const char* region_name, 
        char* alpha_equ_str, int alpha_var_list_count, char** alpha_var_list,
        char* beta_equ_str, int beta_var_list_count, char** beta_var_list,
        char* gradient_equ_str, int gradient_var_list_count, char** gradient_var_list) {
    struct Sec_BC_Def bc_def;

    bc_def.bc_type = SEC_BC_ROBIN;
    strcpy(bc_def.region_name, region_name);

    // Create the Function Objects
    FObj alpha, beta, boundary_func;

    // Parse the equations
    // TODO: When it is supported, replace alpha and beta with constant objects
    // TODO: Also, just use an assert here if that works out fine. Will ignore for now
    int status;
    status = parse_equ_string(&alpha, alpha_equ_str, alpha_var_list_count, alpha_var_list);
    status = parse_equ_string(&beta, beta_equ_str, beta_var_list_count, beta_var_list);
    status = parse_equ_string(&boundary_func, gradient_equ_str, gradient_var_list_count, gradient_var_list);

    bc_def.alpha = alpha;
    bc_def.beta = beta;
    bc_def.boundary_func = boundary_func;

    return bc_def;

}

// Free Functions
// Always got to avoid memory leaks.
void free_mesh_object(struct Sec_Mesh* m) {
    // Freeing node and element information
    free(m->node_list);
    free(m->element_list);
    free(m->boundary_indices);
    free(m->surface_indices);
    free(m->volume_indices);

    // Freeing Mesh Connectivity data
    free(m->mesh_conn.connectivity);
    free(m->mesh_conn.offsets);

}

void free_mesh_region_object(struct Sec_Mesh_Region* r) {
    // Freeing region list, and node/element-to-region mappings
    free(r->region_list);
    free(r->node_to_region);
    free(r->ele_to_region);

}

void free_bc_def(struct Sec_BC_Def* bc_def) {
    // Free all of the associated function objects
    bc_def->alpha.free(&bc_def->alpha);
    bc_def->beta.free(&bc_def->beta);
    bc_def->boundary_func.free(&bc_def->boundary_func);

}

// Mesh Information Printing Function
int full_mesh_info(const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, FILE* output_stream) {
    // Holds the length of the main format string
    int return_str_length = 0;

    // General Formatting String; this will be returned (or printed)
    char* info_format_string = "\
                                Verity: Mesh Info Sheet\n\
                                Mesh Name: %s\n\
                                Original Mesh Format: %s\n\
                                Dimension: %d\n\
                                Number of Nodes: %d\n\
                                Number of Boundary Elements: %d\n\
                                Number of Surface Elements: %d\n\
                                Number of Volume Elements: %d\n\
                                Mesh Region Listing:\n%s\n\
                                List of Nodes: \n%s\n\
                                List of Elements: \n\
                                \tBoundary Elements: \n%s\n\
                                \tSurface Elements: \n%s\n\
                                \tVolume Elements: \n%s\n\
                                Connectivity Listing: \n%s\n\
                                \n\n\
                                ----------------\n\n\
                                ";



    // Do the operations starting here.
    // Get the dimension and the element/node counts
    int dim = m->dimension;
    int num_nodes = m->num_nodes;
    int num_bound_ele = m->num_bound_ele;
    int num_surface_ele = m->num_surface_ele;
    int num_volume_ele = m->num_volume_ele;

    // Populate the mesh region listings
    int region_string_length = 0;
    char* region_string = malloc(sizeof(char));
    if (!region_string) {
        printf("Malloc error.\n");
        return 1;
    }
    region_string[0] = '\0';
    for (int i = 0; i < r->num_regions; i++) {
        char info_str[600];
        struct Sec_Region_Def region_def = r->region_list[i];
        sprintf(info_str, "Region ID %d: \"%s\"\n", region_def.region_id, region_def.region_name);

        int info_str_len = strlen(info_str);
        region_string_length += info_str_len;
        char* tmp = realloc(region_string, (region_string_length + 1)*sizeof(char));
        if (!tmp) {
            printf("Realloc error.\n");
            return 1;
        }
        region_string = tmp;

        strcat(region_string, info_str);

    }

    // Start the node listing
    int node_string_length = 0; // The length MINUS the null byte
    char* node_string = malloc(sizeof(char));
    if (!node_string) {
        printf("Malloc error.\n");
        return 1;
    }
    node_string[0] = '\0';
    for (int i = 0; i < m->num_nodes; i++) {
        char node_info[600];
        char region_name[127];
        int node_id = m->node_list[i].node_id;
        double x = m->node_list[i].x;
        double y = m->node_list[i].y;
        double z = m->node_list[i].z;

        // Get the physical group, if it exists, for this node
        struct Sec_Region_Def* node_reg = r->node_to_region[i];
        if (!node_reg) {
            strcpy(region_name, "N/A");
        }
        else {
            strcpy(region_name, node_reg->region_name);
        }

        // Populate the local buffer, then add to the main string listing
        sprintf(node_info, "\tNode ID %d [%s]: (%f, %f, %f)\n", node_id, region_name, x, y, z);

        // Reallocate based upon node information string
        int info_str_len = strlen(node_info);
        node_string_length += info_str_len;
        char* tmp = realloc(node_string, (node_string_length + 1)*sizeof(char)); // Include the null byte
        if (!tmp) {
            printf("Realloc error.\n");
            return 1;
        }
        node_string = tmp;

        // Finally, copy the individual node info string into the main node string
        strcat(node_string, node_info);
    }

    // Start the element listing now.
    // Boundary Element Section
    int bound_ele_string_length = 0; // The length MINUS the null byte
    char* bound_string = malloc(sizeof(char));
    if (!bound_string) {
        printf("Malloc error.\n");
        return 1;
    }
    bound_string[0] = '\0';
    for (int i = 0; i < m->num_bound_ele; i++) {
        int ele_id = m->boundary_indices[i];
        struct Sec_Element e = m->element_list[ele_id]; // Get the element

        // Get the physical group, if it exists, for this node
        char region_name[127];
        struct Sec_Region_Def* ele_reg = r->ele_to_region[ele_id];
        if (!ele_reg) {
            strcpy(region_name, "N/A");
        }
        else {
            strcpy(region_name, ele_reg->region_name);
        }

        // Have to do this a bit differently
        // The elements can have a variable number of nodes, so a clean format string doesn't work here
        // Instead, I will have to concatenate the individual element string for each node
        char ele_info[600];
        sprintf(ele_info, "\t\tElement ID %d [%s]: ", ele_id, region_name); // Note no newline at the end; need to add the node IDs now
        for (int j = 0; j < e.num_of_nodes; j++) {
            char tmp_str[15]; // Just needs to hold the id number
            sprintf(tmp_str, "%d, ", e.node_list[j].node_id);
            strcat(ele_info, tmp_str);
        }

        // Add the newline
        strcat(ele_info, "\n");

        // Reallocate based upon node information string
        int info_str_len = strlen(ele_info);
        bound_ele_string_length += info_str_len;
        char* tmp = realloc(bound_string, (bound_ele_string_length + 1)*sizeof(char)); // Include the null byte
        if (!tmp) {
            printf("Realloc error.\n");
            return 1;
        }
        bound_string = tmp;

        // Finally, copy the individual node info string into the main string
        strcat(bound_string, ele_info);
    }

    // Surface Element Section
    int surface_ele_string_length = 0; // The length MINUS the null byte
    char* surface_string = malloc(sizeof(char));
    if (!surface_string) {
        printf("Malloc error.\n");
        return 1;
    }
    surface_string[0] = '\0';
    for (int i = 0; i < m->num_surface_ele; i++) {
        int ele_id = m->surface_indices[i];
        struct Sec_Element e = m->element_list[ele_id]; // Get the element

        // Get the physical group, if it exists, for this node
        char region_name[127];
        struct Sec_Region_Def* ele_reg = r->ele_to_region[ele_id];
        if (!ele_reg) {
            strcpy(region_name, "N/A");
        }
        else {
            strcpy(region_name, ele_reg->region_name);
        }

        // Have to do this a bit differently
        // The elements can have a variable number of nodes, so a clean format string doesn't work here
        // Instead, I will have to concatenate the individual element string for each node
        char ele_info[600];
        sprintf(ele_info, "\t\tElement ID %d [%s]: ", ele_id, region_name); // Note no newline at the end; need to add the node IDs now
        for (int j = 0; j < e.num_of_nodes; j++) {
            char tmp_str[15]; // Just needs to hold the id number
            sprintf(tmp_str, "%d, ", e.node_list[j].node_id);
            strcat(ele_info, tmp_str);
        }

        // Add the newline
        strcat(ele_info, "\n");

        // Reallocate based upon node information string
        int info_str_len = strlen(ele_info);
        surface_ele_string_length += info_str_len;
        char* tmp = realloc(surface_string, (surface_ele_string_length + 1)*sizeof(char)); // Include the null byte
        if (!tmp) {
            printf("Realloc error.\n");
            return 1;
        }
        surface_string = tmp;

        // Finally, copy the individual node info string into the main string
        strcat(surface_string, ele_info);
    }

    // Volume Element Section
    int volume_ele_string_length = 0; // The length MINUS the null byte
    char* volume_string = malloc(sizeof(char));
    if (!volume_string) {
        printf("Malloc error.\n");
        return 1;
    }
    volume_string[0] = '\0';
    for (int i = 0; i < m->num_volume_ele; i++) {
        int ele_id = m->volume_indices[i];
        struct Sec_Element e = m->element_list[ele_id]; // Get the element

        // Get the physical group, if it exists, for this node
        char region_name[127];
        struct Sec_Region_Def* ele_reg = r->ele_to_region[ele_id];
        if (!ele_reg) {
            strcpy(region_name, "N/A");
        }
        else {
            strcpy(region_name, ele_reg->region_name);
        }

        // Have to do this a bit differently
        // The elements can have a variable number of nodes, so a clean format string doesn't work here
        // Instead, I will have to concatenate the individual element string for each node
        char ele_info[600];
        sprintf(ele_info, "\t\tElement ID %d [%s]: ", ele_id, region_name); // Note no newline at the end; need to add the node IDs now
        for (int j = 0; j < e.num_of_nodes; j++) {
            char tmp_str[15]; // Just needs to hold the id number
            sprintf(tmp_str, "%d, ", e.node_list[j].node_id);
            strcat(ele_info, tmp_str);
        }

        // Add the newline
        strcat(ele_info, "\n");

        // Reallocate based upon node information string
        int info_str_len = strlen(ele_info);
        volume_ele_string_length += info_str_len;
        char* tmp = realloc(volume_string, (volume_ele_string_length + 1)*sizeof(char)); // Include the null byte
        if (!tmp) {
            printf("Realloc error.\n");
            return 1;
        }
        volume_string = tmp;

        // Finally, copy the individual node info string into the main string
        strcat(volume_string, ele_info);
    }

    // Last thing is the connectivity chart listing.
    // Much of the same logic applies here, given the variable length of nodes preventing a clean format string
    // Connectivity Listing Section
    int conn_string_length = 0; // The length MINUS the null byte
    char* conn_string = malloc(sizeof(char));
    if (!conn_string) {
        printf("Malloc error.\n");
        return 1;
    }
    conn_string[0] = '\0';
    for (int i = 1; i < m->mesh_conn.num_elements + 1; i++) {
        // Set up the info string
        char info_str[600];
        sprintf(info_str, "\tElement ID %d: ", i - 1);

        // Get the start and ending bounds of the i-th element's node list
        int start = m->mesh_conn.offsets[i - 1];
        int end = m->mesh_conn.offsets[i];

        // Iterate through now and get the node IDs
        for (int idx = start; idx < end; idx++) {
            char tmp_str[15];
            int node_id = *(m->mesh_conn.connectivity + idx);
            sprintf(tmp_str, "%d, ", node_id);
            strcat(info_str, tmp_str);
        }

        strcat(info_str, "\n");

        // Reallocate based upon the connectivity information string
        int info_str_len = strlen(info_str);
        conn_string_length += info_str_len;
        char* tmp = realloc(conn_string, (conn_string_length + 1)*sizeof(char)); // Include the null byte
        if (!tmp) {
            printf("Realloc error.\n");
            return 1;
        }
        conn_string = tmp;

        // Finally, copy the individual node info string into the main string
        strcat(conn_string, info_str);
    }

    // Populate the main format string here
    FILE* stream_to_print_to;
    if (!output_stream) stream_to_print_to = stdout;
    else stream_to_print_to = output_stream;

    fprintf(stream_to_print_to, info_format_string, m->metadata.org_mesh_file, m->metadata.mesh_format, 
            dim, num_nodes, num_bound_ele, num_surface_ele, num_volume_ele,
            region_string, node_string, bound_string, surface_string, volume_string, conn_string);

    // Free up stuff
    free(region_string);
    free(node_string);
    free(bound_string);
    free(surface_string);
    free(volume_string);
    free(conn_string);

    return 0;

}

int output_verity_file(const char* output_filename, const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, gsl_vector* solution_vector) {
    // Buffer to perform the concatentation of the extension onto the file name
    char buf[600];
    strncpy(buf, output_filename, sizeof(buf) - 6); // Need space for the extension
    strcat(buf, ".vty");

    // First, attempt to open the mesh file
    FILE* output_file = fopen(buf, "w");
    if (!output_file) {
        fprintf(stderr, "Error creating the file %s; please check.\n", buf);
        return 1;
    }

    // Write out the header first.
    size_t total_ele_num = m->num_bound_ele + m->num_surface_ele + m->num_volume_ele;
    fprintf(output_file, "--- Header ---\n");
    fprintf(output_file, "nodes %lu\nelement %lu\n", m->num_nodes, total_ele_num);

    // Now, write out the nodes section
    // The node ID, coordinates, along with the corresponding solution value will be written in this section.
    fprintf(output_file, "--- Nodes ---\n");
    for (int i = 0; i < m->num_nodes; i++) {
        struct Sec_Node n = m->node_list[i];
        int node_id = n.node_id;
        double x = n.x;
        double y = n.y;
        double z = n.z;
        double sol_value = gsl_vector_get(solution_vector, i);

        fprintf(output_file, "%d %.17f %.17f %.17f %.17f\n", node_id, x, y, z, sol_value);

    }

    // Now, the element connectivity section
    // This is where the elements and their associated nodes are written out. 
    // Note that element type is also recorded by its corresponding enum integer. 
    // NOTE: This is the most volatile right now (and until further notice) since I will probably rearrgane the enum table as I add more elements for aestheic purposes.
    fprintf(output_file, "--- Element Connectivity ---\n");
    for (int i = 0; i < total_ele_num; i++) {
        struct Sec_Element e = m->element_list[i];
        int element_id = i;
        int element_type = e.type;
        int node_count = e.num_of_nodes;

        // Write this out...
        fprintf(output_file, "%d %d %d ", element_id, element_type, node_count);

        // ... then iterate through to record the node ID ...
        for (int j = 0; j < node_count; j++) {
            fprintf(output_file, "%d ", e.node_list[j].node_id);
        }

        // ... and finally print the newline.
        fprintf(output_file, "\n");

    }

    // Now for the mesh regions. 
    // (I am going to isolate the element and node codes into blocks since I am going to copy this code and make alterations.
    // I could be more disciplined, but I'm tired and itching to start playing with the solver at this point, so just bear with me.)
    // Since they are referenced element/node to region, but not the other way around, we have to reconstruct the mapping here.
    {

        // Elements will be done first. 
        // Write out the header first
        fprintf(output_file, "--- Mesh Regions, by Element ---\n");

        // Go ahead and just allocate space for 20 scratchpad structs. It can be resized if necessary
        int num_regions_count = 0;
        int cont_size = 20;
        struct Sec_Internal_Mesh_Region_Holder* region_mapping = malloc(cont_size*sizeof(struct Sec_Internal_Mesh_Region_Holder));
        if (!region_mapping) {
            fprintf(stderr, "There was an error in allocating the region mapping listing.\n");
            return 1;
        }

        // Start iterating through element-to-region list
        int mapping_position_holder = 0; // Tracks where to add a new region
        for (int i = 0; i < total_ele_num; i++) {
            struct Sec_Region_Def* reg_e = r->ele_to_region[i];
            if (!reg_e) continue;

            // Iterate through to see if the region already exists
            bool existing_region = false;
            for (int j = 0; j < num_regions_count; j++) { // TODO: Need to add lines that resize the mapping container
                struct Sec_Internal_Mesh_Region_Holder* cont = &region_mapping[j];
                if (!strcmp(cont->region_name, reg_e->region_name)) {
                    int* num_entities = &cont->num_of_entities;
                    *num_entities += 1;
                    int* tmp = realloc(cont->entity_id_list, *num_entities*sizeof(int));
                    if (!tmp) {
                        fprintf(stderr, "Error when reallocating the internal container array.\n");
                        return 1;
                    }
                    cont->entity_id_list = tmp;
                    cont->entity_id_list[*num_entities - 1] = i;
                    existing_region = true;
                    break;
                }

            }

            // If it doesn't exist, create a new one behind the last created one
            if (!existing_region) {
                int* entity_array = malloc(sizeof(int)); // TODO: Add NULL guard
                entity_array[0] = i;

                // Make the container
                struct Sec_Internal_Mesh_Region_Holder cont;
                strcpy(cont.region_name, reg_e->region_name);
                cont.num_of_entities = 1;
                cont.entity_id_list = entity_array;

                region_mapping[mapping_position_holder++] = cont;
                num_regions_count++;

            }


        }

        // After this, write out to the file
        for (int i = 0; i < num_regions_count; i++) {
            struct Sec_Internal_Mesh_Region_Holder cont = region_mapping[i];
            fprintf(output_file, "%s %d ", cont.region_name, cont.num_of_entities);

            for (int j = 0; j < cont.num_of_entities; j++) {
                fprintf(output_file, "%d ", cont.entity_id_list[j]);
            }

            fprintf(output_file, "\n");

            // While I'm here, free up.
            free(cont.entity_id_list);
        }

        // Free mapping
        free(region_mapping);


    } // Element Output done.

    {
        // Nodes are done next.
        // Write out the header first
        fprintf(output_file, "--- Mesh Regions, by Node ---\n");

        // Go ahead and just allocate space for 20 scratchpad structs. It can be resized if necessary
        int num_regions_count = 0;
        int cont_size = 20;
        struct Sec_Internal_Mesh_Region_Holder* region_mapping = malloc(cont_size*sizeof(struct Sec_Internal_Mesh_Region_Holder));
        if (!region_mapping) {
            fprintf(stderr, "There was an error in allocating the region mapping listing.\n");
            return 1;
        }

        // Start iterating through element-to-region list
        int mapping_position_holder = 0; // Tracks where to add a new region
        for (int i = 0; i < m->num_nodes; i++) {
            struct Sec_Region_Def* reg_e = r->node_to_region[i];
            if (!reg_e) continue;

            // Iterate through to see if the region already exists
            bool existing_region = false;
            for (int j = 0; j < num_regions_count; j++) { // TODO: Need to add lines that resize the mapping container
                struct Sec_Internal_Mesh_Region_Holder* cont = &region_mapping[j];
                if (!strcmp(cont->region_name, reg_e->region_name)) {
                    int* num_entities = &cont->num_of_entities;
                    *num_entities += 1;
                    int* tmp = realloc(cont->entity_id_list, *num_entities*sizeof(int));
                    if (!tmp) {
                        fprintf(stderr, "Error when reallocating the internal container array.\n");
                        return 1;
                    }
                    cont->entity_id_list = tmp;
                    cont->entity_id_list[*num_entities - 1] = i + 1; // NOTE: Remember that nodes are 1-indexed
                    existing_region = true;
                    break;
                }

            }

            // If it doesn't exist, create a new one behind the last created one
            if (!existing_region) {
                int* entity_array = malloc(sizeof(int)); // TODO: Add NULL guard
                entity_array[0] = i + 1; // NOTE: Remember that nodes are 1-indexed

                // Make the container
                struct Sec_Internal_Mesh_Region_Holder cont;
                strcpy(cont.region_name, reg_e->region_name);
                cont.num_of_entities = 1;
                cont.entity_id_list = entity_array;

                region_mapping[mapping_position_holder++] = cont;
                num_regions_count++;

            }


        }

        // After this, write out to the file
        for (int i = 0; i < num_regions_count; i++) {
            struct Sec_Internal_Mesh_Region_Holder cont = region_mapping[i];
            fprintf(output_file, "%s %d ", cont.region_name, cont.num_of_entities);

            for (int j = 0; j < cont.num_of_entities; j++) {
                fprintf(output_file, "%d ", cont.entity_id_list[j]);
            }

            fprintf(output_file, "\n");

            // While I'm here, free up.
            free(cont.entity_id_list);
        }

        // Free mapping
        free(region_mapping);

    } // Node Output done.

    // Close the file
    fclose(output_file);

    return 0;


}

int add_solution_data_to_fields(const struct Sec_Solution_Data data, struct Sec_Solution_Fields* fields, enum Sec_Solution_Add_Type f_type) { 
    // First set the pointers to check depending on the field type
    size_t* field_count;
    struct Sec_Solution_Data** field_data;

    switch (f_type) {
        case SEC_ADD_NODAL_F:
            field_count = &fields->num_nodal_f;
            field_data = &fields->nodal_fields;
            break;
        case SEC_ADD_ELE_F:
            field_count = &fields->num_ele_f;
            field_data = &fields->elemental_fields;
            break;
        case SEC_ADD_ELE_NODAL_F:
            field_count = &fields->num_ele_nodal_f;
            field_data = &fields->elemental_nodal_fields;
            break;
    }

    // Now, perform the (re)allocation based upon the number given
    if (*field_count == 0) {
        // Allocate.
        *field_count += 1;
        struct Sec_Solution_Data* tmp = malloc(*field_count*sizeof(struct Sec_Solution_Data));
        if (!tmp) return 1;

        *field_data = tmp;

        // Add the data
        *field_data[*field_count - 1] = data;
    }

    else {
        // Reallocate.
        *field_count += 1;
        struct Sec_Solution_Data* tmp = realloc(*field_data, *field_count*sizeof(struct Sec_Solution_Data));
        if (!tmp) return 1;

        *field_data = tmp;

        // Add the data
        *field_data[*field_count - 1] = data;
    }

    return 0;

}

int populate_solution_data(struct Sec_Solution_Data* data, char* field_name, double time_step_size, size_t num_time_steps, size_t num_values, size_t num_comp) {
    // Array size
    size_t flat_array_size = num_time_steps*num_values*num_comp;
    data->num_time_steps = num_time_steps;
    data->num_comp = num_comp;
    data->num_values = num_values;

    strcpy(data->field_name, field_name);
    data->time_step_size = time_step_size;

    // Allocating the array
    Transient_Vector_Array tmp = malloc(flat_array_size*sizeof(Transient_Vector_Array));
    if (!tmp) return 1;

    data->data = tmp;

    return 0;

}

void free_solution_data(struct Sec_Solution_Data* d) {
    free(d->data);

}

void free_solution_field_full(struct Sec_Solution_Fields* f) {
    // Free individual data fields
    for (int i = 0; i < f->num_nodal_f; i++) {
        free_solution_data(&f->nodal_fields[i]);
    }
    for (int i = 0; i < f->num_ele_f; i++) {
        free_solution_data(&f->elemental_fields[i]);
    }
    for (int i = 0; i < f->num_ele_nodal_f; i++) {
        free_solution_data(&f->elemental_nodal_fields[i]);
    }

    // Now, free the storage blocks
    free(f->nodal_fields);
    free(f->elemental_fields);
    free(f->elemental_nodal_fields);

}






