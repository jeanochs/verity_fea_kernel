#include <stdlib.h>
#include "secondary.h"

#include "element_kernel_gen.c"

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
void create_element(struct Sec_Element* e, enum Sec_Element_Type ele_type, struct Sec_Node node_list[], size_t size) {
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
            e->shape_func[0] = N0_o1_line;
            e->shape_func[1] = N1_o1_line;

            e->shape_derv[0] = gradN0_o1_line;
            e->shape_derv[1] = gradN1_o1_line;

            e->jacobian = J_o1_line;
            e->jacobian_inv = Jinv_o1_line;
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

            e->jacobian = J_o3_quad;
            e->jacobian_inv = Jinv_o3_quad;
            break;

    }

    // Assign the isoparametric functions
    e->x_iso = x_iso_general;
    e->y_iso = y_iso_general;
    e->z_iso = z_iso_general;

}

