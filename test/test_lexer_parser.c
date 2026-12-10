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

#include "secondary.h"

// Include the test objects header here.
// The source files don't actually include it in their contents, it must be included here.

// Include the source of the Gmsh parser here to access the static data
#include "test_meshes_c_source/beam_1D_order_1.c"
#include "test_meshes_c_source/beam_1D_order_2.c"
#include "test_meshes_c_source/beam_1D_order_3.c"
#include "test_meshes_c_source/plate_2D_order_1.c"
#include "test_meshes_c_source/plate_2D_order_2.c"
#include "test_meshes_c_source/plate_2D_order_3.c"
#include "test_meshes_c_source/surface_2D_order_1.c"

START_TEST(beam_test_order_1) {
    char* mesh_name = "beam_test_order_1";
    // Open the file
    FILE* mesh_file = fopen("test_meshes/beam_1D_order_1.msh", "r");
    if (!mesh_file) ck_abort_msg("Error in opening file.");

    // Load the mesh
    struct Sec_Mesh m;
    struct Sec_Mesh_Region r;
    int status = parse_msh4(mesh_file, mesh_name, &m, &r);

    if (status) ck_abort_msg("Parser returned errors.");

    // Time to check the mesh against the answer table
    // First check the counts
    ck_assert_int_eq(m.dimension, SEC_DIM_ONE);
    ck_assert_int_eq(m.num_nodes, b1o1_node_count);

    int num_elements = m.num_bound_ele + m.num_surface_ele + m.num_volume_ele;
    ck_assert_int_eq(num_elements, b1o1_element_count); // The 2 node elements are ignored
    ck_assert_int_eq(m.mesh_conn.num_elements, num_elements); // Checking for consistency


    // Now iterate through the elements
    // Given that this is a 1D mesh, the 1D node elements are ignored; they should only be represented with their Physical Group
    for (int i = 0; i < b1o1_element_count; i++) {
        struct Sec_Element ele = m.element_list[i];
        struct Test_Element test_ele = b1o1_elements[i];

        // Check that the node counts are the same
        ck_assert_int_eq(ele.num_vertex_nodes, test_ele.num_vertex_nodes);
        ck_assert_int_eq(ele.num_boundary_nodes, test_ele.num_boundary_nodes);
        ck_assert_int_eq(ele.num_face_nodes, test_ele.num_face_nodes);
        ck_assert_int_eq(ele.num_volume_nodes, test_ele.num_volume_nodes);

        // Now, check the node list and ensure that the IDs are the same
        for (int j = 0; j < ele.num_vertex_nodes; j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_vertex_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_boundary_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_face_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes + ele.num_volume_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        // Pull the connectivity chart and verify that the nodes are in order
        int num_nodes = test_ele.num_vertex_nodes + test_ele.num_boundary_nodes + test_ele.num_face_nodes + test_ele.num_volume_nodes;
        int start = m.mesh_conn.offsets[i];
        int end = m.mesh_conn.offsets[i + 1];
        ck_assert_int_eq(end - start, num_nodes); // Ensure that there are the correct number of nodes in the chart

        // Check the actual IDs now to ensure consistency
        for (int idx = start, i = 0; idx < end; idx++, i++) {
            int num = *(m.mesh_conn.connectivity + idx);
            ck_assert_int_eq(ele.node_list[i].node_id, num);
        }

    }

    // Now, check the nodes
    for (int i = 0; i < b1o1_node_count; i++) {
        struct Sec_Node node = m.node_list[i];
        struct Test_Node test_node = b1o1_nodes[i];

        // Ensure matching IDs
        ck_assert_int_eq(node.org_id, test_node.node_id);

        // Check the coordinates
        ck_assert_float_eq(node.x, test_node.x);
        ck_assert_float_eq(node.y, test_node.y);
        ck_assert_float_eq(node.z, test_node.z);

    }

    // Finally, check the mesh regions to ensure they match up with the physical groups
    ck_assert_int_eq(r.num_regions, b1o1_physical_group_count);
    for (int i = 0; i < r.num_regions; i++) {
        char* region_name = r.region_list[i].region_name;
        char* test_region_name = b1o1_physical_group_names[i];
        ck_assert_str_eq(region_name, test_region_name);
    }

    // Check to ensure that the elements and nodes belong to the correct region
    // We can now include the node elements, but note they are only represented in the node_to_region section of the Mesh Region object.
    for (int i = 0; i < b1o1_node_count; i++) { // Nodes
        struct Sec_Region_Def* region_ptr = r.node_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the node ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, b1o1_nodes[i].physical_group_name);

    }

    for (int i = 0; i < b1o1_element_count; i++) {
        struct Sec_Region_Def* region_ptr = r.ele_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the element ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, b1o1_elements[i].physical_group_name);

    }

    // Free up stuff
    free_mesh_object(&m);
    free_mesh_region_object(&r);

}
END_TEST

START_TEST(beam_test_order_2) {
    char* mesh_name = "beam_test_order_2";
    // Open the file
    FILE* mesh_file = fopen("test_meshes/beam_1D_order_2.msh", "r");
    if (!mesh_file) ck_abort_msg("Error in opening file.");

    // Load the mesh
    struct Sec_Mesh m;
    struct Sec_Mesh_Region r;
    int status = parse_msh4(mesh_file, mesh_name, &m, &r);

    if (status) ck_abort_msg("Parser returned errors.");

    // Time to check the mesh against the answer table
    // First check the counts
    ck_assert_int_eq(m.dimension, SEC_DIM_ONE);
    ck_assert_int_eq(m.num_nodes, b1o2_node_count);

    int num_elements = m.num_bound_ele + m.num_surface_ele + m.num_volume_ele;
    ck_assert_int_eq(num_elements, b1o2_element_count); // The 2 node elements are ignored
    ck_assert_int_eq(m.mesh_conn.num_elements, num_elements); // Checking for consistency


    // Now iterate through the elements
    // Given that this is a 1D mesh, the 1D node elements are ignored; they should only be represented with their Physical Group
    for (int i = 0; i < b1o2_element_count; i++) {
        struct Sec_Element ele = m.element_list[i];
        struct Test_Element test_ele = b1o2_elements[i];

        // Check that the node counts are the same
        ck_assert_int_eq(ele.num_vertex_nodes, test_ele.num_vertex_nodes);
        ck_assert_int_eq(ele.num_boundary_nodes, test_ele.num_boundary_nodes);
        ck_assert_int_eq(ele.num_face_nodes, test_ele.num_face_nodes);
        ck_assert_int_eq(ele.num_volume_nodes, test_ele.num_volume_nodes);

        // Now, check the node list and ensure that the IDs are the same
        for (int j = 0; j < ele.num_vertex_nodes; j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_vertex_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_boundary_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_face_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes + ele.num_volume_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        // Pull the connectivity chart and verify that the nodes are in order
        int num_nodes = test_ele.num_vertex_nodes + test_ele.num_boundary_nodes + test_ele.num_face_nodes + test_ele.num_volume_nodes;
        int start = m.mesh_conn.offsets[i];
        int end = m.mesh_conn.offsets[i + 1];
        ck_assert_int_eq(end - start, num_nodes); // Ensure that there are the correct number of nodes in the chart

        // Check the actual IDs now to ensure consistency
        for (int idx = start, i = 0; idx < end; idx++, i++) {
            int num = *(m.mesh_conn.connectivity + idx);
            ck_assert_int_eq(ele.node_list[i].node_id, num);
        }

    }

    // Now, check the nodes
    for (int i = 0; i < b1o2_node_count; i++) {
        struct Sec_Node node = m.node_list[i];
        struct Test_Node test_node = b1o2_nodes[i];

        // Ensure matching IDs
        ck_assert_int_eq(node.org_id, test_node.node_id);

        // Check the coordinates
        ck_assert_float_eq(node.x, test_node.x);
        ck_assert_float_eq(node.y, test_node.y);
        ck_assert_float_eq(node.z, test_node.z);

    }

    // Finally, check the mesh regions to ensure they match up with the physical groups
    ck_assert_int_eq(r.num_regions, b1o2_physical_group_count);
    for (int i = 0; i < r.num_regions; i++) {
        char* region_name = r.region_list[i].region_name;
        char* test_region_name = b1o2_physical_group_names[i];
        ck_assert_str_eq(region_name, test_region_name);
    }

    // Check to ensure that the elements and nodes belong to the correct region
    // We can now include the node elements, but note they are only represented in the node_to_region section of the Mesh Region object.
    for (int i = 0; i < b1o2_node_count; i++) { // Nodes
        struct Sec_Region_Def* region_ptr = r.node_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the node ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, b1o2_nodes[i].physical_group_name);

    }

    for (int i = 0; i < b1o2_element_count; i++) {
        struct Sec_Region_Def* region_ptr = r.ele_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the element ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, b1o2_elements[i].physical_group_name);

    }

    // Free up stuff
    free_mesh_object(&m);
    free_mesh_region_object(&r);

}
END_TEST

START_TEST(beam_test_order_3) {
    char* mesh_name = "beam_test_order_3";
    // Open the file
    FILE* mesh_file = fopen("test_meshes/beam_1D_order_3.msh", "r");
    if (!mesh_file) ck_abort_msg("Error in opening file.");

    // Load the mesh
    struct Sec_Mesh m;
    struct Sec_Mesh_Region r;
    int status = parse_msh4(mesh_file, mesh_name, &m, &r);

    if (status) ck_abort_msg("Parser returned errors.");

    // Time to check the mesh against the answer table
    // First check the counts
    ck_assert_int_eq(m.dimension, SEC_DIM_ONE);
    ck_assert_int_eq(m.num_nodes, b1o3_node_count);

    int num_elements = m.num_bound_ele + m.num_surface_ele + m.num_volume_ele;
    ck_assert_int_eq(num_elements, b1o3_element_count); // The 2 node elements are ignored
    ck_assert_int_eq(m.mesh_conn.num_elements, num_elements); // Checking for consistency


    // Now iterate through the elements
    // Given that this is a 1D mesh, the 1D node elements are ignored; they should only be represented with their Physical Group
    for (int i = 0; i < b1o3_element_count; i++) {
        struct Sec_Element ele = m.element_list[i];
        struct Test_Element test_ele = b1o3_elements[i];

        // Check that the node counts are the same
        ck_assert_int_eq(ele.num_vertex_nodes, test_ele.num_vertex_nodes);
        ck_assert_int_eq(ele.num_boundary_nodes, test_ele.num_boundary_nodes);
        ck_assert_int_eq(ele.num_face_nodes, test_ele.num_face_nodes);
        ck_assert_int_eq(ele.num_volume_nodes, test_ele.num_volume_nodes);

        // Now, check the node list and ensure that the IDs are the same
        for (int j = 0; j < ele.num_vertex_nodes; j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_vertex_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_boundary_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_face_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes + ele.num_volume_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        // Pull the connectivity chart and verify that the nodes are in order
        int num_nodes = test_ele.num_vertex_nodes + test_ele.num_boundary_nodes + test_ele.num_face_nodes + test_ele.num_volume_nodes;
        int start = m.mesh_conn.offsets[i];
        int end = m.mesh_conn.offsets[i + 1];
        ck_assert_int_eq(end - start, num_nodes); // Ensure that there are the correct number of nodes in the chart

        // Check the actual IDs now to ensure consistency
        for (int idx = start, i = 0; idx < end; idx++, i++) {
            int num = *(m.mesh_conn.connectivity + idx);
            ck_assert_int_eq(ele.node_list[i].node_id, num);
        }

    }

    // Now, check the nodes
    for (int i = 0; i < b1o3_node_count; i++) {
        struct Sec_Node node = m.node_list[i];
        struct Test_Node test_node = b1o3_nodes[i];

        // Ensure matching IDs
        ck_assert_int_eq(node.org_id, test_node.node_id);

        // Check the coordinates
        ck_assert_float_eq(node.x, test_node.x);
        ck_assert_float_eq(node.y, test_node.y);
        ck_assert_float_eq(node.z, test_node.z);

    }

    // Finally, check the mesh regions to ensure they match up with the physical groups
    ck_assert_int_eq(r.num_regions, b1o3_physical_group_count);
    for (int i = 0; i < r.num_regions; i++) {
        char* region_name = r.region_list[i].region_name;
        char* test_region_name = b1o3_physical_group_names[i];
        ck_assert_str_eq(region_name, test_region_name);
    }

    // Check to ensure that the elements and nodes belong to the correct region
    // We can now include the node elements, but note they are only represented in the node_to_region section of the Mesh Region object.
    for (int i = 0; i < b1o3_node_count; i++) { // Nodes
        struct Sec_Region_Def* region_ptr = r.node_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the node ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, b1o3_nodes[i].physical_group_name);

    }

    for (int i = 0; i < b1o3_element_count; i++) {
        struct Sec_Region_Def* region_ptr = r.ele_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the element ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, b1o3_elements[i].physical_group_name);

    }

    // Free up stuff
    free_mesh_object(&m);
    free_mesh_region_object(&r);

}
END_TEST

START_TEST(plate_test_order_1) {
    char* mesh_name = "plate_test_order_1";
    // Open the file
    FILE* mesh_file = fopen("test_meshes/plate_2D_order_1.msh", "r");
    if (!mesh_file) ck_abort_msg("Error in opening file.");

    // Load the mesh
    struct Sec_Mesh m;
    struct Sec_Mesh_Region r;
    int status = parse_msh4(mesh_file, mesh_name, &m, &r);

    if (status) ck_abort_msg("Parser returned errors.");

    // Time to check the mesh against the answer table
    // First check the counts
    ck_assert_int_eq(m.dimension, SEC_DIM_TWO);
    ck_assert_int_eq(m.num_nodes, p2o1_node_count);

    int num_elements = m.num_bound_ele + m.num_surface_ele + m.num_volume_ele;
    ck_assert_int_eq(num_elements, p2o1_element_count);
    ck_assert_int_eq(m.mesh_conn.num_elements, num_elements); // Checking for consistency


    // Now iterate through the elements
    // Given that this is a 1D mesh, the 1D node elements are ignored; they should only be represented with their Physical Group
    for (int i = 0; i < p2o1_element_count; i++) {
        struct Sec_Element ele = m.element_list[i];
        struct Test_Element test_ele = p2o1_elements[i];

        // Check that the node counts are the same
        ck_assert_int_eq(ele.num_vertex_nodes, test_ele.num_vertex_nodes);
        ck_assert_int_eq(ele.num_boundary_nodes, test_ele.num_boundary_nodes);
        ck_assert_int_eq(ele.num_face_nodes, test_ele.num_face_nodes);
        ck_assert_int_eq(ele.num_volume_nodes, test_ele.num_volume_nodes);

        // Now, check the node list and ensure that the IDs are the same
        for (int j = 0; j < ele.num_vertex_nodes; j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_vertex_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_boundary_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_face_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes + ele.num_volume_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        // Pull the connectivity chart and verify that the nodes are in order
        int num_nodes = test_ele.num_vertex_nodes + test_ele.num_boundary_nodes + test_ele.num_face_nodes + test_ele.num_volume_nodes;
        int start = m.mesh_conn.offsets[i];
        int end = m.mesh_conn.offsets[i + 1];
        ck_assert_int_eq(end - start, num_nodes); // Ensure that there are the correct number of nodes in the chart

        // Check the actual IDs now to ensure consistency
        for (int idx = start, i = 0; idx < end; idx++, i++) {
            int num = *(m.mesh_conn.connectivity + idx);
            ck_assert_int_eq(ele.node_list[i].node_id, num);
        }

    }

    // Now, check the nodes
    for (int i = 0; i < p2o1_node_count; i++) {
        struct Sec_Node node = m.node_list[i];
        struct Test_Node test_node = p2o1_nodes[i];

        // Ensure matching IDs
        ck_assert_int_eq(node.org_id, test_node.node_id);

        // Check the coordinates
        ck_assert_float_eq(node.x, test_node.x);
        ck_assert_float_eq(node.y, test_node.y);
        ck_assert_float_eq(node.z, test_node.z);

    }

    // Finally, check the mesh regions to ensure they match up with the physical groups
    ck_assert_int_eq(r.num_regions, p2o1_physical_group_count);
    for (int i = 0; i < r.num_regions; i++) {
        char* region_name = r.region_list[i].region_name;
        char* test_region_name = p2o1_physical_group_names[i];
        ck_assert_str_eq(region_name, test_region_name);
    }

    // Check to ensure that the elements and nodes belong to the correct region
    // We can now include the node elements, but note they are only represented in the node_to_region section of the Mesh Region object.
    for (int i = 0; i < p2o1_node_count; i++) { // Nodes
        struct Sec_Region_Def* region_ptr = r.node_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the node ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, p2o1_nodes[i].physical_group_name);

    }

    for (int i = 0; i < p2o1_element_count; i++) {
        struct Sec_Region_Def* region_ptr = r.ele_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the element ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, p2o1_elements[i].physical_group_name);

    }

    // Free up stuff
    free_mesh_object(&m);
    free_mesh_region_object(&r);

}
END_TEST

START_TEST(plate_test_order_2) {
    char* mesh_name = "plate_test_order_2";
    // Open the file
    FILE* mesh_file = fopen("test_meshes/plate_2D_order_2.msh", "r");
    if (!mesh_file) ck_abort_msg("Error in opening file.");

    // Load the mesh
    struct Sec_Mesh m;
    struct Sec_Mesh_Region r;
    int status = parse_msh4(mesh_file, mesh_name, &m, &r);

    if (status) ck_abort_msg("Parser returned errors.");

    // Time to check the mesh against the answer table
    // First check the counts
    ck_assert_int_eq(m.dimension, SEC_DIM_TWO);
    ck_assert_int_eq(m.num_nodes, p2o2_node_count);

    int num_elements = m.num_bound_ele + m.num_surface_ele + m.num_volume_ele;
    ck_assert_int_eq(num_elements, p2o2_element_count);
    ck_assert_int_eq(m.mesh_conn.num_elements, num_elements); // Checking for consistency


    // Now iterate through the elements
    // Given that this is a 1D mesh, the 1D node elements are ignored; they should only be represented with their Physical Group
    for (int i = 0; i < p2o2_element_count; i++) {
        struct Sec_Element ele = m.element_list[i];
        struct Test_Element test_ele = p2o2_elements[i];

        // Check that the node counts are the same
        ck_assert_int_eq(ele.num_vertex_nodes, test_ele.num_vertex_nodes);
        ck_assert_int_eq(ele.num_boundary_nodes, test_ele.num_boundary_nodes);
        ck_assert_int_eq(ele.num_face_nodes, test_ele.num_face_nodes);
        ck_assert_int_eq(ele.num_volume_nodes, test_ele.num_volume_nodes);

        // Now, check the node list and ensure that the IDs are the same
        for (int j = 0; j < ele.num_vertex_nodes; j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_vertex_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_boundary_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_face_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes + ele.num_volume_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        // Pull the connectivity chart and verify that the nodes are in order
        int num_nodes = test_ele.num_vertex_nodes + test_ele.num_boundary_nodes + test_ele.num_face_nodes + test_ele.num_volume_nodes;
        int start = m.mesh_conn.offsets[i];
        int end = m.mesh_conn.offsets[i + 1];
        ck_assert_int_eq(end - start, num_nodes); // Ensure that there are the correct number of nodes in the chart

        // Check the actual IDs now to ensure consistency
        for (int idx = start, i = 0; idx < end; idx++, i++) {
            int num = *(m.mesh_conn.connectivity + idx);
            ck_assert_int_eq(ele.node_list[i].node_id, num);
        }

    }

    // Now, check the nodes
    for (int i = 0; i < p2o2_node_count; i++) {
        struct Sec_Node node = m.node_list[i];
        struct Test_Node test_node = p2o2_nodes[i];

        // Ensure matching IDs
        ck_assert_int_eq(node.org_id, test_node.node_id);

        // Check the coordinates
        ck_assert_float_eq(node.x, test_node.x);
        ck_assert_float_eq(node.y, test_node.y);
        ck_assert_float_eq(node.z, test_node.z);

    }

    // Finally, check the mesh regions to ensure they match up with the physical groups
    ck_assert_int_eq(r.num_regions, p2o2_physical_group_count);
    for (int i = 0; i < r.num_regions; i++) {
        char* region_name = r.region_list[i].region_name;
        char* test_region_name = p2o2_physical_group_names[i];
        ck_assert_str_eq(region_name, test_region_name);
    }

    // Check to ensure that the elements and nodes belong to the correct region
    // We can now include the node elements, but note they are only represented in the node_to_region section of the Mesh Region object.
    for (int i = 0; i < p2o2_node_count; i++) { // Nodes
        struct Sec_Region_Def* region_ptr = r.node_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the node ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, p2o2_nodes[i].physical_group_name);

    }

    for (int i = 0; i < p2o2_element_count; i++) {
        struct Sec_Region_Def* region_ptr = r.ele_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the element ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, p2o2_elements[i].physical_group_name);

    }

    // Free up stuff
    free_mesh_object(&m);
    free_mesh_region_object(&r);

}
END_TEST

START_TEST(plate_test_order_3) {
    char* mesh_name = "plate_test_order_3";
    // Open the file
    FILE* mesh_file = fopen("test_meshes/plate_2D_order_3.msh", "r");
    if (!mesh_file) ck_abort_msg("Error in opening file.");

    // Load the mesh
    struct Sec_Mesh m;
    struct Sec_Mesh_Region r;
    int status = parse_msh4(mesh_file, mesh_name, &m, &r);

    if (status) ck_abort_msg("Parser returned errors.");

    // Time to check the mesh against the answer table
    // First check the counts
    ck_assert_int_eq(m.dimension, SEC_DIM_TWO);
    ck_assert_int_eq(m.num_nodes, p2o3_node_count);

    int num_elements = m.num_bound_ele + m.num_surface_ele + m.num_volume_ele;
    ck_assert_int_eq(num_elements, p2o3_element_count);
    ck_assert_int_eq(m.mesh_conn.num_elements, num_elements); // Checking for consistency


    // Now iterate through the elements
    // Given that this is a 1D mesh, the 1D node elements are ignored; they should only be represented with their Physical Group
    for (int i = 0; i < p2o3_element_count; i++) {
        struct Sec_Element ele = m.element_list[i];
        struct Test_Element test_ele = p2o3_elements[i];

        // Check that the node counts are the same
        ck_assert_int_eq(ele.num_vertex_nodes, test_ele.num_vertex_nodes);
        ck_assert_int_eq(ele.num_boundary_nodes, test_ele.num_boundary_nodes);
        ck_assert_int_eq(ele.num_face_nodes, test_ele.num_face_nodes);
        ck_assert_int_eq(ele.num_volume_nodes, test_ele.num_volume_nodes);

        // Now, check the node list and ensure that the IDs are the same
        for (int j = 0; j < ele.num_vertex_nodes; j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_vertex_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_boundary_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_face_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes + ele.num_volume_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        // Pull the connectivity chart and verify that the nodes are in order
        int num_nodes = test_ele.num_vertex_nodes + test_ele.num_boundary_nodes + test_ele.num_face_nodes + test_ele.num_volume_nodes;
        int start = m.mesh_conn.offsets[i];
        int end = m.mesh_conn.offsets[i + 1];
        ck_assert_int_eq(end - start, num_nodes); // Ensure that there are the correct number of nodes in the chart

        // Check the actual IDs now to ensure consistency
        for (int idx = start, i = 0; idx < end; idx++, i++) {
            int num = *(m.mesh_conn.connectivity + idx);
            ck_assert_int_eq(ele.node_list[i].node_id, num);
        }

    }

    // Now, check the nodes
    for (int i = 0; i < p2o3_node_count; i++) {
        struct Sec_Node node = m.node_list[i];
        struct Test_Node test_node = p2o3_nodes[i];

        // Ensure matching IDs
        ck_assert_int_eq(node.org_id, test_node.node_id);

        // Check the coordinates
        ck_assert_float_eq(node.x, test_node.x);
        ck_assert_float_eq(node.y, test_node.y);
        ck_assert_float_eq(node.z, test_node.z);

    }

    // Finally, check the mesh regions to ensure they match up with the physical groups
    ck_assert_int_eq(r.num_regions, p2o3_physical_group_count);
    for (int i = 0; i < r.num_regions; i++) {
        char* region_name = r.region_list[i].region_name;
        char* test_region_name = p2o3_physical_group_names[i];
        ck_assert_str_eq(region_name, test_region_name);
    }

    // Check to ensure that the elements and nodes belong to the correct region
    // We can now include the node elements, but note they are only represented in the node_to_region section of the Mesh Region object.
    for (int i = 0; i < p2o3_node_count; i++) { // Nodes
        struct Sec_Region_Def* region_ptr = r.node_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the node ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, p2o3_nodes[i].physical_group_name);

    }

    for (int i = 0; i < p2o3_element_count; i++) {
        struct Sec_Region_Def* region_ptr = r.ele_to_region[i];
        if (!region_ptr) ck_abort_msg("There was no region for the element ID; please check.");
        char* region_name = region_ptr->region_name;
        ck_assert_str_eq(region_name, p2o3_elements[i].physical_group_name);

    }

    // Free up stuff
    free_mesh_object(&m);
    free_mesh_region_object(&r);

}
END_TEST

START_TEST(surface_test_order_1) {
    char* mesh_name = "surface_test_order_1";
    // Open the file
    FILE* mesh_file = fopen("test_meshes/surface_2D_order_1.msh", "r");
    if (!mesh_file) ck_abort_msg("Error in opening file.");

    // Load the mesh
    struct Sec_Mesh m;
    struct Sec_Mesh_Region r;
    int status = parse_msh4(mesh_file, mesh_name, &m, &r);

    if (status) ck_abort_msg("Parser returned errors.");

    // Time to check the mesh against the answer table
    // First check the counts
    ck_assert_int_eq(m.dimension, SEC_DIM_TWO);
    ck_assert_int_eq(m.num_nodes, s2o1_node_count);

    int num_elements = m.num_bound_ele + m.num_surface_ele + m.num_volume_ele;
    ck_assert_int_eq(num_elements, s2o1_element_count);
    ck_assert_int_eq(m.mesh_conn.num_elements, num_elements); // Checking for consistency


    // Now iterate through the elements
    // Given that this is a 1D mesh, the 1D node elements are ignored; they should only be represented with their Physical Group
    for (int i = 0; i < s2o1_element_count; i++) {
        struct Sec_Element ele = m.element_list[i];
        struct Test_Element test_ele = s2o1_elements[i];

        // Check that the node counts are the same
        ck_assert_int_eq(ele.num_vertex_nodes, test_ele.num_vertex_nodes);
        ck_assert_int_eq(ele.num_boundary_nodes, test_ele.num_boundary_nodes);
        ck_assert_int_eq(ele.num_face_nodes, test_ele.num_face_nodes);
        ck_assert_int_eq(ele.num_volume_nodes, test_ele.num_volume_nodes);

        // Now, check the node list and ensure that the IDs are the same
        for (int j = 0; j < ele.num_vertex_nodes; j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_vertex_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_boundary_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        for (int j = ele.num_face_nodes; j < (ele.num_vertex_nodes + ele.num_boundary_nodes + ele.num_face_nodes + ele.num_volume_nodes); j++) {
            int ele_node_id = ele.node_list[j].node_id + 1;
            int test_node_id = test_ele.node_id_list[j];
            ck_assert_int_eq(ele_node_id, test_node_id);
        }

        // Pull the connectivity chart and verify that the nodes are in order
        int num_nodes = test_ele.num_vertex_nodes + test_ele.num_boundary_nodes + test_ele.num_face_nodes + test_ele.num_volume_nodes;
        int start = m.mesh_conn.offsets[i];
        int end = m.mesh_conn.offsets[i + 1];
        ck_assert_int_eq(end - start, num_nodes); // Ensure that there are the correct number of nodes in the chart

        // Check the actual IDs now to ensure consistency
        for (int idx = start, i = 0; idx < end; idx++, i++) {
            int num = *(m.mesh_conn.connectivity + idx);
            ck_assert_int_eq(ele.node_list[i].node_id, num);
        }

    }

    // Now, check the nodes
    for (int i = 0; i < s2o1_node_count; i++) {
        struct Sec_Node node = m.node_list[i];
        struct Test_Node test_node = s2o1_nodes[i];

        // Ensure matching IDs
        ck_assert_int_eq(node.org_id, test_node.node_id);

        // Check the coordinates
        ck_assert_float_eq(node.x, test_node.x);
        ck_assert_float_eq(node.y, test_node.y);
        ck_assert_float_eq(node.z, test_node.z);

    }

    // Finally, check the mesh regions to ensure they match up with the physical groups
    ck_assert_int_eq(r.num_regions, s2o1_physical_group_count);
    for (int i = 0; i < r.num_regions; i++) {
        char* region_name = r.region_list[i].region_name;
        char* test_region_name = s2o1_physical_group_names[i];
        ck_assert_str_eq(region_name, test_region_name);
    }

    // Check to ensure that the elements and nodes belong to the correct region
    // We can now include the node elements, but note they are only represented in the node_to_region section of the Mesh Region object.
    for (int i = 0; i < s2o1_node_count; i++) { // Nodes
        struct Sec_Region_Def* region_ptr = r.node_to_region[i];
        if (!region_ptr) {
            // If this is null, check that its corresponding element is NULL
            ck_assert_ptr_null(s2o1_nodes[i].physical_group_name);
        }
        else {
            char* region_name = region_ptr->region_name;
            ck_assert_str_eq(region_name, s2o1_nodes[i].physical_group_name);
        }
    }

    for (int i = 0; i < s2o1_element_count; i++) {
        struct Sec_Region_Def* region_ptr = r.ele_to_region[i];
        if (!region_ptr) {
            // If this is null, check that its corresponding element is NULL
            ck_assert_ptr_null(s2o1_elements[i].physical_group_name);
        }
        else {
            char* region_name = region_ptr->region_name;
            ck_assert_str_eq(region_name, s2o1_elements[i].physical_group_name);
        }
    }

    // Free up stuff
    free_mesh_object(&m);
    free_mesh_region_object(&r);

}
END_TEST

// Check Test Stuff here now
Suite* main_geo_test_suite() {
    Suite* s = suite_create("Core");

    TCase* tc_beam = tcase_create("Beam Tests");
    TCase* tc_plate = tcase_create("Plate Tests");
    TCase* tc_surface = tcase_create("Surface Test");

    tcase_add_test(tc_beam, beam_test_order_1);
    tcase_add_test(tc_beam, beam_test_order_2);
    tcase_add_test(tc_beam, beam_test_order_3);
    tcase_add_test(tc_plate, plate_test_order_1);
    tcase_add_test(tc_plate, plate_test_order_2);
    tcase_add_test(tc_plate, plate_test_order_3);
    tcase_add_test(tc_surface, surface_test_order_1);

    suite_add_tcase(s, tc_beam);
    suite_add_tcase(s, tc_plate);
    suite_add_tcase(s, tc_surface);

    return s;

}

int main() {
    Suite* s_main = main_geo_test_suite();
    SRunner* sr = srunner_create(s_main);
    srunner_set_fork_status(sr, CK_NOFORK);
    srunner_run_all(sr, CK_NORMAL);

    int failures = srunner_ntests_failed(sr);
    srunner_free(sr);

    return (failures == 0) ? EXIT_SUCCESS : EXIT_FAILURE;

}
