// File that contains objects need for testing


// Lightweight Element Test Structure
struct Test_Element {
    int element_id, element_type;
    char* physical_group_name;
    int num_vertex_nodes, num_boundary_nodes, num_face_nodes, num_volume_nodes;
    int* node_id_list;

};
