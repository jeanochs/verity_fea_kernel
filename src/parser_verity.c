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

#include <stdbool.h>
#include <string.h>

#include "secondary.h"


extern inline int return_solution_data_value(const struct Sec_Solution_Data* d, double* return_val, size_t tstep_idx, size_t value_idx, size_t value_comp_idx);

char* grand_header_string = "\
#*********************************************\n\
# The Verity FEA solver output file\n\
# %s\n\
# Produced by version [version here]\n\
#*********************************************\n\n\n\
";


// Scratchpad struct used by the Verity output function.
// Is simply designed to record a mesh region name, number of IDs, whether it be elements or nodes, and the ID list itself.
struct Sec_Internal_Mesh_Region_Holder {
    char region_name[127];
    int num_of_entities;
    int* entity_id_list;
};

int version_num = 1;

// Node Count by Element
// The arrays give the node counts (vertex, boundary, face, volume), indexed by the Element Type enums
// TODO: This is defined again in the base_routines source file. I need to consolidate this one with the other so the source of truth is in one file.
// NOTE: Had to add this _dup suffix just to get this to compile with the Gmsh parser. Huge no-no; need to fix this ASAP
size_t node_count_by_element_dup[][4] = {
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



int read_verity_file(FILE* output_file, struct Sec_Mesh* m, struct Sec_Mesh_Region* r, struct Sec_Solution_Fields* s) {

    return 0;

}


int write_verity_file(FILE* output_file, char* solver_details, const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, const struct Sec_Solution_Fields* s) {
    // Write out the comment header
    // Solver detials can be NULL, if so, output an empty string.
    if (solver_details) {
        fprintf(output_file, grand_header_string, solver_details);
    }
    else {
        fprintf(output_file, grand_header_string, "");
    }


    // Write out the header
    fprintf(output_file, ">>> Header\n");
    fprintf(output_file, "output_version: %d\n", version_num);
    fprintf(output_file, "time_steps: %d\n", s->num_time_steps); // Shoudl all be the same time step
    fprintf(output_file, "dim: %d\n", m->dimension);
    fprintf(output_file, "mesh_only: %d\n", s == NULL);
    fprintf(output_file, ">>> End\n");

    // Now, write out the mesh data
    // TODO: Note that the Verity output standard allows support for mesh changes over time, but the current function signature (and underlying structures) assume a single mesh. The logic for this will be written later once transient mesh storage is figured out. Until then, mesh data is always in the zero-eth time step
    // Next, write out the mesh block
    size_t total_elements = m->num_bound_ele + m->num_surface_ele + m->num_volume_ele;
    fprintf(output_file, ">>> Mesh:0:0.0\n");
    fprintf(output_file, "nodes: %d\n", m->num_nodes);
    fprintf(output_file, "elements: %d\n", total_elements);
    fprintf(output_file, "regions: %d\n", r->num_regions);

    // Nodes section
    fprintf(output_file, ">>> Nodes\n");
    for (int i = 0; i < m->num_nodes; i++) {
        struct Sec_Node n_ptr = m->node_list[i];
        fprintf(output_file, "%d %f %f %f\n", n_ptr.node_id, n_ptr.x, n_ptr.y, n_ptr.z);
    }
    fprintf(output_file, ">>> End\n");

    // Elements Section
    fprintf(output_file, ">>> Elements\n");
    for (int i = 0; i < total_elements; i++) {
        struct Sec_Element e_ptr = m->element_list[i];
        // Print element type, alive status (always alive for now), and element type
        // TODO: Note that when the transisent elements arrive (from above), this also implies that the functionality for mesh adaptiveness will also be here. This is when the alive/dead tag wil be used. For now, it is perpetually 1.
        fprintf(output_file, "%d 1 %d ", i, e_ptr.type);

        // Print out the node list
        for (int i = 0; i < e_ptr.num_of_nodes; i++) {
            fprintf(output_file, "%d ", e_ptr.node_list[i].node_id);
        }

        // Print newline
        fprintf(output_file, "\n");

    }
    fprintf(output_file, ">>> End\n");


    // This section is a modified copy from another function I had written for outputting an output file
    // Because my current structures only map node and elements to regions, and not the other way around, I have to recreate the mapping myself
    {
        // Mesh Regions, Elements
        fprintf(output_file, ">>> Regions_Elements\n");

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
        for (int i = 0; i < total_elements; i++) {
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

        // Output the end block
        fprintf(output_file, ">>> End\n");


    } // Element Output done.

    {
        // Nodes are done next.
        // Write out the header first
        fprintf(output_file, ">>> Regions_Node\n");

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
                    cont->entity_id_list[*num_entities - 1] = i; // NOTE: Remember that nodes are 1-indexed, but I am not adding the 1.
                    existing_region = true;
                    break;
                }

            }

            // If it doesn't exist, create a new one behind the last created one
            if (!existing_region) {
                int* entity_array = malloc(sizeof(int)); // TODO: Add NULL guard
                entity_array[0] = i; // NOTE: Remember that nodes are 1-indexed, but I am not adding the 1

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

        // Output the end block
        fprintf(output_file, ">>> End\n");

    } // Node Output done.
    
    // Okay, full mesh step completed. Write end step 
    fprintf(output_file, ">>> EndStep\n");

    // Alrighty, if the solution data isn't provided (is NULL), simply exit here.
    // Else, we continue on.
    if (s == NULL) {
        // No solution data, exit.
        return 0;
    }

    // As with the mesh, the solution data is given in steps.
    for (int ts = 0; ts < s->num_time_steps; ts++) {
        fprintf(output_file, ">>> Solution:%d:%.17g\n", ts, ts*s->time_step_size);
        
        // Print out the field data now
        // Nodal first
        for (int nodal_idx = 0; nodal_idx < s->num_nodal_f; nodal_idx++) {
            struct Sec_Solution_Data field = s->nodal_fields[nodal_idx];
            fprintf(output_file, ">>> Data\n");
            fprintf(output_file, "@%s:nodal:%d:%d\n", field.field_name, field.num_values, field.num_comp);

            // Okay, actually output the data
            for (int value_idx = 0; value_idx < field.num_values; value_idx++) {
                fprintf(output_file, "%d ", value_idx);

                // Print out the solution values now
                for (int value_comp = 0; value_comp < field.num_comp; value_comp++) {
                    double v;
                    return_solution_data_value(&field, &v, ts, value_idx, value_comp);
                    fprintf(output_file, "%.17g", v);
                }
                fprintf(output_file, "\n");
            }
            fprintf(output_file, ">>> End\n");


        }

        // Elemental next
        for (int ele_idx = 0; ele_idx < s->num_ele_f; ele_idx++) {
            struct Sec_Solution_Data field = s->elemental_fields[ele_idx];
            fprintf(output_file, ">>> Data\n");
            fprintf(output_file, "@%s:elemental:%d:%d\n", field.field_name, field.num_values, field.num_comp);

            // Okay, actually output the data
            for (int value_idx = 0; value_idx < field.num_values; value_idx++) {
                fprintf(output_file, "%d ", value_idx);

                // Print out the solution values now
                for (int value_comp = 0; value_comp < field.num_comp; value_comp++) {
                    double v;
                    return_solution_data_value(&field, &v, ts, value_idx, value_comp);
                    fprintf(output_file, "%.17g", v);
                }
                fprintf(output_file, "\n");
            }
            fprintf(output_file, ">>> End\n");


        }

        // Elemental-nodal last
        // This one is important because the number of components is the number of components ber node times the number of nodes per element.
        // So I will have to do some extra work and pull the element type to get the number of nodes
        for (int ele_idx = 0; ele_idx < s->num_ele_nodal_f; ele_idx++) {
            struct Sec_Solution_Data field = s->elemental_fields[ele_idx];
            fprintf(output_file, ">>> Data\n");
            fprintf(output_file, "@%s:elemental-nodal:%d:%d\n", field.field_name, field.num_values, field.num_comp);

            // Okay, actually output the data
            for (int value_idx = 0; value_idx < field.num_values; value_idx++) {
                // The value index in this case corresponds to the element id.
                // Go ahead and get the type and pull the number of nodes.
                enum Sec_Element_Type e_type = m->element_list[value_idx].type;
                int num_nodes = node_count_by_element_dup[e_type][0];
                fprintf(output_file, "%d ", value_idx);

                // Print out the solution values now
                for (int value_comp = 0; value_comp < field.num_comp*num_nodes; value_comp++) {
                    double v;
                    return_solution_data_value(&field, &v, ts, value_idx, value_comp);
                    fprintf(output_file, "%.17g", v);
                }
                fprintf(output_file, "\n");
            }
            fprintf(output_file, ">>> End\n");


        }

        // All fields are printed; print the end step block
        fprintf(output_file, ">>> EndStep\n");

    }

    // All fields for all time steps are printed.
    // Print farewell and end of file block.
    fprintf(output_file, "# Have a good day.\n");
    fprintf(output_file, ">>> EndFile\n");


    return 0;
}



