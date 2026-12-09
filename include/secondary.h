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

/**
 * @file verity.h
 * @brief Main header that contains all necessary routines for FE workflow
 */

#ifndef SECONDARY_H
#define SECONDARY_H

#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_matrix.h>

#include "fobj.h"

/**
 * @def MAX_NODE_COUNT
 * @brief Maximum node (and shape function/shape function derivative) count. This is good up to the third order hexahedral element and below.
 */
#define MAX_NODE_COUNT 64

/**
 * @def FLAT_ARRAY_STORAGE
 * @brief Defines the size of the flat static arrays for both the Sec_FlatArray object, and the local vector arrays for local element matrix/vector assembly.
 * @note This number was arbitrarily chosen. Will have to calculate a better number.
 */
#define FLAT_ARRAY_STORAGE 70

/**
 * @enum Sec_Dimension
 * @brief Gives the dimension of elements and meshes.
 */
enum Sec_Dimension {
    SEC_DIM_ZERO,
    SEC_DIM_ONE,
    SEC_DIM_TWO,
    SEC_DIM_THREE
};

/**
 * @enum Sec_Element_Type
 * Gives element types. Currently support element types here (<-- need some sort of link here)
 */
enum Sec_Element_Type {
    /** @name Element Types
     * @{
     */
    // 1D Elements
    // Line Elements
    SEC_ELE_LINEAR_LINE, /**< 1D Linear Line Element - 2 vertex nodes */
    SEC_ELE_QUADRATIC_LINE, /**< 1D Quadratic Line Element - 2 vertex nodes, 1 boundary nodes */
    SEC_ELE_CUBIC_LINE, /**< 1D Cubic Line Element - 2 vertex nodes, 2 boundary nodes */

    // 2D Elements
    // Triangular Elements
    SEC_ELE_LINEAR_TRIA, /**< 2D Linear Tria Element - 3 vertex nodes */
    SEC_ELE_QUADRATIC_TRIA, /**< 2D Quadratic Tria Element - 3 vertex nodes, 3 boundary nodes */
    SEC_ELE_CUBIC_TRIA, /**< 2D Cubic Tria Element - 3 vertex nodes, 6 boundary nodes, 1 face node */

    // Quadrangular (rectangular) elements
    SEC_ELE_LINEAR_QUAD, /**< 2D Linear Quad Element - 4 vertex nodes */
    SEC_ELE_QUADRATIC_QUAD, /**< 2D Quadratic Quad Element - 4 vertex nodes, 4 boundary nodes, 1 face node */
    SEC_ELE_CUBIC_QUAD, /**< 2D Cubic Quad Element - 4 vertex nodes, 8 boundary nodes, 4 face nodes */

    /** @} */ /* End Element Types */

};

/**
 * @enum Sec_Integration_Order
 * @brief Used in solver routines to specify the integration order (<--- need a link here)
 */
enum Sec_Integration_Order {
    SEC_INT_ORDER_1,
    SEC_INT_ORDER_2,
    SEC_INT_ORDER_3,
    SEC_INT_ORDER_4,
    SEC_INT_ORDER_5
};


/**
 * @struct Sec_FlatArray
 * @brief Struct that is used to represent a tensor (array).
 * This is normally returned from shape function derivatives and Jacobian/Jacobian inverse functions.
 */
typedef struct {
    size_t mem_count, row_count, column_count;
    double flat_array[FLAT_ARRAY_STORAGE];

} Sec_FlatArray;

/**
 * @struct Sec_Node
 * @brief Represents a node in an FE mesh.
 */
struct Sec_Node {
    // This is purely metadata for cross-checking; not used for any indexing
    int org_id;

    // The node ID internally used by Verity, used to cross-reference from the element object.
    // This should match with its index in the node list
    uint32_t node_id; /**< Node ID, adopted from wherever the mesh is generated from */
    double x, y, z; /**< Cartesian coordinates */

};

/**
 * @struct Sec_Element
 * @brief A main FE data type.
 * This contains the list of nodes and the node count. 
 * In addition, it gives the number of vertex, boundary, face, and volume nodes that corresponds to that element.
 * Since the node are arranged in a flat list of [<vertex nodes>, <boundary nodes>, <face nodes>, <volume nodes>], these counts also serve as the way to iterate through them.
 * The structure also hold function pointers for the shape functions and their derivatives, the Jacobian function and its inverse, and the isoparametric-to-physical equations. 
 */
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

/**
 * @struct Sec_Mesh_Topology
 * @brief Data structure that gives the topology chart for a mesh.
 * It stores the connectivity chart in the compressed sparse row (CSR) format.
 * This means that, to get the list of nodes for element u, the start and end index is offsets[u] and offsets[u + 1], respectively.
 * The node list is then connectivity[start:end] (end not included). 
 */
struct Sec_Mesh_Topology {
    size_t num_elements, num_conn_mem; /**< @c num_elements gives the number of elements, @c num_conn_mem gives the length of the connectivity list. */
    uint16_t* connectivity; /**< Flat list of node IDs for each element, with slices defined by @c offsets list. */
    uint32_t* offsets; /**< Gives the start and end indices for node list, indexed by element ID. Length of list is (number of elements) + 1. */

};

/**
 * @struct Sec_Mesh_Metadata
 * @brief Gives what format the mesh was generated/parsed from, and its original file name upon generation/parsing.
 */
struct Sec_Mesh_Metadata {
    char mesh_format[60];
    char org_mesh_file[600];

};

/**
 * @struct Sec_Mesh
 * @brief A main FE data type.
 * This data structure represents an FE mesh without the mesh regions (this is stored separately). 
 * Note that the mesh object owns each individual node and element, as well as the topology chart.
 * The node and element counts are given, with a list of indices by boundary, surface, and volume.
 */
struct Sec_Mesh {
     size_t num_nodes, num_bound_ele, num_surface_ele, num_volume_ele;
     enum Sec_Dimension dimension; /**< Mesh dimension */
     struct Sec_Node* node_list; /**< Node list */
     struct Sec_Element* element_list; /**< Flat list of elements, unordered */
     uint32_t* boundary_indices; /**< List of the index of boundary elements in the @c element_list */
     uint32_t* surface_indices; /**< List of the index of surface elements in the @c element_list */
     uint32_t* volume_indices; /**< List of the index of volume elements in the @c element_list */
     struct Sec_Mesh_Topology mesh_conn; /**< The topology list that corresponds to this mesh */
     struct Sec_Mesh_Metadata metadata; /**< Metadata that shows where the mesh was generated from */

};

/**
 * @struct Sec_Region_Def
 * @brief Data type that gives the region name and its ID. It adopts the ID from wherever the mesh was generated from.
 */
struct Sec_Region_Def {
    uint16_t region_id;
    char region_name[127];

};

/**
 * @struct Sec_Mesh_Region
 * @brief A main FE data type
 * Stores the list of region names found in a mesh, and indexes them based on the node and element IDs.
 * The lists @c node_to_region and @c ele_to_region are pointer lists that store the *pointer* of the region that corresponds to the node or element of the same index.
 * If the pointer is NULL, there is no region for that element/node.
 */
struct Sec_Mesh_Region {
    size_t num_regions; /**< Number of regions */
    struct Sec_Region_Def* region_list; /**< List of regions; length given by @c num_regions, is pointed to from the region lists */
    struct Sec_Region_Def** node_to_region; /**< List of region pointers by node; a region pointer can be NULL. */
    struct Sec_Region_Def** ele_to_region; /**< List of region pointers by element; a region pointer can be NULL. */

};

// Solution Data Structs

typedef double* Transient_Vector_Array; /**< Alias to plain double pointer; used to express that, in the context, the list represents a 3D transient vector array. */

/**
 * @struct Sec_Solution_Data
 * @brief A main FE data type.
 * Stores an array for a single data field.
 * The array is a **3D array** that, in general, represents a temporal vector field.
 * In other words, the array represents a data field that varies over @f$ T @f$ time steps, on a spatial field with @f$ M @f$ points, where the field value @f$ \vec{u} @f$ at each point has @f$ P @f$ components.
 * (Note that the field value can be a scalar, where @f$ P = 1 @f$.)
 * The total length of the data list is @f$ T*M*P @f$ elements.
 * Given that the data is stored in the row-major format, to get the p-th component of a value at spatial point @f$ m_o @f$ at time step @f$ t_o @f$ (mathematically @f$ [\vec{u}_{m_o}^{t_o}]_{p} @f$), the location is given as data[( t_o * (M*P)) + (m_o * P) + p].
 */
struct Sec_Solution_Data {
    size_t num_time_steps, num_comp, num_values; /**< @c num_comp is the number of components for each value; 1 is a scalar, greater than 1 is a vector. */
    double time_step_size; /**< Time step size */
    char field_name[60]; /**< Name of field. */
    Transient_Vector_Array data; /**<  Indexing data[time_step][value_index][comp_index] - Stored as a flat array */

};

/**
 * @struct Sec_Solution_Fields
 * @brief A main FE data type.
 * Contains all of the individual solution fields that corresponds to one solution routine (ideally).
 * By splitting the data into nodal, elemental, and elemental-nodal lists, the same main solution fields container can be passed between solver routines and post-processing functions. 
 * When initializing an instance, ensure to zero out all fields by using `memset`.
 * The Solution Data lists are allowed to be NULL (if there is no data there).
 */
struct Sec_Solution_Fields {
    size_t num_ele_f, num_nodal_f, num_ele_nodal_f;
    size_t num_time_steps;
    double time_step_size;
    struct Sec_Solution_Data* nodal_fields; /**< List of nodal field data; can be NULL */
    struct Sec_Solution_Data* elemental_fields; /**< List of elemental field data; can be NULL */
    struct Sec_Solution_Data* elemental_nodal_fields; /**< List of elemental-nodal field data; can be NULL */

};

/**
 * @enum Sec_Solution_Add_Type
 * @brief An enum that informs that `add_solution_data_to_fields` routine as to what list to add the passed field data to.
 */
enum Sec_Solution_Add_Type {
    SEC_ADD_NODAL_F,
    SEC_ADD_ELE_F,
    SEC_ADD_ELE_NODAL_F
};

// Boundary Condition Struct
/**
 * @enum Sec_BC_Type
 * @brief The type of boundary condition a definition is.
 */
enum Sec_BC_Type {
    SEC_BC_DIRICHLET,
    SEC_BC_NEUMANN,
    SEC_BC_ROBIN
};

/**
 * @struct Sec_BC_Def
 * @brief Represents a boundary condition, complete with the defining function, and alpha/beta function parameters for the Robin condition.
 */
struct Sec_BC_Def {
    enum Sec_BC_Type bc_type;
    char region_name[127]; /**< Name of the region this BC is applied to */
    FObj alpha, beta; /**< Parameters functions used in the Robin BC definition. */
    FObj boundary_func; /**< Function - a gradient normal expression for Robin and Neumann conditions - that is evaluated at the elements defined in the region. */
};


/* @defgroup solver_params Solver Routine Parameter Structs
 * @brief Set of structs that define the necessary parameters for a given solver routine
 * @{
 */

/** 
 * @struct Sec_Poisson_Setup
 * @brief The parameter struct used for the Poisson solver routines.
 * Defined the right-hand-side driving function @f$ f(\vec{x}) @f$, along with a boundary condition list.
 */
struct Sec_Poisson_Setup {
    FObj driving_func;
    size_t num_bcs;
    struct Sec_BC_Def* bc_list;

};

/** @} */ /* End of the Solver Parameters group */



/**
 * @brief Creates a single FE element
 *
 *
 * @param[out] e An empty Sec_Element struct.
 * @param[in] ele_type The type of element to create
 * @param[in] node_list The list of Sec_Node used to create the element.
 * @param[in] size Size of the passed node list.
 */
void create_element(struct Sec_Element* e, enum Sec_Element_Type ele_type, const struct Sec_Node node_list[], const size_t size);

// Solution Data Addition Functions
/**
 * @brief Adds a single solution data field to the passed fields container.
 * @note This is an element-wise copy, so beware that the passed @c data and the field inside of the fields container holds the same pointer to the underlying array memory.
 *
 * @param[in] data The data field to write into the fields container
 * @param[in, out] fields The fields container that the individual field will be written to
 * @param[in] f_type Enum that tells whether the passed data is nodal, elemental, or elemental-nodal
 */
int add_solution_data_to_fields(const struct Sec_Solution_Data data, struct Sec_Solution_Fields* fields, enum Sec_Solution_Add_Type f_type);

/**
 * @brief Simply fills out all fields expect the transient vector array; this (allocation and assignment) must be done manually by the code
 *
 * @param[out] data The (empty) field object to fill in
 * @param[in] field_name The name of the field to assign to the data field
 * @param[in] time_step_size The size of each time step
 * @param[in] num_time_steps Number of time steps for the field
 * @param[in] num_values The number of values that correspond to the number of nodes
 * @param[in[ num_comp Number of components per value
 */
int populate_solution_data(struct Sec_Solution_Data* data, char* field_name, double time_step_size, size_t num_time_steps, size_t num_values, size_t num_comp);

/**
 * @brief Frees an individual solution data field (specifically the data field)
 *
 * @param[in,out] d The individual field to be freed
 */
void free_solution_data(struct Sec_Solution_Data* d);

/**
 * @brief Frees a full field container with all solution data fields under it
 *
 * @param[in,out] f The fields container to free
 */
void free_solution_field_full(struct Sec_Solution_Fields* f);

// Freeing Functions
/**
 * @brief Frees up the mesh object by freeing each node and element list, along with the indices lists
 *
 * @param[in,out] m The mesh object to free
 */
void free_mesh_object(struct Sec_Mesh* m);

/**
 * @brief Free up the mesh region object by freeing all allocated lists
 *
 * @param[in,out] r The mesh region object to free
 */
void free_mesh_region_object(struct Sec_Mesh_Region* r);

/**
 * @brief Frees up a boundary condition definition; frees up each Function Object
 *
 * @param[in,out] bc_def The boundary condition definition to free
 */
void free_bc_def(struct Sec_BC_Def* bc_def);

// Parsing Routines
/**
 * @brief Parses a Gmsh MSH4 file into Verity's mesh and mesh region format.
 * @details The mesh format must be Gmsh's new version 4; the more common version is not currently supported by Verity.
 *
 * @param[in] mesh_file The open file pointer to the mesh file. The file should be open for reading
 * @param[in] mesh_name The name of the mesh. If NULL, the mesh is simply named "Main."
 * @param[out] m The empty mesh object.
 * @param[out] r The empty mesh region object.
 *
 * @pre @p mesh_name can be NULL
 */
int parse_msh4(FILE* mesh_file, const char* mesh_name, struct Sec_Mesh* m, struct Sec_Mesh_Region* r);

/**
 * @brief Outputs a full formatted report of the number of element, nodes, mesh regions, and which elements and nodes belong to each region.
 *
 * @param[in] m The populated mesh object.
 * @param[in] r The populated mesh region object.
 * @param[in] output_stream The file pointer to print the status to.
 *
 * @pre All parameters must be non-NULL.
 */
int full_mesh_info(const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, FILE* output_stream);

/**
 * @brief Writes an output file in the Verity format that records the mesh, mesh regions, and solution data, if present.
 *
 * @param[in] output_file The open file pointer to write to (must be in write mode)
 * @param[in] solver_details A custom string that is inserted into the grand header comment of the output file
 * @param[in] m The populated mesh object to output.
 * @param[in] r The populated mesh region object to output.
 * @param[in] s The populated solution field container to output, can be NULL in the event of an absent solution.
 *
 */
int write_verity_file(FILE* output_file, char* solver_details, const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, const struct Sec_Solution_Fields* s);

// Boundary Condition Creation Routines
/**
 * @brief Creates a Dirichlet boundary condition
 *
 * @param[in] region_name Name of the region to apply the boundary condition to
 * @param[in] boundary_func The Function Object that is copied into the boundary condition struct.
 *
 * @note The @p alpha and @p beta fields of the BC struct are set to 1 and 0, respectively.
 * @remark This copies the Function Object passed, so the user must remember to free the original Object separate from the boundary condition.
 */
struct Sec_BC_Def create_bc_dirichlet(const char* region_name, FObj* boundary_func);

/**
 * @brief Creates a Neumann boundary condition
 *
 * @param[in] region_name Name of the region to apply the boundary condition to
 * @param[in] boundary_func The Function Object that is copied into the boundary condition struct.
 *
 * @note The @p alpha and @p beta fields of the BC struct are set to 0 and 1, respectively.
 * @remark This copies the Function Object passed, so the user must remember to free the original Object separate from the boundary condition.
 */
struct Sec_BC_Def create_bc_neumann(const char* region_name, FObj* boundary_func);

/**
 * @brief Creates a Robin boundary condition
 *
 * @param[in] region_name Name of the region to apply the boundary condition to
 * @param[in] alpha_func The Function Object that represents the zero-order coefficient.
 * @param[in] beta_func The Function Object that represents the gradient normal coefficient.
 * @param[in] boundary_func The Function Object that is copied into the boundary condition struct.
 *
 * @remark This copies the Function Object passed, so the user must remember to free the original Object separate from the boundary condition.
 */
struct Sec_BC_Def create_bc_robin(const char* region_name, FObj* alpha_func, FObj* beta_func, FObj* gradient_normal);

/**
 * @brief Function that returns a single value from a given solution data field given the time step and spatial index, and the component index.
 *
 * @param[in] d The solution field to return the data from
 * @param[out] return_val The pointer to a double type to return the value to
 * @param[in] tstep_idx The index of the time step
 * @param[in] value_idx The index of the value (spatial) index
 * @param[in] value_comp_idx The index of the component of the selected value
 *
 * @todo This function really does not need to be inlined by name. Will move it later.
 */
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

/**
 * @defgroup solver_rtn Solver Routines Section
 * @brief Set of PDE solver routines
 */

/**
 * @defgroup poisson The Poisson Equation
 * @ingroup solver_rtn
 * @brief The Poisson Equation solution routines, divided into 2D and 3D routines
 *
 * @{
 */

/**
 * @brief Solve the Poisson Equation over a two-dimensional domain.
 * @details Solve the Poisson Equation for a two-dimensional mesh.
 * Represented by the equation 
 * @f[ \nabla^2 \psi = f(\vec{x}) @f]
 * the routine, on the physical side, can represent a variety of physics, from steady state diffusion to heat conduction.
 *
 * @param[in] m The populated mesh object.
 * @param[in] r The populated mesh region object.
 * @param[in] ord The integration order.
 * @param[in] data The Poisson parameter struct; see Sec_Poisson_Setup.
 * @param[in,out] sol_data The prepared solution fields container; regarding zeroing out the object as preparation, see Sec_Solution_Fields.
 *
 * @note Setting the driving function to 0 simplifies the routine to Laplace's Equation, @f[ \nabla^2 \psi = 0 @f]
 */
int solve_poisson_2d(const struct Sec_Mesh* m, const struct Sec_Mesh_Region* r, enum Sec_Integration_Order ord, const struct Sec_Poisson_Setup* data, struct Sec_Solution_Fields* sol_data);


/** @} */ /* End Solver Routines Section */

#endif /* SECONDARY_H */
