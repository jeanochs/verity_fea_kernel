#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdbool.h>

#include "secondary.h"

// Macro that handles the erroring out if the parsing encouters issues
#define EXPECT_VALUE_ERROR_CHECK(expect_result, type_cast) \
if (!expect_result) { \
    return (type_cast){0}; \
} \

// Gmsh Specific Element IDs
static int node_count_by_element_id[] = {
    2,  // 2-node line
    3,  // 3-node triangle
    4,  // 4-node quadrangle
    4,  // 4-node tetrahedron
    8,  // 8-node hexahedron
    6,  // 6-node prism
    5,  // 5-node pyramid
    3,  // 3-node second order line
    6,  // 6-node second order triangle
    9,  // 9-node second order triangle
    10, // 10-node second order tetraahedron
    27, // 27-node second order hexahedron
    18, // 18-node second order prism
    14, // 14-node second order pyramid
    1,  // 1-node point
    8,  // 8-node second order quadrangle
    20, // 20-node seconda order hexahedron
    15, // 15-node second order prisom
    13, // 13-node second order pyramid
    9,  // 9-node third order incomplete triangle
    10, // 10-node third order triangle
    12, // 12-node fourth order incomplete triangle
    15, // 15-node fourth order triangle
    15, // 15-ndoe fifth order incomplete triangle
    21, // 21-node fifth order complete triangle
    4,  // 4-node thir order edge
    5,  // 5-node fourth order edge
    6,  // 6-node fifth order edge
    20, // 20-node third order tetrahedron
    35, // 35-node fourth order tetrahedron
    56  // 56-node fifth order tetrahedron
};



// Scratchpad Structures

struct Node_Entity_Parser {
    uint32_t node_id;
    double x, y, z;

};

struct Element_Entity_Parser {
    uint32_t element_id;
    uint8_t num_nodes;
    uint32_t* node_list;

};


struct Group_Info {
    uint32_t physical_id;
    enum Sec_Dimension dim;
    char group_name[127];
    uint32_t num_of_applications;
    uint32_t* entity_id_list;

};

struct Node_Block_Parser {
    enum Sec_Dimension dim;
    uint32_t entity_tag;
    size_t num_nodes;
    struct Node_Entity_Parser* node_list;

};

struct Element_Block_Parser {
    uint32_t entity_tag;
    size_t num_elements;
    uint8_t element_type;
    enum Sec_Dimension dim;
    struct Element_Entity_Parser* element_list;

};


struct Node_Section_Parser {
    size_t num_blocks, num_nodes;
    struct Node_Block_Parser* node_block_list;

};

struct Element_Section_Parser {
    size_t num_blocks, num_elements;
    struct Element_Block_Parser* element_block_list;

};

struct Physical_Group_Section_Parser {
    size_t num_groups;
    struct Group_Info* group_list;

};

struct Mesh_Version_Section_Parser {
    double mesh_version;
    uint8_t binary_mode;
    uint8_t endianness;

};


/* Lexer and Parser Section
 * This section is the stuff for the lexer and parser to properly charaterize the mesh
 */

// Lexer Structures
enum Token_Type_Msh4 {
    MSH4_INTEGER,
    MSH4_FLOAT,
    MSH4_STRING,
    MSH4_MESH_FORMAT_START,
    MSH4_MESH_FORMAT_END,
    MSH4_PHY_GROUP_START,
    MSH4_PHY_GROUP_END,
    MSH4_ENTITIES_START,
    MSH4_ENTITIES_END,
    MSH4_NODES_START,
    MSH4_NODES_END,
    MSH4_ELEMENTS_START,
    MSH4_ELEMENTS_END,
    MSH4_NEWLINE,
    MSH4_EOF
};

struct Token_Msh4 {
    enum Token_Type_Msh4 type;
    int line_num;
    union {
        int ival;
        double fval;
        char sval[127];
    } value;

};

// Parser Structures
// Parser Error Codes
enum Status_Code_Parser {
    ERROR_PARSER_MSH4
};

struct Parser_Token_Msh4 {
    size_t size;
    int current_token;
    struct Token_Msh4* token_list;

};

static struct Parser_Token_Msh4 tokenize_msh4(FILE* mesh_file) {
    // Start getting each line and initializing the position counter
    int line_num = 1;
    char line_str[300];

    // Initialize the container for the tokens. It will be dynamically reallocated over time.
    size_t token_cont_size = 2;
    int current_token_cont_pos = 0;
    struct Token_Msh4* token_list = malloc(token_cont_size*sizeof(struct Token_Msh4));

    if (token_list == NULL) {
        // Maybe throw a perror?
        return (struct Parser_Token_Msh4){0, 0, NULL};
    }

    while (fgets(line_str, sizeof(line_str), mesh_file) != NULL) {
        // Replace the last newline character with a null byte
        char* newl_ptr = strchr(line_str, '\n');
        if (newl_ptr) line_str[newl_ptr - line_str] = '\0';

        // The '$' charater indicates an ending or beginning section
        if (line_str[0] == '$') {
            struct Token_Msh4 cur_token;
            // Check through strings
            if (strcmp(line_str, "$MeshFormat") == 0) {
                cur_token.type = MSH4_MESH_FORMAT_START;
            }
            else if (strcmp(line_str, "$EndMeshFormat") == 0) {
                cur_token.type = MSH4_MESH_FORMAT_END;
            }
            else if (strcmp(line_str, "$PhysicalNames") == 0) {
                cur_token.type = MSH4_PHY_GROUP_START;
            }
            else if (strcmp(line_str, "$EndPhysicalNames") == 0) {
                cur_token.type = MSH4_PHY_GROUP_END;
            }
            else if (strcmp(line_str, "$Entities") == 0) {
                cur_token.type = MSH4_ENTITIES_START;
            }
            else if (strcmp(line_str, "$EndEntities") == 0) {
                cur_token.type = MSH4_ENTITIES_END;
            }
            else if (strcmp(line_str, "$Nodes") == 0) {
                cur_token.type = MSH4_NODES_START;
            }
            else if (strcmp(line_str, "$EndNodes") == 0) {
                cur_token.type = MSH4_NODES_END;
            }
            else if (strcmp(line_str, "$Elements") == 0) {
                cur_token.type = MSH4_ELEMENTS_START;
            }
            else if (strcmp(line_str, "$EndElements") == 0) {
                cur_token.type = MSH4_ELEMENTS_END;
            }

            // Set the string option to the current string
            strcpy(cur_token.value.sval, line_str);
            cur_token.line_num = line_num;

            // Add to the container, with check
            if (current_token_cont_pos < token_cont_size) {
                token_list[current_token_cont_pos] = cur_token;
            }
            else {
                // Reallocate; container not big enough
                token_cont_size *= 2;
                struct Token_Msh4* temp = realloc(token_list, token_cont_size*sizeof(struct Token_Msh4));
                if (temp == NULL) return (struct Parser_Token_Msh4){0, 0, NULL};
                token_list = temp;
                token_list[current_token_cont_pos] = cur_token;
            }

            current_token_cont_pos += 1;

        }

        // If not a section string, go through the string until either a space or a newline
        else {
            char* current_split = strtok(line_str, " ");
            while (current_split != NULL) {
                struct Token_Msh4 cur_token;

                if (strchr(current_split, '.') != NULL) {
                    double number = strtod(current_split, NULL);
                    cur_token.type = MSH4_FLOAT;
                    cur_token.line_num = line_num;
                    cur_token.value.fval = number;
                }
                else if (strchr(current_split, '"') != NULL) {
                    cur_token.type = MSH4_STRING;
                    cur_token.line_num = line_num;
                    size_t len = strlen(current_split);
                    strcpy(cur_token.value.sval, current_split);
                }
                else {
                    int number = strtol(current_split, NULL, 10);
                    cur_token.type = MSH4_INTEGER;
                    cur_token.line_num = line_num;
                    cur_token.value.ival = number;
                }

                // Add to the container, with check
                if (current_token_cont_pos < token_cont_size) {
                    token_list[current_token_cont_pos] = cur_token;
                }
                else {
                    // Reallocate; container not big enough
                    token_cont_size *= 2;
                    struct Token_Msh4* temp = realloc(token_list, token_cont_size*sizeof(struct Token_Msh4));
                    if (temp == NULL) return (struct Parser_Token_Msh4){0, 0, NULL};
                    token_list = temp;
                    token_list[current_token_cont_pos] = cur_token;
                }

                current_token_cont_pos += 1;

                current_split = strtok(NULL, " ");

            }

        }

        // At the end of these sections, ensure to add the newline token
        struct Token_Msh4 newl_token;
        newl_token.type = MSH4_NEWLINE;
        newl_token.line_num = line_num;
        newl_token.value.sval[0] = '\n';

        // Add to the container, with check
        if (current_token_cont_pos < token_cont_size) {
            token_list[current_token_cont_pos] = newl_token;
        }
        else {
            // Reallocate; container not big enough
            token_cont_size *= 2;
            struct Token_Msh4* temp = realloc(token_list, token_cont_size*sizeof(struct Token_Msh4));
            if (temp == NULL) return (struct Parser_Token_Msh4){0, 0, NULL};
            token_list = temp;
            token_list[current_token_cont_pos] = newl_token;
        }

        current_token_cont_pos += 1;
        line_num += 1;


    }

    // End of the loop here. Add the EOF token here.
    struct Token_Msh4 eof_token = {MSH4_EOF, line_num, {-1}};

    // Add to the container, with check
    if (current_token_cont_pos < token_cont_size) {
        token_list[current_token_cont_pos] = eof_token;
    }
    else {
        // Reallocate; container not big enough
        token_cont_size *= 2;
        struct Token_Msh4* temp = realloc(token_list, token_cont_size);
        if (temp == NULL) return (struct Parser_Token_Msh4){0, 0, NULL};
        token_list = temp;
        token_list[current_token_cont_pos] = eof_token;
    }

    // Return our hard fought (and hopefully valid) token list with the correct resizing
    struct Token_Msh4* temp = realloc(token_list, (current_token_cont_pos + 1)*sizeof(struct Token_Msh4));
    if (temp == NULL) return (struct Parser_Token_Msh4){0, 0, NULL};
    token_list = temp;
    return (struct Parser_Token_Msh4){current_token_cont_pos + 1, 0, token_list};

}

// Test/Debug functions
static char* return_enum_string(enum Token_Type_Msh4 token_type) {
    switch (token_type) {
        case MSH4_INTEGER:
            return "MSH4_INTEGER";
            break;
        case MSH4_FLOAT:
            return "MSH4_FLOAT";
            break;
        case MSH4_STRING:
            return "MSH4_STRING";
            break;
        case MSH4_MESH_FORMAT_START:
            return "MSH4_MESH_FORMAT_START";
            break;
        case MSH4_MESH_FORMAT_END:
            return "MSH4_MESH_FORMAT_END";
            break;
        case MSH4_PHY_GROUP_START:
            return "MSH4_PHY_GROUP_START";
            break;
        case MSH4_PHY_GROUP_END:
            return "MSH4_PHY_GROUP_END";
            break;
        case MSH4_ENTITIES_START:
            return "MSH4_ENTITIES_START";
            break;
        case MSH4_ENTITIES_END:
            return "MSH4_ENTITIES_END";
            break;
        case MSH4_NODES_START:
            return "MSH4_NODES_START";
            break;
        case MSH4_NODES_END:
            return "MSH4_NODES_END";
            break;
        case MSH4_ELEMENTS_START:
            return "MSH4_ELEMENTS_START";
            break;
        case MSH4_ELEMENTS_END:
            return "MSH4_ELEMENTS_END";
            break;
        case MSH4_NEWLINE:
            return "MSH4_NEWLINE";
            break;
        case MSH4_EOF:
            return "MSH4_EOF";
            break;
    }

}

static void print_token_list(struct Parser_Token_Msh4* token_set) {
    for (int i = 0; i < token_set->size; i++) {
        char* type_str;

        int ival;
        double fval;
        char* sval;

        int line_num;

        char print_str[300];

        switch (token_set->token_list[i].type) {
            case MSH4_INTEGER:
                type_str = "INTEGER";
                line_num = token_set->token_list[i].line_num;
                ival = token_set->token_list[i].value.ival;
                sprintf(print_str, "Token: %s, #%d, Value: %d\n", type_str, line_num, ival);
                break;
            case MSH4_FLOAT:
                type_str = "FLOAT";
                line_num = token_set->token_list[i].line_num;
                fval = token_set->token_list[i].value.fval;
                sprintf(print_str, "Token: %s, #%d, Value: %f\n", type_str, line_num, fval);
                break;
            case MSH4_STRING:
                type_str = "STRING";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_MESH_FORMAT_START:
                type_str = "Mesh Format, Start";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_MESH_FORMAT_END:
                type_str = "Mesh Format, End";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_PHY_GROUP_START:
                type_str = "Physical Group, Start";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_PHY_GROUP_END:
                type_str = "Physical Group, End";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_ENTITIES_START:
                type_str = "Entities, Start";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_ENTITIES_END:
                type_str = "Entities, End";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_NODES_START:
                type_str = "Nodes, Start";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_NODES_END:
                type_str = "Nodes, End";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_ELEMENTS_START:
                type_str = "Elements, Start";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_ELEMENTS_END:
                type_str = "Elements, End";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_NEWLINE:
                type_str = "newl";
                line_num = token_set->token_list[i].line_num;
                sval = "\\n";
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
            case MSH4_EOF:
                type_str = "EOF";
                line_num = token_set->token_list[i].line_num;
                sval = token_set->token_list[i].value.sval;
                sprintf(print_str, "Token: %s, #%d, Value: %s\n", type_str, line_num, sval);
                break;
        }

        // Print the string
        printf("%s", print_str);

    }

}

// Main Parser Function
// Function that compares the current token under the current position to the expected token
// This function follows with the BNF that was written for this msh format
static inline bool expect_msh4(struct Parser_Token_Msh4* token_cont, enum Token_Type_Msh4 expected, struct Token_Msh4* out) {
    // Get count
    int* count = &token_cont->current_token;
    if (token_cont->token_list[*count].type == expected) {
        // If out token was NULL, outputting will be ignored.
        // This is in case I just want to consume a token
        if (out) *out = token_cont->token_list[*count];
        *count += 1;
        return true;
    }
    else {
        char* actual = return_enum_string(token_cont->token_list[*count].type);
        char* expected_str = return_enum_string(expected);
        int line_num = token_cont->token_list[*count].line_num;
        printf("Token Error: Expected \"%s\", got \"%s\" instead.\nLine number %d\n", expected_str, actual, line_num);
        return false;
    }
}

enum Token_Type_Msh4 peek_msh4(struct Parser_Token_Msh4* token_cont) {
    int* count = &token_cont->current_token;
    return token_cont->token_list[*count].type;

}

struct Mesh_Version_Section_Parser parse_mesh_version_msh4(struct Parser_Token_Msh4* token_cont) {
    struct Token_Msh4 current_tkn;

    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_MESH_FORMAT_START, &current_tkn), struct Mesh_Version_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Mesh_Version_Section_Parser)

    // Number of Physical Groups
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_FLOAT, &current_tkn), struct Mesh_Version_Section_Parser)
    double mesh_version = current_tkn.value.fval;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Mesh_Version_Section_Parser)
    int binary = current_tkn.value.ival;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Mesh_Version_Section_Parser)
    int endian = current_tkn.value.ival;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Mesh_Version_Section_Parser)

    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_MESH_FORMAT_END, &current_tkn), struct Mesh_Version_Section_Parser)

    return (struct Mesh_Version_Section_Parser){mesh_version, binary, endian};
    
}

struct Physical_Group_Section_Parser parse_phy_group_entity_msh4(struct Parser_Token_Msh4* token_cont) {
    struct Token_Msh4 current_tkn;

    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_PHY_GROUP_START, &current_tkn), struct Physical_Group_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

    // Number of Physical Groups
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
    int num_of_groups = current_tkn.value.ival;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

    // Allocate the array for the Physical Groups
    struct Physical_Group_Section_Parser phy_group_cont;
    phy_group_cont.num_groups = num_of_groups;
    phy_group_cont.group_list = (struct Group_Info*)malloc(num_of_groups*sizeof(struct Group_Info)); // TODO: Need to do the error check

    // 
    for (int i = 0; i < num_of_groups; i++) {
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int dim = current_tkn.value.ival;
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int id = current_tkn.value.ival;
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_STRING, &current_tkn), struct Physical_Group_Section_Parser)
        char grp_name[127];
        strcpy(grp_name, current_tkn.value.sval);
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

        struct Group_Info grp_inf;
        grp_inf.physical_id = id;
        grp_inf.dim = dim;
        strcpy(grp_inf.group_name, grp_name);
        grp_inf.num_of_applications = 0;
        grp_inf.entity_id_list = NULL;

        phy_group_cont.group_list[i] = grp_inf;
    }

    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_PHY_GROUP_END, &current_tkn), struct Physical_Group_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

    // Now, to run through the entites section
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_ENTITIES_START, &current_tkn), struct Physical_Group_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

    // Get the section listings
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
    int num_points = current_tkn.value.ival;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
    int num_lines = current_tkn.value.ival;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
    int num_surfaces = current_tkn.value.ival;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
    int num_volumes = current_tkn.value.ival;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

    // Points Looping
    for (int i = 0; i < num_points; i++) {
        // Entity ID
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int entity_id = current_tkn.value.ival;

        // Check if either the token is an integer or a float
        // These coordinates are ignored.
        for (int i = 1; i <= 3; i++) {
            enum Token_Type_Msh4 tkn = peek_msh4(token_cont);
            if (tkn == MSH4_INTEGER || tkn == MSH4_FLOAT) expect_msh4(token_cont, tkn, &current_tkn);
        }

        // Get the number of physical groups
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int num_phy_grp = current_tkn.value.ival;

        for (int i = 0; i < num_phy_grp; i++) {
            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
            int phy_grp_id = current_tkn.value.ival;

            // Iterate through the physical group info to match the physical id
            for (int j = 0; j < phy_group_cont.num_groups; j++) {
                if (phy_group_cont.group_list[j].physical_id == phy_grp_id) {
                    // Once the ID is found, 
                    phy_group_cont.group_list[j].num_of_applications += 1;

                    uint32_t* grp_ptr = phy_group_cont.group_list[j].entity_id_list;
                    if (!grp_ptr) grp_ptr = (uint32_t*)malloc(phy_group_cont.group_list[j].num_of_applications*sizeof(uint32_t));
                    else {
                        uint32_t* tmp = realloc(grp_ptr, phy_group_cont.group_list[j].num_of_applications*sizeof(uint32_t));
                        // There needs to be an error condition here. 
                        // if (tmp) error here
                        phy_group_cont.group_list[j].entity_id_list = tmp;
                    }
                    phy_group_cont.group_list[j].entity_id_list = grp_ptr;
                    phy_group_cont.group_list[j].entity_id_list[phy_group_cont.group_list[j].num_of_applications - 1] = entity_id;
                    break;
                }
                // TODO: Error out if the physical group can't be found
            }

        }

        // Consume the newline
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

    }

    for (int i = 0; i < num_lines; i++) {
        // Entity ID
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int entity_id = current_tkn.value.ival;

        // Check if either the token is an integer or a float
        // These coordinates are ignored.
        for (int i = 1; i <= 6; i++) {
            enum Token_Type_Msh4 tkn = peek_msh4(token_cont);
            if (tkn == MSH4_INTEGER || tkn == MSH4_FLOAT) expect_msh4(token_cont, tkn, &current_tkn);
        }

        // Get the number of physical groups
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int num_phy_grp = current_tkn.value.ival;

        for (int i = 0; i < num_phy_grp; i++) {
            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
            int phy_grp_id = current_tkn.value.ival;

            // Iterate through the physical group info to match the physical id
            for (int j = 0; j < phy_group_cont.num_groups; j++) {
                if (phy_group_cont.group_list[j].physical_id == phy_grp_id) {
                    // Once the ID is found, 
                    phy_group_cont.group_list[j].num_of_applications += 1;

                    uint32_t* grp_ptr = phy_group_cont.group_list[j].entity_id_list;
                    if (!grp_ptr) {
                        grp_ptr = (uint32_t*)malloc(phy_group_cont.group_list[j].num_of_applications*sizeof(uint32_t));
                        phy_group_cont.group_list[j].entity_id_list = grp_ptr;
                    }
                    else {
                        uint32_t* tmp = realloc(grp_ptr, phy_group_cont.group_list[j].num_of_applications*sizeof(uint32_t));
                        // There needs to be an error condition here. 
                        // if (tmp) error here
                        phy_group_cont.group_list[j].entity_id_list = tmp;
                    }
                    phy_group_cont.group_list[j].entity_id_list[phy_group_cont.group_list[j].num_of_applications - 1] = entity_id;
                    break;
                }
                // TODO: Error out if the physical group can't be found
            }

        }

        // Consume the trailing geometric information and the newline.
        // Note that the geometric information is simply ignored.
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int num_points_in_line = current_tkn.value.ival;

        for (int j = 0; j < num_points_in_line; j++) expect_msh4(token_cont, MSH4_INTEGER, &current_tkn);

        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

    }
    for (int i = 0; i < num_surfaces; i++) {
        // Entity ID
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int entity_id = current_tkn.value.ival;

        // Check if either the token is an integer or a float
        // These coordinates are ignored.
        for (int i = 1; i <= 6; i++) {
            enum Token_Type_Msh4 tkn = peek_msh4(token_cont);
            if (tkn == MSH4_INTEGER || tkn == MSH4_FLOAT) expect_msh4(token_cont, tkn, &current_tkn);
        }

        // Get the number of physical groups
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int num_phy_grp = current_tkn.value.ival;

        for (int i = 0; i < num_phy_grp; i++) {
            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
            int phy_grp_id = current_tkn.value.ival;

            // Iterate through the physical group info to match the physical id
            for (int j = 0; j < phy_group_cont.num_groups; j++) {
                if (phy_group_cont.group_list[j].physical_id == phy_grp_id) {
                    // Once the ID is found, 
                    phy_group_cont.group_list[j].num_of_applications += 1;

                    uint32_t* grp_ptr = phy_group_cont.group_list[j].entity_id_list;
                    if (!grp_ptr) {
                        grp_ptr = (uint32_t*)malloc(phy_group_cont.group_list[j].num_of_applications*sizeof(uint32_t));
                        phy_group_cont.group_list[j].entity_id_list = grp_ptr;
                    }
                    else {
                        uint32_t* tmp = realloc(grp_ptr, phy_group_cont.group_list[j].num_of_applications*sizeof(uint32_t));
                        // There needs to be an error condition here. 
                        // if (tmp) error here
                        phy_group_cont.group_list[j].entity_id_list = tmp;
                    }
                    phy_group_cont.group_list[j].entity_id_list[phy_group_cont.group_list[j].num_of_applications - 1] = entity_id;
                    break;
                }
                // TODO: Error out if the physical group can't be found
            }

        }

        // Consume the trailing geometric information and the newline.
        // Note that the geometric information is simply ignored.
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int num_points_in_line = current_tkn.value.ival;

        for (int j = 0; j < num_points_in_line; j++) expect_msh4(token_cont, MSH4_INTEGER, &current_tkn);

        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

    }
    for (int i = 0; i < num_volumes; i++) {
        // Entity ID
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int entity_id = current_tkn.value.ival;

        // Check if either the token is an integer or a float
        // These coordinates are ignored.
        // TODO: See if this is true; volumes are different
        for (int i = 1; i <= 6; i++) {
            enum Token_Type_Msh4 tkn = peek_msh4(token_cont);
            if (tkn == MSH4_INTEGER || tkn == MSH4_FLOAT) expect_msh4(token_cont, tkn, &current_tkn);
        }

        // Get the number of physical groups
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int num_phy_grp = current_tkn.value.ival;

        for (int i = 0; i < num_phy_grp; i++) {
            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
            int phy_grp_id = current_tkn.value.ival;

            // Iterate through the physical group info to match the physical id
            for (int j = 0; j < phy_group_cont.num_groups; j++) {
                if (phy_group_cont.group_list[j].physical_id == phy_grp_id) {
                    // Once the ID is found, 
                    phy_group_cont.group_list[j].num_of_applications += 1;

                    uint32_t* grp_ptr = phy_group_cont.group_list[j].entity_id_list;
                    if (!grp_ptr) {
                        grp_ptr = (uint32_t*)malloc(phy_group_cont.group_list[j].num_of_applications*sizeof(uint32_t));
                        phy_group_cont.group_list[j].entity_id_list = grp_ptr;
                    }
                    else {
                        uint32_t* tmp = realloc(grp_ptr, phy_group_cont.group_list[j].num_of_applications*sizeof(uint32_t));
                        // There needs to be an error condition here. 
                        // if (tmp) error here
                        phy_group_cont.group_list[j].entity_id_list = tmp;
                    }
                    phy_group_cont.group_list[j].entity_id_list[phy_group_cont.group_list[j].num_of_applications - 1] = entity_id;
                    break;
                }
                // TODO: Error out if the physical group can't be found
            }

        }

        // Consume the trailing geometric information and the newline.
        // Note that the geometric information is simply ignored.
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Physical_Group_Section_Parser)
        int num_points_in_line = current_tkn.value.ival;

        for (int j = 0; j < num_points_in_line; j++) expect_msh4(token_cont, MSH4_INTEGER, &current_tkn);

        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Physical_Group_Section_Parser)

    }

    // Done with the Physical Group and Entity Section; they should be resolved now. 
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_ENTITIES_END, &current_tkn), struct Physical_Group_Section_Parser)

    // Return the Physical Group container
    return phy_group_cont;

}

struct Node_Section_Parser parse_node_msh4(struct Parser_Token_Msh4* token_cont) {
    struct Token_Msh4 current_tkn;

    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NODES_START, &current_tkn), struct Node_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Node_Section_Parser)

    // Get the number of blocks and the number of nodes
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
    int num_blocks = current_tkn.value.ival;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
    int num_nodes = current_tkn.value.ival;

    // Consume the last two integers; these are ignored
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Node_Section_Parser)

    // Allocate the block list from the number of blocks
    struct Node_Block_Parser* block_list = malloc(num_blocks*sizeof(struct Node_Section_Parser));
    if (!block_list) return (struct Node_Section_Parser){0}; // Think of a better error condition
    
    struct Node_Section_Parser node_section_cont = {num_blocks, num_nodes, block_list};

    // Now, iterate through and process each node block
    for (int i = 0; i < num_blocks; i++) {
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
        int dim = current_tkn.value.ival;
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
        int entity_tag = current_tkn.value.ival;
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
        int parametric_option = current_tkn.value.ival; // Ignored for now, will be saved for future versions, if needed.
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
        int num_nodes_block = current_tkn.value.ival;

        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Node_Section_Parser)

        // Allocate the block list from the number of blocks
        struct Node_Entity_Parser* entity_list = malloc(num_nodes_block*sizeof(struct Node_Entity_Parser));
        if (!entity_list) return (struct Node_Section_Parser){0}; // Think of a better error condition

        // Produce the node block object
        struct Node_Block_Parser node_block = {dim, entity_tag, num_nodes_block, entity_list};

        // Go through the nodes in the block
        // Given that the node IDs and their actual coordinates are in separate locations, first an array of Node Entities is made first.
        // Then, the node ids alone are parsed first. The number of IDs is equal to the number of blacks
        // Next, the corresponding node coordinates are parsed next. The number of coordinates lines is equal to the number of blocks.
        // These are added to their corresponding Node Entity objects.
        // Finally, the array is walked and added to the overaching Node Block object
        struct Node_Entity_Parser node_entity_array[num_nodes_block];
        for (int j = 0; j < num_nodes_block; j++) {
            // Make Node Entity object here and add to the array
            struct Node_Entity_Parser node_entity = {0};
            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
            int node_id = current_tkn.value.ival;

            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Node_Section_Parser)

            node_entity.node_id = node_id;
            node_entity_array[j] = node_entity;
        }

        // Establishing the variables here
        // TODO: Need error conditions for the if/else statement
        for (int j = 0; j < num_nodes_block; j++) {
            double x, y, z;
            enum Token_Type_Msh4 tkn;
            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
            tkn = peek_msh4(token_cont);
            if (tkn == MSH4_INTEGER) {
                x = (double)current_tkn.value.ival;
            } 
            else if (tkn == MSH4_FLOAT) {
                x = current_tkn.value.fval;
            }

            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
            tkn = peek_msh4(token_cont);
            if (tkn == MSH4_INTEGER) {
                y = (double)current_tkn.value.ival;
            } 
            else if (tkn == MSH4_FLOAT) {
                y = current_tkn.value.fval;
            }

            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Node_Section_Parser)
            tkn = peek_msh4(token_cont);
            if (tkn == MSH4_INTEGER) {
                z = (double)current_tkn.value.ival;
            } 
            else if (tkn == MSH4_FLOAT) {
                z = current_tkn.value.fval;
            }

            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Node_Section_Parser)

            // Complete the populating of the corresponding entity
            node_entity_array[j].x = x;
            node_entity_array[j].y = y;
            node_entity_array[j].z = z;

            // Add the completed node entity into the list
            node_block.node_list[j] = node_entity_array[j];
        }

        node_section_cont.node_block_list[i] = node_block;
    }

    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NODES_END, &current_tkn), struct Node_Section_Parser)

    return node_section_cont;

}

struct Element_Section_Parser parse_element_msh4(struct Parser_Token_Msh4* token_cont) {
    struct Token_Msh4 current_tkn;

    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_ELEMENTS_START, &current_tkn), struct Element_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Element_Section_Parser)

    // Get the number of blocks and the number of nodes
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
    int num_blocks = current_tkn.value.ival;
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
    int num_elements = current_tkn.value.ival;

    // Consume the last two integers; these are ignored
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Element_Section_Parser)

    // Allocate the block list from the number of blocks
    struct Element_Block_Parser* block_list = malloc(num_blocks*sizeof(struct Element_Block_Parser));
    if (!block_list) return (struct Element_Section_Parser){0}; // Think of a better error condition
    
    struct Element_Section_Parser element_section_cont = {num_blocks, num_elements, block_list};

    // Now, iterate through and process each element block
    for (int i = 0; i < num_blocks; i++) {
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
        int dim = current_tkn.value.ival;
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
        int entity_tag = current_tkn.value.ival;
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
        int element_type = current_tkn.value.ival;
        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
        int num_elements_block = current_tkn.value.ival;

        EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Element_Section_Parser)

        // Allocate the block list from the number of blocks
        struct Element_Entity_Parser* entity_list = malloc(num_elements_block*sizeof(struct Element_Entity_Parser));
        if (!entity_list) return (struct Element_Section_Parser){0}; // Think of a better error condition

        // Produce the element block object
        struct Element_Block_Parser element_block = {entity_tag, num_elements_block, element_type, dim, entity_list};

        // Go through the elements in the block
        for (int j = 0; j < num_elements_block; j++) {
            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
            int element_id = current_tkn.value.ival;

            int number_of_nodes = node_count_by_element_id[element_type - 1];

            // Allocate the element node array and the main object here
            uint32_t* node_list = malloc(number_of_nodes*sizeof(uint32_t));
            if (!node_list) return (struct Element_Section_Parser){0}; // Think of a better error condition

            struct Element_Entity_Parser element_entity = {element_id, number_of_nodes, node_list};

            for (int k = 0; k < number_of_nodes; k++) {
                EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_INTEGER, &current_tkn), struct Element_Section_Parser)
                int node_id = current_tkn.value.ival;
                node_list[k] = node_id;

            }

            EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_NEWLINE, &current_tkn), struct Element_Section_Parser)

            // Add the element entity into the list
            element_block.element_list[j] = element_entity;
        }

        element_section_cont.element_block_list[i] = element_block;
    }

    EXPECT_VALUE_ERROR_CHECK(expect_msh4(token_cont, MSH4_ELEMENTS_END, &current_tkn), struct Element_Section_Parser)

    return element_section_cont;

}

int parse_msh4(FILE* mesh_file, struct Sec_Mesh* m, struct Sec_Mesh_Region* r) {
    // Tokenize the input file first
    struct Parser_Token_Msh4 token_list = tokenize_msh4(mesh_file);

    // Structures here
    struct Mesh_Version_Section_Parser mesh_version;
    struct Physical_Group_Section_Parser phy_grp_section;
    struct Node_Section_Parser node_section;
    struct Element_Section_Parser element_section;

    // Now, iterate through and produce the intermediate forms
    enum Token_Type_Msh4 token_type = peek_msh4(&token_list);
    while (token_type != MSH4_EOF) {
        switch (token_type) {
            case MSH4_MESH_FORMAT_START:
                mesh_version = parse_mesh_version_msh4(&token_list);
                if (mesh_version.mesh_version != 4.1) {
                    printf("Error in parsing; mesh version is '%f' instead of '4.1'.\n", mesh_version.mesh_version);
                    return 1;
                }
                break;
            case MSH4_PHY_GROUP_START:
                phy_grp_section = parse_phy_group_entity_msh4(&token_list);
                if (phy_grp_section.num_groups == 0) {
                    return 1;
                }
                break;
            case MSH4_NODES_START:
                node_section = parse_node_msh4(&token_list);
                if (node_section.num_blocks == 0) {
                    return 1;
                }
                break;
            case MSH4_ELEMENTS_START:
                element_section = parse_element_msh4(&token_list);
                if (element_section.num_blocks == 0) {
                    return 1;
                }
                break;
            default:
                // Error condition
                printf("Error when parsing, the below token was gotten:\n");
                print_token_list(&token_list);
                return 1;
                break;

        }

        // Consume newline
        expect_msh4(&token_list, MSH4_NEWLINE, NULL);
        token_type = peek_msh4(&token_list);

    }

    // With the intermediate forms assembled, process them into the final mesh and mesh region objects
    // The Physical Groups will be resolved into the general mesh regions
    r->num_regions = phy_grp_section.num_groups;

    // Allocate the list of regions
    struct Sec_Region_Def* tmp = malloc(phy_grp_section.num_groups*sizeof(struct Sec_Region_Def));
    if (!tmp) return 1;
    r->region_list = tmp;

    // Go ahead and allocate the arrays for the node and element regions
    // The length is equal to the number of nodes and elements
    struct Sec_Region_Def** tmp1 = malloc(node_section.num_nodes*sizeof(struct Sec_Region_Def*));
    struct Sec_Region_Def** tmp2 = malloc(element_section.num_elements*sizeof(struct Sec_Region_Def*));

    if (!tmp1 || !tmp2) return 1;

    r->node_to_region = tmp1;
    r->ele_to_region = tmp2;

    // Iterate through
    int element_index_count = 0;
    for (int i = 0; i < phy_grp_section.num_groups; i++) {
        struct Group_Info grp_curr = phy_grp_section.group_list[i];

        struct Sec_Region_Def msh_region;
        msh_region.region_id = grp_curr.physical_id;

        // Here, remove the surrounding quotation marks from the group_name before storing it as a definition.
        strncpy(msh_region.region_name, grp_curr.group_name + 1, strlen(grp_curr.group_name) - 2);
        msh_region.region_name[strlen(grp_curr.group_name) - 2] = '\0'; // Append the null byte

        r->region_list[i] = msh_region;

        // Now, match up the current group with the entity id in the list
        for (int j = 0; j < grp_curr.num_of_applications; j++) {
            int entity_id = grp_curr.entity_id_list[j];

            // First, iterate through the node groups and assign the correct physical groups to them.
            // They are identified by dimension and entity ID.
            for (int k = 0; k < node_section.num_blocks; k++) {
                struct Node_Block_Parser nde_blk = node_section.node_block_list[k];
                // If the match for the dimension of the group and the entity id is found
                if ((nde_blk.dim == grp_curr.dim) && (nde_blk.entity_tag == entity_id)) {
                    // Get every node in this block and assign the pointer to the index matching the node ids
                    // Ahhhhhhhhhhh, deep nesting. My absolute favorite. Very Readable.
                    for (int l = 0; l < nde_blk.num_nodes; l++) {
                        int node_id = nde_blk.node_list[l].node_id;
                        r->node_to_region[node_id - 1] = &r->region_list[i];
                    }
                }
            }

            for (int k = 0; k < element_section.num_blocks; k++) {
                struct Element_Block_Parser ele_blk = element_section.element_block_list[k];
                // Ignore the 1D elements once again; Secondary doesn't consider them
                if (ele_blk.dim == 0) continue;

                // If the match for the dimension of the group and the entity id is found
                if ((ele_blk.dim == grp_curr.dim) && (ele_blk.entity_tag == entity_id)) {
                    // Get every element in this block and assign the pointer to the index matching the node ids
                    // Deep nesting once again. Need to redesign these data structures someday.
                    for (int l = 0; l < ele_blk.num_elements; l++) {
                        int element_id = ele_blk.element_list[l].element_id;
                        r->ele_to_region[element_index_count++] = &r->region_list[i];
                    }
                }
            }

        } // By here, the current physical group being considered has been translated to the Mesh region, and the nodes and elements associated with it are properly assigned into the node and element region arrays.

    } // Physical group assignment completely done. The Mesh region object has been assembled fully.
    
    // Now, with the compicated portion over, the Mesh object itself just needs to be assembled. 
    // This process is a bit more trivial. 
    // The node connectivity will be somewhat convoluted, but hopefully it doesn't involve very deep nesting.
    
    // Before actually loading the arrays, I need to get the count. 
    // So a double pass will be done.
    // This is the first pass; it is simply for counting
    int connectivity_size = 0;
    int boundary_element_count = 0;
    int surface_element_count = 0;
    int volume_element_count = 0;

    // This counts how many zero dimensional elements (node elements) were in the count
    // This is subtracted from the overall element count
    int node_element_count = 0;

    for (int i = 0; i < element_section.num_blocks; i++) {
        struct Element_Block_Parser ele_blk = element_section.element_block_list[i];
        switch (ele_blk.dim) {
            case SEC_DIM_ZERO: // Secondary doesn't consider node elements as elements, so this block is simply ignored
                node_element_count += ele_blk.num_elements;
                continue;
                break;
            case SEC_DIM_ONE:
                boundary_element_count += ele_blk.num_elements;
                break;
            case SEC_DIM_TWO:
                surface_element_count += ele_blk.num_elements;
                break;
            case SEC_DIM_THREE:
                volume_element_count += ele_blk.num_elements;
                break;
            default:
                printf("Error: an unkkown element dimension was passed. Please check.");
                return 1;
                break;
        }
        for (int j = 0; j < ele_blk.num_elements; j++) {
            struct Element_Entity_Parser ele_ent = ele_blk.element_list[j];
            connectivity_size += ele_ent.num_nodes;
        }
    }

    // Now, the second pass. 
    // This pass completely resolves the Mesh object after these loops.
    m->num_nodes = node_section.num_nodes;
    m->num_bound_ele = boundary_element_count;
    m->num_surface_ele = surface_element_count;
    m->num_volume_ele = volume_element_count;

    if (!(surface_element_count == 0) && (volume_element_count == 0)) m->dimension = SEC_DIM_TWO;
    else if ((surface_element_count == 0) && (volume_element_count == 0)) m->dimension = SEC_DIM_ONE;
    else m->dimension = SEC_DIM_THREE;

    int total_ele_num = boundary_element_count + surface_element_count + volume_element_count;

    struct Sec_Node* temp10 = malloc(m->num_nodes*sizeof(struct Sec_Node));
    struct Sec_Element* temp11 = malloc(total_ele_num*sizeof(struct Sec_Element));
    uint32_t* temp12 = malloc(m->num_bound_ele*sizeof(uint32_t));
    uint32_t* temp13 = malloc(m->num_surface_ele*sizeof(uint32_t));
    uint32_t* temp14 = malloc(m->num_volume_ele*sizeof(uint32_t));

    if (!temp10 || !temp11 || !temp12 || !temp13 || !temp14) return 1;

    m->node_list = temp10;
    m->element_list = temp11;
    m->boundary_indices = temp12;
    m->surface_indices = temp14;
    m->volume_indices = temp14;

    uint16_t* temp20 = malloc(connectivity_size*sizeof(uint16_t));
    uint32_t* temp21 = malloc((element_section.num_elements + 1)*sizeof(uint32_t));

    if (!temp20 || !temp21) return 1;

    struct Sec_Mesh_Topology mesh_topo;
    mesh_topo.num_elements = element_section.num_elements - node_element_count;
    mesh_topo.num_conn_mem = connectivity_size;
    mesh_topo.connectivity = temp20;
    mesh_topo.offsets = temp21;

    mesh_topo.offsets[0] = 0;

    // Iterate through the nodes first
    for (int i = 0; i < node_section.num_blocks; i++) {
        struct Node_Block_Parser nde_blk = node_section.node_block_list[i];
        for (int j = 0; j < nde_blk.num_nodes; j++) {
            struct Node_Entity_Parser nde_entity = nde_blk.node_list[j];
            struct Sec_Node sec_node = {
                nde_entity.node_id,
                nde_entity.x,
                nde_entity.y,
                nde_entity.z
            };

            m->node_list[nde_entity.node_id - 1] = sec_node;

        }
    }

    // Iterate back through elements
    // Sentinel counts
    int bound_count = 0;
    int surface_count = 0;
    int volume_count = 0;
    int connectivity_count = 0;
    int offset_count = 1;

    // Current element count; keeps track of the current element index
    int element_count = 0;

    // Loop to populate the element, connectivity, and offset lists begins here.
    // The elements are classifies by dimension to determine which array they are added to, then further classified by element type to get the proper number of nodes out and run the appropriate element creation routine.
    for (int i = 0; i < element_section.num_blocks; i++) {
        struct Element_Block_Parser ele_blk = element_section.element_block_list[i];
        for (int j = 0; j < ele_blk.num_elements; j++) {
            struct Element_Entity_Parser ele_ent = ele_blk.element_list[j];
            struct Sec_Element e;
            switch (ele_blk.dim) {
                // Absorb the 0-dimension case. This is the Gmsh 1-node point; Secondary ignores it. 
                case SEC_DIM_ZERO: 
                    continue;
                    break;
                case SEC_DIM_ONE:
                    // Match the proper element type
                    switch(ele_blk.element_type) {
                        case 1: // 2-node linear element
                            ;
                            struct Sec_Node n1 = m->node_list[ele_ent.node_list[0] - 1];
                            struct Sec_Node n2 = m->node_list[ele_ent.node_list[1] - 1];
                            struct Sec_Node node_listing[] = {n1, n2};
                            create_element(&e, SEC_ELE_LINEAR_LINE, node_listing, 2);
                            break;
                        default:
                            // Need a better error condition here
                            return 1;
                            break;
                    }
                    m->element_list[element_count] = e;
                    m->boundary_indices[bound_count] = element_count;
                    bound_count++, element_count++;
                    break;
                case SEC_DIM_TWO:
                    // Match the proper element type
                    switch(ele_blk.element_type) {
                        case 2: // 3-node triangle
                            ;
                            struct Sec_Node n1 = m->node_list[ele_ent.node_list[0] - 1];
                            struct Sec_Node n2 = m->node_list[ele_ent.node_list[1] - 1];
                            struct Sec_Node n3 = m->node_list[ele_ent.node_list[2] - 1];
                            struct Sec_Node node_listing[] = {n1, n2, n3};
                            create_element(&e, SEC_ELE_LINEAR_TRIA, node_listing, 3);
                            break;
                        default:
                            // Need a better error condition here
                            return 1;
                            break;
                    }
                    m->element_list[element_count] = e;
                    m->surface_indices[surface_count] = element_count;
                    surface_count++, element_count++;
                    break;
                case SEC_DIM_THREE:
                    switch(ele_blk.element_type) {
                        default:
                            // Need a better error condition here
                            return 1;
                            break;
                    }
                    volume_count++, element_count++;
                    break;
                default:
                    return 1;
                    break;
            }
            int element_node_counter = 0; // This is used in the below loop to get the 
            for (int k = connectivity_count; k < (connectivity_count + ele_ent.num_nodes); k++) {
                mesh_topo.connectivity[k] = ele_ent.node_list[element_node_counter++];
            }
            connectivity_count += ele_ent.num_nodes;

            // Add the offsets
            mesh_topo.offsets[offset_count] = mesh_topo.offsets[offset_count - 1] + ele_ent.num_nodes;
            offset_count++;
        }
    }

    // Finally, put the mesh topology in the mesh object
    m->mesh_conn = mesh_topo;

    // Mesh object assembled.
    // Parsing complete.

    return 0;

}
