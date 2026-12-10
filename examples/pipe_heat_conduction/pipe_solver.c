#include <stdio.h>
#include <string.h>

#include "secondary.h"
#include "fobj.h"


int main() {
    // Open mesh file
    FILE* msh_f = fopen("pipe.msh", "r");
    if (!msh_f) {
        printf("File not found.\n");
        return 1;
    }


    struct Sec_Mesh m;
    struct Sec_Mesh_Region r;

    int status;
    status = parse_msh4(msh_f, "Example", &m, &r);

    // Make Function Objects
    FObj outer_f, inner_f;
    parse_equ_string(&outer_f, "500", 0, NULL);
    parse_equ_string(&inner_f, "400", 0, NULL);

    // Create boundary conditions
    struct Sec_BC_Def outer = create_bc_dirichlet("outer_wall", &outer_f);
    struct Sec_BC_Def inner = create_bc_dirichlet("inner_wall", &inner_f);

    struct Sec_BC_Def bc_list[2] = {outer, inner};

    FObj d_func;
    parse_equ_string(&d_func, "0", 0, NULL);

    struct Sec_Poisson_Setup s = {d_func, sizeof(bc_list)/sizeof(bc_list[0]), bc_list};

    // Setup solution data
    struct Sec_Solution_Fields sol_data;
    memset(&sol_data, 0, sizeof(sol_data));

    // Solver
    status = solve_poisson_2d(&m, &r, SEC_INT_ORDER_5, &s, &sol_data);

    // Write data
    FILE* solution_file = fopen("pipe_results.vty", "w");
    status = write_verity_file(solution_file, NULL, &m, &r, &sol_data);

    return 0;

}
