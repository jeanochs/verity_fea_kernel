# The Verity FEA Kernel

## Overview

Verity is an FEA kernel written in the C99 standard that aims to solve a wide variety of PDEs from multiple domains of physics and mechanics using the finite element method.

> Currently, the kernel is in active growth.
> See the [Development Status](#development-status) section for which routines are currently implemented and which are planned next.

Given the first-principles nature of the project, Verity is capable of solving any sort of physical problem (if its governing equation(s) are implemented at that point) while maintaining readability for students and practitioners alike.
To facilitate this, each individual PDE is contained in one source file, where its internal structure of integrands, element assembly functions, and the main solver loop attempts to closely imitate how the discretized PDE is mathematically represented.

With a minimal number of dependencies, Verity is capable of accurately solving governing PDEs while still keeping its API and setup as simple as possible.
The typical workflow involves reading a supported mesh format ([see below](#supported-mesh-formats)) into Verity's internal mesh representation (a `Sec_Mesh` and `Sec_Mesh_Region` pair).
The boundary conditions are then set with either constants or analytic functions through the [Function Object](https://github.com/jeanochs/function_object.git) API.
These are then passed into the selected routine, along with routine-specific options, and the mesh is solved.
The solution data can then either be inspected directly in code or written in the Verity output format.
That file can be converted with `verity_reader` from the Verily Testing Framework ([see below](#the-verily-testing-framework)) into files that ParaView and related software can read.
In relatively few lines of C code, a user can easily run a simulation without extensive knowledge of the PDEs themselves or a deep understanding of either the Verity or [Function Object](https://github.com/jeanochs/function_object.git) APIs.

In addition to the codebase, Verity's documentation is a critical part of using the kernel properly.
For those who wish to delve into the theory and implementation of the solver, both the code documentation (which can be generated using Doxygen, [see below](#documentation-generation)) and the Verity Discretization Manual (coming soon) provide the implementation details and the actual mathematics behind each implemented routine.
The Manual aims to serve not only as a layer of documentation for Verity, but also as a guide for others who wish to implement a PDE themselves and check their discretized forms.

Below are instructions for building and linking Verity, as well as information on the Verily Testing Framework, which is written in Python and included in this repository (under the `Notebooks` directory).

> Note: The codebase is officially named Verity; however, for now, the code still uses the old development name "Secondary," the `Sec_` prefix, and the header name `secondary.h`.
> These will be changed to `verity.h` and the `Vty_` prefix in a future version, and every other reference to "Secondary" will be updated as well.

## (Very) Quick Start

To give a very quick introduction to running a simulation with Verity, an abridged version of the tutorial from the docs is given here.

> Build and install everything first (see the [Build Instructions](#build-instructions) section); this process not only builds the Verity library, but also installs what is needed for the Python post-processing script.

In general, the steps of a full FE simulation pipeline are:

1. Geometry Preparation and Cleanup (CAD)
2. Meshing
3. Pre-processing (boundary condition application, material assignment)
4. Solving
5. Post-processing/presenting results

Verity handles steps 3 and 4 and writes the results for step 5 (a Python script is needed for conversion to the VTU format).
At the current stage of development, step 2 has to come from Gmsh (or any program that outputs the MSH4 format).
(Step 1 can come from anywhere, since the geometry has to pass through the mesher anyway.
In this example, however, Gmsh handles the geometry and the meshing.)

Below is the code from the pipe-conduction example (with extra comments):

```c
// pipe_solver.c 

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
    // Parse in the mesh
    status = parse_msh4(msh_f, "Example", &m, &r);

    // Make Function Objects that represent the boundary conditions
    // They are both Dirichlet BCs
    FObj outer_f, inner_f;
    parse_equ_string(&outer_f, "500", 0, NULL);
    parse_equ_string(&inner_f, "400", 0, NULL);

    // Create boundary conditions
    struct Sec_BC_Def outer = create_bc_dirichlet("outer_wall", &outer_f);
    struct Sec_BC_Def inner = create_bc_dirichlet("inner_wall", &inner_f);

    struct Sec_BC_Def bc_list[2] = {outer, inner};

    // Driving function; the right-hand side of the Poisson Equation
    FObj d_func;
    parse_equ_string(&d_func, "0", 0, NULL);

    struct Sec_Poisson_Setup s = {d_func, sizeof(bc_list)/sizeof(bc_list[0]), bc_list};

    // Setup solution data
    struct Sec_Solution_Fields sol_data;
    memset(&sol_data, 0, sizeof(sol_data));

    // Solve!
    status = solve_poisson_2d(&m, &r, SEC_INT_ORDER_5, &s, &sol_data);

    // Write data out to the Verity output file
    FILE* solution_file = fopen("pipe_results.vty", "w");
    status = write_verity_file(solution_file, NULL, &m, &r, &sol_data);

    return 0;

}
```

The results can be viewed in ParaView by converting them with the `verity_reader.py` Python script.
Run this script from the `examples/pipe_heat_conduction` directory.
The resulting VTU file can be opened in ParaView.

First activate the virtual environment, then run the script:

```bash
source ../../Notebooks/venv_main/bin/activate
python3 ../../Notebooks/verity_reader.py --vtu pipe_results pipe_results.vty
```

![Pipe results](docs/pages/figures/pipe_post_graph_fig_5.png)

## Development Status

This is a list of the routines and features that have been implemented and those planned for the future.

- [x] MSH4 Mesh Format
- [ ] MSH2 Mesh Format

- [x] Poisson Equation, 2D
- [ ] Poisson Equation, 3D
- [ ] Heat Equation, 2D
- [ ] Heat Equation, 3D

> Note that first-order meshes have been extensively tested and used. Second- and third-order support has been implemented but is currently untested on full meshes (the second- and third-order elements themselves have been tested).

## Build Instructions

(Currently, only Linux build instructions are provided. The steps may be similar on macOS. Windows is not currently supported.)

Currently, Verity depends on the **GNU Scientific Library (GSL)** and the **[Function Object](https://github.com/jeanochs/function_object.git) repository**, as well as the **Check C testing framework** for unit tests.

### Prerequisites

These instructions assume a Debian-based system such as Ubuntu.
If the machine is missing any of the required tools (say, in a fresh container), install them all with these commands:

```bash
sudo apt-get update
sudo apt install git make gcc doxygen python3 python3-venv libgsl-dev check
```

### Cloning the Repository

Before cloning, note that the directory you clone into must be named `Verity`, because the build scripts depend on that name.
To clone the repository:

```bash
git clone https://github.com/jeanochs/verity_fea_kernel.git Verity/
```

Then pull in the Function Object repository (a Git submodule) with:

```bash
git submodule update --init --recursive
```

### Building Verity

To build the production library, simply run:

```bash
make prod
```

This will automatically build the production version of the [Function Object](https://github.com/jeanochs/function_object.git) by calling that repository's own Makefile and running `make prod` there.
The resulting library `libverity.a` will be placed in the `build` directory, ready to link against.

Note that all build targets currently build the tests as part of the build process; this will be changed so that only development targets build them.


## Documentation Generation

To generate the docs, simply run `doxygen` from the root directory.
The HTML files will be found in `docs/html` and can be served by a web server as normal.


## Supported Mesh Formats

The supported mesh formats are listed below.

- MSH4 (Gmsh mesh format, version 4)

## The Verily Testing Framework

Given the nature of solving finite element problems mathematically, for all but the most trivial of one-dimensional static problems, attempting to perform the matrix calculations and assembly by hand is error-prone and slow.
Thus, *some* sort of computer assistance is needed to speed up the process and, at the very least, manage bookkeeping throughout the solving process.
The downside to this is that, with any computer program, the program must be inspected not only for bugs but also for proper operation.
This can be mitigated by using a language where code introspection is cheap and by designing the code to match the by-hand process as closely as possible.
Then, when a run matches a hand-verified result, we can be confident that the component works every time, or at least that it matches the by-hand process (potential mistakes and all).

For this purpose, Python with NumPy is the best fit, with JupyterLab used for immediate visualization and testing.
This handles the first issue (one can just use `print` statements and `breakpoint()` to drop into `pdb` while developing).
For the second issue, the code is written to match the math as closely as possible.
Like Verity, Verily divides the work into integrands and integral operations, composing them level by level until a single function call assembles the local matrices and vectors from within the solver loop.

With this covered, the Verily Testing Framework is the first place where new solver routines are introduced and, once verified, is also where the test files that check the *logical* correctness of the Verity routine are generated.

In addition to the "onboarding" files, there is one post-processing script named `verity_reader.py`.
The script, written by Claude Opus, reads Verity output files (`.vty` files) and either plots them directly using Matplotlib or writes `.vtu` or Exodus II `.e` files that ParaView and/or VisIt can read.

> Note that this *somewhat* violates the purpose of Verily, since no user-facing utilities are to be present in the suite.
> However, for the sake of completing the pipeline, it is included until native routines are available in Verity.

The Verily suite is found in the `Notebooks` directory.

## License

This project is licensed under the **[GNU Affero General Public License v3.0](LICENSE)** — see the [LICENSE](LICENSE) file for full details.

The bundled [Function Object](https://github.com/jeanochs/function_object.git) library is licensed under the **MIT License**; please see the [Function Object](https://github.com/jeanochs/function_object.git) repository for full details.
