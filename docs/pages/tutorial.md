# Quick Start: How to use the Verity FEA Framework {#tutorial}

After installation and ensuring that your program can properly link to the Verity static library (see the build instructions if it is not there), the next step is to write a finite element program.

Unlike the other FEA platforms such as deal.ii or FEniCS, Verity programs look more like an *FE problem description* instead of a directly mathematical assembly like the former two.
In addition, Verity's API is designed to be as simple, straightforward, and intuitive to use for beginning and skilled practitioners.
Finally, Verity attempts to link both the physics and the pure mathematics together and treat them as one and the same without compromising either. 
This ensures that the user is aware of the transparency of the FE discretization while also keeping their focus on the actual simulation.

Let's take the Poisson equation and perform a steady-state heat conduction analysis on a pipe with no internal heat generation. 

We will assume that it is an "infinite" pipe and, in the longitudinal, temperature fluctuations are applied consistently and equally. 
This means that the temperature variance is significant only in the radial and circumferential directions.
Furthermore, to simplify the analytical analysis, the boundary conditions are applied consistently across the circumferential (around the inside and outside of the pipe), so only the radial direction (across the pipe thickness) will experience a temperature change.

![Figure 1: The geometric sketch of the pipe with geometric and boundary condition labels](figures/pipe_diagram_fig_1.png)

With this discuss, below are the geometric properties, as well as the boundary conditions used.

**Geometric Parameters**

Inner Diameter, @f$r_i = 0.5 m@f$

Outer Diameter, @f$r_o = 0.75 m@f$

**Boundary Conditions**

Temperature at inner wall, @f$400 K@f$

Temperature at outer wall, @f$500 K@f$

The solution to the one-dimensional Poisson's Equation (actually this would technically be Laplace's Equation given no heat generation) is given as:

@f[T(r) = c_1 + c_2\cdot \ln{r}@f]

From the above boundary conditions, @f$c_1 = 570.951@f$ and @f$c_2 = 246.63@f$.

With the math and setup discussed, the FE simulation can now be set up with Verity.

The first thing to do for any FE sim is to actually set up the geometry and mesh. 
Since a pipe and its radial direction is the only direction that features a temperature change, the mesh density needs to be controlled along the radial direction.

Looking at the geometry file `pipe.geo`, the pipe is divided into four quarters.

![Figure 2: The geometry of the pipe in Gmsh](figures/pipe_geometry_fig_2.png)

Transfinite curves are applied to each of the radial lines to directly control the number of nodes in the thickness of the pipe.
With this, the mesh is exported as a MSH4 format (the parser requires version 4; it will complain otherwise) and is prepared to be used in a simulation.

![Figure 3: The mesh of the geometry in Gmsh. Notice the concentration of the nodes throughout the thickness of the pipe; this is controlled by transfinite curve settings](figures/pipe_mesh_fig_3.png)

The Verity API is designed to be as simple and self-explanatory (to anyone that is familiar with the general simulation pipeline, anyway) as possible.
Besides the general verbose-ness of C, for simple or basic simulation pipelines the API is designed to be able to describe it in as little number of lines as possible.
So with that, the code can now be written.

The first step is to parse in the MSH4 file.
In this example, the mesh file is named `pipe.msh`.
It can be parsed into Verity's mesh and mesh regions objects using `parse_msh4`:

```c
FILE* mesh_file = fopen("pipe.msh", "r");

struct Sec_Mesh m;
struct Sec_Mesh_Region r;
parse_msh4(mesh_file, "pipe", &m, &r);
```

Once this is done successfully (return status can be checked), the mesh and mesh region objects can now be used for FE calculations.

> Note that the regions are separated from the mesh since a mesh could very well have multiple region sets that apply to it, i.e. a pipe having different temperature application locations.

The next step is now establishing boundary conditions.
Verity uses the Function Object repository to represent values for any numerical input conditions.
This is to ensure that there is a consistent way to receive user input for as many manners of data as possible, from tables to actual functions.
Since the inner and outer walls are prescribed temperatures, they are essential, or Dirichlet, conditions.
So, the `create_bc_dirichlet` function is used.
First, the Function Objects are created:

```c
FObj inner, outer;
parse_equ_string(&inner, "400", 0, NULL);
parse_equ_string(&outer, "500", 0, NULL);
```

Then, they are passed to the creation functions.

> It is **very important** to note that the boundary condition creation functions *copy* the passed Function Objects. 
> This means that the original objects should be freed separate from the freeing of the boundary condition definition.
> This is to ensure that the BC object owns and maintains a distinct object.

```c
struct Sec_BC_Def inner_bc = create_bc_dirichlet("inner_wall", &inner);
struct Sec_BC_Def outer_bc = create_bc_dirichlet("outer_wall", &outer);

// List of boundary conditions here
struct Sec_BC_Def bc_list[2] = {inner_bc, outer_bc};
```

For every PDE/solver routine, a set of parameters specific to that routine - from driving functions to material properties - is needed.
For the Poisson Equation, only the driving function (the function on the right hand side of the equation) is needed.
Once again, using the Function Object, we set up the parameters for the solver.
Given that the problem requires no heat generation, the right side is actually equal to 0 (simplifying the problem to Laplace's equation).
So, in code:

```c
FObj driving_func;
parse_equ_string(&driving_func, "0", 0, NULL);

// Set up parameters
struct Sec_Poisson_Setup params = {
driving_func,
2,
bc_list
};
```

Now, with everything set up, it is time to invoke the solver and produce results.
The results are placed in the `Sec_Solution_Fields` container, where each individual solution data field is stored.
Unlike the other objects used so far, this object must be set with zeroes since the codes read the internal node counts and assumed they are zero (since a fresh groups starts with no fields).
So, with everything:

```c
struct Sec_Solution_Fields sol_data;
memset(&sol_data, 0, sizeof(sol_data));

// Solve
solve_poisson_2d(&m, &r, SEC_INT_ORDER_5, &params, &sol_data);
```

This runs the solver using the discretized FE form of the Poisson equation.
After solving, the data needs to be post‐processed and reviewed for results.
Since interfacing with graph applications directly in C can be rather tedious (and to avoid the poor user from fiddling with the field data directly in C all of the time), the data can be exported into the Verity output format.
From here, the Verily Python file `verity_reader.py` can be used to graph the data, or export it to the VTU format for further viewing in Paraview.

To export the data, the `write_verity_file` function is used. 

```c
FILE* output_file = fopen("pipe_output.vty", "w");
write_verity_file(output_file, "Pipe Tutorial", &m, &r, &sol_data);
```

Now the results are located in the `pipe_output.vty` file. 
We can now finally view them and see the results visually in Paraview. 

From the `examples/pipe_heat_conduction` directory, we will run `python3 ../../Notebooks/verity_reader.py --vtu pipe_results pipe_results.vty`.
This will output the file `pipe_results_0000.vtu` (the `_0000` part reflects the time step, there is only one in this case).
Opening it in Paraview, we see the below results.
Using the "Plot over Line" feature plots the values on a line graph.
Paraview's Calculator object can be used to write out and plot the analytic solution that was found earlier.

![Figure 4: Post-processed view of the solved mesh](figures/pipe_post_mesh_fig_4.png)

![Figure 5: Graph of the FE solution (red line) against the analytical solution (black line). Note that the values are taken from the line in Figure 4. The FE and analytical solutions are directly on top of each other.](figures/pipe_post_graph_fig_5.png)

Below is the full simulation script `pipe_solver.c` (only difference are the variable names, process is the same):

@include pipe_heat_conduction/pipe_solver.c

> As a final note, note that in the toy script, status codes, though assigned, are not checked, and no objects are freed/closed. 
> This is simply because this is the most simple **correct** code in C, but ensure that for actual code, best coding practices are followed. 







