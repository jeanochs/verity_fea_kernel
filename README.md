# The Verity FEA Kernel

## Overview

Verity is an FEA kernel written in the C99 standard that aims to solve a wide variety of PDEs, ranging from structural mechanics to quantum mechanics, using the finite element method.
Given the first-principles nature of the project, Verity is capable of solving any sort of physical problem (if its governing equation(s) are implemented at that point) just as well as other FEA platforms, while still maintaining readability for students and practitioners alike.
To facilitate this, each individual PDE is contained in one source file, where its internal structure of integrands, element assembly functions, and the main solver loop attempt to closely imitate how the discretized PDE is mathematically represented.

Depending on a minimal number of dependencies (currently 2), Verity is capable of speedy evaluation of governing PDEs while still keeping its API and setup as simple as possible.
The typical workflow involves parsing in a supported mesh format (see below) into Verity's internal mesh representation (a `Sec_Mesh` and `Sec_Mesh_Region` pair). 
The boundary conditions are then set using either constants or analytic functions using the Function Object API. 
These are then passed into the selected routine, along with routine-specific options, and the mesh is solved.
The solution data can then either be inspected in the code directly, or output into the Verity output format, which can then be converted using the `verity_reader` from the Verily Testing Framework (see below), which outputs files that can be read by ParaView and related software. 
In only so many lines of C code, a user can easily run a simulation without extensive knowledge of the PDEs themselves, or a deep understanding of either the Verity or Function Object APIs.

In addition to the codebase, Verity's documentation also serves as a critical part of the kernel's proper usage. 
For those who wish to delve into the theory and implementation of the solver, both the code documentation (which can be generated using Doxygen, see below) and the Verity Discretization Manual (coming soon) provides the implementation details and the actual mathematics behind each routine implemented.
The Manual aims to serve not only as a layer of documentation for Verity, but also as a guide for others who wish to implement a PDE themselves and check their discretized forms. 

Below is additional information regarding build and linking instructions, as well as information on the Verity Testing Framework, written in Python and included in this repository (under the `Notebooks` directory)

## Build Information

(Currently, there is only build information for Linux. Instructions may be similar for MacOS. There is no support currently for Windows.)

Currently, Verity depends on the **GNU Scientific Library (GSL)** and the **Function Object repository**, as well as the **Check C Testing framework** for unit tests.

Finally, before cloning the repository, ensure that the root directory you are cloning into has the name `Verity`. This named is needed for the buidl scripts.

Namely, to clone the repo, it is:

```bash
git <HTTPS link to Verity> Verity/
```


### Prerequisites

First, ensure that `make` and a version of Python 3 is installed on your machine.

Next, ensure that the development version of GSL and the Check C testing framework is installed on your machine:

```bash
sudo apt install libgsl-dev check
```

For the Function Object repository, if starting from a fresh clone of Verity, ensure to run the submodule update first to actually pull in the repo:

```bash
git submodule update --init --recursive
```

### Building Verity

To build the production library, simply run:

```bash
make prod
```

This will automatically build the production version of the Function Object if the repo is freshly cloned, and the Function Object is freshly initialized.
The outputted library `libverity.a` will be placed in the `build` directory and will be available to link.

Note that all build targets will automatically build tests as part of the build process; this will be changed to where only development targets build the tests.


## Documentation Generation

To generate the docs, simply run `doxygen` from the root directory.
The HTML files will be found in `docs/html` and can be served by an HTML server as normal.


## Supported Mesh Formats

The supported mesh formats are listed below.

 - MSH4 (Gmsh Mesh format, version 4)

## The Verily Testing Framework

Given the nature of solving finite element problems mathematically, for all but the most trivial of one-dimensional static problems, attempting to perform the matrix calculations and assembly by hand is error-prone and slow.
Thus, *some* sort of computer assistance is needed to speed up the process and, at the very least, manage bookkeeping throughout the solving process.
The downside to this is, with any computer program, the program must be properly investigated and inspected not only for bugs, but to ensure proper operation. 
This can be mitigated by using a language where code introspection is cheap and designing the code to where it matches the by-hand process as much as possible so when one run matches a hand-verified result, we can be guaranteed that that one component works every time, or at least will match what the process by hand (potential mistakes and all).

From this, Python with NumPy is the best thing to use here, with Jupyter Lab used for immediate visualization and testing.
This handles the first issues (can just use `print` statements and `breakpoint` to drop into `pdb` while developing).
For the second point, the code is ensured to match the math as closely as possible. 
So, like Verity, Verily divides things by integrands and integral operations, composing them from one level to the next until a single function call to assemble the local matrices and vectors is made from the actual solver loop.

With this covered, the Verily testing framework is the first place where new solver routines are introduced, and once verified to be correct, is also where the test files to verify the *logical* correctness of the Verity implemented solver routine.

In addition to the "on-boarding" files, there is one post-processing script named `verity_reader.py`. Written by Claude Opus, the script's job is to read in Verity output files (`.vty` files) and either plot them outright using Matplotlib, or output `.vtu` or Exodus II `.e` files so the files can be read by Paraview and/or ViSit. 

> Note that this *somewhat* violates the purpose of Verily, since no user-sided utilities are to be present in the suite.
> However, for the sake of completing the pipeline, it is included for now until native routines are available in Verity.

The Verily suite is found in the `Notebooks` directory.

