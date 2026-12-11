# Build Instructions {#buildpage}

To build Verity from source, it assumed that GCC (GNU Compiler Collection), Make, Git, and the Python 3 CPython interpreter are installed (in addition, since Verily uses Python's virtual environment feature, it needs to also be installed).

For shiny new environments (like Docker images), this command can be ran:

```bash
sudo apt-get update
sudo apt install git make gcc doxygen python3 python3-venv
```

Prerequisites to build Verity are the GNU Scietific Library and the Function Object repository (it is a submodule in the Verity repo). 
The Check C Testing framework is needed to build tests; currently, both development and production targets automatically build tests.

Finally, when cloning the repository, ensure that the root directory that is being cloned into is named `Verity`; this is needed for the build scripts.

Namely, to clone the repo, it is:

```bash
git <HTTPS link to Verity> Verity/
```


## Linux Instructions

To install GSL and the Check testing framework:

```bash
sudo apt install libgsl-dev check
```

Next, the Function Object repository needs to be pulled in to the repo using `git submodule`:

```bash
git submodule update --init --recursive
```

Now, with all prerequisites built and installed, to build the production library, run: 

```bash
make prod
```

This command will move into the Function Object repo that was pulled in, build its library, then complete the building of Verity's library. 

For development purposes, simply run `make`. (This is automatically the `dev` target.)

The `libverity.a` and `libfuncobj.a` static libraries are located in `./build` and `./third_party/function_field`, respectively. 
