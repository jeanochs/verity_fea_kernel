# Build Instructions {#buildpage}

To build Verity from source, the prerequisites are the Python 3 C interpreter (CPython), the GNU Scientific Library (GSL), and the Function Object repository (a submodule in this repository). Furthermore, to build tests, the Check C Testing framework is needed.

## Linux Instructions

First, install GSL:

```bash
sudo apt install libgsl-dev
```

Next, the Function Object repository needs to be pulled in to the repo using `git submodule`:

```bash
git submodule init --recursive --update
```

For the ability to build tests, install Check:

```bash
sudo apt install check
```

Now, with all prerequisites built, to build the library (without tests), run

```bash
make prod
```

This command will move into the Function Object repo that was pulled in, build its library, then complete the building of Verity's library. 

For development purposes, simply run `make`. (This automatically builds the tests, so ensure to have Check installed.)

The `libverity.a` and `libfuncobj.a` static libraries are located in `./build` and `./third_party/function_field`, respectively. 
