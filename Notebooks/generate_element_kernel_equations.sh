#!/bin/bash

# This file runs the `element_kernel_gen.py` script that generates the `element_kernel_gen.c` file and moves the file to the `src` directory.
# The Python file runs within the virtual environment
source ./venv_main/bin/activate
python3 element_kernel_gen.py

# Move the output
mv element_kernel_gen.c ../src/
