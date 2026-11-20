#!/bin/bash

# This file runs the `element_kernel_gen.py` script that generates the `element_kernel_gen.c` file and moves the file to the `src` directory.
# First, check where this is running.
# The Makefile file calls from the root directory, but I may call the script here.
# So, the script needs to decide whether to `cd` or not
# NOTE: This is rather brittle, as I discovered setting this up freshly.
dir_name="${PWD##*/}"
if [[ $dir_name == "Verity" ]]; then
    echo "Switching directory to the Notebooks from root."
    cd Notebooks
elif [[ $dir_name == "test" ]]; then
    echo "Switching directory to the Notebooks from the test folder ."
    cd ../Notebooks
fi

# First, check and see if the virtual environment exists. 
# If not, run the setup script, then continue
if [[ ! -d "$(pwd)/venv_main" ]]; then
    echo "Fresh directory, setting up the virtual environment."
    ./setup.sh
fi

# The Python file runs within the virtual environment
source ./venv_main/bin/activate
python3 element_kernel_gen.py

# Move the output
mv element_kernel_gen.c ../src/
