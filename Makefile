CC = gcc
AR = ar
AR_FLAGS = rcs

SRC_DIR = src
BUILD_DIR = build
TEST_DIR = test
FUNC_OBJ_DIR = third_party/function_field

INCLUDE_PATH = -I./include -I./$(FUNC_OBJ_DIR)/include

LIB_PATH = -L./$(BUILD_DIR) 

FUNC_OBJ_LIB_PATH = -L./$(FUNC_OBJ_DIR)
FUNC_OBJ_LIB_FLAG = -lfuncobj

LIB_OUTPUT = $(BUILD_DIR)/libverity.a
FUNC_OBJ_LIB = ./$(FUNC_OBJ_DIR)/libfuncobj.a

SOURCE = src/base_routines.c \
		 src/parser_verity.c \
		 src/parser_gmsh.c \
		 src/poisson_solver.c
SOURCE_DEP = src/element_kernel_gen.c \
			 src/quadrature_subroutines.c
BUILD_OBJ = $(SOURCE:src/%.c=./$(BUILD_DIR)/%.o)

LINK_FLAG = -lgsl -lm -fsanitize=address,undefined 

CC_FLAGS_DEV = -Wall -Wextra -fsanitize=address,undefined -c -g -O0 
CC_FLAGS_PROD = -c -O1

.PHONY = all lib clean tests

dev: CC_FLAGS = $(CC_FLAGS_DEV)
dev: all

prod: CC_FLAGS = $(CC_FLAGS_PROD)
prod: all

# Head rule to build the library and the tests after the library build
all: lib

# Library build rules
lib: $(FUNC_OBJ_LIB) $(SOURCE_DEP) tests $(LIB_OUTPUT)

# Call the test directory Makefile
tests:
	$(MAKE) -C test

# Makes the Function Object static archive
# This assumes that the submodule is already loaded and ready to go; the Makefile won't handle this job
$(FUNC_OBJ_LIB):
	$(MAKE) -C ./$(FUNC_OBJ_DIR) prod

$(LIB_OUTPUT): $(BUILD_OBJ)
	$(AR) $(AR_FLAGS) $@ $^

./$(BUILD_DIR)/%.o: ./$(SRC_DIR)/%.c $(SOURCE_DEP)| $(BUILD_DIR)
	$(CC) $(INCLUDE_PATH) $(FUNC_OBJ_LIB_PATH) $(CC_FLAGS) $< -o $@ $(FUNC_OBJ_LIB_FLAG)

# Ensure that the build directory exists
$(BUILD_DIR):
	mkdir -p $@

# Check to see if the Python shape function code has changed
# If so, regenerate the element kernel C source.
src/element_kernel_gen.c: ./Notebooks/element_kernel_gen.py ./Notebooks/element_listing.py
	./Notebooks/generate_element_kernel_equations.sh

clean_all: clean clean_tests

clean:
	rm -rf ./$(BUILD_DIR)/

clean_tests:
	$(MAKE) -C test clean





