CC = gcc
AR = ar
AR_FLAGS = rcs

SRC_DIR = src
BUILD_DIR = build
INCLUDE_PATH = -I../include -I../third_party/function_field/include
LIB_PATH = -L../third_party/function_field

TEST_EXE_1 = test_element_kernel.out
TEST_EXE_2 = test_parser_gmsh.out
TEST_EXE_3 = test_poisson_routines.out
TEST_EXE_4 = test_quadrature_routines.out

TEST_SOURCE_1 = test_element_kernel.c
TEST_SOURCE_2 = test_lexer_parser.c
TEST_SOURCE_3 = test_poisson_routines.c
TEST_SOURCE_4 = test_quadrature_routines.c

SOURCE = ../src/base_routines.c \
		 ../src/parser_gmsh.c \
		 ../src/parser_verity.c
SOURCE_DEP = ../src/element_kernel_gen.c
BUILD_OBJ = $(SOURCE:../src/%.c=./$(BUILD_DIR)/%.o)

CC_FLAGS = -c -g -O0
CC_FLAGS = -fsanitize=address,undefined -c -g -O0 
LINK_FLAGS = -lcheck -lsubunit -lrt -lm -lpthread -lgsl -lm -lfuncobj -fsanitize=address,undefined 

.PHONY = tests all

all: tests

tests: $(SOURCE_DEP) $(TEST_EXE_1) $(TEST_EXE_2) $(TEST_EXE_3) $(TEST_EXE_4)

# Construct stuff for the first test
# These rules are a bit different since the test only needs the kernel functions
$(TEST_EXE_1): ./$(BUILD_DIR)/$(TEST_SOURCE_1:.c=.o) $(BUILD_OBJ)
	$(CC) $(INCLUDE_PATH) $(LIB_PATH) $^ -o $@ $(LINK_FLAGS)

./$(BUILD_DIR)/$(TEST_SOURCE_1:.c=.o): $(TEST_SOURCE_1) | $(BUILD_DIR)
	$(CC) $(INCLUDE_PATH) $(CC_FLAGS) $< -o $@

# Construct the stuff for the second test
$(TEST_EXE_2): ./$(BUILD_DIR)/$(TEST_SOURCE_2:.c=.o) $(BUILD_OBJ)
	$(CC) $(INCLUDE_PATH) $(LIB_PATH) $^ -o $@ $(LINK_FLAGS)

./$(BUILD_DIR)/$(TEST_SOURCE_2:.c=.o): $(TEST_SOURCE_2) | $(BUILD_DIR)
	$(CC) $(INCLUDE_PATH) $(CC_FLAGS) $< -o $@

# Construct the stuff for the third test
$(TEST_EXE_3): ./$(BUILD_DIR)/$(TEST_SOURCE_3:.c=.o) $(BUILD_OBJ)
	$(CC) $(INCLUDE_PATH) $(LIB_PATH) $^ -o $@ $(LINK_FLAGS) -lfuncobj

./$(BUILD_DIR)/$(TEST_SOURCE_3:.c=.o): $(TEST_SOURCE_3) | $(BUILD_DIR)
	$(CC) $(INCLUDE_PATH) $(CC_FLAGS) $< -o $@

# Construct the stuff for the fourth test
$(TEST_EXE_4): ./$(BUILD_DIR)/$(TEST_SOURCE_4:.c=.o) $(BUILD_OBJ)
	$(CC) $(INCLUDE_PATH) $(LIB_PATH) $^ -o $@ $(LINK_FLAGS) -lfuncobj

./$(BUILD_DIR)/$(TEST_SOURCE_4:.c=.o): $(TEST_SOURCE_4) | $(BUILD_DIR)
	$(CC) $(INCLUDE_PATH) $(CC_FLAGS) $< -o $@

# General build instructions
./$(BUILD_DIR)/%.o: ../$(SRC_DIR)/%.c | $(BUILD_DIR)
	$(CC) $(INCLUDE_PATH) $(CC_FLAGS) $^ -o $@

# Ensure that the build directory exists
$(BUILD_DIR):
	mkdir -p $@

# Check to see if the Python shape function code has changed
# If so, regenerate the element kernel C source.
$(SOURCE_DEP): ../Notebooks/element_kernel_gen.py ../Notebooks/element_listing.py
	../Notebooks/generate_element_kernel_equations.sh

clean:
	rm -rf build $(TEST_EXE_1) $(TEST_EXE_2) $(TEST_EXE_3) $(TEST_EXE_4)
