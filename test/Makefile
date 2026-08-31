CC = gcc
AR = ar
AR_FLAGS = rcs

SRC_DIR = src
BUILD_DIR = build
INCLUDE_PATH = -I../include

TEST_EXE_1 = test_element_kernel.out
TEST_EXE_2 = test_parser_gmsh.out

# TEST_SOURCE_1 = 
TEST_SOURCE_2 = test_lexer_parser.c

SOURCE = ../src/base_routines.c \
		 ../src/parser_gmsh.c
SOURCE_DEP = ../src/element_kernel_gen.c
BUILD_OBJ = $(SOURCE:../src/%.c=./$(BUILD_DIR)/%.o)

CC_FLAGS = -c -g -O0
LINK_FLAGS = -lcheck -lsubunit -lrt -lm -lpthread -lgsl -lm

.PHONY = tests all

all: tests

tests: $(TEST_EXE_2)

# Construct the stuff for the second test
$(TEST_EXE_2): ./$(BUILD_DIR)/$(TEST_SOURCE_2:.c=.o) $(BUILD_OBJ)
	$(CC) $(INCLUDE_PATH) $^ -o $@ $(LINK_FLAGS)

./$(BUILD_DIR)/$(TEST_SOURCE_2:.c=.o): $(TEST_SOURCE_2) | $(BUILD_DIR)
	$(CC) $(INCLUDE_PATH) $(CC_FLAGS) $< -o $@

# General build instructions
./$(BUILD_DIR)/%.o: ../$(SRC_DIR)/%.c | $(BUILD_DIR)
	$(CC) $(INCLUDE_PATH) $(CC_FLAGS) $^ -o $@

# Ensure that the build directory exists
$(BUILD_DIR):
	mkdir -p $@

clean:
	rm -rf build $(TEST_EXE_2)
