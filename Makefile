CC = gcc
AR = ar
AR_FLAGS = rcs

SRC_DIR = src
BUILD_DIR = build
TEST_DIR = test

INCLUDE_PATH = -I./include
LIB_PATH = -L./$(BUILD_DIR)

LIB_OUTPUT = $(BUILD_DIR)/libverity.a

SOURCE = src/base_routines.c \
		 src/parser_gmsh.c
SOURCE_DEP = src/element_kernel_gen.c
BUILD_OBJ = $(SOURCE:src/%.c=./$(BUILD_DIR)/%.o)

LINK_FLAG = -lgsl -lm

CC_FLAGS = -c -g -O0

.PHONY = all lib clean tests

# Head rule to build the library and the tests after the library build
all: lib

# Library build rules
lib: tests $(LIB_OUTPUT)

# Call the test directory Makefile
tests:
	$(MAKE) -C test

$(LIB_OUTPUT): $(BUILD_OBJ)
	$(AR) $(AR_FLAGS) $@ $^

./$(BUILD_DIR)/%.o: ./$(SRC_DIR)/%.c | $(BUILD_DIR) $(SOURCE_DEP)
	$(CC) $(INCLUDE_PATH) $(CC_FLAGS) $^ -o $@

# Ensure that the build directory exists
$(BUILD_DIR):
	mkdir -p $@

clean_all: clean clean_tests

clean:
	rm -rf ./$(BUILD_DIR)/

clean_tests:
	$(MAKE) -C test clean





