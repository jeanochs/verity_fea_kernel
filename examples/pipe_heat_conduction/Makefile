LIB_PATH_VERITY = -L ../../build
LIB_PATH_FOBJ = -L ../../third_party/function_field

INCLUDE_PATH_VERITY = -I ../../include
INCLUDE_PATH_FOBJ = -I ../../third_party/function_field/include

FULL_INCLUDE_LIB = $(LIB_PATH_VERITY) $(LIB_PATH_FOBJ) $(INCLUDE_PATH_VERITY) $(INCLUDE_PATH_FOBJ)
W = -Wno-deprecated-declarations

all:
	gcc -std=c99 $(FULL_INCLUDE_LIB) pipe_solver.c -o pipe_solver -lverity -lfuncobj -lgsl -lm $(W)
