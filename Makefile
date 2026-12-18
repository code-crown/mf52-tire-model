# compiler and flags
CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O3 -Isrc -I$(ODE)

# directories
SRC = src
OBJ = obj
EXMPL = examples
BIN = bin
ODE = $(EXMPL)/external/ode-solver/src

# os detection for file extension and directory creation
ifeq ($(OS),Windows_NT)
    MKDIR_OBJ = if not exist $(OBJ) mkdir $(OBJ)
    MKDIR_BIN = if not exist $(BIN) mkdir $(BIN)
    RM_ALL = if exist $(OBJ) rmdir /s /q $(OBJ) & if exist $(BIN) rmdir /s /q $(BIN)
    LIB_EXT = dll
    LIB_LDFLAGS = -L$(BIN) -lmf52
else
    MKDIR_OBJ = mkdir -p $(OBJ)
    MKDIR_BIN = mkdir -p $(BIN)
    RM_ALL = rm -rf $(OBJ) $(BIN)
    UNAME_S := $(shell uname -s)
    ifeq ($(UNAME_S),Darwin)
        LIB_EXT = dylib
        LIB_LDFLAGS = -L$(BIN) -lmf52 -Wl,-rpath,@executable_path/$(BIN)
    else
        LIB_EXT = so
        LIB_LDFLAGS = -L$(BIN) -lmf52 -Wl,-rpath,'$$ORIGIN/$(BIN)' -lm
    endif
endif

# name of the final shared library
TARGET = $(BIN)/libmf52.$(LIB_EXT)

# standard target
all: $(TARGET)

# create object file for shared library
$(OBJ)/mf52.o: $(SRC)/mf52.c
	@$(MKDIR_OBJ)
	$(CC) $(CFLAGS) -fpic -c $< -o $@

$(TARGET): $(OBJ)/mf52.o
	@$(MKDIR_BIN)
	$(CC) -shared $< -o $@


# build example programs using the shared library
# dynamic target: make <name> (searches in examples/<name>.c)
# %: $(BIN)/%
#	@

# rule: builds the example program and ensures the library exists first
%: $(EXMPL)/%.c $(TARGET)
	@$(MKDIR_BIN)
	$(CC) $(CFLAGS) $< $(ODE)/odeslv.c $(LIB_LDFLAGS) -o $(BIN)/$@

# clean build artifacts
clean:
	$(RM_ALL)

.PHONY: all clean