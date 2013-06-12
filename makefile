# Main directories
BINDIR = bin
DOCDIR = doc
OBJDIR = obj
MODDIR = mod
SRCDIR = src

# Directories to create if not already existant
MKDIR := $(OBJDIR) $(MODDIR) $(BINDIR)

# Binary file
BIN := $(BINDIR)/divast-tvd

# Module object files
FMOD_SRC := $(wildcard $(SRCDIR)/*_mod.f95)
FMOD_OBJ := $(patsubst %.f95,%.o,$(subst $(SRCDIR),$(OBJDIR),$(FMOD_SRC)))

# Main object files
F_SRC := $(wildcard $(SRCDIR)/*.f95)
F_OBJ := $(patsubst %.f95,%.o,$(subst $(SRCDIR),$(OBJDIR),$(F_SRC)))

# Doxygen config file
DOXY_SRC = .doxyfile

# Compiler options
G95 = gfortran
G95FLAGS := -c -O3 -J $(MODDIR)

# Linker options
LDFLAGS =
LDLIBS =


# DEFAULT TARGET
all: $(MKDIR) $(BIN)

# DOXYGEN TARGET
doc: $(F_SRC) $(DOXY_SRC)
	mkdir -p $(DOCDIR)
	doxygen $(DOXY_SRC)


# CREATE DIRS
$(MKDIR):
	mkdir -p $@

# CREATE BINARY
$(BIN): $(FMOD_OBJ) $(F_OBJ)
	@$(RM) $(BIN)
	$(G95) $(LDFLAGS) $^ $(LDLIBS) -o $@
	@echo "\n**** Compiled on: "`date`" ****"

# COMPILE
$(OBJDIR)/%.o: $(SRCDIR)/%.f95
	$(G95) $(G95FLAGS) $< -o $@

# Clean project
clean:
	$(RM) $(BIN)
	$(RM) $(F_OBJ)
	$(RM) $(MODDIR)/*
