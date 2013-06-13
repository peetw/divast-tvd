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

# Fortran object files
F_SRC := $(wildcard $(SRCDIR)/*.f95)
F_OBJ := $(patsubst %.f95,%.o,$(subst $(SRCDIR),$(OBJDIR),$(F_SRC)))

# Dependency file
DEP = .depend

# Doxygen config file
DOXY_SRC = .doxyfile

# Compiler options
FC = gfortran
FFLAGS := -c -std=f2003 -J $(MODDIR) -Wall -Warray-temporaries \
			-fall-intrinsics -ffpe-trap=invalid,zero,overflow -fimplicit-none

# Linker options
LDFLAGS =
LDLIBS =


# DEFAULT TARGET
all: FFLAGS += -O3
all: $(MKDIR) $(BIN)

# DEBUG TARGET
debug: FFLAGS += -g -pg
debug: $(MKDIR) $(BIN)

# DOXYGEN TARGET
doc: $(F_SRC) $(DOXY_SRC)
	mkdir -p $(DOCDIR)
	doxygen $(DOXY_SRC)


# CREATE DIRS
$(MKDIR):
	mkdir -p $@

# CREATE BINARY
$(BIN): $(F_OBJ)
	@$(RM) $(BIN)
	$(FC) $(LDFLAGS) $^ $(LDLIBS) -o $@
	@echo "\n**** Compiled on: "`date`" ****"

# DETERMINE DEPENDICES
$(DEP): $(F_SRC)
	@makedepf90 $^ > $(DEP)
	@sed -i 's|$(SRCDIR)/\([^ ]*\.o\)|$(OBJDIR)/\1|g' $(DEP)

-include $(DEP)

# COMPILE
$(OBJDIR)/%.o: $(SRCDIR)/%.f95
	$(FC) $(FFLAGS) $< -o $@

# Clean project
clean:
	$(RM) $(BIN)
	$(RM) $(F_OBJ)
	$(RM) $(MODDIR)/*
