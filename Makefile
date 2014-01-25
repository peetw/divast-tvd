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
FSRC := $(wildcard $(SRCDIR)/*.f03)
FOBJ := $(patsubst %.f03,%.o,$(subst $(SRCDIR),$(OBJDIR),$(FSRC)))

# Dependency file
DEP = .depend

# Doxygen config file
DOXYSRC = .doxyfile

# Compiler options
FC = gfortran
FFLAGS := -c -O3 -J $(MODDIR) -std=f2003 -pedantic-errors -Wall -Wextra -Warray-temporaries -Werror \
		  -mtune=native -ffpe-trap=invalid,zero,overflow -fimplicit-none -fopenmp

# Linker options
LDFLAGS = -fopenmp
LDLIBS =

# NON-FILE TARGETS
.PHONY: all debug profile serial precise doc clean

# DEFAULT TARGET
all: $(MKDIR) $(BIN)

# DEBUG TARGET
debug: FFLAGS := -g $(filter-out -O%, $(FFLAGS))
debug: LDFLAGS := -g $(filter-out -O%, $(LDFLAGS))
debug: all

# PROFILING TARGET
profile: FC = scalasca -instrument gfortran
profile: all

# SERIAL TARGET
serial: FFLAGS := $(filter-out -fopenmp, $(FFLAGS))
serial: LDFLAGS := $(filter-out -fopenmp, $(LDFLAGS))
serial: all

# PRECISE TARGET
precise: FFLAGS += -fdefault-real-8
precise: all

# DOXYGEN TARGET
doc: $(FSRC) $(DOXYSRC)
	mkdir -p $(DOCDIR)
	doxygen $(DOXYSRC)


# CREATE DIRS
$(MKDIR):
	mkdir -p $@

# CREATE BINARY
$(BIN): $(FOBJ)
	@$(RM) $(BIN)
	$(FC) $(LDFLAGS) $^ $(LDLIBS) -o $@
	@echo "\n**** Compiled on: "`date`" ****"

# DETERMINE DEPENDICES
$(DEP): $(FSRC)
	@makedepf90 $^ > $(DEP)
	@sed -i 's|$(SRCDIR)/\([^ ]*\.o\)|$(OBJDIR)/\1|g' $(DEP)

-include $(DEP)

# COMPILE
$(OBJDIR)/%.o: $(SRCDIR)/%.f03
	$(FC) $(FFLAGS) $< -o $@

# Clean project
clean:
	$(RM) $(BIN)
	$(RM) $(DEP)
	$(RM) $(FOBJ)
	$(RM) $(MODDIR)/*
