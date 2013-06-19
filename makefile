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
FSRC := $(wildcard $(SRCDIR)/*.f95)
FOBJ := $(patsubst %.f95,%.o,$(subst $(SRCDIR),$(OBJDIR),$(FSRC)))

# Dependency file
DEP = .depend

# Doxygen config file
DOXYSRC = .doxyfile

# Compiler options
FC = gfortran
FFLAGS := -c -std=f2003 -J $(MODDIR) -Wall -Warray-temporaries \
			-ffpe-trap=invalid,zero,overflow -fimplicit-none -fopenmp

# Linker options
LDFLAGS = -fopenmp
LDLIBS =


# DEFAULT TARGET
all: FFLAGS += -O3
all: $(MKDIR) $(BIN)

# DEBUG TARGET
debug: FFLAGS += -g
debug: LDFLAGS += -g
debug: $(MKDIR) $(BIN)

# PROFILING TARGET
profile: FC = scalasca -instrument gfortran
profile: all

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
$(OBJDIR)/%.o: $(SRCDIR)/%.f95
	$(FC) $(FFLAGS) $< -o $@

# Clean project
clean:
	$(RM) $(BIN)
	$(RM) $(FOBJ)
	$(RM) $(MODDIR)/*
