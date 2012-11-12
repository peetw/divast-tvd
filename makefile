# Main directories
TOP = $(CURDIR)
SRCDIR = $(TOP)/src
OBJDIR = $(TOP)/obj
MODDIR = $(TOP)/mod
BINDIR = $(TOP)/bin

# Directories to create if not already existant
MKDIR = $(OBJDIR) $(MODDIR) $(BINDIR)

# Binary file
BIN = $(BINDIR)/MacTVD

# Module object files
FMOD_SRC = $(wildcard $(SRCDIR)/*_mod.f95)
FMOD_OBJ = $(patsubst %.f95,%.o,$(subst $(SRCDIR),$(OBJDIR),$(FMOD_SRC)))

# Main object files
F_SRC = $(wildcard $(SRCDIR)/*.f95)
F_OBJ = $(patsubst %.f95,%.o,$(subst $(SRCDIR),$(OBJDIR),$(F_SRC)))

# Compiler options
COMPILER = gfortran
COMP_OPT = -c -O3 -J $(MODDIR)


# LINK
all: $(MKDIR) $(FMOD_OBJ) $(F_OBJ)
	@rm -f $(BIN)
	$(COMPILER) $(OBJDIR)/*.o -o $(BIN)
	@echo "\n**** Compiled on: "`date`" ****"
	
# CREATE DIRS
$(MKDIR):
	mkdir -p $@
	
# COMPILE
$(OBJDIR)/%.o: $(SRCDIR)/%.f95
	$(COMPILER) $(COMP_OPT) $< -o $@	
	
# Clean project
clean:
	rm -f $(BINDIR)/*
	rm -f $(MODDIR)/*
	rm -f $(OBJDIR)/*
