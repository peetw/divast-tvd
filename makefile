# Main directories
SRCDIR = src
OBJDIR = obj
MODDIR = mod

# Module object files
FMOD_SRC = $(wildcard $(SRCDIR)/*_mod.f95)
FMOD_OBJ = $(patsubst %.f95,%.o,$(subst $(SRCDIR),$(OBJDIR),$(FMOD_SRC)))

# Main object files
F_SRC = $(wildcard $(SRCDIR)/*.f95)
F_OBJ = $(patsubst %.f95,%.o,$(subst $(SRCDIR),$(OBJDIR),$(F_SRC)))

# Compiler options
COMPILER = gfortran
COMP_OPT = -c -O3 -J $(MODDIR)

# Binary file
BIN = MacTVD

# LINK
all: $(OBJDIR) $(MODDIR) $(FMOD_OBJ) $(F_OBJ)
	@rm -f $(BIN)
	$(COMPILER) $(OBJDIR)/*.o -o $(BIN)
	@echo "\n**** Compiled on: "`date`" ****"
	
# CREATE DIRS
$(OBJDIR):
	mkdir -p $@

$(MODDIR):
	mkdir -p $@
	
# COMPILE
$(OBJDIR)/%.o: $(SRCDIR)/%.f95
	$(COMPILER) $(COMP_OPT) $< -o $@	
	
# Clean project
clean:
	rm -f $(BIN)
	rm -f $(MODDIR)/*
	rm -f $(OBJDIR)/*
