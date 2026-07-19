# Disables GNU Make's built-in implicit rules - in particular its
# legacy Modula-2 rule "%.o : %.mod", which otherwise collides with
# Fortran's own unrelated use of the .mod extension for module
# interface files: after `make clean` (which removes .o files but
# deliberately leaves .mod files alone - see clean/distclean below),
# a stale src/foo.mod with no matching src/foo.o made Make pick that
# builtin rule over this file's own explicit .f90.o rule, failing with
# "m2c: No such file or directory" (there is no Modula-2 compiler here
# - "m2c" is just that rule's hardcoded compiler name). Safe to
# disable entirely: every rule actually used to build this project
# (.f90.o, %:%.f90, %:%.f, depends/%.o) is already defined explicitly
# below, not inherited from Make's built-in database.
MAKEFLAGS += -r

F77    := gfortran
F90    := gfortran
LIBAUT := bifpy
LIBDIR := lib
MKADIR := mkdir -p
MODULS := auto_constants nompi f2003 mesh support io ae interfaces \
          toolboxae equilibrium solvebv bvp toolboxbv homcont maps \
          floquet periodic optimization parabolic timeint user_c \
          utility
MODOBJ := $(patsubst %, src/%.o, $(MODULS))
MODDIR := src
# capi/*.f90 (bifpy's own code, not part of MODULS) ends up in AUTOBJ
# below, which the shared/static targets build after MODOBJ - so by
# the time it's compiled, the vendored modules it USEs already have
# their .mod interface files available.
LIBSRC := $(wildcard src/*.f90) $(wildcard capi/*.f90)
AUTOBJ := $(filter-out $(MODOBJ),$(patsubst %.f90,%.o, $(LIBSRC)))
DEPDIR := depends
DEPSRC := $(wildcard $(DEPDIR)/*.f)
DEPOBJ := $(patsubst %.f,%.o, $(DEPSRC))
INCDIR := include
BINDIR := bin
BINSRC := $(wildcard $(BINDIR)/*.f90)
BINEXE := $(patsubst %.f90,%, $(BINSRC))

.SUFFIXES: .o .f90
.PHONY: $(LIBDIR) update

all: shared

.f90.o: 
	$(F90) -c -I $(INCDIR) -fPIC -J $(MODDIR) -o $@ $<

%:%.f90
	$(F90) -o $@ $< -I $(INCDIR) -L $(LIBDIR) -l $(LIBAUT) -J $(MODDIR)

%:%.f
	$(F77) -o $@ $< -I $(INCDIR) -L $(LIBDIR) -l $(LIBAUT) -J $(MODDIR)

# This was previously written as "depends/%.f.o:", a pattern that can
# only ever match a literal target ending in ".f.o" (e.g.
# depends/blas.f.o) - never depends/blas.o, the target actually
# needed below. That meant this rule was already dead: what really
# built depends/*.o was GNU Make's built-in "%.o : %.f" rule, silently
# relied on until MAKEFLAGS += -r above disabled it. Fixed to be a
# real pattern rule, %.o depending on %.f, matching the working
# .f90.o rule above.
depends/%.o: depends/%.f
	$(F77) -c -o $@ $<

static: $(MODOBJ) $(AUTOBJ) $(DEPOBJ) $(LIBDIR) 
	ar cr $(LIBDIR)/lib$(LIBAUT).a $(AUTOBJ) $(MODOBJ) $(DEPOBJ)

shared: $(MODOBJ) $(AUTOBJ) $(DEPOBJ) $(LIBDIR)
	$(F90) -shared -o $(LIBDIR)/lib$(LIBAUT).so $(AUTOBJ) $(MODOBJ) $(DEPOBJ)


$(LIBDIR):
	$(MKADIR) $(LIBDIR)

clean:
	$(RM) $(AUTOBJ) $(MODOBJ) $(DEPOBJ)

distclean: clean
	$(RM) $(MODDIR)/*.mod
	$(RM) -r $(LIBDIR)
	$(RM) $(BINEXE) bin/fcon

update:
	./update
