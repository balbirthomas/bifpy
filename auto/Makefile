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

depends/%.f.o:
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
