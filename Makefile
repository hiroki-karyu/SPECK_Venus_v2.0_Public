FC = gfortran

# Build type: "release" (default) or "debug".
#   make          -> SPECK.exe        (optimised, used by shell/Run_SPECK-*)
#   make debug    -> SPECK_debug.exe  (all runtime checks + floating-point traps)
#   make test     -> run the regression tests in regress/
# Object and module files go to build/<type>/ so the two builds do not mix.
BUILD ?= release
# (the two -Wno- options below silence warnings about intended code: flags stored as
#  0/1 reals are compared exactly, and guarded accesses like "if (k>1) v(k-1)")

ifeq ($(BUILD),debug)
  FFLAGS = -g -O0 -fbacktrace -fcheck=all,no-array-temps \
           -ffpe-trap=invalid,zero,overflow -finit-real=snan -Wall -Wextra \
           -Wno-compare-reals -Wno-do-subscript
  EXEC   = SPECK_debug.exe
else
  FFLAGS = -fbounds-check -O2
  EXEC   = SPECK.exe
endif

OBJDIR = build/$(BUILD)

# Objects/modules left in the source directory by the old flat build would be
# found before the ones in build/ (the compiler searches the current directory
# first), so remove them.
$(shell rm -f *.o *.mod)

# Order = compile order (module dependencies).
SRCS = constants.f90 species.f90 particle.f90 params.f90 vars.f90 bcond.f90 chemistry.f90 coagulation.f90 nucleation.f90 \
       condensation.f90 microphysics.f90 diffusion.f90 advection.f90 history.f90 restart.f90 budget.f90 main.f90
OBJS = $(addprefix $(OBJDIR)/,$(SRCS:.f90=.o))

.PHONY: all debug test unit clean
.NOTPARALLEL:

all: $(EXEC)

debug:
	$(MAKE) BUILD=debug

# unit tests of the stateless routines, then the regression cases
test: all unit
	./regress/run_regress.sh

UNIT = $(OBJDIR)/unit_tests.exe
unit: $(UNIT)
	mkdir -p regress/work/unit && cd regress/work/unit && $(CURDIR)/$(UNIT)

$(UNIT): regress/unit_tests.f90 $(filter-out $(OBJDIR)/main.o,$(OBJS))
	$(FC) $(FFLAGS) -J$(OBJDIR) -o $@ regress/unit_tests.f90 $(filter-out $(OBJDIR)/main.o,$(OBJS))

$(OBJDIR):
	mkdir -p $(OBJDIR)

$(OBJDIR)/%.o: %.f90 | $(OBJDIR)
	$(FC) $(FFLAGS) -J$(OBJDIR) -c $< -o $@

# Module dependencies: every object depends on all objects before it in SRCS,
# so editing a module recompiles everything that may use it.
define DEP_RULE
$(OBJDIR)/$(word $(1),$(SRCS:.f90=.o)): $(addprefix $(OBJDIR)/,$(wordlist 1,$(shell expr $(1) - 1),$(SRCS:.f90=.o)))
endef
$(foreach i,$(shell seq 2 $(words $(SRCS))),$(eval $(call DEP_RULE,$(i))))

$(EXEC): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $(OBJS)

clean:
	rm -rf build
	rm -f *.o *.mod SPECK.exe SPECK_debug.exe
