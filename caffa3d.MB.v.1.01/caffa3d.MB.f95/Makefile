# ============================================================
# Makefile for CAFFA3D Fortran 95 version
#
# Requires gfortran (or any Fortran 95-compliant compiler).
# Optional: compile with OpenMP using the SIP.OpenMP solver.
#
# Targets:
#   make            – build with standard SIP solver
#   make openmp     – build with OpenMP SIP solver
#   make cgstab     – build with CGSTAB solver
#   make clean      – remove objects and module files
# ============================================================

FC       = gfortran
FFLAGS   = -O2 -Wall -std=f95 -fimplicit-none
OMPFLAGS = -fopenmp

EXE      = caffa

# Source files (order matters: module must be compiled first)
MOD_SRC  = caffa3d_module.f90

COMMON_SRC = \
    user.f90 \
    innwalls_user.f90 \
    turbulence_models.f90 \
    new1.f90

MAIN_SRC = caffa3d.f90

# Default: use standard SIP solver
SIP_SRC  = solverSIP/sipsol3d.f90

# ---- Default target ----
all: $(EXE)

OBJS = $(MOD_SRC:.f90=.o) $(SIP_SRC:.f90=.o) $(COMMON_SRC:.f90=.o) $(MAIN_SRC:.f90=.o)

$(EXE): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $^

# ---- OpenMP target (uses SIP.OpenMP solver) ----
openmp: FFLAGS += $(OMPFLAGS)
openmp: SIP_SRC = solverSIP.OpenMP/sipsol3d.f90
openmp: OBJS    = $(MOD_SRC:.f90=.o) solverSIP.OpenMP/sipsol3d.o $(COMMON_SRC:.f90=.o) $(MAIN_SRC:.f90=.o)
openmp: $(EXE)

# ---- CGSTAB solver target ----
cgstab: SIP_SRC = solverCGSTAB/cgstab3d.f90
cgstab: OBJS    = $(MOD_SRC:.f90=.o) solverCGSTAB/cgstab3d.o $(COMMON_SRC:.f90=.o) $(MAIN_SRC:.f90=.o)
cgstab: $(EXE)

# ---- Generic compile rule ----
%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

solverSIP/sipsol3d.o: solverSIP/sipsol3d.f90 caffa3d_module.o
	$(FC) $(FFLAGS) -c $< -o $@

solverSIP.OpenMP/sipsol3d.o: solverSIP.OpenMP/sipsol3d.f90 caffa3d_module.o
	$(FC) $(FFLAGS) $(OMPFLAGS) -c $< -o $@

solverCGSTAB/cgstab3d.o: solverCGSTAB/cgstab3d.f90 caffa3d_module.o
	$(FC) $(FFLAGS) -c $< -o $@

# ---- Dependencies ----
caffa3d_module.o:    caffa3d_module.f90
user.o:              user.f90              caffa3d_module.o
innwalls_user.o:     innwalls_user.f90     caffa3d_module.o
turbulence_models.o: turbulence_models.f90 caffa3d_module.o
new1.o:              new1.f90              caffa3d_module.o
caffa3d.o:           caffa3d.f90           caffa3d_module.o

clean:
	rm -f *.o *.mod solverSIP/*.o solverSIP.OpenMP/*.o solverCGSTAB/*.o $(EXE)

.PHONY: all openmp cgstab clean
