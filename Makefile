#=======================================================================
#  Makefile: "make" builds the program boutnp
#=======================================================================
#  h5pfc is the compiler wrapper of parallel HDF5 (it calls mpif90).
#  All reals are explicitly double precision (kind dp in param.F90): no
#  flag such as -r8 or -fdefault-real-8 is needed. All run options are
#  in input.nml.

FC = h5pfc
FFLAGS = -O3 -march=native -fallow-argument-mismatch
#  gfortran older than version 10 does not know -fallow-argument-mismatch:
#  remove it there. -march=native is for the machine that compiles; remove
#  it if the program runs on a different kind of processor.
#  one MPI process per core is the usual choice; for threads as well:
#FFLAGS += -fopenmp      (and add -lfftw3_omp to LIBS, before -lfftw3)
#  to look for errors:
#FFLAGS = -O0 -g -fbacktrace -fcheck=all -ffpe-trap=invalid,zero,overflow -fallow-argument-mismatch
#  Intel compiler:
#FFLAGS = -O3 -xHost

LIBS = -lfftw3 -llapack -lblas
#  Intel MKL (with FFTW):
#LIBS = -lfftw3 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread
#  libraries in another folder: LIBS = -L/path/to/lib ...

PROGRAM = boutnp

MODULES = param.o

OBJECTS = CalcMaxCFL.o CreateGrid.o SetTempBCs.o CalcLocalDivergence.o \
          CheckDivergence.o gcurv.o ExplicitTermsVX.o ExplicitTermsVY.o \
          ExplicitTermsVZ.o ExplicitTermsTemp.o ReadInitCond.o \
          CreateInitialConditions.o ImplicitAndUpdateVX.o \
          ImplicitAndUpdateVY.o ImplicitAndUpdateVZ.o \
          ImplicitAndUpdateTemp.o OpenLogs.o MpiAuxRoutines.o \
          ReadPPartInput.o matrix_transpose.o mpi_routines.o \
          AuxiliaryRoutines.o InitTimeMarcherScheme.o papero.o \
          CorrectPressure.o InitPointP.o PPForceVel.o SolveImpVXY_Z.o \
          SolveImpVXYZ_X.o SolveImpVXYZ_Y.o CalcPointPVel.o \
          UpdatePointParticlePosition.o StatRoutines.o \
          PointPartAuxRoutines.o PointPartIO.o DeallocateArrays.o \
          SolveImpVZ_Z.o SolveImpTemp_Z.o DefineIBMObject.o \
          tripvmy_line.o TimeMarcher.o CorrectVelocity.o \
          GlobalQuantities.o InitPressureSolver.o Dump3DFiles.o \
          SolvePressureCorrection.o CalcDissipationNu.o \
          InterpolateGrid.o LocateLargeDivergence.o CalcPlateNu.o \
          CalcVorticity.o CalcMaterialDerivative.o InitArrays.o \
          ReadInputFile.o TriPeriodicConst.o

$(PROGRAM): $(MODULES) $(OBJECTS)
	$(FC) $(FFLAGS) $(MODULES) $(OBJECTS) $(LIBS) -o $@

param.o: param.F90
	$(FC) $(FFLAGS) -c $<

# modules other than those in param.F90
InitArrays.o DeallocateArrays.o PointPartAuxRoutines.o: AuxiliaryRoutines.o

%.o: %.F90 $(MODULES)
	$(FC) $(FFLAGS) -c $<

clean:
	rm -f *.o *.mod $(PROGRAM)

.PHONY: clean
