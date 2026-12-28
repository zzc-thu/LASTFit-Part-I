# GNU Fortran with an MPI wrapper built for gfortran.
FC = mpifort
FFLAGS ?= -O2
GNUFLAGS = -cpp -ffree-line-length-none -fcray-pointer
LDLIBS ?= -llapack -lblas
B := build/gnu
OBJ := $(patsubst src/%.f90,$(B)/%.o,$(wildcard src/*.f90))

.PHONY: all clean
all: LastFit

LastFit: $(OBJ)
	$(FC) $(FFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(B):
	mkdir -p $@

$(B)/%.o: src/%.f90 Makefile | $(B)
	$(FC) $(CPPFLAGS) $(FFLAGS) $(GNUFLAGS) -J$(B) -I$(B) -c $< -o $@

clean:
	$(RM) $(OBJ) $(B)/*.mod LastFit

# Fortran module dependencies for parallel builds.
$(B)/Calculate_AcDeri.o: $(B)/Module_Constant.o
$(B)/Calculate_Flux.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_Parallel.o
$(B)/Calculate_Jaco.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_FD_5th.o $(B)/Module_OutputParaView.o $(B)/Module_Parallel.o
$(B)/Calculate_Pert.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_Griddistributions.o $(B)/Module_OutputParaView.o $(B)/Module_Parallel.o $(B)/Module_SFitting.o
$(B)/Calculate_TimeSteps.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_Parallel.o
$(B)/Complete_Flux_un.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_FD_1st.o $(B)/Module_FD_5th.o $(B)/Module_Parallel.o
$(B)/Complete_Flux_un_d.o: $(B)/Module_CFD.o $(B)/Module_Parallel.o
$(B)/Initial_Fields.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_OutputParaView.o $(B)/Module_Parallel.o $(B)/Module_SFitting.o
$(B)/Initial_Grid.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_FD_5th.o $(B)/Module_OutputParaView.o $(B)/Module_Parallel.o
$(B)/main.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_DPLUR.o $(B)/Module_Dir.o $(B)/Module_Krylov.o $(B)/Module_LNS.o $(B)/Module_Monitor.o $(B)/Module_OutputParaView.o $(B)/Module_Parallel.o $(B)/Module_RK4.o $(B)/OutputResults.o
$(B)/Module_CFD.o: $(B)/Module_Constant.o
$(B)/Module_DPLUR.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_FD_5th.o $(B)/Module_Parallel.o $(B)/Module_SFitting.o
$(B)/Module_FD_1st.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_Parallel.o
$(B)/Module_FD_5th.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_FD_1st.o $(B)/Module_Parallel.o
$(B)/Module_Krylov.o: $(B)/Module_CFD.o $(B)/Module_Constant.o
$(B)/Module_LNS.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_Griddistributions.o $(B)/Module_Monitor.o $(B)/Module_OutputParaView.o $(B)/Module_Parallel.o $(B)/Module_SFitting.o $(B)/OutputResults.o
$(B)/Module_Monitor.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_Parallel.o
$(B)/Module_OutputParaView.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_Parallel.o
$(B)/Module_Parallel.o: $(B)/Module_CFD.o $(B)/Module_Constant.o
$(B)/Module_RK4.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_Parallel.o
$(B)/Module_SFitting.o: $(B)/Module_CFD.o $(B)/Module_Constant.o
$(B)/OutputResults.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_OutputParaView.o $(B)/Module_Parallel.o
$(B)/Read_Para.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_Krylov.o $(B)/Module_Parallel.o
$(B)/Singular_Initial_Fields.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_OutputParaView.o $(B)/Module_Parallel.o $(B)/Module_SFitting.o
$(B)/Singular_Initial_Grid.o: $(B)/Module_CFD.o $(B)/Module_Constant.o $(B)/Module_FD_5th.o $(B)/Module_OutputParaView.o $(B)/Module_Parallel.o
$(B)/util.o: $(B)/Module_CFD.o $(B)/Module_Constant.o
