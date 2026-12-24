# Intel MPI + Intel classic Fortran. CV50 convergence runs.
PROFILE ?= ycsc-avx2
ifneq ($(PROFILE),ycsc-avx2)
$(error This benchmark requires PROFILE=ycsc-avx2)
endif
LIBS = -qmkl=sequential
SRC_DIR = $(if $(wildcard src/Module_Constant.f90),src,.)
.DEFAULT_GOAL := all
.PHONY: all clean
FC = mpiifort -fc=ifort
FFLAGS = -O3 -diag-disable=10448 -march=core-avx2 -mtune=core-avx2 -align array64byte -ip -qopt-report=5 -fp-model precise -fpp -heap-arrays -convert little_endian
BUILD = build-avx2
PROGRAM = LastFit1-avx2
OBJECTS = $(BUILD)/Calculate_AcDeri.o \
    $(BUILD)/Calculate_Flux.o \
    $(BUILD)/Calculate_Jaco.o \
    $(BUILD)/Calculate_Pert.o \
    $(BUILD)/Calculate_TimeSteps.o \
    $(BUILD)/Calculate_UshkDeri_CV1.o \
    $(BUILD)/Calculate_UshkDeri_CV2.o \
    $(BUILD)/Calculate_UshkDeri_CV3.o \
    $(BUILD)/Calculate_UshkDeri_CV4.o \
    $(BUILD)/Calculate_UshkDeri_CV5.o \
    $(BUILD)/Complete_Flux_un.o \
    $(BUILD)/Complete_Flux_un_d.o \
    $(BUILD)/Initial_Fields.o \
    $(BUILD)/Initial_Grid.o \
    $(BUILD)/main.o \
    $(BUILD)/Module_CFD.o \
    $(BUILD)/Module_Constant.o \
    $(BUILD)/Module_Dir.o \
    $(BUILD)/Module_DPLUR.o \
    $(BUILD)/Module_FD_1st.o \
    $(BUILD)/Module_FD_5th.o \
    $(BUILD)/Module_Griddistributions.o \
    $(BUILD)/Module_Krylov.o \
    $(BUILD)/Module_LNS.o \
    $(BUILD)/Module_Monitor.o \
    $(BUILD)/Module_OutputParaView.o \
    $(BUILD)/Module_Parallel.o \
    $(BUILD)/Module_RK4.o \
    $(BUILD)/Module_SFitting.o \
    $(BUILD)/OutputResults.o \
    $(BUILD)/Read_Para.o \
    $(BUILD)/Singular_Initial_Fields.o \
    $(BUILD)/Singular_Initial_Grid.o \
    $(BUILD)/Update_Variables.o \
    $(BUILD)/util.o

all: $(PROGRAM)

$(PROGRAM): $(OBJECTS)
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)

$(BUILD):
	mkdir -p $@

$(BUILD)/%.o: $(SRC_DIR)/%.f90 | $(BUILD)
	cd "$(BUILD)" && $(FC) $(FFLAGS) -c "$(abspath $<)" -o "$(notdir $@)"

clean:
	$(RM) -- "$(PROGRAM)" "$(BUILD)"/*.o "$(BUILD)"/*.mod "$(BUILD)"/*.smod

$(BUILD)/Calculate_AcDeri.o: $(BUILD)/Module_Constant.o
$(BUILD)/Calculate_Flux.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Parallel.o
$(BUILD)/Calculate_Jaco.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_FD_5th.o $(BUILD)/Module_OutputParaView.o $(BUILD)/Module_Parallel.o
$(BUILD)/Calculate_Pert.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Griddistributions.o $(BUILD)/Module_OutputParaView.o $(BUILD)/Module_Parallel.o $(BUILD)/Module_SFitting.o
$(BUILD)/Calculate_TimeSteps.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Parallel.o
$(BUILD)/Initial_Fields.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_OutputParaView.o $(BUILD)/Module_Parallel.o $(BUILD)/Module_SFitting.o
$(BUILD)/Initial_Grid.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_FD_5th.o $(BUILD)/Module_OutputParaView.o $(BUILD)/Module_Parallel.o
$(BUILD)/main.o: $(BUILD)/Module_Dir.o $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_DPLUR.o $(BUILD)/Module_Krylov.o $(BUILD)/Module_LNS.o $(BUILD)/Module_Monitor.o $(BUILD)/Module_OutputParaView.o $(BUILD)/Module_Parallel.o $(BUILD)/Module_RK4.o $(BUILD)/OutputResults.o
$(BUILD)/Module_CFD.o: $(BUILD)/Module_Constant.o
$(BUILD)/Module_DPLUR.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_FD_5th.o $(BUILD)/Module_Parallel.o $(BUILD)/Module_SFitting.o
$(BUILD)/Module_FD_1st.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Parallel.o
$(BUILD)/Module_FD_5th.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_FD_1st.o $(BUILD)/Module_Parallel.o
$(BUILD)/Module_Krylov.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Parallel.o
$(BUILD)/Module_LNS.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Griddistributions.o $(BUILD)/Module_Monitor.o $(BUILD)/Module_OutputParaView.o $(BUILD)/Module_Parallel.o $(BUILD)/Module_SFitting.o $(BUILD)/OutputResults.o
$(BUILD)/Module_Monitor.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Parallel.o
$(BUILD)/Module_OutputParaView.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Parallel.o
$(BUILD)/Module_Parallel.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o
$(BUILD)/Module_RK4.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Parallel.o
$(BUILD)/Module_SFitting.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Parallel.o
$(BUILD)/OutputResults.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_OutputParaView.o $(BUILD)/Module_Parallel.o
$(BUILD)/Read_Para.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_Krylov.o $(BUILD)/Module_Parallel.o
$(BUILD)/Singular_Initial_Fields.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_OutputParaView.o $(BUILD)/Module_Parallel.o $(BUILD)/Module_SFitting.o
$(BUILD)/Singular_Initial_Grid.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o $(BUILD)/Module_FD_5th.o $(BUILD)/Module_OutputParaView.o $(BUILD)/Module_Parallel.o
$(BUILD)/util.o: $(BUILD)/Module_CFD.o $(BUILD)/Module_Constant.o

$(BUILD)/Complete_Flux_un.o $(BUILD)/Complete_Flux_un_d.o: $(BUILD)/Module_Parallel.o $(BUILD)/Module_CFD.o
$(BUILD)/Complete_Flux_un.o: $(BUILD)/Module_FD_1st.o $(BUILD)/Module_FD_5th.o $(BUILD)/Module_Constant.o
