program LastFit1
  use SF_CFD_Global,only:Steady_Run_Mode,Cylinder_Plane,Geometry_Type,IF_Continue_Calculate,TotalTimeSteps,Nx,Nx_head
  use SF_Constant,only:Steady_NS_Analysis
  use MPI_Global, only: Parallel_Initilize, Parallel_Finalize, MPI_Wtime,MyId,MPI_Abort,MPI_Barrier,MPI_COMM_WORLD,ierr
  use SF_CFD_Global, only: ModelType,AnalysisType,Phase_Locked,flow_results_directory
  use SF_Constant, only: Unsteady_NS_Analysis,LNS_Analysis
  use Directory_Utils, only: ensure_directory_exists
use OutputParaView, only: checkpoint_only_output
  implicit none
  real(8) :: start_time, phase_reference_length
  integer :: directory_status
  character(12) :: result_dir

  call Parallel_Initilize
  start_time=MPI_Wtime()
  call Read_Para(phase_locked,phase_reference_length)
  if(Steady_Run_Mode/=0.or.Cylinder_Plane)then
    if(Steady_Run_Mode<0.or.Steady_Run_Mode>2.or.AnalysisType/=Steady_NS_Analysis.or. &
       ModelType/=1.or.Geometry_Type/=1.or.Nx_head/=Nx.or.phase_locked.or.TotalTimeSteps<1.or. &
       (Cylinder_Plane.and.IF_Continue_Calculate/=1).or.(Steady_Run_Mode==1.and.TotalTimeSteps/=20))then
      if(MyId==0)write(*,*)'Invalid steady cylinder benchmark configuration'
      call MPI_Abort(MPI_COMM_WORLD,86,ierr)
    endif
  endif
  if(MyId==0.and.Steady_Run_Mode==0)then
    result_dir=flow_results_directory()
    call ensure_directory_exists(trim(result_dir),directory_status)
    if(directory_status/=0)call MPI_Abort(MPI_COMM_WORLD,74,ierr)
    if(.not.checkpoint_only_output())then
        call ensure_directory_exists('INIT',directory_status)
        if(directory_status/=0)call MPI_Abort(MPI_COMM_WORLD,74,ierr)
    endif
  endif
  call MPI_Barrier(MPI_COMM_WORLD,ierr)
  if (phase_locked.and.ModelType==4.and.(AnalysisType==Unsteady_NS_Analysis.or.AnalysisType==LNS_Analysis)) then
    call Phase_Locked_Solver(start_time,phase_reference_length)
  else
    call LastFit_standard(start_time,phase_locked)
  endif
  call Parallel_Finalize
end program LastFit1

subroutine LastFit_standard(time_origin,phase_locked)
  use SF_CFD_Global,only:Steady_Run_Mode,ShockH,Ucons0,nx_local,ny,nz_local
  use mpi,only:MPI_DOUBLE_PRECISION,MPI_MAX
  !=========================================================================!
  !                                                                         !
  ! If your program takes more than 500 steps to reach a steady state,      !
  ! you are probably doing something wrong.                                 !
  !                                                                         !
  !                 Numerical Computation of Compressible and Viscous Flows !
  !                                                - Robert W. MacCormack   !
  !=========================================================================!
  use SF_Constant,       only: ik,RK4_Methods, DPLUR_Methods, GMRES_Methods,&
                              & Steady_NS_Analysis,Unsteady_NS_Analysis,LNS_Analysis,HLNS_Analysis
  use SF_CFD_Global,     only: Iteration, TotalTimeSteps,&
                              &Select_Kind_Solver,IfConverge,ModelType,AnalysisType,&
                              &IF_FixedDeltatime,FixedDeltatime,dT0,Rds_Max,StepsWriteData,&
                              &IF_Continue_Calculate,Iteration_start
  use MPI_Global,        only: MyId,MPI_COMM_WORLD,ierr,MPI_Wtime
  ! matrix and arrays
  ! subroutine and function declaration
  use SF_CFD_Global,     only: Initilize_SFSolver, Finilize_SFSolver
  use MPI_GLOBAL,        only: Parallel_SplitXZ, Parallel_Allocate,&
                               MPI_Barrier,MPI_Abort
  use Runge_Kutta_4,     only: IncreamentRK4,IncreamentRK4_unsteady
  use DPLUR,             only: DPLUR_Solver
  use Krylov_SubSpace,   only: GMRES_iteration,Gmres_SF_Solver,validate_solver_options
  use Monitor,           only: Output_Brief_Information,open_transient_timing,write_transient_timing
  use Monitor,           only: phase_sampling_window,start_phase_sampling,phase_sample_due,finish_phase_sampling
  use SF_CFD_Global,     only: P,T,ShockV,Phase_Sample_Periods
  use SF_CFD_Global,only:Time_new,Pert_Type,StepsOutputScreen
  use Monitor,only:sync_timing,configure_timing
  use, intrinsic::ieee_arithmetic,only:ieee_is_finite
  use Transient_Checkpoint, only: restore_transient_checkpoint
  use OutputParaView,    only: Output_Results
  use SF_LNS,            only: LNS_Solver
  implicit none
  integer :: clock_unit,last_timed_step,samples_written
  character(32) :: job_id
  character(64) :: steady_timing_file
  real(8), intent(in) :: time_origin
  logical, intent(in) :: phase_locked
  real(8) :: step_started,elapsed
  real(8) :: stamp(0:2),wall(2),slow(2)
  integer :: ix,iy,iz
  logical :: save_sample
  type(phase_sampling_window) :: periodic_window
  last_timed_step=0
  call validate_solver_options
  if(Steady_Run_Mode==0)call configure_timing
  if(AnalysisType==Steady_NS_Analysis.or.AnalysisType==Unsteady_NS_Analysis)then
    if(IF_FixedDeltaTime==1)then
      if(.not.ieee_is_finite(FixedDeltaTime).or.FixedDeltaTime<=0.d0)then
        if(MyId==0)write(*,*) "FixedDeltaTime must be finite and positive"
        call MPI_Abort(MPI_COMM_WORLD,80,ierr)
      endif
    endif
    if(AnalysisType==Unsteady_NS_Analysis)then
      if(Pert_Type<1.or.Pert_Type>4)then
        if(MyId==0)write(*,*) "Unsteady RK4 requires Pert_Type=1..4"
        call MPI_Abort(MPI_COMM_WORLD,80,ierr)
      endif
    endif
  endif
  if(IF_FixedDeltaTime==2.and.(AnalysisType/=Steady_NS_Analysis.or. &
      Select_Kind_Solver/=RK4_Methods.or.ModelType/=1))then
    if(MyId==0)write(*,*) "IF_FixedDeltaTime=2 requires steady RK4, ModelType=1"
    call MPI_Abort(MPI_COMM_WORLD,80,ierr)
  endif
  ! Initialize the grid and the grid partition
  call Parallel_SplitXZ
  Time_new=0.d0
  Iteration_start=1_ik
  if(AnalysisType==Unsteady_NS_Analysis .and. IF_Continue_Calculate==1)call restore_transient_checkpoint(Iteration_start)
  ! Allocate memory for the variables
  call Initilize_SFSolver
  ! Allocate memory for the parallel transfer
  call Parallel_Allocate
  call Initialize_Grid_For_Model
  if (ModelType == 1) then
    call Calculate_Jaco
    call Initial_Fields
  else
    call Singular_Calculate_Jaco
    call Singular_Initial_Fields
  endif

  ! Here we start the main Time loop
  if(MyId == 0.and.Steady_Run_Mode==0) then
    write(*,*)"=========================================================="
    write(*,*)"                                                          "
    write(*,*)" If your program takes more than 500 steps to reach a     "
    write(*,*)" steady state, you are probably doing something wrong.    "                      
    write(*,*)"                                                          "
    write(*,*)" Numerical Computation of Compressible and Viscous Flows  "
    write(*,*)"                                  - Robert W. MacCormack  "
    write(*,*)"                                                          "
    write(*,*)"=========================================================="
    write(*,*)"                    Start Time Loop                       "
  end if

  ! Select the kind analysis type for the solver
 SELECT CASE(AnalysisType)
 CASE(Steady_NS_Analysis) ! Steady Navier-Stokes Analysis
    if(Steady_Run_Mode/=0)then
      call MPI_Barrier(MPI_COMM_WORLD,ierr)
      stamp(0)=MPI_Wtime()
    else if(MyId==0)then
      call get_environment_variable('SLURM_JOB_ID',job_id)
      steady_timing_file='step_timing.csv'
      if(len_trim(job_id)>0)steady_timing_file='step_timing_'//trim(job_id)//'.csv'
      open(newunit=clock_unit,file=trim(steady_timing_file),status='new',action='write')
      write(clock_unit,'(a)') 'step,pseudo_dt,step_wall_s,accumulated_wall_s'
      flush(clock_unit)
    endif
    do Iteration=1_ik,TotalTimeSteps
      if(Steady_Run_Mode==0)step_started=MPI_Wtime()
      ! DPLUR also needs the local spectral radii and the implicit diagonal.
      if(IF_FixedDeltaTime==1.and.Select_Kind_Solver/=DPLUR_Methods)then
        DT0=FixedDeltaTime
        if(mod(Iteration-1,20*StepsOutputScreen)==0)call Calculate_CFL
      else
        call Calculate_TimeSteps(Iteration)
      endif
      select case(Select_Kind_Solver)
      case(RK4_Methods)
            call IncreamentRK4(reuse_geometry=Iteration>1_ik)
        if(ModelType==1)then
          call Calculate_Jaco
        else
          call Singular_Calculate_Jaco
        endif
        call Update_Variables
      case(DPLUR_Methods)
        call DPLUR_Solver(reuse_flux=Iteration>1_ik)
      case(GMRES_Methods)
        call GMRES_iteration(reuse_flux=Iteration>1_ik)
      end select
      if(Steady_Run_Mode==1)then
        if(mod(Iteration,StepsOutputScreen)==0)call Output_Brief_Information(Iteration,time_origin)
        if(Iteration==10)then
          call MPI_Barrier(MPI_COMM_WORLD,ierr)
          stamp(1)=MPI_Wtime()
        endif
        cycle
      endif
      call Output_Brief_Information(Iteration,time_origin)
      if(Steady_Run_Mode==2)then
        last_timed_step=Iteration
        if(IfConverge)exit
        cycle
      endif
      call OutputResults(Iteration)
      if(sync_timing.or.Iteration==TotalTimeSteps.or.IfConverge)call MPI_Barrier(MPI_COMM_WORLD,ierr)
      last_timed_step=Iteration
      if(MyId==0)then
        elapsed=MPI_Wtime()
        write(clock_unit,'(i0,3(",",es25.16))') Iteration,dT0,elapsed-step_started,elapsed-time_origin
        if(sync_timing.or.mod(Iteration,StepsOutputScreen)==0.or.IfConverge)flush(clock_unit)
      endif
      if(IfConverge)then
        if(MyId==0)write(*,*) 'Iteration has Converged at step ',Iteration
        exit
      endif
    enddo

    if(Steady_Run_Mode/=0)then
      call MPI_Barrier(MPI_COMM_WORLD,ierr)
      stamp(2)=MPI_Wtime()
      if(Steady_Run_Mode==2)stamp(1)=stamp(0)
      wall=stamp(2)-stamp(0:1)
      call MPI_Reduce(wall,slow,2,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
      ! Reject invalid states outside the timed region, before publishing any measurement.
      do iz=1,nz_local
        do ix=1,nx_local
          if(.not.ieee_is_finite(ShockH(ix,iz)).or.ShockH(ix,iz)<=0.or. &
             .not.ieee_is_finite(ShockV(ix,iz)))call MPI_Abort(MPI_COMM_WORLD,88,ierr)
        enddo
        do iy=1,Ny
          do ix=1,nx_local
            if(.not.all(ieee_is_finite(Ucons0(:,ix,iy,iz))).or.Ucons0(1,ix,iy,iz)<=0.or. &
               .not.ieee_is_finite(P(ix,iy,iz)).or.P(ix,iy,iz)<=0.or. &
               .not.ieee_is_finite(T(ix,iy,iz)).or.T(ix,iy,iz)<=0)call MPI_Abort(MPI_COMM_WORLD,88,ierr)
          enddo
        enddo
      enddo
      call MPI_Barrier(MPI_COMM_WORLD,ierr)
      if(MyId==0)then
        if(Steady_Run_Mode==1)then
          open(newunit=clock_unit,file='timing.txt',status='new',action='write')
          write(clock_unit,'(i0,2(1x,es25.16))') TotalTimeSteps,slow
        else
          open(newunit=clock_unit,file='convergence.txt',status='new',action='write')
          write(clock_unit,'(a,1x,i0,1x,es25.16)') trim(merge('CONVERGED ','STEP_LIMIT',IfConverge)),last_timed_step,slow(1)
        endif
        close(clock_unit)
      endif
      call Finilize_SFSolver
      return
    endif

 CASE(Unsteady_NS_Analysis) ! Unsteady Navier-Stokes Analysis
      if(phase_locked.and.IF_FixedDeltatime/=1)then
        if(MyId==0)write(*,*)'Phase_Locked UnSF requires IF_FixedDeltatime=1.'
        call MPI_Abort(MPI_COMM_WORLD,72,ierr)
      endif
      call start_phase_sampling(periodic_window,phase_locked,FixedDeltatime,Iteration_start,'RESU')
      call open_transient_timing('unsf',Iteration_start,TotalTimeSteps,clock_unit)
      samples_written=0
      Main_Time_LoopRK4_unsteady: do Iteration = Iteration_start, TotalTimeSteps     
         step_started=MPI_Wtime()

         IF(IF_FixedDeltatime == 1) THEN
             dT0 = FixedDeltatime
         ELSE
         ! Calculate the Time Steps, based on the CFL numbers
          call Calculate_TimeSteps(Iteration)
         END IF
          !write(*,*)dT0
         ! Here we have the time marching
          call IncreamentRK4_unsteady
          !call test_complete_flux
          call Calculate_Jaco
          call Update_Variables
          save_sample=phase_sample_due(periodic_window,Iteration,P,T,ShockV)
          if(save_sample)then
            if(phase_locked)then
              call write_standard_unsf_phase(Iteration,Time_new)
              samples_written=samples_written+1
            else
              call Calculate_Pert(Iteration)
            endif
          endif
          if(IF_FixedDeltaTime==1.and.mod(Iteration-1,20*StepsOutputScreen)==0)call Calculate_CFL
          call Output_Brief_Information(Iteration,time_origin)
          call OutputResultsAtSample(Iteration,save_sample.and..not.phase_locked)
          call write_transient_timing(clock_unit,Iteration,Time_new,dT0,step_started,time_origin)
          last_timed_step=Iteration
          if(samples_written==32_ik*Phase_Sample_Periods)exit Main_Time_LoopRK4_unsteady

    end do Main_Time_LoopRK4_unsteady
    call finish_phase_sampling(periodic_window,last_timed_step)
    if(MyId==0)close(clock_unit)
   
 CASE(LNS_Analysis) 
  ! Linearized Navier-Stokes Analysis
  ! In this case the linearized Navier-Stokes equations are solved
  ! also in the similar form as the Navier-Stokes equations, which
  ! means the conservation form of the equations are used.
  
  ! In linearized Navier-Stokes equations, we simulate the evolution
  ! of linearized perturbations of the flow field based on the solution
  ! of a fixed base flow. 

  call LNS_Solver(time_origin,phase_locked)

  call MPI_Barrier(MPI_COMM_WORLD,ierr);
  
 CASE(HLNS_Analysis)! Harmonic Linearized Navier-Stokes Analysis
 
 END SELECT


  ! Output Final Results
  if(MyId == 0) then
    write(*,*)"=========================================================="
    write(*,*)"                                                          "
    write(*,*)" If your program takes more than 500 steps to reach a     "
    write(*,*)" steady state, you are probably doing something wrong.    "                      
    write(*,*)"                                                          "
    write(*,*)" Numerical Computation of Compressible and Viscous Flows  "
    write(*,*)"                                  - Robert W. MacCormack  "
    write(*,*)"                                                          "
    write(*,*)"=========================================================="
    write(*,*)"                    End Time Loop                         "
    write(*,*)"                                                          "
    write(*,*)"              Output the final results                    "
  end if
  
  ! Save final steady state even if convergence occurs between periodic exports.
  if(AnalysisType == Steady_NS_Analysis) then
    if(last_timed_step==0.or.mod(last_timed_step,StepsWriteData)/=0)call OutputResults(0_ik)
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    if(MyId==0)then
      close(clock_unit)
      write(*,'(a,1x,i0,1x,es25.16)') 'STEADY_TIMING_FINISH',last_timed_step,MPI_Wtime()-time_origin
    endif
  endif

  ! Deallocate memory for the variables
  
  if( MyId == 0 ) then
    write(*,*)"=========================================================="
    write(*,*)"                                                          "
    write(*,*)"            Deallocate memory for the variables           "
    write(*,*)"                                                          "
    write(*,*)"=========================================================="
  end if

  call Finilize_SFSolver

  if( MyId == 0 ) then
    write(*,*)"=========================================================="
    write(*,*)"                                                          "
    write(*,*)"              Deallocate MPI Environment                  "
    write(*,*)"                                                          "
    write(*,*)"=========================================================="
  end if
  ! Finalize the mpi


end subroutine LastFit_standard
