program LastFit1
  use MPI_Global, only: Parallel_Initilize, Parallel_Finalize, MPI_Wtime,MyId,MPI_Abort,MPI_Barrier,MPI_COMM_WORLD,ierr
  use SF_CFD_Global, only: ModelType,AnalysisType,Phase_Locked,flow_results_directory
  use SF_Constant, only: Unsteady_NS_Analysis,LNS_Analysis
  use Directory_Utils, only: ensure_directory_exists
  implicit none
  real(8) :: start_time, phase_reference_length
  integer :: directory_status
  character(12) :: result_dir

  call Parallel_Initilize
  start_time=MPI_Wtime()
  call Read_Para(phase_locked,phase_reference_length)
  if(MyId==0)then
    result_dir=flow_results_directory()
    call ensure_directory_exists(trim(result_dir),directory_status)
    if(directory_status/=0)call MPI_Abort(MPI_COMM_WORLD,74,ierr)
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
  logical :: save_sample
  type(phase_sampling_window) :: periodic_window
  last_timed_step=0
  call validate_solver_options
  if(IF_FixedDeltaTime==2.and.(AnalysisType/=Steady_NS_Analysis.or. &
      Select_Kind_Solver/=RK4_Methods.or.ModelType/=1))then
    if(MyId==0)write(*,*) "IF_FixedDeltaTime=2 requires steady RK4, ModelType=1"
    call MPI_Abort(MPI_COMM_WORLD,80,ierr)
  endif
  ! Initialize the grid and the grid partition
  call Parallel_SplitXZ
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
    write(*,*)"                    Start Time Loop                       "
  end if

  ! Select the kind analysis type for the solver
 SELECT CASE(AnalysisType)
 CASE(Steady_NS_Analysis) ! Steady Navier-Stokes Analysis
    if(MyId==0)then
      call get_environment_variable('SLURM_JOB_ID',job_id)
      steady_timing_file='step_timing.csv'
      if(len_trim(job_id)>0)steady_timing_file='step_timing_'//trim(job_id)//'.csv'
      open(newunit=clock_unit,file=trim(steady_timing_file),status='new',action='write')
      write(clock_unit,'(a)') 'step,pseudo_dt,step_wall_s,accumulated_wall_s'
      flush(clock_unit)
    endif
    ! In order to improve the performance, we can use the select case
    ! outside the time loop
  SELECT CASE(Select_Kind_Solver)
   CASE( RK4_Methods )
    ! Time loop
    Main_Time_LoopRK4: do Iteration = 1_ik, TotalTimeSteps
          step_started=MPI_Wtime()
         ! Calculate the Time Steps, based on the CFL numbers
           IF(IF_FixedDeltatime == 1) THEN
             dT0 = FixedDeltatime
         ELSE
         ! Calculate the Time Steps, based on the CFL numbers
          call Calculate_TimeSteps(Iteration)
         END IF
         ! Here we have the time marching
          call IncreamentRK4
          !call test_complete_flux
          if(ModelType == 1) then
              call Calculate_Jaco
          else
              call Singular_Calculate_Jaco
          endif
          
          call Update_Variables
          call Output_Brief_Information(Iteration,time_origin)
          call OutputResults(Iteration)
          call MPI_Barrier(MPI_COMM_WORLD,ierr)
          last_timed_step=Iteration
          if(MyId==0)then
            elapsed=MPI_Wtime()
            write(clock_unit,'(i0,3(",",es25.16))') Iteration,dT0,elapsed-step_started,elapsed-time_origin
            flush(clock_unit)
          endif
          !PAUSE
         ! Check the convergence
         If(IfConverge) then
          if(MyId == 0 ) then
           WRITE(*,*)
           WRITE(*,*)
           WRITE(*,"(' Iteration has Converged at step ',I9,'.')") Iteration
           WRITE(*,*)
           WRITE(*,*)
          endif
           CALL MPI_Barrier(MPI_COMM_WORLD,ierr);
           EXIT Main_Time_LoopRK4
         endif
    end do Main_Time_LoopRK4
    
   CASE( DPLUR_Methods )
    ! Implicit methods need more variables
    !  call Calculate_Jaco_Implicit
    ! Time loop
    Main_Time_LoopDPLUR: do Iteration = 1_ik, TotalTimeSteps
          step_started=MPI_Wtime()
         ! Calculate the Time Steps, based on the CFL numbers
          call Calculate_TimeSteps(Iteration)
         ! Here we have the time marching 
          call DPLUR_Solver

          call Output_Brief_Information(Iteration,time_origin)
          call OutputResults(Iteration)
          call MPI_Barrier(MPI_COMM_WORLD,ierr)
          last_timed_step=Iteration
          if(MyId==0)then
            elapsed=MPI_Wtime()
            write(clock_unit,'(i0,3(",",es25.16))') Iteration,dT0,elapsed-step_started,elapsed-time_origin
            flush(clock_unit)
          endif

         ! Check the convergence
         If(IfConverge) then
          if(MyId == 0 ) then
           WRITE(*,*)
           WRITE(*,*)
           WRITE(*,"(' Iteration has Converged at step ',I9,'.')") Iteration
           WRITE(*,*)
           WRITE(*,*)
          endif
           CALL MPI_Barrier(MPI_COMM_WORLD,ierr);
           EXIT Main_Time_LoopDPLUR
         endif
          
    end do Main_Time_LoopDPLUR

   CASE( GMRES_Methods )
    ! Time loop
    Main_Time_LoopGMRES: do Iteration = 1_ik, TotalTimeSteps
          step_started=MPI_Wtime()
         ! Calculate the Time Steps, based on the CFL numbers
          call Calculate_TimeSteps(Iteration)
         ! Here we have the time marching
           call GMRES_iteration
         ! call Gmres_SF_Solver

          call Output_Brief_Information(Iteration,time_origin)
          call OutputResults(Iteration)
          call MPI_Barrier(MPI_COMM_WORLD,ierr)
          last_timed_step=Iteration
          if(MyId==0)then
            elapsed=MPI_Wtime()
            write(clock_unit,'(i0,3(",",es25.16))') Iteration,dT0,elapsed-step_started,elapsed-time_origin
            flush(clock_unit)
          endif

         ! Check the convergence
         If(IfConverge) then
          if(MyId == 0 ) then
           WRITE(*,*)
           WRITE(*,*)
           WRITE(*,"(' Iteration has Converged at step ',I9,'.')") Iteration
           WRITE(*,*)
           WRITE(*,*)
          endif
           CALL MPI_Barrier(MPI_COMM_WORLD,ierr);
           EXIT Main_Time_LoopGMRES
         endif
       
    end do Main_Time_LoopGMRES


   END SELECT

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
              call write_standard_unsf_phase(Iteration,Iteration*dT0)
              samples_written=samples_written+1
            else
              call Calculate_Pert(Iteration)
            endif
          endif
          call Calculate_CFL
          call Output_Brief_Information(Iteration,time_origin)
          call OutputResultsAtSample(Iteration,save_sample.and..not.phase_locked)
          call write_transient_timing(clock_unit,Iteration,Iteration*dT0,dT0,step_started,time_origin)
          last_timed_step=Iteration
          if(samples_written==32_ik*Phase_Sample_Periods)exit Main_Time_LoopRK4_unsteady

         ! Check the convergence
         If(IfConverge) then
          if(MyId == 0 ) then
           WRITE(*,*)
           WRITE(*,*)
           WRITE(*,"(' Iteration has Converged at step ',I9,'.')") Iteration
           WRITE(*,*)
           WRITE(*,*)
          endif
           CALL MPI_Barrier(MPI_COMM_WORLD,ierr);
           EXIT Main_Time_LoopRK4_unsteady
         endif 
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
    call OutputResults(0_ik)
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
