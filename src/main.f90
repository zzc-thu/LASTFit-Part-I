! LastFit - main.f90
program LastFit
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
  if(MyId==0)then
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
end program LastFit

subroutine LastFit_standard(time_origin,phase_locked)
  use SF_CFD_Global,only:ShockH,Ucons0,nx_local,ny,nz_local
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
  use Monitor,only:sync_timing,configure_timing,open_timing_csv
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
  real(8) :: steady_start,wall,slow
  integer :: ix,iy,iz
  logical :: save_sample
  type(phase_sampling_window) :: periodic_window
  last_timed_step=0
  call validate_solver_options
  call configure_timing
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
      steady_timing_file='step_timing'
      if(len_trim(job_id)>0)steady_timing_file='step_timing_'//trim(job_id)
      call open_timing_csv(steady_timing_file,clock_unit)
      write(clock_unit,'(a)') 'step,pseudo_dt,step_wall_s,accumulated_wall_s'
      flush(clock_unit)
    endif
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    steady_start=MPI_Wtime()
    do Iteration=1_ik,TotalTimeSteps
      step_started=MPI_Wtime()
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
      call Output_Brief_Information(Iteration,time_origin)
      if(ModelType==2.or.ModelType==4)then
        if(Iteration==1.or.mod(Iteration,StepsOutputScreen)==0.or.Iteration==TotalTimeSteps.or.IfConverge)then
          call sf_monitor_nyquist(Iteration)
          if(ModelType==2)call sf_monitor_pole(Iteration)
          if(Select_Kind_Solver==GMRES_Methods)call sf_check_steady_geometry(Iteration)
        endif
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

    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    wall=MPI_Wtime()-steady_start
    call MPI_Reduce(wall,slow,1,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
    if(ModelType==1)then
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
    endif
    call MPI_Barrier(MPI_COMM_WORLD,ierr)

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
      open(newunit=clock_unit,file='convergence.txt',status='replace',action='write')
      write(clock_unit,'(a,1x,i0,1x,es25.16)') trim(merge('CONVERGED ','STEP_LIMIT',IfConverge)),last_timed_step,slow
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

! Track physical azimuthal harmonics separately from non-regular
! m=1 behavior. Only observe the solution, never modify H or V.
subroutine sf_monitor_pole(step)
use mpi
use MPI_Global,only:npx,npz,myid,i_offset,k_offset
use SF_CFD_Global,only:shockh,shockv,nx_local,nz_local,nz
use SF_Constant,only:ik
implicit none
integer(ik),intent(in)::step
integer i,k,j,ier,iu,m,l
real(8) a(2,3,2,2),b(2,3,2,2),theta,ph(2)
a=0.d0
do k=1,nz_local
 theta=2.d0*acos(-1.d0)*dble(k_offset(npz)+k-2)/dble(nz)
 do i=1,nx_local
  j=i_offset(npx)+i-1
  if(j>2)cycle
  do m=1,3
   ph=[cos(m*theta),sin(m*theta)]/dble(nz)
   a(:,m,j,1)=a(:,m,j,1)+ph*shockh(i,k)
   a(:,m,j,2)=a(:,m,j,2)+ph*shockv(i,k)
  enddo
 enddo
enddo
call MPI_Reduce(a,b,size(a),MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ier)
if(myid==0)then
 open(newunit=iu,file='pole.dat',status='unknown',position='append')
 write(iu,'(i10,8(1x,es22.13))') step,((norm2(b(:,m,1,l)),m=1,3),norm2(b(:,1,1,l)-b(:,1,2,l)/3.d0),l=1,2)
 close(iu)
endif
end subroutine sf_monitor_pole

subroutine sf_monitor_nyquist(step)
 use mpi
 use MPI_Global, only: npx,npz,myid,i_offset,k_offset
 use SF_CFD_Global, only: shockh,shockv,nx_local,nz_local,nx,nz
 use SF_Constant, only: ik
 implicit none
 integer(ik),intent(in)::step
 integer i,k,j,ier,unit0
 real(8) a(nx,2),b(nx,2),sg
 if(mod(nz,2)/=0)return
 a=0.d0
 do k=1,nz_local
   sg=(-1.d0)**(k_offset(npz)+k-2)/dble(nz)
   do i=1,nx_local
     j=i_offset(npx)+i-1
     a(j,1)=a(j,1)+sg*shockh(i,k)
     a(j,2)=a(j,2)+sg*shockv(i,k)
   enddo
 enddo
 call MPI_Reduce(a,b,2*nx,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ier)
 if(myid==0)then
   open(newunit=unit0,file='nyquist.dat',status='unknown',position='append')
   write(unit0,'(i10,2(1x,es22.13,1x,i3))')step,maxval(abs(b(:,1))),maxloc(abs(b(:,1)),1), &
       maxval(abs(b(:,2))),maxloc(abs(b(:,2)),1)
   close(unit0)
 endif
end subroutine

! Diagnostics of the accepted steady state only. No correction or filtering.
subroutine sf_check_steady_geometry(step)
 use mpi
 use sf_cfd_global
 use mpi_global,only:myid
 use sf_constant,only:o=>overlap,ik
 use ieee_arithmetic,only:ieee_is_finite
 implicit none
 integer(ik),intent(in)::step
 integer m,n,ii,kk,l,d,pa,ier,iu
 real(8),dimension(1-o:nx_local+o,ny,1-o:nz_local+o)::f,df,r
 real(8) loc(14),worst(14),up(5),dn(5),nm(3),spd,delta0,qq(5)
real(8),allocatable,dimension(:,:,:,:)::unitx,unity,unitz,dc
 m=nx_local;n=nz_local
if((modeltype==2.or.modeltype==4).and.select_scheme==5)then
 allocate(dc(5,1-o:m+o,ny,1-o:n+o))
 allocate(unitx,unity,unitz,mold=dc)
 dc=0.d0;unitx=0.d0;unity=0.d0;unitz=0.d0
 unitx(1,:,:,:)=1.d0;unity(2,:,:,:)=1.d0;unitz(3,:,:,:)=1.d0
 call sf_ray_flux_split(m,ny,n,o,shockh,shockh,.false.,unitx,unity,unitz,dc)
endif
 loc=0.d0
 if(any(.not.ieee_is_finite(jaco(1:m,:,1:n))).or.any(jaco(1:m,:,1:n)<=0.d0) .or. &
    any(.not.ieee_is_finite(ucons0(:,1:m,:,1:n))).or.any(ucons0(1,1:m,:,1:n)<=0.d0).or. &
    any(.not.ieee_is_finite(p(1:m,:,1:n))).or.any(p(1:m,:,1:n)<=0.d0).or. &
    any(.not.ieee_is_finite(shockh(1:m,1:n))).or.any(shockh(1:m,1:n)<=0.d0).or. &
    any(.not.ieee_is_finite(shockv(1:m,1:n))))then
   write(*,*)'Nonphysical steady state, step,rank',step,myid
   call MPI_Abort(MPI_COMM_WORLD,88,ier)
 endif
 do l=1,4
  r=0
  if(l==4)r=invjacodt

  do d=1,3
   pa=merge(1,-1,d==1)
   select case(3*(l-1)+d)
   case(1)
    f=dxidx/jaco
   case(2)
    f=detadx/jaco
   case(3)
    f=dzetadx/jaco
   case(4)
    f=dxidy/jaco
   case(5)
    f=detady/jaco
   case(6)
    f=dzetady/jaco
   case(7)
    f=dxidz/jaco
   case(8)
    f=detadz/jaco
   case(9)
    f=dzetadz/jaco
   case(10)
    f=dxidt/jaco
   case(11)
    f=detadt/jaco
   case(12)
    f=dzetadt/jaco
   end select
   call sf_metric_grad(df,f,d,pa,2,m,ny,n,o)
   r(1:m,:,1:n)=r(1:m,:,1:n)+df(1:m,:,1:n)
  enddo
  if(l<=3.and.allocated(dc))r(1:m,:,1:n)=r(1:m,:,1:n)+dc(l,1:m,:,1:n)
 if(.not.all(ieee_is_finite(r(1:m,:,1:n))))call MPI_Abort(MPI_COMM_WORLD,90,ier)
  loc(l)=maxval(abs(r(1:m,:,1:n)))
 enddo
 loc(12)=-minval(1.d0/jaco(1:m,:,1:n))
 loc(13)=-huge(1.d0)
 loc(14)=-minval(p(1:m,:,1:n))
 up=[rho_inf,rho_inf*u_inf,rho_inf*v_inf,rho_inf*w_inf, &
     p_inf/(gamma-1.d0)+0.5d0*rho_inf*(u_inf**2+v_inf**2+w_inf**2)]
 do kk=1,n
 do ii=1,m
   nm=[detadx(ii,ny,kk),detady(ii,ny,kk),detadz(ii,ny,kk)]/nablaeta(ii,ny,kk)
   spd=-detadt(ii,ny,kk)/nablaeta(ii,ny,kk)
   delta0=dot_product(nm,up(2:4))/rho_inf-spd
   dn=ucons0(:,ii,ny,kk)
   qq=ale_jump_flux(dn)-ale_jump_flux(up)
   if(.not.all(ieee_is_finite(qq)).or..not.all(ieee_is_finite([shockvn(ii,kk), &
      shocknormalx(ii,kk),shocknormaly(ii,kk),shocknormalz(ii,kk)])))call MPI_Abort(MPI_COMM_WORLD,89,ier)
   loc(5:9)=max(loc(5:9),abs(qq))
   loc(10)=max(loc(10),abs(spd-shockvn(ii,kk)))
   loc(11)=max(loc(11),maxval(abs(nm-[shocknormalx(ii,kk),shocknormaly(ii,kk),shocknormalz(ii,kk)])))
   loc(13)=max(loc(13),-abs(delta0)*sqrt(rho_inf/(gamma*p_inf)))
 enddo
 enddo
 call MPI_Reduce(loc,worst,14,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ier)
 if(myid==0)then
   open(newunit=iu,file='geometry.dat',status='unknown',position='append')
   write(iu,'(i10,14(1x,es24.15))')step,worst(1:11),-worst(12:14)
   close(iu)
   ! Diagnostics only. Never modify the accepted solution on failure.
   if(.not.all(ieee_is_finite(worst)).or.maxval(worst(1:11))>1.d-10.or. &
       worst(12)>=0.d0.or.worst(13)>=-1.d0.or.worst(14)>=0.d0)then
     write(*,*)'Steady geometry/RH check failed. See geometry.dat at step',step
     call MPI_Abort(MPI_COMM_WORLD,91,ier)
   endif
 endif
contains
 function ale_jump_flux(q0)result(fl)
  real(8),intent(in)::q0(5)
  real(8) fl(5),un0,p0
  un0=dot_product(nm,q0(2:4))/q0(1)
  p0=(gamma-1.d0)*(q0(5)-0.5d0*sum(q0(2:4)**2)/q0(1))
  fl=(un0-spd)*q0
  fl(2:4)=fl(2:4)+p0*nm
  fl(5)=fl(5)+p0*un0
 end function
end subroutine

