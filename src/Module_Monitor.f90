! LastFit - Module_Monitor.f90
Module Monitor
! This module contain all the information that has 
! been used to monitoring the residuals of the 
! present shock fitting solver        
  ! basic variables
  use SF_Constant,  only: ik,rk
  use SF_CFD_Global,only: nx_local,Ny,nz_local,StepsOutputScreen,&
                          AVE_RES_Rho,AVE_RES_RhoE

  use mpi
  use MPI_GLOBAL,   only: MyId,NumProcess,ierr
  ! arrays and matrix variables
  use SF_CFD_Global,only: dUcons,dShockH,dShockV
  ! subs and functions
  implicit none

  logical,protected :: sync_timing=.false.
  integer,private :: timing_last_step
  integer, parameter, private :: phase_count=32, phase_probe_count=27
  type :: phase_sampling_window
    private
    logical :: enabled=.false., have_previous=.false.
    integer(ik) :: slots=0, comparisons=0, first_sample=-1
    integer :: unit=0
    real(rk) :: trace(phase_probe_count,phase_count)=0.d0
    real(rk) :: previous(phase_probe_count,phase_count)=0.d0
  end type phase_sampling_window

    contains
   subroutine start_phase_sampling(window,enabled,dt,first_step,result_dir)
     use SF_CFD_Global, only: k_infty,C_inf,StepsWriteData,Phase_Start_Period
     use MPI_Global, only: MPI_Abort
     use,intrinsic::ieee_arithmetic,only:ieee_is_finite
     type(phase_sampling_window), intent(out) :: window
     logical, intent(in) :: enabled
     real(rk), intent(in) :: dt
     integer(ik), intent(in) :: first_step
     character(*), intent(in) :: result_dir
     real(rk) :: interval_ratio
     character(128) :: filename

     window%enabled=enabled
     if(.not.enabled)return
     if(Phase_Start_Period>0) window%first_sample=Phase_Start_Period*phase_count*StepsWriteData
     interval_ratio=abs(k_infty*C_inf)*dt*StepsWriteData*phase_count/(2.d0*acos(-1.d0))
     if(dt<=0.d0.or.StepsWriteData<1.or..not.ieee_is_finite(interval_ratio).or.abs(interval_ratio-1.d0)>1.d-12)then
       if(MyId==0)write(*,*)'Phase_Locked requires fixed dt and 32 equally spaced phases per incident period.'
       call MPI_Abort(MPI_COMM_WORLD,72,ierr)
     endif
     if(MyId==0)then
       write(filename,'(a,a,i9.9,a)') trim(result_dir),'/phase_sampling_from_',first_step-1,'.csv'
       open(newunit=window%unit,file=trim(filename),status='replace',action='write')
       write(window%unit,'(a)')'event,step,maximum_cycle_change,consecutive_matches'
       if(window%first_sample>=0)write(window%unit,'(a,i0,a)')'fixed_start,',window%first_sample,',,'
       flush(window%unit)
     endif
   end subroutine start_phase_sampling

   logical function phase_sample_due(window,step,pressure,temperature,shock_velocity) result(sample)
     use SF_Constant, only: overlap
     use SF_CFD_Global, only: Nx,Nz,P_inf,epsilon,StepsWriteData,Phase_Stable_Matches,Phase_Sample_Periods
     use MPI_Global, only: npx,npz,I_offset,K_offset
     use,intrinsic::ieee_arithmetic,only:ieee_is_finite
     type(phase_sampling_window), intent(inout) :: window
     integer(ik), intent(in) :: step
     real(rk), intent(in) :: pressure(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
     real(rk), intent(in) :: temperature(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
     real(rk), intent(in) :: shock_velocity(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
     integer :: i,k,ix,kz,probe,slot,j
     real(rk) :: local(phase_probe_count),observed(phase_probe_count),reference,change,signal

     sample=.false.
     if(mod(step,StepsWriteData)/=0)return
     if(.not.window%enabled)then
       sample=.true.
       return
     endif
     if(window%first_sample>=0.and.step>=window%first_sample)then
       sample=(step-window%first_sample)/StepsWriteData<phase_count*Phase_Sample_Periods
       if(sample.and.MyId==0)then
         write(window%unit,'(a,i0,a,i0)')'sample,',step,',,',window%comparisons
         flush(window%unit)
       endif
       return
     endif

     slot=mod(step/StepsWriteData,phase_count)+1
     if(slot==1)window%slots=0
     local=0.d0
     do ix=1,3
       i=1+nint(real(Nx-1,rk)*ix/4.d0)-I_offset(npx)+1
       if(i<1.or.i>nx_local)cycle
       do kz=1,3
         k=1+nint(real(Nz-1,rk)*(kz-1)/4.d0)-K_offset(npz)+1
         if(k<1.or.k>nz_local)cycle
         probe=3*((ix-1)*3+kz-1)
         local(probe+1)=pressure(i,1,k)/P_inf
         local(probe+2)=temperature(i,max(2,ny/4),k)
         local(probe+3)=shock_velocity(i,k)
       enddo
     enddo
     call MPI_Allreduce(local,observed,phase_probe_count,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
     window%trace(:,slot)=observed
     window%slots=window%slots+1
     if(slot/=phase_count.or.window%slots/=phase_count)return
     if(window%have_previous)then
       signal=0.d0
       change=0.d0
       do j=1,phase_probe_count
         reference=norm2(window%previous(j,:)-sum(window%previous(j,:))/phase_count)
         signal=max(signal,reference)
         reference=max(reference,1.d-5*abs(epsilon),1.d-12)
         change=max(change,norm2(window%trace(j,:)-window%previous(j,:))/reference)
       enddo
       if(all(ieee_is_finite(window%trace)).and.all(ieee_is_finite(window%previous)).and. &
          change<=.01d0.and.signal>=max(1.d-3*abs(epsilon),1.d-12))then
         window%comparisons=window%comparisons+1
       else
         window%comparisons=0
       endif
       if(MyId==0)write(window%unit,'(a,i0,a,es15.7,a,i0)') 'cycle,',step,',',change,',',window%comparisons
       if(window%first_sample<0.and.window%comparisons>=Phase_Stable_Matches)then
         window%first_sample=step+StepsWriteData
         if(MyId==0)write(window%unit,'(a,i0,a,i0)')'sampling_enabled,',window%first_sample,',,',window%comparisons
       endif
       if(MyId==0)flush(window%unit)
     endif
     window%previous=window%trace
     window%have_previous=.true.
   end function phase_sample_due

   subroutine finish_phase_sampling(window,step)
     type(phase_sampling_window), intent(inout) :: window
     integer(ik), intent(in) :: step
     if(.not.window%enabled.or.MyId/=0)return
     if(window%first_sample<0.or.step<window%first_sample)then
       write(window%unit,'(a,i0,a,i0)')'no_periodic_samples,',step,',,',window%comparisons
     endif
     close(window%unit)
   end subroutine finish_phase_sampling

   subroutine configure_timing()
     use MPI_Global,only:MPI_LOGICAL
     character(16)::setting
     if(MyId==0)then
       call get_environment_variable('LASTFIT_SYNC_TIMING',setting)
       sync_timing=trim(setting)=='1'
     endif
     call MPI_Bcast(sync_timing,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
   end subroutine

   ! Rank zero owns the timing log. Retried jobs can reuse the same step
   ! range and scheduler ID. Keep the measurements from each attempt.
   subroutine open_timing_csv(stem,unit)
     character(*), intent(in) :: stem
     integer, intent(out) :: unit
     character(len(stem)+32) :: filename
     logical :: exists
     integer :: attempt

     filename=trim(stem)//'.csv'
     attempt=0
     do
       inquire(file=trim(filename),exist=exists)
       if(.not.exists)exit
       attempt=attempt+1
       write(filename,'(a,i0,a)')trim(stem)//'_retry_',attempt,'.csv'
     enddo
     open(newunit=unit,file=trim(filename),status='new',action='write')
   end subroutine open_timing_csv

   subroutine open_transient_timing(method,first_step,last_step,unit)
     character(*), intent(in) :: method
     integer(ik), intent(in) :: first_step,last_step
     integer, intent(out) :: unit
     character(100) :: filename

     timing_last_step=last_step
     unit=0
     if(MyId/=0)return
     write(filename,'(a,a,i9.9,a,i9.9)') method,'_step_timing_from_',first_step-1,'_through_',last_step
     call open_timing_csv(filename,unit)
     write(unit,'(a)') 'step,solver_time,solver_dt,step_wall_s,wall_from_start_s'
     flush(unit)
   end subroutine open_transient_timing

   subroutine write_transient_timing(unit,step,solver_time,dt,step_started,time_origin)
     use MPI_Global, only: MPI_Barrier,MPI_Wtime
     integer, intent(in) :: unit
     integer(ik), intent(in) :: step
     real(rk), intent(in) :: solver_time,dt,step_started,time_origin
     real(rk) :: step_end

     if(NumProcess>1.and.(sync_timing.or.step==timing_last_step))call MPI_Barrier(MPI_COMM_WORLD,ierr)
     if(MyId/=0)return
     step_end=MPI_Wtime()
     write(unit,'(i0,4(",",es25.16))') step,solver_time,dt,step_end-step_started,step_end-time_origin
     if(sync_timing.or.mod(step,StepsOutputScreen)==0.or.step==timing_last_step)flush(unit)
   end subroutine write_transient_timing
   
   subroutine Output_Brief_Information(Iter,time_origin)
     use SF_Constant,only:Converge_Tol,Steady_NS_Analysis,RK4_Methods
     use SF_CFD_Global,only:Nx,Nz,CFL,DT0,IfConverge,AnalysisType,Select_Kind_Solver, &
                            dUcons0,ShockV,ShockAc,krylov_i_first,krylov_i_last
     use MPI_Global,only:MPI_Abort
     integer(ik),intent(in)::Iter
     real(rk),intent(in)::time_origin
     real(rk)::local_stats(4),averages(4),points,peak,rhs_peak
     ! Absolute, nondimensional RHS guard against tiny pseudo-steps.
     real(rk),parameter::rhs_tol=sqrt(spacing(1.0_rk))

     IfConverge=.false.
     if(AnalysisType==Steady_NS_Analysis)then
       peak=global_peak(dUcons(:,1:nx_local,2:Ny-1,1:nz_local), &
                        dShockH(1:nx_local,1:nz_local),dShockV(1:nx_local,1:nz_local))
       if(peak<Converge_Tol)then
         ! Implicit steps already evaluated the accepted state. RK stage 4 is a trial.
         if(Select_Kind_Solver==RK4_Methods)call sf_stage_core(.true.)
         rhs_peak=global_peak(dUcons0(:,krylov_i_first:krylov_i_last,2:Ny-1,1:nz_local), &
                              ShockV(1:nx_local,1:nz_local),ShockAc(1:nx_local,1:nz_local))
         IfConverge=rhs_peak<=rhs_tol
         if(IfConverge.and.MyId==0) &
           write(*,'(a,i0,a,es24.16,a,es24.16)') 'Accepted step=',Iter,' max increment=',peak,' max RHS=',rhs_peak
         if(.not.IfConverge.and.MyId==0.and.(Iter==1.or.mod(Iter,StepsOutputScreen)==0)) &
           write(*,'(a,es14.6,a,es14.6)')'Steady max increment=',peak,' max RHS=',rhs_peak
       endif
     endif

     ! Keep the per-step stop test above. Reduce the display statistics only when needed.
     if(mod(Iter,StepsOutputScreen)/=0.and. &
        mod(Iter-1_ik,20_ik*StepsOutputScreen)/=0)return
     averages=0.d0
     if(mod(Iter,StepsOutputScreen)==0)then
       local_stats(1)=sum(abs(dUcons(1,1:nx_local,2:Ny-1,1:nz_local)))
       local_stats(2)=sum(abs(dUcons(5,1:nx_local,2:Ny-1,1:nz_local)))
       local_stats(3)=sum(dShockH(1:nx_local,1:nz_local)**2)
       local_stats(4)=sum(dShockV(1:nx_local,1:nz_local)**2)
       call MPI_Allreduce(local_stats,averages,4,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
       points=real(Nx,rk)*real(Nz,rk)
       averages(1:2)=averages(1:2)/(points*(Ny-2))
       averages(3:4)=sqrt(averages(3:4)/points)
       AVE_RES_Rho=averages(1)
       AVE_RES_RhoE=averages(2)
     endif
     call Write_Brief_Information(Iter,CFL,DT0,averages,time_origin)
   contains
     function global_peak(flow,height,velocity) result(value)
       use, intrinsic::ieee_arithmetic,only:ieee_is_finite
       real(rk),intent(in)::flow(:,:,:,:),height(:,:),velocity(:,:)
       real(rk)::value,local
       local=max(maxval(abs(flow)),maxval(abs(height)),maxval(abs(velocity)))
       if(.not.all(ieee_is_finite(flow)).or..not.all(ieee_is_finite(height)).or. &
          .not.all(ieee_is_finite(velocity)))local=huge(local)
       call MPI_Allreduce(local,value,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
       if(value==huge(value))then
         if(MyId==0)write(*,*)'Nonfinite steady update or residual at step ',Iter
         call MPI_Abort(MPI_COMM_WORLD,83,ierr)
       endif
     end function
   end subroutine Output_Brief_Information

   subroutine Write_Brief_Information(Iter,CFL,DT0,averages,time_origin)
     use, intrinsic :: iso_fortran_env, only: output_unit
     use MPI_Global, only: MPI_Wtime
     use SF_Constant, only: Steady_NS_Analysis
     use SF_CFD_Global, only: AnalysisType
     integer(ik), intent(in) :: Iter
     real(rk), intent(in) :: CFL,DT0,averages(4)
     real(rk), intent(in) :: time_origin

     if(MyId/=0)return
     if(mod(Iter-1_ik,20_ik*StepsOutputScreen)==0)then
       write(*,*)
       write(*,*)
       write(*,*)
       write(*,'(a,f12.5,a,es12.5,a,es14.6)') "    CFL  =  ",CFL,",    TimeStep DT0 =  ",DT0, &
                                                    ",    Total_time (s) =  ",MPI_Wtime()-time_origin
       write(*,*)
       write(*,'(a)')"========================================================================================="
       write(*,'(a)')"   Its   |   Ave Rho Res   |   Ave RhoE Res   |   Ave ShockH Res   |   Ave ShockV Res   |"
     endif
     if(mod(Iter,StepsOutputScreen)==0)then
       if(AnalysisType==Steady_NS_Analysis)then
         ! Preserve the precision needed to compare different MPI layouts.
         write(*,'(i8,4(1x,es23.15))')Iter,averages
       else
         write(*,34274)Iter,averages
       endif
     endif
     if(mod(Iter,20_ik*StepsOutputScreen)==0)then
       write(*,'(a)')"========================================================================================="
     endif
     if(mod(Iter,StepsOutputScreen)==0.or.mod(Iter-1_ik,20_ik*StepsOutputScreen)==0)flush(output_unit)
34274 FORMAT(I8,2X,2(e14.4,5X),2X,e14.4,7X,e14.4)
   end subroutine Write_Brief_Information

   real(rk) function solver_time_scale_s(reference_length_m) result(scale)
     use SF_CFD_Global, only: Mach_Ref,Gamma,Te_Ref
     real(rk), intent(in) :: reference_length_m
     real(rk), parameter :: gas_constant_air=287.05_rk
     scale=reference_length_m/(Mach_Ref*sqrt(Gamma*gas_constant_air*Te_Ref))
   end function solver_time_scale_s
   
   subroutine Output_Detailed_Information
     ! Output the detailed information for all residuals
     implicit none
     
   end subroutine
    
END Module Monitor
