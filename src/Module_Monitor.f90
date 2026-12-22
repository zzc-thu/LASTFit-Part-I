Module Monitor
! This module contain all the information that has 
! been used to monitoring the residuals of the 
! present shock fitting solver        
  ! basic variables
  use SF_Constant,  only: ik,rk
  use SF_CFD_Global,only: nx_local,Ny,nz_local,StepsOutputScreen,&
                          AVE_RES_Rho,AVE_RES_RhoU,AVE_RES_RhoV,AVE_RES_RhoW,AVE_RES_RhoE

  use MPI_GLOBAL,   only: MPI_COMM_WORLD,MPI_DOUBLE_PRECISION,MyId,NumProcess,ierr,&
                          MPI_MAX,MPI_MIN,MPI_SUM
  ! arrays and matrix variables
  use SF_CFD_Global,only: dUcons,dShockH,dShockV
  ! subs and functions
  implicit none

  ! Define the Max and Min Residuals of the present variables
  ! Rho,RhoU,RhoV,RhoW,RhoE,ShockH,ShockV  
  real( kind = rk )::MaxRhoResidual,MaxRhoUResidual,MaxRhoVResidual,MaxRhoWResidual,MaxRhoEResidual
  real( kind = rk )::MinRhoResidual,MinRhoUResidual,MinRhoVResidual,MinRhoWResidual,MinRhoEResidual
  real( kind = rk )::AveRhoResidual,AveRhoUResidual,AveRhoVResidual,AveRhoWResidual,AveRhoEResidual
  real( kind = rk )::MaxShockHResidual,MaxShcokVResidual
  real( kind = rk )::MinShockHResidual,MinShockVResidual
  real( kind = rk )::AveShockHResidual,AveShockVResidual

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
     use SF_CFD_Global, only: k_infty,C_inf,StepsWriteData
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
     interval_ratio=abs(k_infty*C_inf)*dt*StepsWriteData*phase_count/(2.d0*acos(-1.d0))
     if(dt<=0.d0.or.StepsWriteData<1.or..not.ieee_is_finite(interval_ratio).or.abs(interval_ratio-1.d0)>1.d-12)then
       if(MyId==0)write(*,*)'Phase_Locked requires fixed dt and 32 equally spaced phases per incident period.'
       call MPI_Abort(MPI_COMM_WORLD,72,ierr)
     endif
     if(MyId==0)then
       write(filename,'(a,a,i9.9,a)') trim(result_dir),'/phase_sampling_from_',first_step-1,'.csv'
       open(newunit=window%unit,file=trim(filename),status='replace',action='write')
       write(window%unit,'(a)')'event,step,maximum_cycle_change,consecutive_matches'
       flush(window%unit)
     endif
   end subroutine start_phase_sampling

   logical function phase_sample_due(window,step,pressure,temperature,shock_velocity) result(sample)
     use SF_Constant, only: overlap
     use SF_CFD_Global, only: Nx,Nz,P_inf,epsilon,StepsWriteData,Phase_Stable_Matches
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
     if(window%first_sample>=0)then
       sample=step>=window%first_sample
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
       if(window%comparisons>=Phase_Stable_Matches)then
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

   subroutine open_transient_timing(method,first_step,last_step,unit)
     character(*), intent(in) :: method
     integer(ik), intent(in) :: first_step,last_step
     integer, intent(out) :: unit
     character(100) :: filename

     unit=0
     if(MyId/=0)return
     write(filename,'(a,a,i9.9,a,i9.9,a)') method,'_step_timing_from_',first_step-1,'_through_',last_step,'.csv'
     open(newunit=unit,file=trim(filename),status='replace',action='write')
     write(unit,'(a)') 'step,solver_time,solver_dt,step_wall_s,wall_from_start_s'
     flush(unit)
   end subroutine open_transient_timing

   subroutine write_transient_timing(unit,step,solver_time,dt,step_started,time_origin)
     use MPI_Global, only: MPI_Barrier,MPI_Wtime
     integer, intent(in) :: unit
     integer(ik), intent(in) :: step
     real(rk), intent(in) :: solver_time,dt,step_started,time_origin
     real(rk) :: step_end

     if(NumProcess>1)call MPI_Barrier(MPI_COMM_WORLD,ierr)
     if(MyId/=0)return
     step_end=MPI_Wtime()
     write(unit,'(i0,4(",",es25.16))') step,solver_time,dt,step_end-step_started,step_end-time_origin
     flush(unit)
   end subroutine write_transient_timing
   
   subroutine Output_Calculate_MinMaxAveResiduals
     use SF_CFD_Global,only: Nx,Nz,nx_local,Ny,nz_local,AVE_RES_Rho,AVE_RES_RhoE
     implicit none
     real( kind = rk )::ResidualRho, MaxRhoResidualLCL, MinRhoResidualLCL, AveRhoResidualLCL
     real( kind = rk )::ResidualRhoE,MaxRhoEResidualLCL,MinRhoEResidualLCL,AveRhoEResidualLCL
     real( kind = rk )::ResidualShockH,MaxShockHResidualLCL,MinShockHResidualLCL,AveShockHResidualLCL
     real( kind = rk )::ResidualShockV,MaxShockVResidualLCL,MinShockVResidualLCL,AveShockVResidualLCL
     integer(kind =ik)::ic,jc,kc,iVar
     real( kind = rk )::temp_NumPoints,temp_NumPointsSurf
     ! 边界处的变量更新由边界条件完全控制，因此，我们在这里，仅仅考虑内部计算区域中的变量变化
     ! 即计算对应的（1：nx_local，2:Ny-1，1:nz_local）的变量的残差
     ! Calculate the Max and Min Residuals of the present process     
     ! ==========================================================
     temp_NumPoints = REAL(Nx,rk)*REAL(Nz,rk)*REAL(Ny-2_ik,rk)
     temp_NumPointsSurf = REAL(Nx,rk)*REAL(Nz,rk)

     ResidualRho = 0.0_rk;
     iVar = 1_ik;
     do kc = 1,nz_local
      do jc = 2,Ny-1
       do ic = 1,nx_local
         ResidualRho  = ResidualRho  + abs(dUcons(iVar,ic,jc,kc));  
       enddo
      enddo
     enddo
     MaxRhoResidualLCL = MAXVAL(dUcons(iVar,1:nx_local,2:Ny-1,1:nz_local));
     MinRhoResidualLCL = MINVAL(dUcons(iVar,1:nx_local,2:Ny-1,1:nz_local));
     AveRhoResidualLCL = ResidualRho
     ! ==========================================================
     ! ==========================================================
     ResidualRhoE = 0.0_rk;
     iVar = 5_ik;
     do kc = 1,nz_local
      do jc = 2,Ny-1        
       do ic = 1,nx_local
         ResidualRhoE = ResidualRhoE + abs(dUcons(iVar,ic,jc,kc));  
       enddo
      enddo
     enddo
     MaxRhoEResidualLCL = MAXVAL(dUcons(iVar,1:nx_local,2:Ny-1,1:nz_local));
     MinRhoEResidualLCL = MINVAL(dUcons(iVar,1:nx_local,2:Ny-1,1:nz_local));
     AveRhoEResidualLCL = ResidualRhoE
     ! ==========================================================
     ResidualShockH = 0.0_rk;
     do kc = 1, nz_local
      do ic = 1, nx_local
       ResidualShockH = ResidualShockH + dShockH(ic,kc)*dShockH(ic,kc);     
      enddo
     enddo
     MaxShockHResidualLCL = MAXVAL(dShockH(1:nx_local,1:nz_local));
     MinShockHResidualLCL = MINVAL(dShockH(1:nx_local,1:nz_local));
     AveShockHResidualLCL = ResidualShockH
     ! ==========================================================
     ResidualShockV = 0.0_rk;
     do kc = 1, nz_local
      do ic = 1, nx_local
       ResidualShockV = ResidualShockV + dShockV(ic,kc)*dShockV(ic,kc);
      enddo
     enddo
     MaxShockVResidualLCL = MAXVAL(dShockV(1:nx_local,1:nz_local));
     MinShockVResidualLCL = MINVAL(dShockV(1:nx_local,1:nz_local));
     AveShockVResidualLCL = ResidualShockV
     
     call MPI_Barrier(MPI_COMM_WORLD,ierr);
     
     ! Get the global Max, Min and Ave Residuals
     call MPI_Allreduce(MaxRhoResidualLCL, MaxRhoResidual, 1_ik,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr);
     call MPI_Allreduce(MinRhoResidualLCL, MinRhoResidual, 1_ik,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr);
     call MPI_Allreduce(AveRhoResidualLCL, AveRhoResidual, 1_ik,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr);
     AveRhoResidual = AveRhoResidual/temp_NumPoints
     AVE_RES_Rho = AveRhoResidual;
     
     call MPI_Allreduce(MaxRhoEResidualLCL,MaxRhoEResidual,1_ik,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr);
     call MPI_Allreduce(MinRhoEResidualLCL,MinRhoEResidual,1_ik,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr);
     call MPI_Allreduce(AveRhoEResidualLCL,AveRhoEResidual,1_ik,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr);
     AveRhoEResidual = AveRhoEResidual/temp_NumPoints
     AVE_RES_RhoE = AveRhoEResidual;
     
     call MPI_Allreduce(MaxShockHResidualLCL,MaxShockHResidual,1_ik,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr);
     call MPI_Allreduce(MinShockHResidualLCL,MinShockHResidual,1_ik,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr);
     call MPI_Allreduce(AveShockHResidualLCL,AveShockHResidual,1_ik,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr);
     AveShockHResidual = SQRT(AveShockHResidual/temp_NumPointsSurf)
     
     call MPI_Allreduce(MaxShockVResidualLCL,MaxShcokVResidual,1_ik,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr);
     call MPI_Allreduce(MinShockVResidualLCL,MinShockVResidual,1_ik,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr);
     call MPI_Allreduce(AveShockVResidualLCL,AveShockVResidual,1_ik,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr);
     AveShockVResidual = SQRT(AveShockVResidual/temp_NumPointsSurf)
     
   end subroutine
    
   subroutine Output_Brief_Information(Iter,time_origin)
     ! Output only the ave information
     use SF_Constant,       only: Converge_Tol,Unsteady_NS_Analysis
     use SF_CFD_Global,     only: CFL,DT0,IfConverge,Phase_Locked,AnalysisType
     implicit none
     integer(kind = ik),intent(in):: Iter
     real(rk), intent(in) :: time_origin
     
     call Output_Calculate_MinMaxAveResiduals
     
     ! Check the Converge_Tol
     if((abs(MaxRhoResidual) < Converge_Tol) .AND. (abs(MinRhoResidual) < Converge_Tol)) then
      ! Flow field is converged
      if((abs(MaxShockHResidual) < Converge_Tol) .AND. (abs(MinShockHResidual) < Converge_Tol)) then
         if(.not.(Phase_Locked.and.AnalysisType==Unsteady_NS_Analysis))IfConverge = .True.
      endif
     endif
     
     call Write_Brief_Information(Iter,CFL,DT0, &
          [AVE_RES_Rho,AVE_RES_RhoE,AveShockHResidual,AveShockVResidual],time_origin)
   end subroutine Output_Brief_Information

   subroutine Write_Brief_Information(Iter,CFL,DT0,averages,time_origin)
     use, intrinsic :: iso_fortran_env, only: output_unit
     use MPI_Global, only: MPI_Wtime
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
     if(mod(Iter,StepsOutputScreen)==0)write(*,34274)Iter,averages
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
