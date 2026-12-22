Module SF_LNS
   use SF_Constant,           only: LaxFriSmall,Csutherland,ik,rk,overLap,LaxFriSmall,NumVar
   use SF_Constant,           only: PertForContinue
   use SF_CFD_Global,         only: Ucons0,shockH,shockV,&  
                 & nx_local,Ny,nz_local,Gamma,Mach_Ref,Re_Ref,Csthlnd_Ref,Pr_Ref,&
                 & Finv_inf,Ginv_inf,Hinv_inf,CV_inf,WallSX,WallSY,WallSZ,&
                 & WallSXdxi,WallSYdxi,WallSZdxi,WallSXdzeta,WallSYdzeta,WallSZdzeta,&
                 & Wallnormalx,Wallnormaly,Wallnormalz,&
                 & WallNormalXdxi,WallNormalYdxi,WallNormalZdxi,&
                 & WallNormalXdzeta,WallNormalYdzeta,WallNormalZdzeta,&    
                 & Heta,Hetadxi,Hetadeta,Hetadzeta,&
                 & dUcons0,shockAc,Nx,Nz,LNS_start
   use SF_CFD_Global,         only: LNS_CVp0,LNS_CVp1,LNS_CVp2,LNS_CVp3,LNS_CVp4,&
                                  & LNS_ShockHp0,LNS_ShockHp1,LNS_ShockHp2,LNS_ShockHp3,LNS_ShockHp4,&
                                  & LNS_ShockVp0,LNS_ShockVp1,LNS_ShockVp2,LNS_ShockVp3,LNS_ShockVp4,&
                                  & AB_Sum_CVp0,AB_Sum_SHp0,AB_Sum_SVp0
   use SF_CFD_Global,         only: Rho_inf,U_inf,V_inf,W_inf,P_inf,C_inf,T_inf,x_grid,LNS_dt,LNS_Steps_MAX,Rd,ShockAcd,&
                                  & Pert_Type,k_infty,epsilon,shockxtau,&
                                  & Rho_pert,U_pert,V_pert,W_pert,P_pert,T_pert,Rho0,U0,V0,W0,P0,T0,&
                                  & Rho_free,U_free,V_free,W_free,P_free,T_free,shockH_steady,shockV_steady,&
                                  & Rho_pert_tau,U_pert_tau,V_pert_tau,W_pert_tau,P_pert_tau,&
                                  & Rho_pert_taud,U_pert_taud,V_pert_taud,W_pert_taud,P_pert_taud,&
                                  & StepsWriteData,OutputFileNo,IF_Continue_LNS,StepsOutputScreen,dT0,&
                                  & x_grid,y_grid,z_grid,Ucons0_steady,x_grid_steady,y_grid_steady,z_grid_steady,&
                                  & x_grid_interp,y_grid_interp,z_grid_interp,Hdst_interp,etaSC,Hdst,&
                                  & Rho_inte,U_inte,V_inte,W_inte,P_inte,T_inte,&
                                  & shocknormalxd,shocknormalyd,shocknormalzd,&
                                  & shockNormalx_steady,shockNormaly_steady,shockNormalz_steady,&
                                  & shockNormalx,shockNormaly,shockNormalz,shockXtau_steady,shockXtau,shockXtaud
   
   use MPI_GLOBAL,            only: MyId,NumProcess,Parallel_Exchange,Parallel_Exchange_NumVar,&
                                  & Parallel_Exchange_Surface,ierr,MPI_COMM_WORLD,Parallel_Exchange_interp
   use OutputParaView,        only: output_LNSResults,output_phase_vtk
   use SFitting,              only: ShockRelation3D_per,ShockRelation3D,ShockRelation3D_per0
   use grid_distribution,     only: GridDistributions
   use Transient_Checkpoint,  only: restore_transient_checkpoint,write_transient_checkpoint
   implicit none

  abstract interface
    subroutine lns_vector_rhs(n,t,y,f)
      import rk
      integer,intent(in)::n
      real(rk),intent(in)::t,y(n)
      real(rk),intent(out)::f(n)
    end subroutine
  end interface
  contains

  subroutine LNS_Solver(time_origin,phase_locked)
    use MPI_Global, only: MPI_Wtime
    use Monitor, only: open_transient_timing,write_transient_timing
    use Monitor, only: phase_sampling_window,start_phase_sampling,phase_sample_due,finish_phase_sampling
    use SF_CFD_Global, only: Phase_Sample_Periods

    implicit none
    integer( kind = ik ):: LNS_Steps,ic,jc,kc
    real(rk), intent(in) :: time_origin
    logical, intent(in) :: phase_locked
    real(rk) :: step_started
    integer :: timing_unit
    integer(ik) :: samples_written,finished_step
    logical :: save_sample
    real(rk) :: display_cfl
    type(phase_sampling_window) :: periodic_window
   
    ! read ShockH and ShockV and Ucons0 from the previous NS simulation
    call ReadSteadyState
    call calculate_lns_base_cfl(display_cfl)

    if(IF_Continue_LNS == 1)then
      call restore_transient_checkpoint(LNS_start)
    else
      LNS_start=1
    endif
    call start_phase_sampling(periodic_window,phase_locked,LNS_dt,LNS_start,'LNSResults')
    if(IF_Continue_LNS == 1)then
      call READ_LNS_RESULTS
      call open_transient_timing('lns',LNS_start,LNS_Steps_Max,timing_unit)
    else
      call open_transient_timing('lns',1_ik,LNS_Steps_Max,timing_unit)
      call Calculate_freestream(0)
      call LNS_BC_update(LNS_ShockHp0,LNS_ShockVp0,0)
      call lns_sync_physical_state
      LNS_CVp4=LNS_CVp0; LNS_ShockHp4=LNS_ShockHp0; LNS_ShockVp4=LNS_ShockVp0
      ! Three classical RK4 steps provide fourth-order starting histories.
      do LNS_Steps=1,min(3,LNS_Steps_Max)
        step_started=MPI_Wtime()
        call lns_startup_step(LNS_Steps)
        select case(LNS_Steps)
        case(1)
          LNS_CVp3=LNS_CVp0; LNS_ShockHp3=LNS_ShockHp0; LNS_ShockVp3=LNS_ShockVp0
        case(2)
          LNS_CVp2=LNS_CVp0; LNS_ShockHp2=LNS_ShockHp0; LNS_ShockVp2=LNS_ShockVp0
        case(3)
          LNS_CVp1=LNS_CVp0; LNS_ShockHp1=LNS_ShockHp0; LNS_ShockVp1=LNS_ShockVp0
          if(LNS_Steps_Max==3)call OutputLNS_Results(LNS_Steps,.false.)
        end select
        call write_transient_timing(timing_unit,LNS_Steps,LNS_Steps*LNS_dt,LNS_dt,step_started,time_origin)
        call write_lns_startup_screen(LNS_Steps,display_cfl,time_origin)
      enddo
      LNS_start=4
    endif

     samples_written=0
     finished_step=LNS_start-1
     DO LNS_Steps = LNS_start, LNS_Steps_Max
       step_started=MPI_Wtime()
        !====The fourth step for using n-1,n-2,n-3,n-4,to obtain n
       call Calculate_freestream(LNS_Steps-1,ab_order=4)

       AB_Sum_CVp0 = 55.d0/24.d0 * LNS_CVp1     - 59.d0/24.d0 * LNS_CVp2     + 37.d0/24.d0 * LNS_CVp3     - 3.d0/8.d0 * LNS_CVp4
       AB_Sum_SHp0 = 55.d0/24.d0 * LNS_ShockHp1 - 59.d0/24.d0 * LNS_ShockHp2 + 37.d0/24.d0 * LNS_ShockHp3 - 3.d0/8.d0 * LNS_ShockHp4
       AB_Sum_SVp0 = 55.d0/24.d0 * LNS_ShockVp1 - 59.d0/24.d0 * LNS_ShockVp2 + 37.d0/24.d0 * LNS_ShockVp3 - 3.d0/8.d0 * LNS_ShockVp4

       
       call LNS_Solver_RHS(AB_Sum_CVp0,AB_Sum_SHp0,AB_Sum_SVp0,Rd,ShockAcd,shockAc,LNS_Steps,shocknormalxd,shocknormalyd,shocknormalzd,shockXtaud)

        ! Update the solution 
       
       LNS_CVp0     = LNS_CVp1     + Rd * LNS_dt
       LNS_ShockVp0 = LNS_ShockVp1 + ShockAcd * LNS_dt
       LNS_ShockHp0 = LNS_ShockHp1 + AB_Sum_SVp0 * LNS_dt
       
       ! The BC projection belongs to the new time, not the AB-weighted force.
       call Calculate_freestream(LNS_Steps)
       call LNS_BC_Update(LNS_ShockHp0,LNS_ShockVp0,LNS_Steps)
       call lns_sync_physical_state
       ! Update the fields for 1,2,3,4
        LNS_CVp4 = LNS_CVp3
        LNS_ShockHp4 = LNS_ShockHp3
        LNS_ShockVp4 = LNS_ShockVp3

        LNS_CVp3 = LNS_CVp2
        LNS_ShockHp3 = LNS_ShockHp2
        LNS_ShockVp3 = LNS_ShockVp2

        LNS_CVp2 = LNS_CVp1
        LNS_ShockHp2 = LNS_ShockHp1
        LNS_ShockVp2 = LNS_ShockVp1

        LNS_CVp1 = LNS_CVp0
        LNS_ShockHp1 = LNS_ShockHp0
        LNS_ShockVp1 = LNS_ShockVp0     
        
    
    do ic = 1-overLap, nx_local+overLap
        do jc = 1, Ny
            do kc = 1-overLap, nz_local+overLap
                call CVtoU_pert(Rho0(ic,jc,kc),U0(ic,jc,kc),V0(ic,jc,kc),W0(ic,jc,kc),P0(ic,jc,kc),LNS_CVp0(1:NumVar,ic,jc,kc),&
                             &   Rho_pert(ic,jc,kc), U_pert(ic,jc,kc), V_pert(ic,jc,kc), W_pert(ic,jc,kc), P_pert(ic,jc,kc))
                !T_pert(ic,jc,kc) = (Gamma * Mach_Ref * Mach_Ref *( P0(ic,jc,kc)+ P_pert(ic,jc,kc)) - Rho_pert(ic,jc,kc) * T0(ic,jc,kc)- Rho0(ic,jc,kc) * T0(ic,jc,kc)) / Rho0(ic,jc,kc)
                T_pert(ic,jc,kc) = (Gamma * Mach_Ref * Mach_Ref * P_pert(ic,jc,kc) - Rho_pert(ic,jc,kc) * T0(ic,jc,kc))/Rho0(ic,jc,kc)
            end do
        enddo
    enddo        
        !write(*,*),'U_pert(1,:,1)',U_pert(1,:,1) 
        call write_lns_screen(LNS_Steps,display_cfl,time_origin,Rd,AB_Sum_SVp0,ShockAcd)
        
        !output the linear solution
        save_sample=phase_sample_due(periodic_window,LNS_Steps,P_pert,T_pert,LNS_ShockVp0)
        if(mod(LNS_Steps,StepsWriteData) == 0) then
          if(phase_locked.and.save_sample)then
            call write_regular_lns_sample(LNS_Steps)
            samples_written=samples_written+1
            OutputFileNo=OutputFileNo+1
          endif
          call OutputLNS_Results(LNS_Steps,save_sample.and..not.phase_locked)
        else if(LNS_Steps==LNS_Steps_Max)then
          call OutputLNS_Results(LNS_Steps,.false.)
        endif
        call write_transient_timing(timing_unit,LNS_Steps,LNS_Steps*LNS_dt,LNS_dt,step_started,time_origin)
        finished_step=LNS_Steps
        if(samples_written==32_ik*Phase_Sample_Periods)exit
     ENDDO
     call finish_phase_sampling(periodic_window,finished_step)
     if(MyId==0)close(timing_unit)
     
  end subroutine LNS_Solver

  subroutine write_lns_startup_screen(step,display_cfl,time_origin)
    use Monitor, only: Write_Brief_Information
    integer(ik), intent(in) :: step
    real(rk), intent(in) :: display_cfl,time_origin
    if (mod(step,StepsOutputScreen)/=0) then
      call Write_Brief_Information(step,display_cfl,LNS_dt,[0.d0,0.d0,0.d0,0.d0],time_origin)
      return
    endif
    select case(step)
    case(1)
      call write_lns_screen(step,display_cfl,time_origin,LNS_CVp3-LNS_CVp4, &
           LNS_ShockHp3-LNS_ShockHp4,LNS_ShockVp3-LNS_ShockVp4,1.d0)
    case(2)
      call write_lns_screen(step,display_cfl,time_origin,LNS_CVp2-LNS_CVp3, &
           LNS_ShockHp2-LNS_ShockHp3,LNS_ShockVp2-LNS_ShockVp3,1.d0)
    case(3)
      call write_lns_screen(step,display_cfl,time_origin,LNS_CVp1-LNS_CVp2, &
           LNS_ShockHp1-LNS_ShockHp2,LNS_ShockVp1-LNS_ShockVp2,1.d0)
    end select
  end subroutine write_lns_startup_screen

  subroutine write_lns_screen(step,display_cfl,time_origin,flow,shock_h,shock_v,scale_override)
    use MPI_Global, only: MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr
    use Monitor, only: Write_Brief_Information
    integer(ik), intent(in) :: step
    real(rk), intent(in) :: display_cfl,time_origin
    real(rk), intent(in) :: flow(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
    real(rk), intent(in) :: shock_h(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(rk), intent(in) :: shock_v(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(rk), optional, intent(in) :: scale_override
    real(rk) :: local(4),totals(4),scale

    totals=0.d0
    if (mod(step,StepsOutputScreen)==0) then
      scale=LNS_dt
      if (present(scale_override)) scale=scale_override
      local(1)=sum(abs(flow(1,1:nx_local,2:Ny-1,1:nz_local)))
      local(2)=sum(abs(flow(5,1:nx_local,2:Ny-1,1:nz_local)))
      local(3)=sum(shock_h(1:nx_local,1:nz_local)**2)
      local(4)=sum(shock_v(1:nx_local,1:nz_local)**2)
      call MPI_Allreduce(local,totals,4,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
      totals(1:2)=scale*totals(1:2)/(real(Nx,rk)*(Ny-2)*Nz)
      totals(3:4)=scale*sqrt(totals(3:4)/(real(Nx,rk)*Nz))
    endif
    call Write_Brief_Information(step,display_cfl,LNS_dt,totals,time_origin)
  end subroutine write_lns_screen


  ! 这里是一个对于计算线化SF_NS方程右端项的一个封装
  ! 主要是为了方便调用,这里直接给出对应的线化input的output
  !    call CompleteFlux_D_mpi(ucons0, ucons0d, shockh, shockhd, shockv, &
  !    & shockvd, nx_local, ny_local, nz_local, overlap, gamma, mach_ref, &
  !    & re_ref, csthlnd_ref, pr_ref, laxfrismall, finv_inf, ginv_inf, hinv_inf&
  !    & , cv_inf, wallsx, wallsy, wallsz, wallsxdxi, wallsydxi, wallszdxi, &
  !    & wallsxdzeta, wallsydzeta, wallszdzeta, wallnormalx, wallnormaly, &
  !    & wallnormalz, wallnormalxdxi, wallnormalydxi, wallnormalzdxi, &
  !    & wallnormalxdzeta, wallnormalydzeta, wallnormalzdzeta, heta, hetadxi, &
  !    & hetadeta, hetadzeta, r, rd, shockac_new, shockacd) 
  subroutine LNS_Solver_RHS(ucons0d_local,shockHd_local,shockvd_local,Rd_local,shockAcd_local,shockAc_local,Iter,shocknormalxd_local,shocknormalyd_local,shocknormalzd_local,shockXtaud_local)
    implicit none
    integer( kind = ik ), intent(in) :: Iter
    real( kind = rk ), dimension(1:NumVar,1-overlap:nx_local+overlap,1:Ny,1-overlap:nz_local+overlap),intent(in) :: ucons0d_local
    real( kind = rk ), dimension(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap), intent(in) :: shockHd_local,shockvd_local
    real( kind = rk ), dimension(1:NumVar,1-overlap:nx_local+overlap,1:Ny,1-overlap:nz_local+overlap),intent(out):: Rd_local
    real( kind = rk ), dimension(1-overlap:nx_local+overLap,1-overlap:nz_local+overLap), intent(out) :: shockAcd_local
    real( kind = rk ), dimension(1-overlap:nx_local+overLap,1-overlap:nz_local+overLap), intent(out) :: shocknormalxd_local,shocknormalyd_local,shocknormalzd_local,shockXtaud_local
    real (kind = rk ), dimension(1:NumVar,1-overlap:nx_local+overlap, ny, 1-overlap:nz_local+overlap) :: R_local
    real( kind = rk ), dimension(1-overlap:nx_local+overLap,1-overlap:nz_local+overLap), intent(out) :: shockAc_local

    R_local = 0.0_rk
    Rd_local = 0.0_rk
    shockAc_local = 0.0_rk
    shockAcd_local = 0.0_rk

    block
      real(rk)::qproject(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
      call sf_tangent_stage(ucons0d_local,shockHd_local,shockvd_local,R_local,Rd_local, &
        shockAc_local,shockAcd_local,shocknormalxd_local,shocknormalyd_local,shocknormalzd_local,shockXtaud_local,qproject)
    end block

  end subroutine LNS_Solver_RHS

  
  ! Shock and wall tangents are supplied by sf_tangent_stage.

  
  subroutine ReadSteadyState
    ! This processes are very similar to previous one
    use SF_Constant,   only: FilesForContinue
    use MPI_GLOBAL,    only: MyId,ierr,MPI_COMM_WORLD,MPI_Abort
    use OutputParaView,only: output_results

    implicit none
    logical:: dir_exists
    integer( kind = ik ):: ic,jc,kc,iVar
    character(len=100)::FILENAME_FLOW
    character(len=100)::FILENAME_SHK    

    ! Here we read the initial fields from previous simulation
    ! in order to increase the efficient of the simulation
    ! all the processes read the sepearated files simultaneously
    if(MyId == 0) then
      write(*,'(A)')"We are reading the Steady fields from previous simulation"
      inquire(file="./RESU_STEADY/SF_Results00000.flowsfg", exist=dir_exists)
       if (.not. dir_exists) then
         write(*,'(A)')"The CONT file does not exist, you should have a steady state"
         call MPI_Abort(MPI_COMM_WORLD,11,ierr)
       else
         write(*,'(A)')"The CONT file exists, we will read the steady state from it"
       end if     
    endif
    
    CALL MPI_Barrier(MPI_COMM_WORLD,ierr);
      
      ! Read the previous results
      write(filename_flow,'(A,A,I5.5,A)')'RESU_STEADY/',trim(FilesForContinue),MyId,'.flowsfg'
      if(MyId == 0 ) write(*,*)"Reading flow"
      open(112,file=filename_flow,form='unformatted',status='old')
       read(112)Ucons0_steady
       read(112)x_grid_steady
       read(112)y_grid_steady
       read(112)z_grid_steady
      close(112)
      
      ! Obtain the basic variables
    do ic = 1,nx_local
      do jc = 1,Ny
        do kc = 1,nz_local  
           call CVtoU_CPG(Rho0(ic,jc,kc),U0(ic,jc,kc),V0(ic,jc,kc),W0(ic,jc,kc),P0(ic,jc,kc),Ucons0_steady(1:NumVar,ic,jc,kc))
           T0(ic,jc,kc) = Gamma * Mach_ref * Mach_ref * P0(ic,jc,kc) / Rho0(ic,jc,kc) 
        end do
      end do
    end do
      
      ! Read the previous shock informations
      write(filename_shk,'(A,A,I5.5,A)')'RESU_STEADY/',trim(FilesForContinue),MyId,'.shksfg'
     if(MyId == 0 ) write(*,*)"Reading ShockH and ShockV"
     open(113,file=filename_shk,form='unformatted',status='old')
      read(113)ShockH_steady
      read(113)ShockV_steady
     close(113)

     !Ucons0 = Ucons0_steady
     !shockH = ShockH_steady
     !shockV = ShockV_steady
      ! Update the Jacobian
      !call Calculate_Jaco
     
    if(MyId == 0) then
      write(*,'(A)')"We have read the steady fields from previous simulation"
      write(*,"(A)")"========================================================================================="
    end if    

    call Parallel_Exchange(Rho0)
    call Parallel_Exchange(U0)
    call Parallel_Exchange(V0)
    call Parallel_Exchange(W0)
    call Parallel_Exchange(P0)
    call Parallel_Exchange(T0)
    call Parallel_Exchange_NumVar(Ucons0_steady)
    !call Parallel_Exchange_NumVar(Ucons0)
    call Parallel_Exchange(X_grid_steady)
    call Parallel_Exchange(Y_grid_steady)
    call Parallel_Exchange(Z_grid_steady)
    ! Exchange the shock related variables
    call Parallel_Exchange_Surface(ShockH_steady)
    call Parallel_Exchange_Surface(ShockV_steady)
    !call Parallel_Exchange_Surface(shockH)
    !call Parallel_Exchange_Surface(shockV)
    
    !! Checking parts
    !!#ifdef DEBUG
    !if( MyId == 0 ) then
    !  write(*,'(A)')" Output the steady state results for checking "
    !end if
    !
    !do ic = 1,nx_local
    !  do jc = 1,Ny
    !      do kc = 1,nz_local
    !      	 call CVtoU_CPG(Rho0(ic,jc,kc),U0(ic,jc,kc),V0(ic,jc,kc),W0(ic,jc,kc),P0(ic,jc,kc),Ucons0(1:NumVar,ic,jc,kc))
    !         T0(ic,jc,kc) = Gamma * Mach_ref * Mach_ref * P0(ic,jc,kc) / Rho0(ic,jc,kc) 
    !      end do
    !  end do
    !end do
    !OutputFileNo =
    !call output_results
    !
    call MPI_Barrier(MPI_COMM_WORLD,ierr);
    !stop
    !!#endif

  end subroutine ReadSteadyState

  subroutine Read_LNS_Results
    use MPI_Global, only: MPI_Abort
   
    implicit none
    logical:: dir_exists
    character(len=200)::FILENAME_FLOW
    character(len=200)::FILENAME_SHK    
   
    ! Here we read the initial fields from previous simulation
    ! in order to increase the efficient of the simulation
    ! all the processes read the sepearated files simultaneously
    if(MyId == 0) then
      write(*,'(A)')"We are reading the LNS results from previous simulation"
      inquire(file="./LNSResults/Pert_Results_t0_00000.flowsfg", exist=dir_exists)
       if (.not. dir_exists) then
         write(*,'(A)')"The CONT file does not exist, you should have a LNS results"
         call MPI_Abort(MPI_COMM_WORLD,11,ierr)
       else
         write(*,'(A)')"The CONT file exists, we will read the LNS results from it"
       end if     
    endif
    
    CALL MPI_Barrier(MPI_COMM_WORLD,ierr);
      
      ! Read the previous shock informations
      write(filename_shk,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t0_',MyId,'.shksfg'
      if(MyId == 0 ) write(*,*)"Reading perturbaiton of ShockH and ShockV at Step = n" 
      open(1111,file=filename_shk,form='unformatted',status='old')
       read(1111)LNS_ShockHp1
       read(1111)LNS_ShockVp1
      close(1111)

      write(filename_shk,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t1_',MyId,'.shksfg'
      if(MyId == 0 ) write(*,*)"Reading perturbaiton of ShockH and ShockV at Step = n-1" 
      open(1112,file=filename_shk,form='unformatted',status='old')
       read(1112)LNS_ShockHp2
       read(1112)LNS_ShockVp2
      close(1112) 
      
      write(filename_shk,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t2_',MyId,'.shksfg'
      if(MyId == 0 ) write(*,*)"Reading perturbaiton of ShockH and ShockV at Step = n-2" 
      open(1113,file=filename_shk,form='unformatted',status='old')
       read(1113)LNS_ShockHp3
       read(1113)LNS_ShockVp3
      close(1113) 
      
      write(filename_shk,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t3_',MyId,'.shksfg'
      if(MyId == 0 ) write(*,*)"Reading perturbaiton of ShockH and ShockV at Step = n-3" 
      open(1114,file=filename_shk,form='unformatted',status='old')
       read(1114)LNS_ShockHp4
       read(1114)LNS_ShockVp4
      close(1114) 
      
      !Read flow Perturbation
      write(filename_flow,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t0_',MyId,'.flowsfg'
      if(MyId == 0 ) write(*,*)"Reading flow Perturbation at Step = n" 
      open(1115,file=filename_flow,form='unformatted',status='old')
       read(1115)LNS_CVp1
      close(1115)

      write(filename_flow,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t1_',MyId,'.flowsfg'
      if(MyId == 0 ) write(*,*)"Reading flow Perturbation at Step = n-1" 
      open(1116,file=filename_flow,form='unformatted',status='old')
       read(1116)LNS_CVp2
      close(1116) 

      write(filename_flow,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t2_',MyId,'.flowsfg'
      if(MyId == 0 ) write(*,*)"Reading flow Perturbation at Step = n-2" 
      open(1117,file=filename_flow,form='unformatted',status='old')
       read(1117)LNS_CVp3
      close(1117) 
      
      write(filename_flow,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t3_',MyId,'.flowsfg'
      if(MyId == 0 ) write(*,*)"Reading flow Perturbation at Step = n-3" 
      open(1118,file=filename_flow,form='unformatted',status='old')
       read(1118)LNS_CVp4
      close(1118)  
      
      
    if(MyId == 0) then
      write(*,'(A)')"We have read the LNS Results from previous simulation"
      write(*,"(A)")"========================================================================================="
    end if    
  end subroutine Read_LNS_Results
  
  subroutine LNS_BC_update(LNS_shockHp_local,LNS_shockVp_local,Iter)
    implicit none
    integer(ik),intent(in)::Iter
    real(rk),intent(in)::LNS_shockHp_local(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(rk),intent(in)::LNS_shockVp_local(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(rk)::rr(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
    real(rk)::rrd(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
    real(rk)::qb(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
    real(rk)::aa(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(rk)::aad(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    integer::ic,jc,kc
    call sf_tangent_stage(LNS_CVp0,LNS_shockHp_local,LNS_shockVp_local,rr,rrd,aa,aad, &
       shocknormalxd,shocknormalyd,shocknormalzd,shockXtaud,qb)
    LNS_CVp0=qb
    do kc=1-overlap,nz_local+overlap
    do jc=1,Ny
    do ic=1-overlap,nx_local+overlap
      call CVtoU_pert(Rho0(ic,jc,kc),U0(ic,jc,kc),V0(ic,jc,kc),W0(ic,jc,kc),P0(ic,jc,kc), &
         LNS_CVp0(:,ic,jc,kc),Rho_pert(ic,jc,kc),U_pert(ic,jc,kc),V_pert(ic,jc,kc),W_pert(ic,jc,kc),P_pert(ic,jc,kc))
      T_pert(ic,jc,kc)=(Gamma*Mach_Ref**2*P_pert(ic,jc,kc)-Rho_pert(ic,jc,kc)*T0(ic,jc,kc))/Rho0(ic,jc,kc)
    enddo
    enddo
    enddo
  end subroutine LNS_BC_update
  
  subroutine OutputLNS_Results(Iter,save_frame)
  
    implicit none
    integer( kind = ik ), intent(in) :: Iter
    logical, intent(in) :: save_frame
    integer( kind = ik ):: ic,jc,kc,loc_jc
    character(len=200)filename
    character(len=200)filename_shk,filename_flow
    
    !if(mod(Iter,StepsWriteData) == 0) then
        
    ! Here we output the results of the LNS results
    !if(MyId == 0) then
    !  write(*,"(A)")"========================================================================================="
    !endif
 
    ! Output the perturbation flow fields
     call write_transient_checkpoint(0_ik)
     write(filename_shk,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t0_',MyId,'.shksfg'
     if(MyId == 0 ) write(*,*)"Saving perturbaiton of ShockH and ShockV at Step = n"
     open(111,file=filename_shk,form='unformatted',status='replace')
     write(111)LNS_ShockHp1
     write(111)LNS_ShockVp1
     close(111)
    
     write(filename_shk,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t1_',MyId,'.shksfg'
     if(MyId == 0 ) write(*,*)"Saving perturbaiton of ShockH and ShockV Step = n-1"
     open(112,file=filename_shk,form='unformatted',status='replace')
     write(112)LNS_ShockHp2
     write(112)LNS_ShockVp2
     close(112)
     
     write(filename_shk,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t2_',MyId,'.shksfg'
     if(MyId == 0 ) write(*,*)"Saving perturbaiton of ShockH and ShockV Step = n-2"
     open(113,file=filename_shk,form='unformatted',status='replace')
     write(113)LNS_ShockHp3
     write(113)LNS_ShockVp3
     close(113)
     
     write(filename_shk,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t3_',MyId,'.shksfg'
     if(MyId == 0 ) write(*,*)"Saving perturbaiton of ShockH and ShockV Step = n-3"
     open(114,file=filename_shk,form='unformatted',status='replace')
     write(114)LNS_ShockHp4
     write(114)LNS_ShockVp4
     close(114) 
     if(MyId == 0 ) write(*,*)"Saving perturbaiton of ShockH and ShockV finished"
     
     write(filename_flow,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t0_',MyId,'.flowsfg'
     if(MyId == 0 ) write(*,*)"Saving flow Perturbation Step = n"
     open(115,file=filename_flow,form='unformatted',status='replace')
     write(115)LNS_CVp1
     close(115)
     
     write(filename_flow,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t1_',MyId,'.flowsfg'
     if(MyId == 0 ) write(*,*)"Saving flow Perturbation Step = n-1"
     open(116,file=filename_flow,form='unformatted',status='replace')
     write(116)LNS_CVp2
     close(116)
  
     write(filename_flow,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t2_',MyId,'.flowsfg'
     if(MyId == 0 ) write(*,*)"Saving flow Perturbation Step = n-2"
     open(117,file=filename_flow,form='unformatted',status='replace')
     write(117)LNS_CVp3
     close(117)
     
     write(filename_flow,'(A,A,A,I5.5,A)')'./LNSResults/',trim(PertForContinue),'_t3_',MyId,'.flowsfg'
     if(MyId == 0 ) write(*,*)"Saving flow Perturbation Step = n-3"
     open(118,file=filename_flow,form='unformatted',status='replace')
     write(118)LNS_CVp4
     close(118)
     
     if(MyId == 0 ) write(*,*)"Saving flow field finished"
     if(.not.save_frame)then
       call write_transient_checkpoint(Iter)
       return
     endif
    ! Interp_LNS_Results
     
  call GridDistributions(Ny,(Ny+1)/2,(Ny+1)/2,1.05d0,etaSC)  
  
  do kc = 1-overLap, nz_local+overLap
    do jc = 1,Ny
     do ic = 1-overLap, nx_local+overLap
         Hdst(ic,jc,kc) = ShockH(ic,kc)* Heta(ic,jc,kc);
     enddo
    enddo
   enddo
  
  do kc = 1-overLap, nz_local+overLap
    do jc = 1,2*Ny-1
     do ic = 1-overLap, nx_local+overLap
          Hdst_interp(ic,jc,kc)   = shockH(ic,kc) * etaSC(jc)
          X_grid_interp(ic,jc,kc) = WallSx(ic,kc) + WallNormalX(ic,kc) * Hdst_interp(ic,jc,kc);
          Y_grid_interp(ic,jc,kc) = WallSy(ic,kc) + WallNormalY(ic,kc) * Hdst_interp(ic,jc,kc);
          Z_grid_interp(ic,jc,kc) = WallSz(ic,kc) + WallNormalZ(ic,kc) * Hdst_interp(ic,jc,kc);
       enddo
    enddo
  enddo
 
    do kc = 1, nz_local
      do ic = 1,nx_local
          do jc = 1,2*Ny-1
          	 if (Hdst_interp(ic,jc,kc) .GE. ShockH_steady(ic,kc))then
              loc_jc = jc
             exit 
             endif
          end do
          
    call CubicSplineInterp1D(Hdst(ic,1:Ny,kc),Rho_pert(ic,1:Ny,kc),Hdst_interp(ic,1:loc_jc,kc),Rho_inte(ic,1:loc_jc,kc),loc_jc)
    call CubicSplineInterp1D(Hdst(ic,1:Ny,kc),U_pert(ic,1:Ny,kc),Hdst_interp(ic,1:loc_jc,kc),U_inte(ic,1:loc_jc,kc),loc_jc)
    call CubicSplineInterp1D(Hdst(ic,1:Ny,kc),V_pert(ic,1:Ny,kc),Hdst_interp(ic,1:loc_jc,kc),V_inte(ic,1:loc_jc,kc),loc_jc)
    call CubicSplineInterp1D(Hdst(ic,1:Ny,kc),W_pert(ic,1:Ny,kc),Hdst_interp(ic,1:loc_jc,kc),W_inte(ic,1:loc_jc,kc),loc_jc)
    call CubicSplineInterp1D(Hdst(ic,1:Ny,kc),P_pert(ic,1:Ny,kc),Hdst_interp(ic,1:loc_jc,kc),P_inte(ic,1:loc_jc,kc),loc_jc)
    call CubicSplineInterp1D(Hdst(ic,1:Ny,kc),T_pert(ic,1:Ny,kc),Hdst_interp(ic,1:loc_jc,kc),T_inte(ic,1:loc_jc,kc),loc_jc)
          
          Rho_inte(ic,loc_jc:2*Ny-1,kc)= Rho_free(ic,Ny,kc)- Rho_inf
          U_inte(ic,loc_jc:2*Ny-1,kc)  = U_free(ic,Ny,kc)  - U_inf
          V_inte(ic,loc_jc:2*Ny-1,kc)  = V_free(ic,Ny,kc)  - V_inf
          W_inte(ic,loc_jc:2*Ny-1,kc)  = W_free(ic,Ny,kc)  - W_inf
          P_inte(ic,loc_jc:2*Ny-1,kc)  = P_free(ic,Ny,kc)  - P_inf
          T_inte(ic,loc_jc:2*Ny-1,kc)  = T_free(ic,Ny,kc)  - T_inf
      enddo 
    enddo
    
        if(MyId == 0) then
        write(filename_flow,'(A,A,"_",I5.5,A)')'LNSResults/',trim(PertForContinue),OutputFileNo,'.dat'
        open(55,file=filename_flow,form='unformatted',access = 'stream')
        endif
        call Parallel_OutputFunction(55,x_grid(:,:,4),Nx,Ny,nx_local,Ny)
        call Parallel_OutputFunction(55,y_grid(:,:,4),Nx,Ny,nx_local,Ny)
        call Parallel_OutputFunction(55,Rho_pert(:,:,4),Nx,Ny,nx_local,Ny)
        call Parallel_OutputFunction(55,U_pert(:,:,4),Nx,Ny,nx_local,Ny)
        call Parallel_OutputFunction(55,V_pert(:,:,4),Nx,Ny,nx_local,Ny)
        call Parallel_OutputFunction(55,W_pert(:,:,4),Nx,Ny,nx_local,Ny)
        call Parallel_OutputFunction(55,P_pert(:,:,4),Nx,Ny,nx_local,Ny)
        call Parallel_OutputFunction(55,T_pert(:,:,4),Nx,Ny,nx_local,Ny)    
        
        if(MyId == 0) then
        close(55)
        endif   
    ! Output the perturbation shock height/the perturbation shock velocity
     OutputFileNo = OutputFileNo + 1; 
     
    call Parallel_Exchange_interp(Rho_inte)
    call Parallel_Exchange_interp(U_inte)
    call Parallel_Exchange_interp(V_inte)
    call Parallel_Exchange_interp(W_inte)    
    call Parallel_Exchange_interp(P_inte)
    call Parallel_Exchange_interp(T_inte)
    call Parallel_Exchange_interp(X_grid_interp)
    call Parallel_Exchange_interp(Y_grid_interp)
    call Parallel_Exchange_interp(Z_grid_interp)
    call Parallel_Exchange_interp(Hdst_interp)
    call Parallel_Exchange(Hdst)
    
    call output_LNSResults
    call write_transient_checkpoint(Iter)
     
     !if(MyId == 0) then
     !write(*,"(A)")"=========================================================================================" 
     !endif


  end subroutine OutputLNS_Results

!  subroutine InterpToSteadyGrid(h_unsteady, phi_unsteady, h_steady, phi_interp)
!    !--- 输入输出参数声明 ---
!    use SF_Constant,  only: ik,rk,OverLap
!    use SF_CFD_Global,only: nx_local,nz_local,Ny
!    implicit none
!    real( kind = rk ), intent(in)  :: h_unsteady  (1-OverLap:nx_local+OverLap, 1:ny, 1-OverLap:nz_local+OverLap)   ! 非定常网格高度(3D)
!    real( kind = rk ), intent(in)  :: phi_unsteady(1-OverLap:nx_local+OverLap, 1:ny, 1-OverLap:nz_local+OverLap)  ! 非定常物理量(3D)
!    real( kind = rk ), intent(in)  :: h_steady    (1-OverLap:nx_local+OverLap, 1:2*ny-1, 1-OverLap:nz_local+OverLap)     ! 定常网格高度(3D)
!    real( kind = rk ), intent(out) :: phi_interp  (1-OverLap:nx_local+OverLap, 1:2*ny-1, 1-OverLap:nz_local+OverLap)  ! 输出物理量(3D)
!    
!    
!    !--- 局部变量 ---
!    integer( kind = ik ) :: ic, jc, kc
!    
!    !--- 三维网格遍历 ---
!        do kc = 1-OverLap, nz_local+OverLap
!            do ic = 1-OverLap, nx_local+OverLap
!                
!                !call LinearInterp1D(h_unsteady(ic,:,kc), phi_unsteady(ic,:,kc), h_steady(ic,:,kc), phi_interp(ic,:,kc))
!                call CubicSplineInterp1D(h_unsteady(ic,:,kc), phi_unsteady(ic,:,kc), h_steady(ic,:,kc), phi_interp(ic,:,kc))
!            end do
!        end do
!
!    end subroutine InterpToSteadyGrid
!    
!    subroutine LinearInterp1D(x, y, xi, yi) 
!    !--- 输入输出参数声明 --- 
!    use SF_Constant,  only: ik,rk 
!    use SF_CFD_Global,only: ny 
!    
!    implicit none 
!    real(kind = rk), intent(in) :: x(ny)    ! 原始网格点 
!    real(kind = rk), intent(in) :: y(ny)    ! 原始物理量 
!    real(kind = rk), intent(in) :: xi(ny)   ! 插值网格点 
!    real(kind = rk), intent(out) :: yi(ny)  ! 插值后的物理量 
!    
!  
!    !--- 局部变量 --- 
!    integer(kind = ik) :: i, j 
!    real(kind = rk) :: slope 
! 
!    !--- 遍历插值点 --- 
!    do i = 1, ny 
!        ! 寻找插值点所在的区间 
!        do j = 1, ny - 1 
!            if (xi(i) >= x(j) .and. xi(i) <= x(j+1)) then 
!                ! 计算线性插值的斜率 
!                slope = (y(j+1) - y(j)) / (x(j+1) - x(j)) 
!                ! 进行线性插值 
!                yi(i) = y(j) + slope * (xi(i) - x(j)) 
!                exit 
!            end if 
!        end do 
!    end do 
!    end subroutine LinearInterp1D 
!    
!    ! 导入必要的模块 
!subroutine CubicSplineInterp1D(x, y, xi, yi) 
!    !--- 输入输出参数声明 --- 
!    use SF_Constant,  only: ik,rk 
!    use SF_CFD_Global,only: ny 
!    implicit none 
!    real(kind = rk), intent(in) :: x(ny)    ! 原始网格点 
!    real(kind = rk), intent(in) :: y(ny)    ! 原始物理量 
!    real(kind = rk), intent(in) :: xi(2*ny-1)   ! 插值网格点 
!    real(kind = rk), intent(out) :: yi(2*ny-1)  ! 插值后的物理量 
! 
!    !--- 局部变量 --- 
!    integer(kind = ik) :: i, j 
!    real(kind = rk) :: h(ny-1), alpha(ny-1), l(ny), mu(ny), z(ny) 
!    real(kind = rk) :: a(ny), b(ny), c(ny), d(ny) 
!    real(kind = rk) :: dx, dy 
! 
!    ! 计算步长 
!    do i = 1, ny-1 
!        h(i) = x(i+1) - x(i) 
!    end do 
! 
!    ! 计算 alpha 
!    do i = 2, ny-1 
!        alpha(i) = 3.0_rk / h(i) * (y(i+1) - y(i)) - 3.0_rk / h(i-1) * (y(i) - y(i-1)) 
!    end do 
! 
!    ! 求解三对角线性方程组 
!    l(1) = 1.0_rk 
!    mu(1) = 0.0_rk 
!    z(1) = 0.0_rk 
!    do i = 2, ny-1 
!        l(i) = 2.0_rk * (x(i+1) - x(i-1)) - h(i-1) * mu(i-1) 
!        mu(i) = h(i) / l(i) 
!        z(i) = (alpha(i) - h(i-1) * z(i-1)) / l(i) 
!    end do 
!    l(ny) = 1.0_rk 
!    z(ny) = 0.0_rk 
!    c(ny) = 0.0_rk 
!    do j = ny-1, 1, -1 
!        c(j) = z(j) - mu(j) * c(j+1) 
!        b(j) = (y(j+1) - y(j)) / h(j) - h(j) * (c(j+1) + 2.0_rk * c(j)) / 3.0_rk 
!        d(j) = (c(j+1) - c(j)) / (3.0_rk * h(j)) 
!        a(j) = y(j) 
!    end do 
! 
!    ! 遍历插值点 
!    do i = 1, 2*ny-1 
!        ! 寻找插值点所在的区间 
!        do j = 1, ny - 1 
!            if (xi(i) >= x(j) .and. xi(i) <= x(j+1)) then 
!                dx = xi(i) - x(j) 
!                ! 进行三次样条插值 
!                yi(i) = a(j) + b(j) * dx + c(j) * dx**2 + d(j) * dx**3 
!                exit 
!            end if 
!        end do 
!    end do 
!end subroutine CubicSplineInterp1D 

subroutine lns_ab_weights(order,w)
 integer,intent(in)::order
 real(rk),intent(out)::w(4)
 w=0.d0
 select case(order)
 case(1); w(1)=1.d0
 case(2); w(1:2)=[1.5d0,-.5d0]
 case(3); w(1:3)=[23.d0,-16.d0,5.d0]/12.d0
 case(4); w=[55.d0,-59.d0,37.d0,-9.d0]/24.d0
 case default
   call MPI_Abort(MPI_COMM_WORLD,97,ierr)
 end select
end subroutine

subroutine Calculate_freestream(Iter,time_value,ab_order)
 integer(ik),intent(in)::Iter
 real(rk),optional,intent(in)::time_value
 integer,optional,intent(in)::ab_order
 integer::i,j,k,l,order
 real(rk)::weights(4),phase,c,ct,t,ar,au,av,ap
 order=1
 if(present(ab_order))order=ab_order
 call lns_ab_weights(order,weights)
 ar=epsilon*mach_ref; au=0.d0; av=0.d0; ap=0.d0
 select case(Pert_Type)
 case(1); au=epsilon; ap=epsilon*mach_ref*gamma/(gamma*mach_ref*mach_ref)
 case(2); au=-epsilon; ap=epsilon*mach_ref*gamma/(gamma*mach_ref*mach_ref)
 case(3)
 case default; av=epsilon
 end select
 rho_free=rho_inf; u_free=u_inf; v_free=v_inf; w_free=w_inf; p_free=p_inf
 t_free=gamma*mach_ref**2*p_inf/rho_inf
 rho_pert_tau=0.d0; u_pert_tau=0.d0; v_pert_tau=0.d0; w_pert_tau=0.d0; p_pert_tau=0.d0
 j=ny
 do k=1-overlap,nz_local+overlap
 do i=1-overlap,nx_local+overlap
   c=0.d0;ct=0.d0
   do l=1,order
     ! Integer stages preserve the prescribed original phase expression.
     t=C_inf*LNS_dt*(Iter-l+1)
     if(present(time_value))t=C_inf*(time_value-LNS_dt*(l-1))
     phase=k_infty*((x_grid_steady(i,j,k)-1.d0)-t)
     c=c+weights(l)*cos(phase)
     ct=ct-weights(l)*k_infty*(shockxtau_steady(i,k)-C_inf)*sin(phase)
   enddo
   rho_free(i,j,k)=rho_inf+ar*c; u_free(i,j,k)=u_inf+au*c
   v_free(i,j,k)=v_inf+av*c; p_free(i,j,k)=p_inf+ap*c
   t_free(i,j,k)=gamma*mach_ref**2*p_free(i,j,k)/rho_free(i,j,k)
   rho_pert_tau(i,j,k)=ar*ct; u_pert_tau(i,j,k)=au*ct
   v_pert_tau(i,j,k)=av*ct; p_pert_tau(i,j,k)=ap*ct
 enddo
 enddo
 ! All primitive variables here are Cartesian scalars under the polar map.
 call sf_halo_scalar(rho_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(u_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(v_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(w_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(p_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(t_free,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(rho_pert_tau,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(u_pert_tau,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(v_pert_tau,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(w_pert_tau,nx_local,ny,nz_local,overlap,1)
 call sf_halo_scalar(p_pert_tau,nx_local,ny,nz_local,overlap,1)
end subroutine Calculate_freestream

subroutine lns_rk4_vector(n,y,t,dt,rhs)
 integer,intent(in)::n
 real(rk),intent(inout)::y(n)
 real(rk),intent(in)::t,dt
 procedure(lns_vector_rhs)::rhs
 real(rk)::a(n),b(n),c(n),d(n)
 call rhs(n,t,y,a)
 call rhs(n,t+dt/2.d0,y+dt*a/2.d0,b)
 call rhs(n,t+dt/2.d0,y+dt*b/2.d0,c)
 call rhs(n,t+dt,y+dt*c,d)
 y=y+dt*(a+2.d0*b+2.d0*c+d)/6.d0
end subroutine

subroutine lns_stage_vector_rhs(n,t,y,f)
 integer,intent(in)::n
 real(rk),intent(in)::t,y(n)
 real(rk),intent(out)::f(n)
 real(rk)::q(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
 real(rk)::h(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),v(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 integer::i,j,k,l,m
 q=0.d0;h=0.d0;v=0.d0;m=0
 do k=1,nz_local
 do i=1,nx_local
   do j=1,Ny-1
   do l=1,NumVar
     m=m+1;q(l,i,j,k)=y(m)
   enddo
   enddo
   m=m+1;h(i,k)=y(m);m=m+1;v(i,k)=y(m)
 enddo
 enddo
 call Calculate_freestream(0,time_value=t)
 call LNS_Solver_RHS(q,h,v,Rd,ShockAcd,shockAc,0,shocknormalxd,shocknormalyd,shocknormalzd,shockXtaud)
 m=0
 do k=1,nz_local
 do i=1,nx_local
   do j=1,Ny-1
   do l=1,NumVar
     m=m+1;f(m)=Rd(l,i,j,k)
   enddo
   enddo
   m=m+1;f(m)=v(i,k);m=m+1;f(m)=ShockAcd(i,k)
 enddo
 enddo
end subroutine

subroutine lns_startup_step(step)
 integer,intent(in)::step
 integer::n,m,i,j,k,l
 real(rk),allocatable::y(:)
 n=nx_local*nz_local*(NumVar*(Ny-1)+2);allocate(y(n));m=0
 do k=1,nz_local
 do i=1,nx_local
   do j=1,Ny-1
   do l=1,NumVar
     m=m+1;y(m)=LNS_CVp0(l,i,j,k)
   enddo
   enddo
   m=m+1;y(m)=LNS_ShockHp0(i,k);m=m+1;y(m)=LNS_ShockVp0(i,k)
 enddo
 enddo
 call lns_rk4_vector(n,y,(step-1)*LNS_dt,LNS_dt,lns_stage_vector_rhs)
 m=0
 do k=1,nz_local
 do i=1,nx_local
   do j=1,Ny-1
   do l=1,NumVar
     m=m+1;LNS_CVp0(l,i,j,k)=y(m)
   enddo
   enddo
   m=m+1;LNS_ShockHp0(i,k)=y(m);m=m+1;LNS_ShockVp0(i,k)=y(m)
 enddo
 enddo
 call sf_halo_surface(LNS_ShockHp0,nx_local,nz_local,overlap,1)
 call sf_halo_surface(LNS_ShockVp0,nx_local,nz_local,overlap,1)
 call Calculate_freestream(step)
 call LNS_BC_update(LNS_ShockHp0,LNS_ShockVp0,step)
 call lns_sync_physical_state
end subroutine

subroutine lns_sync_physical_state
 integer::i,j,k
 Ucons0=Ucons0_steady+LNS_CVp0
 shockH=shockH_steady+LNS_ShockHp0;shockV=shockV_steady+LNS_ShockVp0
 shockNormalx=shockNormalx_steady+shocknormalxd;shockNormaly=shockNormaly_steady+shocknormalyd
 shockNormalz=shockNormalz_steady+shocknormalzd;shockXtau=shockXtau_steady+shockXtaud
 do k=1-overlap,nz_local+overlap
 do j=1,Ny
 do i=1-overlap,nx_local+overlap
   X_grid(i,j,k)=WallSx(i,k)+WallNormalX(i,k)*shockH(i,k)*Heta(i,j,k)
   Y_grid(i,j,k)=WallSy(i,k)+WallNormalY(i,k)*shockH(i,k)*Heta(i,j,k)
   Z_grid(i,j,k)=WallSz(i,k)+WallNormalZ(i,k)*shockH(i,k)*Heta(i,j,k)
 enddo
 enddo
 enddo
end subroutine

subroutine write_regular_lns_sample(step)
 integer(ik),intent(in) :: step
 real(rk) :: fields(6,nx_local,Ny,nz_local)
 fields(1,:,:,:)=Rho_pert(1:nx_local,:,1:nz_local)
 fields(2,:,:,:)=U_pert(1:nx_local,:,1:nz_local)
 fields(3,:,:,:)=V_pert(1:nx_local,:,1:nz_local)
 fields(4,:,:,:)=W_pert(1:nx_local,:,1:nz_local)
 fields(5,:,:,:)=P_pert(1:nx_local,:,1:nz_local)
 fields(6,:,:,:)=T_pert(1:nx_local,:,1:nz_local)
 call output_phase_vtk(step,step*LNS_dt,fields,LNS_ShockHp0(1:nx_local,1:nz_local), &
      LNS_ShockVp0(1:nx_local,1:nz_local),ShockH_steady(1:nx_local,1:nz_local))
end subroutine write_regular_lns_sample

END Module SF_LNS

subroutine Phase_Locked_Solver(mpi_started,reference_length_m)
 use SF_CFD_Global
 use MPI_Global
 use Monitor,only:Write_Brief_Information,solver_time_scale_s
 use OutputParaView,only:output_phase_vtk,output_unsf_phase_vtk,phase_vtk_index_path
 use SF_Constant,only:FilesForContinue,PertForContinue,LaxFriSmall
 use Transient_Checkpoint,only:restore_transient_checkpoint,write_transient_checkpoint
 use,intrinsic::ieee_arithmetic,only:ieee_is_finite
 implicit none
 integer::ilo,ihi,klo,khi,step_now,hold,iu,cold_from
 real(8)::tn,stage_max,max_projection
 real(8),allocatable::qdir(:,:,:,:),qtrial(:,:,:,:),qmean(:,:,:,:),qr(:,:,:,:),qb(:,:,:,:),qbd(:,:,:,:)
 real(8),allocatable::hist_r(:,:,:,:,:),acc_r(:,:,:,:),sd(:,:),vd(:,:),sd_trial(:,:),vd_trial(:,:)
 real(8),allocatable::ar(:,:),ard(:,:),hist_h(:,:,:),hist_a(:,:,:),acc_h(:,:),acc_a(:,:)
 real(8),allocatable::nx0(:,:),ny0(:,:),nz0(:,:),xt0(:,:),nxd(:,:),nyd(:,:),nzd(:,:),xtd(:,:)
 real(8),allocatable::far_r(:,:,:),far_u(:,:,:),far_p(:,:,:),same_zero(:,:,:)
 real(8),allocatable::wave_r(:,:,:),wave_u(:,:,:),wave_p(:,:,:),wave_rt(:,:,:),wave_ut(:,:,:),wave_pt(:,:,:)
 real(8),allocatable::x_shock(:,:),phase(:,:),amplitude(:,:),derivative(:,:)
 real(8)::diags(3),half,weight(4)
 character(200)::fname
 character(12)::result_dir,read_result_dir
 logical::continue_from_state,nonlinear,phase_done,resume_exists,legacy_state,have_vtk_window
 integer,parameter::phase_count=32
 integer::sample_start,stable_cycles,finished_step,history_slots,sample_periods,period_steps
 real(8)::phase_trace(15,phase_count),previous_trace(15,phase_count),sampling_frequency
 integer::timing_unit,diagnostic_unit
 real(8),intent(in)::mpi_started,reference_length_m
 real(8)::loop_started,step_started,step_seconds,step_total
 real(8)::time_scale_s,local_cfl_rate,screen_cfl,residual_scale
 real(8)::local_averages(4),screen_averages(4),flow_points,wall_points
 logical::sampling_before,measure_cfl,screen_header,screen_row
 character(80)::timing_name
 nonlinear=AnalysisType==2
 sample_periods=Phase_Sample_Periods
 period_steps=phase_count*StepsWriteData
 continue_from_state=IF_Continue_LNS==1
 if(nonlinear)continue_from_state=continue_from_state.or.IF_Continue_Calculate==1
 result_dir=flow_results_directory()
 measure_cfl=.false.
 screen_cfl=0.d0
 if(ModelType/=4.or.(.not.nonlinear.and.AnalysisType/=3).or.Select_Scheme/=5.or.Pert_Type/=1)then
   if(MyId==0)write(*,*)'Phase_Locked requires ModelType=4, AnalysisType=2 or 3, Select_Scheme=5 and Pert_Type=1.'
   call MPI_Abort(MPI_COMM_WORLD,61,ierr)
 endif
 sampling_frequency=k_infty*C_inf/(2.d0*acos(-1.d0))
 if(StepsWriteData<1.or.abs(sampling_frequency*LNS_dt*StepsWriteData*phase_count-1.d0)>1.d-12) &
   call MPI_Abort(MPI_COMM_WORLD,72,ierr)
 if(V_inf/=0.d0.or.W_inf/=0.d0.or.LNS_dt<=0.d0)call MPI_Abort(MPI_COMM_WORLD,62,ierr)
 ! Scale nondimensional time by L_ref/U_inf.
 if(min(Te_ref,gamma,mach_ref,reference_length_m)<=0.d0)call MPI_Abort(MPI_COMM_WORLD,73,ierr)
 time_scale_s=solver_time_scale_s(reference_length_m)
 if(MyId==0)then
   if(continue_from_state)then
     open(newunit=diagnostic_unit,file='phase_progress.log',status='unknown',position='append',action='write')
   else
     open(newunit=diagnostic_unit,file='phase_progress.log',status='replace',action='write')
   endif
   write(diagnostic_unit,'(a,1x,es25.16)')'PHASE_PHYSICAL_TIME_SCALE_S',time_scale_s
   flush(diagnostic_unit)
 endif
 call Parallel_SplitXZ
 call allocate_grid_only
 call Parallel_Allocate
 call Initialize_Grid_For_Model
 deallocate(X_grid,Y_grid,Z_grid,X_grid_total,Y_grid_total,Z_grid_total)
 deallocate(HetaDxi_total,HetaDeta_total,HetaDzeta_total)
 ilo=1-overlap;ihi=nx_local+overlap
 klo=1-overlap;khi=nz_local+overlap
 if(MyId==0)write(*,"(A)")"We are reading the Steady fields from previous simulation"
 write(fname,'(a,a,i5.5,a)')'RESU_STEADY/',trim(FilesForContinue),MyId,'.flowsfg'
 open(newunit=iu,file=trim(fname),form='unformatted',status='old',action='read')
 if(MyId==0)then
   write(*,"(A)")"The CONT file exists, we will read the steady state from it"
   write(*,*)"Reading flow"
 endif
 read(iu)Ucons0
 close(iu)
 if(MyId==0)write(*,*)"Reading ShockH and ShockV"
 write(fname,'(a,a,i5.5,a)')'RESU_STEADY/',trim(FilesForContinue),MyId,'.shksfg'
 open(newunit=iu,file=trim(fname),form='unformatted',status='old',action='read')
 read(iu)ShockH
 read(iu)ShockV
 close(iu)
 if(MyId==0)then
   write(*,"(A)")"We have read the steady fields from previous simulation"
   write(*,"(A)")"========================================================================================="
 endif
 allocate(qdir,mold=Ucons0);allocate(qtrial,mold=Ucons0);allocate(qmean,mold=Ucons0)
 allocate(qr,mold=Ucons0);allocate(qb,mold=Ucons0);allocate(qbd,mold=Ucons0)
 history_slots=3
 if(nonlinear)history_slots=0
 allocate(hist_r(5,ilo:ihi,ny,klo:khi,0:history_slots));allocate(acc_r,mold=Ucons0)
 allocate(sd,mold=ShockH);allocate(vd,mold=ShockH)
 allocate(sd_trial,mold=ShockH);allocate(vd_trial,mold=ShockH)
 allocate(ar,mold=ShockH);allocate(ard,mold=ShockH)
 allocate(hist_h(ilo:ihi,klo:khi,0:history_slots));allocate(hist_a(ilo:ihi,klo:khi,0:history_slots))
 allocate(acc_h,mold=ShockH);allocate(acc_a,mold=ShockH)
 allocate(nx0,mold=ShockH);allocate(ny0,mold=ShockH);allocate(nz0,mold=ShockH);allocate(xt0,mold=ShockH)
 allocate(nxd,mold=ShockH);allocate(nyd,mold=ShockH);allocate(nzd,mold=ShockH);allocate(xtd,mold=ShockH)
 allocate(far_r(ilo:ihi,ny,klo:khi),far_u(ilo:ihi,ny,klo:khi),far_p(ilo:ihi,ny,klo:khi),same_zero(ilo:ihi,ny,klo:khi))
 allocate(wave_r,mold=far_r);allocate(wave_u,mold=far_r);allocate(wave_p,mold=far_r)
 allocate(wave_rt,mold=far_r);allocate(wave_ut,mold=far_r);allocate(wave_pt,mold=far_r)
 allocate(x_shock,mold=ShockH);allocate(phase,mold=ShockH)
 allocate(amplitude,mold=ShockH);allocate(derivative,mold=ShockH)
 x_shock=WallSX+WallNormalX*ShockH*Heta(:,ny,:)
 far_r=rho_inf;far_u=u_inf;far_p=p_inf;same_zero=0.d0
 wave_r=0.d0;wave_u=0.d0;wave_p=0.d0;wave_rt=0.d0;wave_ut=0.d0;wave_pt=0.d0
 qdir=0.d0;sd=0.d0;vd=0.d0;hist_r=0.d0;hist_h=0.d0;hist_a=0.d0
 if(nonlinear)then
   qdir=Ucons0;sd=ShockH;vd=ShockV
 endif
 phase_trace=0.d0;previous_trace=0.d0
 sample_start=-1;stable_cycles=0;phase_done=.false.
 if(LNS_Steps_Max==0)then
   call tangent_check
   if(MyId==0)close(diagnostic_unit)
   return
 endif
 weight=[55.d0,-59.d0,37.d0,-9.d0]/24.d0
 if(.not.nonlinear)then
   call evaluate_nonlinear(0.d0,Ucons0,ShockH,ShockV,.false.,.true.)
   call MPI_Allreduce(local_cfl_rate,screen_cfl,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
   screen_cfl=screen_cfl*LNS_dt
 endif
 flow_points=dble(nx_local)*(ny-2)*nz_local
 wall_points=dble(nx_local)*nz_local
 cold_from=0
 if(continue_from_state)then
   call restore_phase_checkpoint(cold_from,legacy_state)
   have_vtk_window=.false.
   if(.not.legacy_state.and.sample_start>=0)then
     fname=phase_vtk_index_path(sample_start*StepsWriteData)
     inquire(file=trim(fname),exist=have_vtk_window)
   endif
   if(stable_cycles<Phase_Stable_Matches)then
     sample_start=-1
   else if(sample_start<0.or..not.have_vtk_window)then
     ! Begin a complete VTK window when migrating a checkpoint with earlier sampling output.
     sample_start=max(sample_start,((cold_from+period_steps-1)/period_steps)*phase_count)
     if(MyId==0)then
       write(diagnostic_unit,*)'PHASE_SAMPLING_RESUME',sample_start*StepsWriteData,stable_cycles
       flush(diagnostic_unit)
     endif
   else
     phase_done=cold_from/StepsWriteData>sample_start+sample_periods*phase_count-1
   endif
 else
   call evaluate(0.d0,qdir,sd,vd,.false.)
   max_projection=maxval(abs(qb(:,1:nx_local,:,1:nz_local)-Ucons0(:,1:nx_local,:,1:nz_local)))
   call MPI_Allreduce(max_projection,stage_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
   if(MyId==0)write(diagnostic_unit,*)'PHASE_BASEFLOW_PROJECTION_MAX',stage_max
   max_projection=max(maxval(abs(qr(:,1:nx_local,:,1:nz_local))),maxval(abs(ar(1:nx_local,1:nz_local))))
   call MPI_Allreduce(max_projection,stage_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
   if(MyId==0)then
     write(diagnostic_unit,*)'PHASE_BASEFLOW_NONDIM_RHS_ABS_MAX',stage_max
     flush(diagnostic_unit)
   endif
   if(.not.nonlinear)then
     if(max(maxval(abs(acc_r)),maxval(abs(ard)))>1.d-12)call MPI_Abort(MPI_COMM_WORLD,65,ierr)
   endif
 endif
 if(MyId==0)then
   write(timing_name,'(a,i9.9,a,i9.9,a)') 'step_timing_from_',cold_from,'_through_',LNS_Steps_Max,'.csv'
   open(newunit=timing_unit,file=trim(timing_name),status='new',action='write')
   write(timing_unit,'(a)') 'step,solver_time,step_wall_s,accumulated_step_wall_s,'// &
       'block_loop_wall_s,block_mpi_wall_s,physical_time_s'
 endif
 if(NumProcess>1)call MPI_Barrier(MPI_COMM_WORLD,ierr)
 loop_started=MPI_Wtime()
 step_total=0.d0
 if(MyId==0)then
   write(diagnostic_unit,*)'PHASE_TIMING_BLOCK_START',cold_from,loop_started-mpi_started
   flush(diagnostic_unit)
 endif
 do step_now=cold_from+1,LNS_Steps_Max
   step_started=MPI_Wtime()
   tn=(step_now-1)*LNS_dt
   hold=mod(step_now-1,4)
   screen_header=mod(step_now-1,20*StepsOutputScreen)==0
   screen_row=mod(step_now,StepsOutputScreen)==0
   measure_cfl=nonlinear.and.screen_header
   call evaluate(tn,qdir,sd,vd,.true.)
   if(measure_cfl)then
     call MPI_Allreduce(local_cfl_rate,screen_cfl,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
     screen_cfl=screen_cfl*LNS_dt
     measure_cfl=.false.
   endif
   sampling_before=sample_start>=0
   call periodic_monitor(step_now-1)
   if(MyId==0.and..not.sampling_before.and.sample_start>=0)then
     write(diagnostic_unit,*)'PHASE_TIMING_PERIODIC_STABLE',step_now-1,MPI_Wtime()-loop_started,MPI_Wtime()-mpi_started
     flush(diagnostic_unit)
   endif
   if (phase_done) then
     call checkpoint(step_now-1)
     exit
   endif
   if(.not.nonlinear)then
     hist_r(:,:,:,:,hold)=acc_r
     hist_h(:,:,hold)=vd
     hist_a(:,:,hold)=ard
   endif
   if(nonlinear.or.step_now<=3)then
     call rk4_start(tn)
     residual_scale=LNS_dt/6.d0
   else
     call adams_bashforth(hold)
     residual_scale=LNS_dt
   endif
   if(step_now==LNS_Steps_Max.or.mod(step_now,phase_count*StepsWriteData)==0)then
     call checkpoint(step_now)
   endif
   if(NumProcess>1)call MPI_Barrier(MPI_COMM_WORLD,ierr)
   if(MyId==0)then
     step_seconds=MPI_Wtime()-step_started
     step_total=step_total+step_seconds
     write(timing_unit,'(i0,6(",",es25.16))') step_now,step_now*LNS_dt,step_seconds,step_total, &
          MPI_Wtime()-loop_started,MPI_Wtime()-mpi_started,step_now*LNS_dt*time_scale_s
     flush(timing_unit)
   endif
   if(MyId==0.and.(step_now<=3.or.mod(step_now,StepsOutputScreen)==0.or.step_now==LNS_Steps_Max))then
     write(diagnostic_unit,*)'PHASE_STEP',step_now,step_now*LNS_dt
     flush(diagnostic_unit)
   endif
   if(screen_header.or.screen_row)then
     screen_averages=0.d0
     if(screen_row)then
       local_averages(1)=sum(abs(qmean(1,1:nx_local,2:ny-1,1:nz_local)))/flow_points
       local_averages(2)=sum(abs(qmean(5,1:nx_local,2:ny-1,1:nz_local)))/flow_points
       local_averages(3)=sqrt(sum(acc_h(1:nx_local,1:nz_local)**2)/wall_points)
       local_averages(4)=sqrt(sum(acc_a(1:nx_local,1:nz_local)**2)/wall_points)
       local_averages=local_averages*residual_scale/NumProcess
       call MPI_Allreduce(local_averages,screen_averages,4,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
     endif
     call Write_Brief_Information(step_now,screen_cfl,LNS_dt,screen_averages,mpi_started)
   endif
 enddo
 finished_step=step_now-1
 if(MyId==0)then
   close(timing_unit)
   write(diagnostic_unit,*)'PHASE_TIMING_BLOCK_FINISH',finished_step,MPI_Wtime()-loop_started,MPI_Wtime()-mpi_started
   flush(diagnostic_unit)
 endif
 if (MyId==0) then
   if (phase_done) then
     write(diagnostic_unit,*)'PHASE_COMPLETE',finished_step
   else
     write(diagnostic_unit,*)'PHASE_CHECKPOINTED',finished_step
   endif
   close(diagnostic_unit)
 endif
contains
 subroutine evaluate(at,qt,ht,vt,forcing)
 real(8),intent(in)::at,qt(5,ilo:ihi,ny,klo:khi),ht(ilo:ihi,klo:khi),vt(ilo:ihi,klo:khi)
 logical,intent(in)::forcing
 integer::bad,global_bad
 if(nonlinear)then
   call evaluate_nonlinear(at,qt,ht,vt,forcing,measure_cfl)
 else
 if(forcing)then
   phase=k_infty*(x_shock-1.d0-C_inf*at)
   amplitude=epsilon*cos(phase)
   derivative=-epsilon*k_infty*(WallNormalX*ShockV-C_inf)*sin(phase)
   wave_r(:,ny,:)=mach_ref*amplitude
   wave_u(:,ny,:)=amplitude
   wave_p(:,ny,:)=amplitude/mach_ref
   wave_rt(:,ny,:)=mach_ref*derivative
   wave_ut(:,ny,:)=derivative
   wave_pt(:,ny,:)=derivative/mach_ref
 endif
 call sf_baseflow_residual_d(Ucons0,qt,ShockH,ht,ShockV,vt, &
   far_r,wave_r,far_u,wave_u,same_zero,same_zero,same_zero,same_zero,far_p,wave_p, &
   same_zero,wave_rt,same_zero,wave_ut,same_zero,same_zero,same_zero,same_zero,same_zero,wave_pt, &
   nx_local,ny,nz_local,overlap,gamma,mach_ref,re_ref,csthlnd_ref,pr_ref,LaxFriSmall, &
   wallsx,wallsy,wallsz,wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta,wallsydzeta,wallszdzeta, &
   wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi,wallnormalydxi,wallnormalzdxi, &
   wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta,hetadxi,hetadeta,hetadzeta, &
   ModelType,npx,npx0,Select_Scheme,twall,qr,acc_r,ar,ard,nx0,nxd,ny0,nyd,nz0,nzd,xt0,xtd,qb,qbd,diags)
 endif
 bad=0
 if(.not.all(ieee_is_finite(acc_r(:,1:nx_local,:,1:nz_local))))bad=1
 if(.not.all(ieee_is_finite(ard(1:nx_local,1:nz_local))))bad=1
 call MPI_Allreduce(bad,global_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(global_bad/=0)call MPI_Abort(MPI_COMM_WORLD,66,ierr)
 end subroutine

 subroutine evaluate_nonlinear(at,qt,ht,vt,forcing,measure_rate)
 real(8),intent(in)::at,qt(5,ilo:ihi,ny,klo:khi),ht(ilo:ihi,klo:khi),vt(ilo:ihi,klo:khi)
 logical,intent(in)::forcing,measure_rate
 amplitude=0.d0;derivative=0.d0
 if(forcing)then
   x_shock=WallSX+WallNormalX*ht*Heta(:,ny,:)
   phase=k_infty*(x_shock-1.d0-C_inf*at)
   amplitude=epsilon*cos(phase)
   derivative=-epsilon*k_infty*(WallNormalX*vt-C_inf)*sin(phase)
 endif
 far_r(:,ny,:)=rho_inf+mach_ref*amplitude
 far_u(:,ny,:)=u_inf+amplitude
 far_p(:,ny,:)=p_inf+amplitude/mach_ref
 wave_rt(:,ny,:)=mach_ref*derivative
 wave_ut(:,ny,:)=derivative
 wave_pt(:,ny,:)=derivative/mach_ref
 call sf_baseflow_residual(qt,ht,vt,far_r,far_u,same_zero,same_zero,far_p, &
   wave_rt,wave_ut,same_zero,same_zero,wave_pt,nx_local,ny,nz_local,overlap, &
   gamma,mach_ref,re_ref,csthlnd_ref,pr_ref,LaxFriSmall, &
   wallsx,wallsy,wallsz,wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta,wallsydzeta,wallszdzeta, &
   wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi,wallnormalydxi,wallnormalzdxi, &
   wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta,hetadxi,hetadeta,hetadzeta, &
   ModelType,npx,npx0,Select_Scheme,twall,acc_r,ard,nx0,ny0,nz0,xt0,qb,diags,measure_rate,local_cfl_rate)
 qr=acc_r;ar=ard
 end subroutine evaluate_nonlinear

 subroutine tangent_check
 integer::i,j,k,m
 real(8)::a,errors(2,2),global_errors(2,2),diag_now(3),shape
 real(8),allocatable::rbase(:,:,:,:),abase(:,:),rnow(:,:,:,:),anow(:,:)
 allocate(rbase,mold=Ucons0);allocate(rnow,mold=Ucons0)
 allocate(abase,mold=ShockH);allocate(anow,mold=ShockH)
 qdir=0.d0
 do k=1,nz_local
 do i=1,nx_local
   shape=1.d0+.1d0*cos(2.d0*acos(-1.d0)*(K_offset(npz)+k-2)/Nz)
   sd(i,k)=1.d-3*ShockH(i,k)*shape
   vd(i,k)=2.d-3*shape
   do j=1,ny
     qdir(:,i,j,k)=1.d-2*shape*(1.d0+.1d0*Heta(i,j,k))*[1.d0,.1d0,.15d0,.2d0,1.5d0]
   enddo
 enddo
 enddo
 call evaluate(0.d0,qdir,sd,vd,.true.)
 rbase=qr;abase=ar
 do m=1,2
   a=.1d0**m
   qtrial=Ucons0+a*qdir
   sd_trial=ShockH+a*sd
   vd_trial=ShockV+a*vd
   call sf_baseflow_residual(qtrial,sd_trial,vd_trial, &
     far_r+a*wave_r,far_u+a*wave_u,same_zero,same_zero,far_p+a*wave_p, &
     a*wave_rt,a*wave_ut,same_zero,same_zero,a*wave_pt, &
     nx_local,ny,nz_local,overlap,gamma,mach_ref,re_ref,csthlnd_ref,pr_ref,LaxFriSmall, &
     wallsx,wallsy,wallsz,wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta,wallsydzeta,wallszdzeta, &
     wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi,wallnormalydxi,wallnormalzdxi, &
     wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta,hetadxi,hetadeta,hetadzeta, &
     ModelType,npx,npx0,Select_Scheme,twall,rnow,anow,nx0,ny0,nz0,xt0,qb,diag_now,.false.,local_cfl_rate)
   errors(1,m)=maxval(abs(rnow(:,1:nx_local,:,:)-rbase(:,1:nx_local,:,:)-a*acc_r(:,1:nx_local,:,:)))
   errors(2,m)=maxval(abs(anow(1:nx_local,:)-abase(1:nx_local,:)-a*ard(1:nx_local,:)))
 enddo
 call MPI_Allreduce(errors,global_errors,4,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(MyId==0)then
   write(diagnostic_unit,*)'PHASE_TAYLOR_ABS_FLOW_AND_SHOCK',global_errors
   write(diagnostic_unit,*)'PHASE_TAYLOR_ORDERS',log10(global_errors(:,1)/global_errors(:,2))
   flush(diagnostic_unit)
 endif
 if(any(global_errors(:,2)<=0.d0))call MPI_Abort(MPI_COMM_WORLD,70,ierr)
 if(any(abs(log10(global_errors(:,1)/global_errors(:,2))-2.d0)>.2d0))call MPI_Abort(MPI_COMM_WORLD,71,ierr)
 end subroutine

 subroutine rk4_start(t)
 real(8),intent(in)::t
 real(8)::a
 integer::stage
 qmean=acc_r;acc_h=vd;acc_a=ard
 sd_trial=vd
 half=.5d0*LNS_dt
 do stage=2,4
    a=half
    if(stage==4)a=LNS_dt
    qtrial=qdir+a*acc_r
    sd_trial=sd+a*sd_trial
    vd_trial=vd+a*ard
    call evaluate(t+a,qtrial,sd_trial,vd_trial,.true.)
    a=2.d0
    if(stage==4)a=1.d0
    qmean=qmean+a*acc_r
    acc_h=acc_h+a*vd_trial
    acc_a=acc_a+a*ard
    sd_trial=vd_trial
 enddo
 qdir=qdir+LNS_dt*qmean/6.d0
 sd=sd+LNS_dt*acc_h/6.d0
 vd=vd+LNS_dt*acc_a/6.d0
 end subroutine

 subroutine adams_bashforth(here)
 integer,intent(in)::here
 integer::p,idx
 if(screen_row)then
   qmean(1,:,:,:)=0.d0
   qmean(5,:,:,:)=0.d0
   acc_h=0.d0
   acc_a=0.d0
 endif
 do p=1,4
    idx=modulo(here+1-p,4)
    if(screen_row)then
      qmean(1,:,:,:)=qmean(1,:,:,:)+weight(p)*hist_r(1,:,:,:,idx)
      qmean(5,:,:,:)=qmean(5,:,:,:)+weight(p)*hist_r(5,:,:,:,idx)
      acc_h=acc_h+weight(p)*hist_h(:,:,idx)
      acc_a=acc_a+weight(p)*hist_a(:,:,idx)
    endif
    qdir=qdir+LNS_dt*weight(p)*hist_r(:,:,:,:,idx)
    sd=sd+LNS_dt*weight(p)*hist_h(:,:,idx)
    vd=vd+LNS_dt*weight(p)*hist_a(:,:,idx)
 enddo
 end subroutine


 real(8) function wall_pressure_perturbation(i,k) result(p)
 integer,intent(in)::i,k
 real(8)::ub(3),bpressure,qrho
 ub=Ucons0(2:4,i,1,k)/Ucons0(1,i,1,k)
 if (nonlinear) then
   qrho=qb(1,i,1,k)
   bpressure=(gamma-1.d0)*(Ucons0(5,i,1,k)-.5d0*sum(ub*Ucons0(2:4,i,1,k)))
   p=(gamma-1.d0)*(qb(5,i,1,k)-.5d0*sum(qb(2:4,i,1,k)**2)/qrho)-bpressure
 else
   p=(gamma-1.d0)*(qbd(5,i,1,k)-sum(ub*qbd(2:4,i,1,k))+.5d0*sum(ub*ub)*qbd(1,i,1,k))
 endif
 end function wall_pressure_perturbation

 subroutine periodic_monitor(n)
 integer,intent(in)::n
 integer::j,m,i,k,gx,gz,ordinal,slot,cycle,station
 real(8)::local(15),global(15),change,reference
 if (phase_done.or.mod(n,StepsWriteData)/=0) return
 ordinal=n/StepsWriteData
 if (sample_start>=0) then
   if (ordinal>=sample_start)then
     if(nonlinear)then
       call output_unsf_phase_vtk(n,n*LNS_dt,qb,Ucons0,sd,vd,ShockH,ShockV)
     else
       call write_3d_lns_sample(n)
     endif
     call observe(n)
   endif
   if (ordinal==sample_start+sample_periods*phase_count-1) phase_done=.true.
   return
 endif
 slot=mod(ordinal,phase_count)+1
 cycle=ordinal/phase_count
 local=0.d0
 ! Relative grid indices include upstream, middle and downstream stations.
 ! Meridians span both principal axes and intermediate azimuths.
 do j=1,3
   gx=1+nint(real(Nx-1,8)*real(j,8)/4.d0)
   i=gx-I_offset(npx)+1
   if (i<1.or.i>nx_local) cycle
   do m=1,5
     gz=1+nint(real(Nz,8)*real(m-1,8)/8.d0)
     k=gz-K_offset(npz)+1
     if (k<1.or.k>nz_local) cycle
     station=(j-1)*5+m
     local(station)=wall_pressure_perturbation(i,k)
   enddo
 enddo
 call MPI_Allreduce(local,global,15,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 phase_trace(:,slot)=global
 if (slot/=phase_count) return
 if (cycle>0) then
   change=0.d0
   do station=1,15
     reference=max(1.d-12,1.d-5*epsilon,sqrt(sum(previous_trace(station,:)**2)))
     change=max(change,sqrt(sum((phase_trace(station,:)-previous_trace(station,:))**2))/reference)
   enddo
   if (change<=.01d0.and.maxval(abs(phase_trace))>=1.d-3*epsilon) then
     stable_cycles=stable_cycles+1
   else
     stable_cycles=0
   endif
   if(MyId==0)write(diagnostic_unit,*)'PHASE_PERIODIC_CHECK',cycle+1,change,stable_cycles
   if (stable_cycles>=Phase_Stable_Matches) then
     sample_start=(cycle+1)*phase_count
     if(MyId==0)write(diagnostic_unit,*)'PHASE_SAMPLING_ENABLED',sample_start*StepsWriteData
   endif
 endif
 previous_trace=phase_trace
 if(MyId==0)flush(diagnostic_unit)
 end subroutine periodic_monitor


 subroutine observe(n)
 integer,intent(in)::n
 integer::i,k
 real(8)::p_loc,p_peak
 p_loc=0.d0
 do k=1,nz_local
 do i=1,nx_local
   p_loc=max(p_loc,abs(wall_pressure_perturbation(i,k)))
 enddo
 enddo
 call MPI_Allreduce(p_loc,p_peak,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 if(MyId==0)then
   write(diagnostic_unit,*)'PHASE_OBSERVATION',n,n*LNS_dt,p_peak
   flush(diagnostic_unit)
 endif
 end subroutine

 subroutine write_3d_lns_sample(n)
 integer,intent(in)::n
 integer::i,j,k
 real(8)::fields(6,nx_local,ny,nz_local),base_velocity(3),base_pressure,base_temperature,inverse_density

 do k=1,nz_local
 do j=1,ny
 do i=1,nx_local
   inverse_density=1.d0/qb(1,i,j,k)
   base_velocity=qb(2:4,i,j,k)*inverse_density
   base_pressure=(gamma-1.d0)*(qb(5,i,j,k)-.5d0*dot_product(base_velocity,qb(2:4,i,j,k)))
   base_temperature=gamma*mach_ref**2*base_pressure*inverse_density
   call CVtoU_pert(qb(1,i,j,k),base_velocity(1),base_velocity(2),base_velocity(3),base_pressure,qbd(:,i,j,k), &
                  fields(1,i,j,k),fields(2,i,j,k),fields(3,i,j,k),fields(4,i,j,k),fields(5,i,j,k))
   fields(6,i,j,k)=(gamma*mach_ref**2*fields(5,i,j,k)-base_temperature*fields(1,i,j,k))*inverse_density
 enddo
 enddo
 enddo
 call output_phase_vtk(n,n*LNS_dt,fields,sd(1:nx_local,1:nz_local),vd(1:nx_local,1:nz_local), &
      ShockH(1:nx_local,1:nz_local))
 end subroutine write_3d_lns_sample

 subroutine phase_checkpoint_path(n,suffix,name)
 integer,intent(in)::n
 character(*),intent(in)::suffix
 character(*),intent(out)::name
 character(14)::prefix
 prefix=PertForContinue
 if(nonlinear)prefix=FilesForContinue
 write(name,'(a,"/",a,"_",i8.8,"_",i5.5,a)')trim(result_dir),trim(prefix),n,MyId,suffix
 end subroutine phase_checkpoint_path

 subroutine restore_phase_checkpoint(n,legacy_state)
 integer,intent(out)::n
 logical,intent(out)::legacy_state
 integer::unit,next_step,status
 character(200)::data_path

 inquire(file=trim(result_dir)//'/restart_meta.dat',exist=resume_exists)
 legacy_state=.not.resume_exists
 if(resume_exists)then
   call restore_transient_checkpoint(next_step,StepsWriteData)
   n=next_step-1
   call phase_checkpoint_path(n,'.flowsfg',data_path)
   call open_phase_checkpoint(data_path,n,unit)
   read(unit,iostat=status)qdir,hist_r
   close(unit)
   call check_phase_io(status,data_path)
   call phase_checkpoint_path(n,'.shksfg',data_path)
   call open_phase_checkpoint(data_path,n,unit)
   read(unit,iostat=status)sd,vd,hist_h,hist_a,sample_start,stable_cycles,phase_trace,previous_trace
 else
   ! Former releases stored both rank arrays in one stream and used a separate step pointer.
   read_result_dir=result_dir
   inquire(file=trim(result_dir)//'/phase_resume_step.txt',exist=resume_exists)
   if(nonlinear.and..not.resume_exists)read_result_dir='LNSResults'
   data_path=trim(read_result_dir)//'/phase_resume_step.txt'
   open(newunit=unit,file=data_path,status='old',action='read',iostat=status)
   call check_phase_io(status,data_path)
   read(unit,*,iostat=status)n
   close(unit)
   call check_phase_io(status,data_path)
   if(n<3.or.n>LNS_Steps_Max)call check_phase_io(1,data_path)
   write(data_path,'(a,"/phase_checkpoint_",i8.8,"_",i5.5,a)')trim(read_result_dir),n,MyId,'.bin'
   call open_phase_checkpoint(data_path,n,unit)
   read(unit,iostat=status)qdir,sd,vd,hist_r,hist_h,hist_a,sample_start,stable_cycles,phase_trace,previous_trace
 endif
 close(unit)
 call check_phase_io(status,data_path)
 end subroutine restore_phase_checkpoint

 subroutine open_phase_checkpoint(path,n,unit)
 character(*),intent(in)::path
 integer,intent(in)::n
 integer,intent(out)::unit
 integer::status,read_step,nx_rank,ny_rank,nz_rank,npx_check,npz_check
 real(8)::dt_check

 open(newunit=unit,file=path,form='unformatted',access='stream',status='old',action='read',iostat=status)
 call check_phase_io(status,path)
 read(unit,iostat=status)read_step,nx_rank,ny_rank,nz_rank,npx_check,npz_check,dt_check
 call check_phase_io(status,path)
 if(read_step/=n.or.nx_rank/=nx_local.or.ny_rank/=ny.or.nz_rank/=nz_local.or. &
    npx_check/=npx0.or.npz_check/=npz0.or.dt_check/=LNS_dt)call check_phase_io(1,path)
 end subroutine open_phase_checkpoint

 subroutine check_phase_io(status,path)
 integer,intent(in)::status
 character(*),intent(in)::path
 if(status==0)return
 write(*,'(a,i0,2a)')'Invalid or incomplete checkpoint for MPI rank ',MyId,': ',trim(path)
 call MPI_Abort(MPI_COMM_WORLD,64,ierr)
 end subroutine check_phase_io

 subroutine checkpoint(n)
 integer,intent(in)::n
 integer::unit,status,close_status
 character(200)::data_path

 call phase_checkpoint_path(n,'.flowsfg',data_path)
 open(newunit=unit,file=data_path,form='unformatted',access='stream',status='replace',action='write',iostat=status)
 call check_phase_io(status,data_path)
 write(unit,iostat=status)n,nx_local,ny,nz_local,npx0,npz0,LNS_dt,qdir,hist_r
 close(unit,iostat=close_status)
 call check_phase_io(status,data_path)
 call check_phase_io(close_status,data_path)
 call phase_checkpoint_path(n,'.shksfg',data_path)
 open(newunit=unit,file=data_path,form='unformatted',access='stream',status='replace',action='write',iostat=status)
 call check_phase_io(status,data_path)
 write(unit,iostat=status)n,nx_local,ny,nz_local,npx0,npz0,LNS_dt,sd,vd,hist_h,hist_a, &
      sample_start,stable_cycles,phase_trace,previous_trace
 close(unit,iostat=close_status)
 call check_phase_io(status,data_path)
 call check_phase_io(close_status,data_path)
 call write_transient_checkpoint(n,StepsWriteData)
 end subroutine checkpoint
subroutine allocate_grid_only
 integer::nx_min,nx_max,nz_min,nz_max,nz_total_max
 nx_min=1-overlap;nx_max=nx_local+overlap
 nz_min=1-overlap;nz_max=nz_local+overlap;nz_total_max=Nz+overlap
 allocate(Sxi_Surface(nx_min:nx_max,nz_min:nz_max))
 Sxi_Surface=0.d0
 allocate(Sxi_Surface_total(nx_min:nx_max,nz_min:nz_total_max))
 Sxi_Surface_total=0.d0
 allocate(WallSX(nx_min:nx_max,nz_min:nz_max))
 WallSX=0.d0
 allocate(WallSY(nx_min:nx_max,nz_min:nz_max))
 WallSY=0.d0
 allocate(WallSZ(nx_min:nx_max,nz_min:nz_max))
 WallSZ=0.d0
 allocate(WallSXdxi(nx_min:nx_max,nz_min:nz_max))
 WallSXdxi=0.d0
 allocate(WallSYdxi(nx_min:nx_max,nz_min:nz_max))
 WallSYdxi=0.d0
 allocate(WallSZdxi(nx_min:nx_max,nz_min:nz_max))
 WallSZdxi=0.d0
 allocate(WallSXdzeta(nx_min:nx_max,nz_min:nz_max))
 WallSXdzeta=0.d0
 allocate(WallSYdzeta(nx_min:nx_max,nz_min:nz_max))
 WallSYdzeta=0.d0
 allocate(WallSZdzeta(nx_min:nx_max,nz_min:nz_max))
 WallSZdzeta=0.d0
 allocate(WALLSX_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSX_total=0.d0
 allocate(WALLSY_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSY_total=0.d0
 allocate(WALLSZ_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSZ_total=0.d0
 allocate(WALLSXdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSXdxi_total=0.d0
 allocate(WALLSYdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSYdxi_total=0.d0
 allocate(WALLSZdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSZdxi_total=0.d0
 allocate(WALLSXdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSXdzeta_total=0.d0
 allocate(WALLSYdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSYdzeta_total=0.d0
 allocate(WALLSZdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WALLSZdzeta_total=0.d0
 allocate(WallNormalX(nx_min:nx_max,nz_min:nz_max))
 WallNormalX=0.d0
 allocate(WallNormalY(nx_min:nx_max,nz_min:nz_max))
 WallNormalY=0.d0
 allocate(WallNormalZ(nx_min:nx_max,nz_min:nz_max))
 WallNormalZ=0.d0
 allocate(WallNormalXdxi(nx_min:nx_max,nz_min:nz_max))
 WallNormalXdxi=0.d0
 allocate(WallNormalYdxi(nx_min:nx_max,nz_min:nz_max))
 WallNormalYdxi=0.d0
 allocate(WallNormalZdxi(nx_min:nx_max,nz_min:nz_max))
 WallNormalZdxi=0.d0
 allocate(WallNormalXdzeta(nx_min:nx_max,nz_min:nz_max))
 WallNormalXdzeta=0.d0
 allocate(WallNormalYdzeta(nx_min:nx_max,nz_min:nz_max))
 WallNormalYdzeta=0.d0
 allocate(WallNormalZdzeta(nx_min:nx_max,nz_min:nz_max))
 WallNormalZdzeta=0.d0
 allocate(WallNormalX_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalX_total=0.d0
 allocate(WallNormalY_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalY_total=0.d0
 allocate(WallNormalZ_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalZ_total=0.d0
 allocate(WallNormalXdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalXdxi_total=0.d0
 allocate(WallNormalYdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalYdxi_total=0.d0
 allocate(WallNormalZdxi_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalZdxi_total=0.d0
 allocate(WallNormalXdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalXdzeta_total=0.d0
 allocate(WallNormalYdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalYdzeta_total=0.d0
 allocate(WallNormalZdzeta_total(nx_min:nx_max,nz_min:nz_total_max))
 WallNormalZdzeta_total=0.d0
 allocate(Heta(nx_min:nx_max,1:Ny,nz_min:nz_max))
 Heta=0.d0
 allocate(HetaDxi(nx_min:nx_max,1:Ny,nz_min:nz_max))
 HetaDxi=0.d0
 allocate(HetaDeta(nx_min:nx_max,1:Ny,nz_min:nz_max))
 HetaDeta=0.d0
 allocate(HetaDzeta(nx_min:nx_max,1:Ny,nz_min:nz_max))
 HetaDzeta=0.d0
 allocate(HetaDxi_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 HetaDxi_total=0.d0
 allocate(HetaDeta_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 HetaDeta_total=0.d0
 allocate(HetaDzeta_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 HetaDzeta_total=0.d0
 allocate(X_grid(nx_min:nx_max,1:Ny,nz_min:nz_max))
 X_grid=0.d0
 allocate(Y_grid(nx_min:nx_max,1:Ny,nz_min:nz_max))
 Y_grid=0.d0
 allocate(Z_grid(nx_min:nx_max,1:Ny,nz_min:nz_max))
 Z_grid=0.d0
 allocate(X_grid_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 X_grid_total=0.d0
 allocate(Y_grid_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 Y_grid_total=0.d0
 allocate(Z_grid_total(nx_min:nx_max,1:Ny,nz_min:nz_total_max))
 Z_grid_total=0.d0
 allocate(Ucons0(1:NumVar,nx_min:nx_max,1:Ny,nz_min:nz_max))
 Ucons0=0.d0
 allocate(ShockH(nx_min:nx_max,nz_min:nz_max))
 ShockH=0.d0
 allocate(ShockV(nx_min:nx_max,nz_min:nz_max))
 ShockV=0.d0
 allocate(ShockH_total(nx_min:nx_max,nz_min:nz_total_max))
 ShockH_total=0.d0
 allocate(ShockV_total(nx_min:nx_max,nz_min:nz_total_max))
 ShockV_total=0.d0
end subroutine allocate_grid_only
end subroutine Phase_Locked_Solver
