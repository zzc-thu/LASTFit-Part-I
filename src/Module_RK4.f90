! LastFit - Module_RK4.f90
Module Runge_Kutta_4
  ! This is the standard RK4 explicit time marching module
  use SF_Constant,     only: rk
  use SF_CFD_Global,   only: Iteration,DT0,ModelType

  ! Arrays and matrix
  use SF_CFD_Global,   only: UconsOld,ShockH_old,ShockV_old,&
                             dUconsRK1,dUcons0,&
                             ShockAc_RK1,ShockAc_RK2,ShockAc_RK3,&
                             ShockV_RK1,ShockV_RK2,ShockV_RK3,&
                             Ucons0,ShockH,ShockV,ShockAc,&
                             dShockH,dShockV,dUcons
  implicit none
  !
  real(rk),parameter :: rk4_column_cap=2.0_rk
  contains

  ! This is the RK4 time marching subroutine
SUBROUTINE IncreamentRK4(start_time,reuse_geometry)
    use SF_CFD_Global, only: nx_local,nz_local,Ny,LocalDT,IF_FixedDeltaTime
    use SF_Constant, only: overlap
    use MPI_Global, only: MPI_Abort,MPI_COMM_WORLD,ierr
    use ieee_arithmetic, only: ieee_is_finite
    implicit none
    real(rk),optional,intent(in)::start_time
logical,optional,intent(in)::reuse_geometry
logical::ready
    integer :: i,j,k
    real(rk) :: RK_dt(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(rk) :: col(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    ! Freeze one pseudo-step for the entire moving column, including H and V.
    ! Never rescale the velocity used in the jump conditions or ALE flux.
ready=.false.
if(present(reuse_geometry))ready=reuse_geometry
    col=DT0
    if(IF_FixedDeltaTime==2)then
      if(ModelType/=1.or..not.ieee_is_finite(DT0).or.DT0<=0)then
        write(*,*) "Column RK4 requires ModelType=1 and positive finite dt"
        call MPI_Abort(MPI_COMM_WORLD,81,ierr)
      endif
      do k=1,nz_local
        do i=1,nx_local
          if(any(.not.ieee_is_finite(LocalDT(i,:,k))).or.any(LocalDT(i,:,k)<=0))then
            write(*,*) "Bad local CFL step",i,k
            call MPI_Abort(MPI_COMM_WORLD,82,ierr)
          endif
          col(i,k)=min(rk4_column_cap*DT0,minval(LocalDT(i,:,k)))
        enddo
      enddo
    endif
    ! Calculate the increament  
    
     UconsOld = Ucons0;
    ShockH_old= ShockH;
    ShockV_old= ShockV;
   
    RK_dt=0.5_rk*col
    if(present(start_time))call set_forcing(start_time)
    call sf_stage_into(.true.,ready,ready,dUconsRK1,ShockAc_RK1)
    ShockV_RK1=ShockV_old+RK_dt*ShockAc_RK1
    call set_stage(ShockV_old,ShockV_RK1,dUconsRK1)

    if(present(start_time))call set_forcing(start_time+0.5_rk*DT0)
    ! Accumulate K1+2*K2 before reusing the increment buffer for K3.
    call sf_stage_into(.true.,.false.,.false.,dUcons,ShockAc_RK2)
    ShockV_RK2=ShockV_old+RK_dt*ShockAc_RK2
    call set_stage(ShockV_RK1,ShockV_RK2,dUcons,dUconsRK1)

    RK_dt=col
! Stage 3 has the same time as stage 2 but a different shock position and velocity.
    if(present(start_time))call set_forcing(start_time+0.5_rk*DT0)
    call sf_stage_into(.true.,.false.,.false.,dUcons,ShockAc_RK3)
    ShockV_RK3=ShockV_old+RK_dt*ShockAc_RK3
    call set_stage(ShockV_RK2,ShockV_RK3,dUcons)

    if(present(start_time))call set_forcing(start_time+DT0)
    call sf_stage_core(.true.)
    do k=1,nz_local
      do j=1,Ny
        do i=1,nx_local
          dUcons(:,i,j,k)=col(i,k)*(dUconsRK1(:,i,j,k) &
              +2.0_rk*dUcons(:,i,j,k)+dUcons0(:,i,j,k))/6.0_rk
          Ucons0(:,i,j,k)=UconsOld(:,i,j,k)+dUcons(:,i,j,k)
        enddo
      enddo
    enddo
    dShockH=col*(ShockV_old+2.0_rk*ShockV_RK1+2.0_rk*ShockV_RK2+ShockV_RK3)/6.0_rk
    dShockV=col*(ShockAc_RK1+2.0_rk*ShockAc_RK2+2.0_rk*ShockAc_RK3+ShockAc)/6.0_rk
    ShockH=ShockH_old+dShockH
    ShockV=ShockV_old+dShockV
  contains
    subroutine set_stage(v_rhs,v_next,slope,partial)
      real(rk),intent(in)::v_rhs(:,:),v_next(:,:)
      real(rk),intent(in)::slope(5,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
      real(rk),intent(inout),optional::partial(5,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
      integer :: ii,jj,kk
      do kk=1,nz_local
        do jj=1,Ny
          do ii=1,nx_local
            Ucons0(:,ii,jj,kk)=UconsOld(:,ii,jj,kk)+RK_dt(ii,kk)*slope(:,ii,jj,kk)
            if(present(partial))partial(:,ii,jj,kk)=partial(:,ii,jj,kk)+2.0_rk*slope(:,ii,jj,kk)
          enddo
        enddo
      enddo
      ShockH=ShockH_old+RK_dt*v_rhs
      ShockV=v_next
    end subroutine set_stage
  END SUBROUTINE IncreamentRK4


  subroutine IncreamentRK4_unsteady
use SF_CFD_Global,only:Time_old,Time_new,IF_FixedDeltaTime,Iteration_start
    Time_old=Time_new
    if(IF_FixedDeltaTime==1)Time_old=(Iteration-1)*DT0
call IncreamentRK4(Time_old,Iteration>Iteration_start)
    Time_new=Time_old+DT0
    if(IF_FixedDeltaTime==1)Time_new=Iteration*DT0
    ! Project the accepted shock using its own position, not the trial fourth stage.
    call set_forcing(Time_new)
  end subroutine

  subroutine set_forcing(stage_time)
    use SF_CFD_Global,only:Pert_Type,Rho_inf,U_inf,V_inf,W_inf,P_inf, &
        Rho_pert_tau,U_pert_tau,V_pert_tau,W_pert_tau,P_pert_tau, &
        Rho_free,U_free,V_free,W_free,P_free,T_free,C_inf,k_infty,Mach_Ref, &
        epsilon,Gamma,nz_local,Ny,nx_local,WallSx,WallNormalX,Heta
    real(rk),intent(in)::stage_time
    integer::i,k
    real(rk)::ar,au,av,ap,x,xt,phase,c,ct
    ! Match the four incoming modes in the linearized solver.
    ar=epsilon*Mach_Ref
    au=0.d0
    av=0.d0
    ap=0.d0
    select case(Pert_Type)
    case(1,2)
      au=merge(epsilon,-epsilon,Pert_Type==1)
      ap=epsilon*Mach_Ref*Gamma/(Gamma*Mach_Ref*Mach_Ref)
    case(4)
      av=epsilon
    end select
    do k=1,nz_local
      do i=1,nx_local
        x=WallSx(i,k)+WallNormalX(i,k)*ShockH(i,k)*Heta(i,Ny,k)
        xt=WallNormalX(i,k)*ShockV(i,k)
        phase=k_infty*((x-1.d0)-C_inf*stage_time)
        c=cos(phase)
        ct=-k_infty*(xt-C_inf)*sin(phase)
        Rho_free(i,Ny,k)=Rho_inf+ar*c
        U_free(i,Ny,k)=U_inf+au*c
        V_free(i,Ny,k)=V_inf+av*c
        W_free(i,Ny,k)=W_inf
        P_free(i,Ny,k)=P_inf+ap*c
        T_free(i,Ny,k)=Gamma*Mach_Ref**2*P_free(i,Ny,k)/Rho_free(i,Ny,k)
        Rho_pert_tau(i,Ny,k)=ar*ct
        U_pert_tau(i,Ny,k)=au*ct
        V_pert_tau(i,Ny,k)=av*ct
        W_pert_tau(i,Ny,k)=0.d0
        P_pert_tau(i,Ny,k)=ap*ct
      enddo
    enddo
  end subroutine
End Module Runge_Kutta_4
