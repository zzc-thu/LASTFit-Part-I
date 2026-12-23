Subroutine Calculate_TimeSteps(Iteration)
  use SF_Constant,                 only: ik,rk
  use SF_CFD_Global,               only: StepChangeCFLStart,CFL_End,StepChangeCFL,CFL,&
                                        CFL_Start,CFL_End,nz_local,Ny,nx_local,Gamma,Pr_Ref,&
                                        LocalDT,DT0

  use MPI_GLOBAL,                  only: ierr,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD
  ! matrix and some arrays
  use SF_CFD_Global,               only: Mu,Rds_Xi,Rds_Eta,Rds_Zeta,Rds_Max,&
                                        Cs,BigU_Xi,BigU_Eta,BigU_Zeta,Jaco,invJacodt,&
                                        nablaxi,nablaeta,nablazeta,Rho,DIAG
  use MPI_GLOBAL, only: exchange_dplur_rates
  use SF_CFD_Global, only: Select_Kind_Solver,AnalysisType,IF_FixedDeltaTime,FixedDeltaTime,StepsOutputScreen
  use SF_Constant, only: DPLUR_Methods,Steady_NS_Analysis
  implicit none
  integer( kind = ik ), intent(in) :: Iteration
  ! Local variables
  integer( kind = ik ) :: ic,jc,kc
  real( kind = rk ) :: Rds_Vis 
  real( kind = rk ) :: Max_Values(2_ik),lf_alpha(3)
  real( kind = rk ) :: LocalDT_PerThread
logical :: need_min
real(rk) :: point_dt
  
  
  ! Calculate the local CFL numbers, as the simulation always runs
  ! with small CFL numbers, we can use the local CFL numbers
    if(IF_FixedDeltaTime==1)then
        CFL=1.0_rk
    elseif( Iteration < StepChangeCFLStart ) then
        CFL = CFL_Start
    elseif( Iteration >= StepChangeCFLStart + StepChangeCFL - 1_ik ) then
        CFL = CFL_End
    else
        CFL = CFL_Start + (CFL_End - CFL_Start) * &
              REAL(Iteration - StepChangeCFLStart,kind=rk) / REAL(StepChangeCFL - 1_ik,kind=rk)
    endif
    
    ! Calculate the Spectral Radius, take the viscous effect into account
need_min=IF_FixedDeltaTime/=1.or.mod(Iteration-1,20*StepsOutputScreen)==0
LocalDT_PerThread=huge(1.0_rk)
    call sf_global_lf_rates(lf_alpha)
    Rds_Vis = 0.0_rk
    DO kc = 1, nz_local
        DO jc = 1, Ny
            DO ic = 1, nx_local
             Max_Values(1) = 4.d0 / 3.d0 * Mu(ic,jc,kc);
             Max_Values(2) = Gamma / Pr_Ref * Mu(ic,jc,kc);
             Rds_Vis = maxval(Max_Values) / Rho(ic,jc,kc);
             ! Obtaing the spectral radius along each directions
               Rds_Xi(ic,jc,kc)=lf_alpha(1)*jaco(ic,jc,kc)+2.d0*Rds_Vis*nablaxi(ic,jc,kc)**2;
              Rds_Eta(ic,jc,kc)=lf_alpha(2)*jaco(ic,jc,kc)+2.d0*Rds_Vis*nablaeta(ic,jc,kc)**2;
             Rds_Zeta(ic,jc,kc)=lf_alpha(3)*jaco(ic,jc,kc)+2.d0*Rds_Vis*nablazeta(ic,jc,kc)**2;
             ! Here we have the dxi = deta = dzeta = 1
              Rds_Max(ic,jc,kc)=Rds_Xi(ic,jc,kc)+Rds_Zeta(ic,jc,kc)+&
                                Rds_Eta(ic,jc,kc)+abs(jaco(ic,jc,kc)*invJacodt(ic,jc,kc));
                if(need_min)then
                    point_dt=CFL/Rds_Max(ic,jc,kc)
                    LocalDT_PerThread=min(LocalDT_PerThread,point_dt)
                    if(IF_FixedDeltaTime==2)LocalDT(ic,jc,kc)=point_dt
                endif
            END DO
        END DO
    END DO
    
    ! With prescribed dt the global rate is needed only for the CFL display.
if(need_min)then
      call MPI_ALLREDUCE(LocalDT_PerThread,DT0,1,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
      if(IF_FixedDeltaTime==1)CFL=FixedDeltaTime/DT0
    endif
    if(IF_FixedDeltaTime==1)DT0=FixedDeltaTime
   ! Only the steady DPLUR line solve reads the diagonal or adjacent rates.
   if(AnalysisType/=Steady_NS_Analysis.or.Select_Kind_Solver/=DPLUR_Methods)return
   ! The following processes copy 
   ! For wall surfaces
   jc = 1_ik;
   DO kc = 1, nz_local
     DO ic = 1, nx_local
      DIAG(ic,jc,kc) = 1.0_rk / DT0 + Rds_Xi(ic,jc,kc) &
                                   &+ Rds_Zeta(ic,jc,kc) + jaco(ic,jc,kc)*invJacodt(ic,jc,kc);
     ENDDO
   ENDDO
   ! For inner points
   DO kc = 1, nz_local    
    DO jc = 2, Ny-1
     DO ic = 1, nx_local
      DIAG(ic,jc,kc) = 1.0_rk / DT0 + Rds_Max(ic,jc,kc)
     ENDDO
    ENDDO
   ENDDO
   ! For shock boundary condition
   ! 注意激波边界的变量由运动R-H关系式，精确确定，因此对应的时间步长理论上可以取到无穷大
   jc = Ny;
   DO kc = 1, nz_local
     DO ic = 1, nx_local
      DIAG(ic,jc,kc) = Rds_Xi(ic,jc,kc) &
                  &+ Rds_Zeta(ic,jc,kc) + jaco(ic,jc,kc)*invJacodt(ic,jc,kc);
     ENDDO
   ENDDO

   ! Eta lines are rank-local. Only the first xi and zeta neighbours enter the stencil.
   call exchange_dplur_rates(Rds_Xi,Rds_Zeta)

    end Subroutine Calculate_TimeSteps
    
    
  Subroutine Calculate_CFL
  use SF_Constant,                 only: ik,rk
  use SF_CFD_Global,               only: nz_local,Ny,nx_local,Gamma,Pr_Ref,&
                                         LocalDT,DT0,CFL

  use MPI_GLOBAL,                  only: ierr,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD
  ! matrix and some arrays
  use SF_CFD_Global,               only: Mu,Rds_Xi,Rds_Eta,Rds_Zeta,Rds_Max,&
                                        Cs,BigU_Xi,BigU_Eta,BigU_Zeta,Jaco,invJacodt,&
                                        nablaxi,nablaeta,nablazeta,Rho,DIAG
  implicit none
  ! Local variables
  integer( kind = ik ) :: ic,jc,kc
  real( kind = rk ) :: Rds_Vis, Rds_max_local,Rds_max_global
  real( kind = rk ) :: Max_Values(2_ik),lf_alpha(3)

    ! Calculate the Spectral Radius, take the viscous effect into account
    call sf_global_lf_rates(lf_alpha)
    Rds_Vis = 0.0_rk
    DO kc = 1, nz_local
        DO jc = 1, Ny
            DO ic = 1, nx_local
             Max_Values(1) = 4.d0 / 3.d0 * Mu(ic,jc,kc);
             Max_Values(2) = Gamma / Pr_Ref * Mu(ic,jc,kc);
             Rds_Vis = maxval(Max_Values) / Rho(ic,jc,kc);
             ! Obtaing the spectral radius along each directions
               Rds_Xi(ic,jc,kc)=lf_alpha(1)*jaco(ic,jc,kc)+2.d0*Rds_Vis*nablaxi(ic,jc,kc)**2;
              Rds_Eta(ic,jc,kc)=lf_alpha(2)*jaco(ic,jc,kc)+2.d0*Rds_Vis*nablaeta(ic,jc,kc)**2;
             Rds_Zeta(ic,jc,kc)=lf_alpha(3)*jaco(ic,jc,kc)+2.d0*Rds_Vis*nablazeta(ic,jc,kc)**2;
             ! Here we have the dxi = deta = dzeta = 1
              Rds_Max(ic,jc,kc)=Rds_Xi(ic,jc,kc)+Rds_Zeta(ic,jc,kc)+&
                                Rds_Eta(ic,jc,kc)+abs(jaco(ic,jc,kc)*invJacodt(ic,jc,kc));
            END DO
        END DO
    END DO

    Rds_max_local = maxval(Rds_Max(1:nx_local,:,1:nz_local))
    call MPI_Allreduce(Rds_max_local,Rds_max_global,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
    
    CFL = dT0 * Rds_max_global

end Subroutine Calculate_CFL
! Estimate the fixed-step LNS CFL on the steady field using the same metric
! and spectral-radius definitions as Calculate_CFL. Only the diagnostic is returned.
subroutine calculate_lns_base_cfl(display_cfl)
  use sf_chain_metrics,only:use_gcl,sf_chain_geometry
  use SF_CFD_Global,only:wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta,wallsydzeta,wallszdzeta, &
       wallnormalxdxi,wallnormalydxi,wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta, &
       hetadxi,hetadeta,hetadzeta
  use SF_Constant, only: rk,overlap,LaxFriSmall
  use SF_CFD_Global, only: nx_local,ny,nz_local,LNS_dt,ShockV_steady,ModelType, &
       WallSx,WallSy,WallSz,WallNormalX,WallNormalY,WallNormalZ,ShockH_steady,Heta, &
       Rho0,P0,T0,U0,V0,W0,Gamma,Re_Ref,Pr_Ref,CSTHLND_REF
  use MPI_Global, only: MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr
  implicit none
  real(rk), intent(out) :: display_cfl
  real(rk) :: a(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,3,3)
  real(rk) :: at(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,5)
  real(rk) :: deriv(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,3,3)
  real(rk) :: b(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,3)
  real(rk) :: vol(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
  real(rk) :: vol_t(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
  real(rk) :: gx(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
  real(rk) :: gy(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
  real(rk) :: speed(3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
  real(rk) :: gz(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
  real(rk) :: alpha(3),metric_norm(3),viscous,local_rate,global_rate
  integer :: i,j,k,d

  if(use_gcl)then
    do j=1,ny
      gx(:,j,:)=WallNormalX*ShockV_steady*Heta(:,j,:)
      gy(:,j,:)=WallNormalY*ShockV_steady*Heta(:,j,:)
      gz(:,j,:)=WallNormalZ*ShockV_steady*Heta(:,j,:)
    enddo
    call sf_gcl_geometry( &
        spread(WallSx,2,ny)+spread(WallNormalX*ShockH_steady,2,ny)*Heta, &
        spread(WallSy,2,ny)+spread(WallNormalY*ShockH_steady,2,ny)*Heta, &
        spread(WallSz,2,ny)+spread(WallNormalZ*ShockH_steady,2,ny)*Heta,gx,gy,gz, &
        nx_local,ny,nz_local,overlap,a,at,vol,vol_t,b,deriv,.false.,ModelType==1)
  else
    call sf_chain_geometry(shockh_steady,shockv_steady,wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta,wallsydzeta,wallszdzeta, &
      wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi,wallnormalydxi,wallnormalzdxi, &
      wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta,hetadxi,hetadeta,hetadzeta, &
      modeltype,a,at,vol,vol_t,b)
  endif
  do d=1,3
    gx=a(:,:,:,d,1)*U0+a(:,:,:,d,2)*V0+a(:,:,:,d,3)*W0+b(:,:,:,d)
    gy=sqrt(sum(a(:,:,:,d,:)**2,dim=4))*sqrt(Gamma*P0/Rho0)
    speed(d,:,:,:)=sqrt(gx**2+(LaxFriSmall*gy)**2)+gy
  enddo
  call sf_lf_bounds(alpha,speed,nx_local,ny,nz_local,overlap)
  local_rate=0.d0
  do k=1,nz_local
    do j=1,ny
      do i=1,nx_local
        metric_norm=sum(a(i,j,k,:,:)**2,dim=2)/vol(i,j,k)**2
        viscous=max(4.d0/3.d0,Gamma/Pr_Ref)*T0(i,j,k)**1.5d0*(1.d0+CSTHLND_REF) &
            /((T0(i,j,k)+CSTHLND_REF)*Re_Ref*Rho0(i,j,k))
        local_rate=max(local_rate,(sum(alpha)+abs(vol_t(i,j,k)))/vol(i,j,k)+2.d0*viscous*sum(metric_norm))
      enddo
    enddo
  enddo
  call MPI_Allreduce(local_rate,global_rate,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
  display_cfl=LNS_dt*global_rate
end subroutine calculate_lns_base_cfl
