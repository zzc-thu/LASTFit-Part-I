! LastFit - Module_SFitting.f90
! This module is used to give the variables behind the shock surface
! by using the Rankine-Hugoniot relations, and the shock acceleration
! by using the Xiaolin Zhong's method (JCP 1999).
Module SFitting
    implicit none
    ! Local variables

    contains

SUBROUTINE ShockRelation3D
  ! This subroutine calculate the primitive variables after the shock wave	
  use SF_Constant,  only:ik,rk,OverLap
  use SF_CFD_Global,only:nx_local,Ny,nz_local,&
                         Gamma,Mach_Ref,&
                         U_inf,V_inf,W_inf,P_inf,Rho_inf
  ! arrays
  use SF_CFD_Global,only:ShockNormalX,ShockNormalY,ShockNormalZ,ShockV,&
                         WallNormalX,WallNormalY,WallNormalZ,&
                         U,V,W,P,Rho,T
  ! subs and functions

  implicit none
  real( kind = rk )::Delta_Inf,Masn2Inf,DeltaShkUinf
  
  integer( kind=ik)::ic,jc,kc
  
  jc = Ny ! Standing for the Shock Surface
  do kc = 1,nz_local
   do ic = 1,nx_local
    ! Velocity ahead of the shocks
    Delta_Inf = U_inf*ShockNormalX(ic,kc) + V_inf*ShockNormalY(ic,kc) + W_inf*ShockNormalZ(ic,kc) &
             &- ShockV(ic,kc)*(WallNormalX(ic,kc)*ShockNormalX(ic,kc)&
                             &+WallNormalY(ic,kc)*ShockNormalY(ic,kc) &
                             &+WallNormalZ(ic,kc)*ShockNormalZ(ic,kc));
    ! Shock normal Mach number^2
      Masn2Inf = (Mach_Ref * Delta_Inf)**2.d0;
    ! Velocity normal to the shock after the shock
      DeltaShkUinf = 2.d0 * Delta_Inf / (Gamma + 1.d0) * (1.d0 / Masn2Inf - 1.d0);
      
      U(ic,jc,kc) = U_inf + DeltaShkUinf * ShockNormalX(ic,kc);

      V(ic,jc,kc) = V_inf + DeltaShkUinf * ShockNormalY(ic,kc);

      W(ic,jc,kc) = W_inf + DeltaShkUinf * ShockNormalZ(ic,kc);

      P(ic,jc,kc) = P_inf * (1.d0 + 2.d0 * Gamma / (Gamma + 1.d0) * (Masn2Inf - 1.d0));

    Rho(ic,jc,kc) = Rho_inf * (Gamma + 1.d0) * Masn2Inf / ((Gamma - 1.d0) * Masn2Inf + 2.d0);

      T(ic,jc,kc) = P(ic,jc,kc) * Gamma * Mach_Ref * Mach_Ref / Rho(ic,jc,kc);
   enddo
  enddo
  

END SUBROUTINE ShockRelation3D

SUBROUTINE Calculate_ShockAC3D
 implicit none
 call sf_stage_apply
END SUBROUTINE Calculate_ShockAC3D

SUBROUTINE Calculate_ShockAC3D_Implicit
  use SF_Constant,only:ik,rk,NumVar
  use SF_CFD_Global,only:nx_local,Ny,nz_local,Gamma,CV_INF,Rho,U,V,W,P,ShockNormalX,ShockNormalY, &
                         ShockNormalZ,ShockVN,Ucons0,WallNormalX,WallNormalY,WallNormalZ,CO_AC_UT
  implicit none
  real(rk)::locRho,locU,locV,locW,locP,locC,locUns,LAM5,L5(NumVar),SUM_L5_U,CO_TEMP,localQ2
  integer(ik)::ic,jc,kc,iVar

  ! Only the local time derivative coefficient enters the DPLUR shock row.
  jc = Ny;
  do kc = 1,nz_local
    do ic = 1,nx_local
      locRho = Rho(ic,jc,kc);
      locU   =   U(ic,jc,kc);
      locV   =   V(ic,jc,kc);
      locW   =   W(ic,jc,kc);
      locP   =   P(ic,jc,kc);
      locC   = sqrt(Gamma * locP / locRho);
      ! local Q2: velocity magnitude square
      localQ2 = locU * locU + locV * locV + locW * locW;

      ! Calculate the local normal
      locUns = locU * ShockNormalX(ic,kc) + locV * ShockNormalY(ic,kc) + locW * ShockNormalZ(ic,kc);
      LAM5   = locUns - ShockVN(ic,kc) + locC;

      L5(1) = 0.5d0 * (Gamma - 1.d0)* localQ2 - locUns * locC;
      L5(2) =       - (Gamma - 1.d0)* locU + ShockNormalX(ic,kc) * locC;
      L5(3) =       - (Gamma - 1.d0)* locV + ShockNormalY(ic,kc) * locC;
      L5(4) =       - (Gamma - 1.d0)* locW + ShockNormalZ(ic,kc) * locC;
      L5(5) =         (Gamma - 1.d0);

      SUM_L5_U  = 0.d0;
      do iVar=1,NumVar
        SUM_L5_U=SUM_L5_U+L5(iVar)*(Ucons0(iVar,ic,jc,kc)-CV_INF(iVar))
      enddo
      CO_TEMP = LAM5 /( (WallNormalX(ic,kc) * ShockNormalX(ic,kc) &
                     & + WallNormalY(ic,kc) * ShockNormalY(ic,kc) &
                     & + WallNormalZ(ic,kc) * ShockNormalZ(ic,kc)) * SUM_L5_U );

      DO iVar = 1, NumVar
        CO_AC_UT(iVar,ic,kc) = CO_TEMP * L5(iVar);
      ENDDO
    enddo
  enddo
END SUBROUTINE Calculate_ShockAC3D_Implicit


SUBROUTINE ShockRelation3D_per(Rho_free,U_free,V_free,W_free,P_free,sRho_pert,sU_pert,sV_pert,sW_pert,sP_pert,sT_pert)
  ! This subroutine calculate the primitive variables after the shock wave	
  use SF_Constant,  only:ik,rk,OverLap
  use SF_CFD_Global,only:nx_local,Ny,nz_local,&
                         Gamma,Mach_Ref,&
                         U_inf,V_inf,W_inf,P_inf,Rho_inf
  ! arrays
  use SF_CFD_Global,only:ShockNormalX,ShockNormalY,ShockNormalZ,ShockV,&
                         WallNormalX,WallNormalY,WallNormalZ,&
                         shockNormalX_steady,shockNormalY_steady,shockNormalZ_steady,shockV_steady
  ! subs and functions
  
  implicit none
  real( kind = rk ), dimension(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),intent(in)  :: Rho_free,U_free,V_free,W_free,P_free
  real( kind = rk ), dimension(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),intent(out) :: sRho_pert,sU_pert,sV_pert,sW_pert,sP_pert,sT_pert

  ! Local variables
  real( kind = rk ), dimension(:,:,:),allocatable:: sRho_un,sU_un,sV_un,sW_un,sP_un,sT_un
  real( kind = rk ), dimension(:,:,:),allocatable:: sRho_st,sU_st,sV_st,sW_st,sP_st,sT_st
  real( kind = rk )::Delta_Inf,Masn2Inf,DeltaShkUinf,Delta2_free,Delta2
  real( kind = rk )::Delta_Inf_free,Masn2Inf_free,DeltaShkUinf_free
  integer( kind = ik )::ic,jc,kc
  
  allocate(sRho_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sU_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sV_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),&
           sW_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sP_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sT_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap))
  allocate(sRho_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sU_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sV_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),&
           sW_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sP_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sT_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap))
  
  
  !write(*,*),'shockNormalX(1,1)',shockNormalX(41,1)
  !write(*,*),'shockNormalX_steady(1,1)',shockNormalX_steady(41,1)
  
  jc = Ny ! Standing for the Shock Surface
  do kc = 1-overLap,nz_local+overLap
   do ic = 1-overLap,nx_local+overLap
    ! Velocity ahead of the shocks
    Delta_Inf_free = U_free(ic,jc,kc)*ShockNormalX(ic,kc) + V_free(ic,jc,kc)*ShockNormalY(ic,kc) + W_free(ic,jc,kc)*ShockNormalZ(ic,kc) &
             &- ShockV(ic,kc)*(WallNormalX(ic,kc)*ShockNormalX(ic,kc) &
                             &+WallNormalY(ic,kc)*ShockNormalY(ic,kc) &
                             &+WallNormalZ(ic,kc)*ShockNormalZ(ic,kc));

    Delta2_free = (Gamma - 1.d0) * Delta_inf_free/(Gamma + 1.d0) + 2.d0 * Gamma * P_free(ic,jc,kc)/((Gamma + 1.d0)*Rho_free(ic,jc,kc) * delta_inf_free);
   
      sU_un(ic,jc,kc) = U_free(ic,jc,kc) + (Delta2_free - Delta_Inf_free) * ShockNormalX(ic,kc);

      sV_un(ic,jc,kc) = V_free(ic,jc,kc) + (Delta2_free - Delta_Inf_free) * ShockNormalY(ic,kc);

      sW_un(ic,jc,kc) = W_free(ic,jc,kc) + (Delta2_free - Delta_Inf_free) * ShockNormalZ(ic,kc);

      sP_un(ic,jc,kc) = 2.0 * Rho_free(ic,jc,kc) * delta_inf_free * delta_inf_free/(gamma + 1.0) - (gamma - 1.0) * P_free(ic,jc,kc) / (gamma + 1.0);

    sRho_un(ic,jc,kc) = delta_inf_free * Rho_free(ic,jc,kc) / delta2_free;

      sT_un(ic,jc,kc) = sP_un(ic,jc,kc) * Gamma * Mach_Ref * Mach_Ref / sRho_un(ic,jc,kc);
   enddo
  enddo
 
  
  jc = Ny ! Standing for the Shock Surface
  do kc = 1-overLap,nz_local+overLap
   do ic = 1-overLap,nx_local+overLap
    ! Velocity ahead of the shocks
    Delta_Inf = U_inf * ShockNormalX(ic,kc) + V_inf * ShockNormalY(ic,kc) + W_inf * ShockNormalZ(ic,kc) &
              &- ShockV_steady(ic,kc) *(WallNormalX(ic,kc) * ShockNormalX(ic,kc) &
                                    & + WallNormalY(ic,kc) * ShockNormalY(ic,kc) &
                                    & + WallNormalZ(ic,kc) * ShockNormalZ(ic,kc));
    
    Delta2 = (Gamma - 1.d0) * Delta_inf/(Gamma + 1.d0) + 2.d0 * Gamma * P_inf/((Gamma + 1.d0)*Rho_inf * delta_inf);
    
      sU_st(ic,jc,kc) = U_inf + (Delta2 - Delta_Inf) * ShockNormalX(ic,kc);

      sV_st(ic,jc,kc) = V_inf + (Delta2 - Delta_Inf) * ShockNormalY(ic,kc);

      sW_st(ic,jc,kc) = W_inf + (Delta2 - Delta_Inf) * ShockNormalZ(ic,kc);

      sP_st(ic,jc,kc) = 2.0 * Rho_inf * delta_inf * delta_inf/(gamma + 1.0) - (gamma - 1.0) * P_inf / (gamma + 1.0);

    sRho_st(ic,jc,kc) = delta_inf * Rho_inf / delta2;

      sT_st(ic,jc,kc) = sP_st(ic,jc,kc) * Gamma * Mach_Ref * Mach_Ref / sRho_st(ic,jc,kc);
   enddo
  enddo
  ! Calculate the basic varaibles of the perturbed state
  jc = Ny ! Standing for the Shock Surface
    do kc = 1-overLap,nz_local+overLap
      do ic = 1-overLap,nx_local+overLap
        sRho_pert(ic,jc,kc)   = sRho_un(ic,jc,kc) - sRho_st(ic,jc,kc)
          sU_pert(ic,jc,kc)   = sU_un(ic,jc,kc)   - sU_st(ic,jc,kc)
          sV_pert(ic,jc,kc)   = sV_un(ic,jc,kc)   - sV_st(ic,jc,kc)
          sW_pert(ic,jc,kc)   = sW_un(ic,jc,kc)   - sW_st(ic,jc,kc)
          sP_pert(ic,jc,kc)   = sP_un(ic,jc,kc)   - sP_st(ic,jc,kc)
          sT_pert(ic,jc,kc)   = sT_un(ic,jc,kc)   - sT_st(ic,jc,kc)
      enddo
    enddo

    deallocate(sRho_un,sU_un,sV_un,sW_un,sP_un,sT_un)
    deallocate(sRho_st,sU_st,sV_st,sW_st,sP_st,sT_st)
END SUBROUTINE ShockRelation3D_per

SUBROUTINE ShockRelation3D_per0(Rho_free,U_free,V_free,W_free,P_free,sRho_pert,sU_pert,sV_pert,sW_pert,sP_pert,sT_pert)
  ! This subroutine calculate the primitive variables after the shock wave	
  use SF_Constant,  only:ik,rk,OverLap
  use SF_CFD_Global,only:nx_local,Ny,nz_local,&
                         Gamma,Mach_Ref,&
                         U_inf,V_inf,W_inf,P_inf,Rho_inf
  ! arrays
  use SF_CFD_Global,only:ShockNormalX,ShockNormalY,ShockNormalZ,ShockV,&
                         WallNormalX,WallNormalY,WallNormalZ,&
                         shockNormalX_steady,shockNormalY_steady,shockNormalZ_steady,shockV_steady
  ! subs and functions
  
  implicit none
  real( kind = rk ), dimension(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),intent(in)  :: Rho_free,U_free,V_free,W_free,P_free
  real( kind = rk ), dimension(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),intent(out) :: sRho_pert,sU_pert,sV_pert,sW_pert,sP_pert,sT_pert

  ! Local variables
  real( kind = rk ), dimension(:,:,:),allocatable:: sRho_un,sU_un,sV_un,sW_un,sP_un,sT_un
  real( kind = rk ), dimension(:,:,:),allocatable:: sRho_st,sU_st,sV_st,sW_st,sP_st,sT_st
  real( kind = rk )::Delta_Inf,Masn2Inf,DeltaShkUinf,Delta2_free,Delta2
  real( kind = rk )::Delta_Inf_free,Masn2Inf_free,DeltaShkUinf_free
  integer( kind = ik )::ic,jc,kc
  
  allocate(sRho_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sU_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sV_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),&
           sW_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sP_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sT_un(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap))
  allocate(sRho_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sU_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sV_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),&
           sW_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sP_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap),sT_st(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap))
  jc = Ny ! Standing for the Shock Surface
  do kc = 1-overLap,nz_local+overLap
   do ic = 1-overLap,nx_local+overLap
    ! Velocity ahead of the shocks
    Delta_Inf_free = U_free(ic,jc,kc)*ShockNormalX_steady(ic,kc) + V_free(ic,jc,kc)*ShockNormalY_steady(ic,kc) + W_free(ic,jc,kc)*ShockNormalZ_steady(ic,kc) &
             &- ShockV_steady(ic,kc)*(WallNormalX(ic,kc)*ShockNormalX_steady(ic,kc) &
                                    &+WallNormalY(ic,kc)*ShockNormalY_steady(ic,kc) &
                                    &+WallNormalZ(ic,kc)*ShockNormalZ_steady(ic,kc));

    Delta2_free = (Gamma - 1.d0) * Delta_inf_free/(Gamma + 1.d0) + 2.d0 * Gamma * P_free(ic,jc,kc)/((Gamma + 1.d0)*Rho_free(ic,jc,kc) * delta_inf_free);
   
      sU_un(ic,jc,kc) = U_free(ic,jc,kc) + (Delta2_free - Delta_Inf_free) * ShockNormalX_steady(ic,kc);

      sV_un(ic,jc,kc) = V_free(ic,jc,kc) + (Delta2_free - Delta_Inf_free) * ShockNormalY_steady(ic,kc);

      sW_un(ic,jc,kc) = W_free(ic,jc,kc) + (Delta2_free - Delta_Inf_free) * ShockNormalZ_steady(ic,kc);

      sP_un(ic,jc,kc) = 2.0 * Rho_free(ic,jc,kc) * delta_inf_free * delta_inf_free/(gamma + 1.0) - (gamma - 1.0) * P_free(ic,jc,kc) / (gamma + 1.0);

    sRho_un(ic,jc,kc) = delta_inf_free * Rho_free(ic,jc,kc) / delta2_free;

      sT_un(ic,jc,kc) = sP_un(ic,jc,kc) * Gamma * Mach_Ref * Mach_Ref / sRho_un(ic,jc,kc);
   enddo
  enddo

  jc = Ny ! Standing for the Shock Surface
  do kc = 1-overLap,nz_local+overLap
   do ic = 1-overLap,nx_local+overLap
    ! Velocity ahead of the shocks
    Delta_Inf = U_inf * ShockNormalX_steady(ic,kc) + V_inf * ShockNormalY_steady(ic,kc) + W_inf * ShockNormalZ_steady(ic,kc) &
              &- ShockV_steady(ic,kc) *(WallNormalX(ic,kc) * ShockNormalX_steady(ic,kc) &
                                    & + WallNormalY(ic,kc) * ShockNormalY_steady(ic,kc) &
                                    & + WallNormalZ(ic,kc) * ShockNormalZ_steady(ic,kc));
    
    Delta2 = (Gamma - 1.d0) * Delta_inf/(Gamma + 1.d0) + 2.d0 * Gamma * P_inf/((Gamma + 1.d0)*Rho_inf * delta_inf);
    
      sU_st(ic,jc,kc) = U_inf + (Delta2 - Delta_Inf) * ShockNormalX_steady(ic,kc);

      sV_st(ic,jc,kc) = V_inf + (Delta2 - Delta_Inf) * ShockNormalY_steady(ic,kc);

      sW_st(ic,jc,kc) = W_inf + (Delta2 - Delta_Inf) * ShockNormalZ_steady(ic,kc);

      sP_st(ic,jc,kc) = 2.0 * Rho_inf * delta_inf * delta_inf/(gamma + 1.0) - (gamma - 1.0) * P_inf / (gamma + 1.0);

    sRho_st(ic,jc,kc) = delta_inf * Rho_inf / delta2;

      sT_st(ic,jc,kc) = sP_st(ic,jc,kc) * Gamma * Mach_Ref * Mach_Ref / sRho_st(ic,jc,kc);
   enddo
  enddo
  ! Calculate the basic varaibles of the perturbed state
  jc = Ny ! Standing for the Shock Surface
    do kc = 1-overLap,nz_local+overLap
      do ic = 1-overLap,nx_local+overLap
        sRho_pert(ic,jc,kc)   = sRho_un(ic,jc,kc) - sRho_st(ic,jc,kc)
          sU_pert(ic,jc,kc)   = sU_un(ic,jc,kc)   - sU_st(ic,jc,kc)
          sV_pert(ic,jc,kc)   = sV_un(ic,jc,kc)   - sV_st(ic,jc,kc)
          sW_pert(ic,jc,kc)   = sW_un(ic,jc,kc)   - sW_st(ic,jc,kc)
          sP_pert(ic,jc,kc)   = sP_un(ic,jc,kc)   - sP_st(ic,jc,kc)
          sT_pert(ic,jc,kc)   = sT_un(ic,jc,kc)   - sT_st(ic,jc,kc)
      enddo
    enddo

    deallocate(sRho_un,sU_un,sV_un,sW_un,sP_un,sT_un)
    deallocate(sRho_st,sU_st,sV_st,sW_st,sP_st,sT_st)
END SUBROUTINE ShockRelation3D_per0

SUBROUTINE Calculate_ShockAC3D_unsteady
 implicit none
 call sf_stage_apply
END SUBROUTINE Calculate_ShockAC3D_unsteady

SUBROUTINE ShockRelation3D_unsteady_old
  ! This subroutine calculate the primitive variables after the shock wave	
  use SF_Constant,  only:ik,rk
  use SF_CFD_Global,only:nx_local,Ny,nz_local,&
                         Gamma,Mach_Ref
  ! arrays
  use SF_CFD_Global,only:ShockNormalX,ShockNormalY,ShockNormalZ,ShockV,&
                         WallNormalX,WallNormalY,WallNormalZ,&
                         U,V,W,P,Rho,T,Rho_free,U_free,V_free,W_free,P_free
  ! subs and functions

  implicit none
  real( kind = rk )::Delta_Inf,Masn2Inf,DeltaShkUinf
  integer( kind=ik)::ic,jc,kc
  
  jc = Ny ! Standing for the Shock Surface
  do kc = 1,nz_local
   do ic = 1,nx_local
    ! Velocity ahead of the shocks
    Delta_Inf = U_free(ic,jc,kc) * ShockNormalX(ic,kc) + V_free(ic,jc,kc) * ShockNormalY(ic,kc) + W_free(ic,jc,kc) * ShockNormalZ(ic,kc) &
             &- ShockV(ic,kc)*(WallNormalX(ic,kc)*ShockNormalX(ic,kc) &
                             &+WallNormalY(ic,kc)*ShockNormalY(ic,kc) &
                             &+WallNormalZ(ic,kc)*ShockNormalZ(ic,kc));
    ! Shock normal Mach number^2                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     
      Masn2Inf = (Mach_Ref * Delta_Inf)**2.d0;
    ! Velocity normal to the shock after the shock
      DeltaShkUinf = 2.d0 * Delta_Inf / (Gamma + 1.d0) * (1.d0 / Masn2Inf - 1.d0);
      
      U(ic,jc,kc) = U_free(ic,jc,kc) + DeltaShkUinf * ShockNormalX(ic,kc);

      V(ic,jc,kc) = V_free(ic,jc,kc) + DeltaShkUinf * ShockNormalY(ic,kc);

      W(ic,jc,kc) = W_free(ic,jc,kc) + DeltaShkUinf * ShockNormalZ(ic,kc);

      P(ic,jc,kc) = P_free(ic,jc,kc) * (1.d0 + 2.d0 * Gamma / (Gamma + 1.d0) * (Masn2Inf - 1.d0));

    Rho(ic,jc,kc) = Rho_free(ic,jc,kc) * (Gamma + 1.d0) * Masn2Inf / ((Gamma - 1.d0) * Masn2Inf + 2.d0);

      T(ic,jc,kc) = P(ic,jc,kc) * Gamma * Mach_Ref * Mach_Ref / Rho(ic,jc,kc);
   enddo
  enddo
!write(*,*)rho(1,Ny,1)
END SUBROUTINE ShockRelation3D_unsteady_old

SUBROUTINE ShockRelation3D_unsteady
  ! This subroutine calculate the primitive variables after the shock wave	
  use SF_Constant,  only:ik,rk
  use SF_CFD_Global,only:nx_local,Ny,nz_local,&
                         Gamma,Mach_Ref
  ! arrays
  use SF_CFD_Global,only:ShockNormalX,ShockNormalY,ShockNormalZ,ShockV,&
                         WallNormalX,WallNormalY,WallNormalZ,&
                         U,V,W,P,Rho,T,Rho_free,U_free,V_free,W_free,P_free
  ! subs and functions

  implicit none
  real( kind = rk )::Delta_Inf,Delta2
  integer( kind=ik)::ic,jc,kc
  
  jc = Ny ! Standing for the Shock Surface
  do kc = 1,nz_local
   do ic = 1,nx_local
    ! Velocity ahead of the shocks
    Delta_Inf = U_free(ic,jc,kc) * ShockNormalX(ic,kc) + V_free(ic,jc,kc) * ShockNormalY(ic,kc) + W_free(ic,jc,kc) * ShockNormalZ(ic,kc) &
             &- ShockV(ic,kc)*(WallNormalX(ic,kc)*ShockNormalX(ic,kc) &
                             &+WallNormalY(ic,kc)*ShockNormalY(ic,kc) &
                             &+WallNormalZ(ic,kc)*ShockNormalZ(ic,kc));
    Delta2 = (Gamma - 1.d0) * Delta_inf/(Gamma + 1.d0) + 2.d0 * Gamma * P_free(ic,jc,kc)/((Gamma + 1.d0)*Rho_free(ic,jc,kc) * delta_inf);
    ! Velocity normal to the shock after the shock
      
      U(ic,jc,kc) = U_free(ic,jc,kc) + (Delta2 - Delta_Inf) * ShockNormalX(ic,kc);

      V(ic,jc,kc) = V_free(ic,jc,kc) + (Delta2 - Delta_Inf) * ShockNormalY(ic,kc);

      W(ic,jc,kc) = W_free(ic,jc,kc) + (Delta2 - Delta_Inf) * ShockNormalZ(ic,kc);

      P(ic,jc,kc) = 2.0 * Rho_free(ic,jc,kc) * delta_inf * delta_inf/(gamma + 1.0) - (gamma - 1.0) * P_free(ic,jc,kc) / (gamma + 1.0);

    Rho(ic,jc,kc) = delta_inf * Rho_free(ic,jc,kc) / delta2;

      T(ic,jc,kc) = P(ic,jc,kc) * Gamma * Mach_Ref * Mach_Ref / Rho(ic,jc,kc);
   enddo
  enddo
!write(*,*)rho(1,Ny,1)
END SUBROUTINE ShockRelation3D_unsteady

END Module SFitting