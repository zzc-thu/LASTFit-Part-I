! LastFit - Calculate_Flux.f90
! Shared explicit primal is the only production residual implementation.
subroutine Calculate_Flux
 implicit none
 call sf_stage_apply
end subroutine Calculate_Flux

! Production adapters. Both residual and LNS call the same explicit primal.
subroutine sf_stage_apply
 implicit none
 call sf_stage_core(.false.)
end subroutine sf_stage_apply

subroutine sf_stage_core(rhs_only)
implicit none
logical,intent(in)::rhs_only
call sf_stage_cached(rhs_only,.false.,.false.)
end subroutine sf_stage_core

! Reuse is explicit. Only the first RK stage can read the accepted metrics.
subroutine sf_stage_cached(rhs_only,geometry_ready,surfaces_ready)
use SF_CFD_Global,only:dUcons0,ShockAc
implicit none
logical,intent(in)::rhs_only,geometry_ready,surfaces_ready
call sf_stage_into(rhs_only,geometry_ready,surfaces_ready,dUcons0,ShockAc)
end subroutine sf_stage_cached

! The caller owns the two RHS buffers, including the retained RK slopes.
subroutine sf_stage_into(rhs_only,geometry_ready,surfaces_ready,rr,aa)
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global,only:npx,npx0
 implicit none
 logical,intent(in)::rhs_only,geometry_ready,surfaces_ready
 real(8)::force(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,10)
 real(8)::rr(5, &
 & 1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),aa(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),qb(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::normalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),normaly(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),normalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap), &
 & xt(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 intent(out)::rr,aa
 if(AnalysisType/=Unsteady_NS_Analysis)then
 force(:,ny,:,6:10)=0.d0
 force(:,ny,:,1)=rho_inf;force(:,ny,:,2)=u_inf;force(:,ny,:,3)=v_inf
 force(:,ny,:,4)=w_inf;force(:,ny,:,5)=p_inf
 else
 force(:,ny,:,1)=rho_free(:,ny,:);force(:,ny,:,2)=u_free(:,ny,:);force(:,ny,:,3)=v_free(:,ny,:)
 force(:,ny,:,4)=w_free(:,ny,:);force(:,ny,:,5)=p_free(:,ny,:)
 force(:,ny,:,6)=rho_pert_tau(:,ny,:);force(:,ny,:,7)=u_pert_tau(:,ny,:);force(:,ny,:,8)=v_pert_tau(:,ny,:)
 force(:,ny,:,9)=w_pert_tau(:,ny,:);force(:,ny,:,10)=p_pert_tau(:,ny,:)
 endif
 call sf_coupled_primal( &
 & ucons0,shockh,shockv,force(:,:,:,1),force(:,:,:,2), &
 & force(:,:,:,3),force(:,:,:,4),force(:,:,:,5),force(:,:,:,6),force(:,:,:,7), &
 & force(:,:,:,8),force(:,:,:,9),force(:,:,:,10),nx_local,ny, &
 & nz_local,overlap,gamma,mach_ref,re_ref, &
 & csthlnd_ref,pr_ref,laxfrismall,wallsx,wallsy, &
 & wallsz,wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta, &
 & wallsydzeta,wallszdzeta,wallnormalx,wallnormaly,wallnormalz, &
 & wallnormalxdxi,wallnormalydxi,wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta, &
 & wallnormalzdzeta,heta,hetadxi,hetadeta,hetadzeta, &
 & ModelType,npx,npx0,Select_Scheme,twall, &
 & rr,aa,normalx,normaly,normalz, &
    & xt,qb,.not.rhs_only,geometry_ready,surfaces_ready)
! The RK stages consume only the two derivatives. Keep their state private.
 if(rhs_only)return
 ucons0=qb
 shocknormalx=normalx;shocknormaly=normaly;shocknormalz=normalz;shockxtau=xt
 if(AnalysisType==3)then
   shocknormalx_steady=shocknormalx;shocknormaly_steady=shocknormaly;shocknormalz_steady=shocknormalz
   shockxtau_steady=shockxtau
 endif
end subroutine sf_stage_into

subroutine sf_project_global
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global,only:npx,npx0
 implicit none
 real(8)::force(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,5)
 integer::i,j,k
accepted_lf_alpha=0.d0
 force(:,ny,:,1)=rho_inf;force(:,ny,:,2)=u_inf;force(:,ny,:,3)=v_inf
 force(:,ny,:,4)=w_inf;force(:,ny,:,5)=p_inf
 if(AnalysisType == Unsteady_NS_Analysis)then
 force(:,ny,:,1)=rho_free(:,ny,:);force(:,ny,:,2)=u_free(:,ny,:);force(:,ny,:,3)=v_free(:,ny,:)
 force(:,ny,:,4)=w_free(:,ny,:);force(:,ny,:,5)=p_free(:,ny,:)
 endif
 call sf_project_given_normal(ucons0,merge(shockvn,shockv,modeltype==2.or.modeltype==4),shocknormalx,shocknormaly,shocknormalz, &
   wallnormalx,wallnormaly,wallnormalz,force(:,:,:,1),force(:,:,:,2),force(:,:,:,3),force(:,:,:,4),force(:,:,:,5), &
   nx_local,ny,nz_local,overlap,gamma,mach_ref,twall,ModelType,npx,npx0,Select_Scheme)
 call sf_halo_vector(ucons0,nx_local,ny,nz_local,overlap,1)
 do k=1-overlap,nz_local+overlap
 do j=1,ny
 do i=1-overlap,nx_local+overlap
 rho(i,j,k)=ucons0(1,i,j,k)
 u(i,j,k)=ucons0(2,i,j,k)/rho(i,j,k);v(i,j,k)=ucons0(3,i,j,k)/rho(i,j,k)
 w(i,j,k)=ucons0(4,i,j,k)/rho(i,j,k)
 p(i,j,k)=(gamma-1.d0)*(ucons0(5,i,j,k)-.5d0*rho(i,j,k)*(u(i,j,k)**2+v(i,j,k)**2+w(i,j,k)**2))
 t(i,j,k)=gamma*mach_ref**2*p(i,j,k)/rho(i,j,k)
 mu(i,j,k)=t(i,j,k)**1.5d0*(1.d0+csthlnd_ref)/(t(i,j,k)+csthlnd_ref)/re_ref
 cs(i,j,k)=sqrt(gamma*p(i,j,k)/rho(i,j,k))
 bigu_xi(i,j,k)=u(i,j,k)*dxidx(i,j,k)+v(i,j,k)*dxidy(i,j,k)+w(i,j,k)*dxidz(i,j,k)+dxidt(i,j,k)
 bigu_eta(i,j,k)=u(i,j,k)*detadx(i,j,k)+v(i,j,k)*detady(i,j,k)+w(i,j,k)*detadz(i,j,k)+detadt(i,j,k)
 bigu_zeta(i,j,k)=u(i,j,k)*dzetadx(i,j,k)+v(i,j,k)*dzetady(i,j,k)+w(i,j,k)*dzetadz(i,j,k)+dzetadt(i,j,k)
 enddo
 enddo
 enddo
end subroutine sf_project_global

subroutine sf_tangent_stage(qind,hind,vind,rr,rrd,aa,aad,normalxd,normalyd,normalzd,xtd,qbd)
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global,only:npx,npx0
 implicit none
 real(8),intent(in)::qind(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::hind(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::vind(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::rr(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::rrd(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::aa(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::aad(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::normalxd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::normalyd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::normalzd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::xtd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::qbd(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::force(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,10)
 real(8)::forced(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,10)
real(8)::qb(5, &
 & 1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::normalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),normaly(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),normalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap), &
 & xt(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 force(:,ny,:,:)=0.d0;forced(:,ny,:,:)=0.d0
 force(:,ny,:,1)=rho_inf;force(:,ny,:,2)=u_inf;force(:,ny,:,3)=v_inf
 force(:,ny,:,4)=w_inf;force(:,ny,:,5)=p_inf
 forced(:,ny,:,1)=rho_free(:,ny,:)-rho_inf;forced(:,ny,:,2)=u_free(:,ny,:)-u_inf;forced(:,ny,:,3)=v_free(:,ny,:)-v_inf
 forced(:,ny,:,4)=w_free(:,ny,:)-w_inf;forced(:,ny,:,5)=p_free(:,ny,:)-p_inf
 forced(:,ny,:,6)=rho_pert_tau(:,ny,:);forced(:,ny,:,7)=u_pert_tau(:,ny,:);forced(:,ny,:,8)=v_pert_tau(:,ny,:)
 forced(:,ny,:,9)=w_pert_tau(:,ny,:);forced(:,ny,:,10)=p_pert_tau(:,ny,:)
 call sf_coupled_primal_d( &
    & ucons0_steady,qind,shockh_steady,hind,shockv_steady, &
 & vind,force(:,:,:,1),forced(:,:,:,1),force(:,:,:,2),forced(:,:,:,2), &
 & force(:,:,:,3),forced(:,:,:,3),force(:,:,:,4),forced(:,:,:,4),force(:,:,:,5), &
 & forced(:,:,:,5),force(:,:,:,6),forced(:,:,:,6),force(:,:,:,7),forced(:,:,:,7), &
 & force(:,:,:,8),forced(:,:,:,8),force(:,:,:,9),forced(:,:,:,9),force(:,:,:,10), &
 & forced(:,:,:,10),nx_local,ny,nz_local,overlap, &
 & gamma,mach_ref,re_ref,csthlnd_ref,pr_ref, &
 & laxfrismall,wallsx,wallsy,wallsz,wallsxdxi, &
 & wallsydxi,wallszdxi,wallsxdzeta,wallsydzeta,wallszdzeta, &
 & wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi,wallnormalydxi, &
 & wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta, &
 & hetadxi,hetadeta,hetadzeta,ModelType,npx, &
 & npx0,Select_Scheme,twall,rr,rrd, &
 & aa,aad,normalx,normalxd,normaly, &
 & normalyd,normalz,normalzd,xt,xtd, &
 & qb,qbd)
! Only the LNS adapter needs a complete derivative field on the halos.
call sf_halo_vector_d(rr,rrd,nx_local,ny,nz_local,overlap,1)
call sf_halo_surface_d(aa,aad,nx_local,nz_local,overlap,1)
end subroutine sf_tangent_stage

! Frozen steady-state AD action for the implicit Krylov operator.
subroutine sf_implicit_tangent(qind,hind,vind,rrd,aad)
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global,only:npx,npx0
 implicit none
 real(8),intent(in)::qind(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::hind(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(in)::vind(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::rr(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::rrd(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::aa(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8),intent(out)::aad(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::normalxd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::normalyd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::normalzd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::xtd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::qbd(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::force(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,10)
 real(8)::forced(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,10)
real(8)::qb(5, &
 & 1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::normalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),normaly(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),normalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap), &
 & xt(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 force(:,ny,:,:)=0.d0;forced(:,ny,:,:)=0.d0
 force(:,ny,:,1)=rho_inf;force(:,ny,:,2)=u_inf;force(:,ny,:,3)=v_inf
 force(:,ny,:,4)=w_inf;force(:,ny,:,5)=p_inf
 call sf_coupled_primal_d( &
    & uconsOld,qind,shockh_old,hind,shockv_old, &
 & vind,force(:,:,:,1),forced(:,:,:,1),force(:,:,:,2),forced(:,:,:,2), &
 & force(:,:,:,3),forced(:,:,:,3),force(:,:,:,4),forced(:,:,:,4),force(:,:,:,5), &
 & forced(:,:,:,5),force(:,:,:,6),forced(:,:,:,6),force(:,:,:,7),forced(:,:,:,7), &
 & force(:,:,:,8),forced(:,:,:,8),force(:,:,:,9),forced(:,:,:,9),force(:,:,:,10), &
 & forced(:,:,:,10),nx_local,ny,nz_local,overlap, &
 & gamma,mach_ref,re_ref,csthlnd_ref,pr_ref, &
 & laxfrismall,wallsx,wallsy,wallsz,wallsxdxi, &
 & wallsydxi,wallszdxi,wallsxdzeta,wallsydzeta,wallszdzeta, &
 & wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi,wallnormalydxi, &
 & wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta, &
 & hetadxi,hetadeta,hetadzeta,ModelType,npx, &
 & npx0,Select_Scheme,twall,rr,rrd, &
 & aa,aad,normalx,normalxd,normaly, &
 & normalyd,normalz,normalzd,xt,xtd, &
 & qb,qbd)
end subroutine sf_implicit_tangent
