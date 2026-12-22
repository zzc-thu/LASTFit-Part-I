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
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global,only:npx,npx0
 implicit none
 logical,intent(in)::rhs_only
 real(8)::force(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::qin(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),hin(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),vin(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),rr(5, &
 & 1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),aa(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),qb(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::normalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),normaly(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),normalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap), &
 & xt(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::aux(65,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 if(.not.rhs_only)call Calculate_Jaco
 qin=ucons0;hin=shockh;vin=shockv
 force=0.d0
 force(1,:,:,:)=rho_inf;force(2,:,:,:)=u_inf;force(3,:,:,:)=v_inf
 force(4,:,:,:)=w_inf;force(5,:,:,:)=p_inf
 if(AnalysisType == Unsteady_NS_Analysis)then
 force(1,:,:,:)=rho_free;force(2,:,:,:)=u_free;force(3,:,:,:)=v_free
 force(4,:,:,:)=w_free;force(5,:,:,:)=p_free
 force(6,:,:,:)=rho_pert_tau;force(7,:,:,:)=u_pert_tau;force(8,:,:,:)=v_pert_tau
 force(9,:,:,:)=w_pert_tau;force(10,:,:,:)=p_pert_tau
 endif
 call sf_coupled_primal( &
 & qin,hin,vin,force(1,:,:,:),force(2,:,:,:), &
 & force(3,:,:,:),force(4,:,:,:),force(5,:,:,:),force(6,:,:,:),force(7,:,:,:), &
 & force(8,:,:,:),force(9,:,:,:),force(10,:,:,:),nx_local,ny, &
 & nz_local,overlap,gamma,mach_ref,re_ref, &
 & csthlnd_ref,pr_ref,laxfrismall,wallsx,wallsy, &
 & wallsz,wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta, &
 & wallsydzeta,wallszdzeta,wallnormalx,wallnormaly,wallnormalz, &
 & wallnormalxdxi,wallnormalydxi,wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta, &
 & wallnormalzdzeta,heta,hetadxi,hetadeta,hetadzeta, &
 & ModelType,npx,npx0,Select_Scheme,twall, &
 & rr,aa,normalx,normaly,normalz, &
 & xt,qb,aux)
 dUcons0=rr;shockac=aa
 ! The steady RK stages only consume these two derivatives. The primal
 ! constructs its own geometry and projects q on its own exchanged halos.
 if(rhs_only)return
 ucons0=qb
 shocknormalx=normalx;shocknormaly=normaly;shocknormalz=normalz;shockxtau=xt
 rho=aux(1,:,:,:)
 u=aux(2,:,:,:)
 v=aux(3,:,:,:)
 w=aux(4,:,:,:)
 p=aux(5,:,:,:)
 t=aux(6,:,:,:)
 cs=aux(7,:,:,:)
 mu=aux(8,:,:,:)
 udxi=aux(9,:,:,:)
 udeta=aux(10,:,:,:)
 udzeta=aux(11,:,:,:)
 vdxi=aux(12,:,:,:)
 vdeta=aux(13,:,:,:)
 vdzeta=aux(14,:,:,:)
 wdxi=aux(15,:,:,:)
 wdeta=aux(16,:,:,:)
 wdzeta=aux(17,:,:,:)
 tdxi=aux(18,:,:,:)
 tdeta=aux(19,:,:,:)
 tdzeta=aux(20,:,:,:)
 udx=aux(21,:,:,:)
 udy=aux(22,:,:,:)
 udz=aux(23,:,:,:)
 vdx=aux(24,:,:,:)
 vdy=aux(25,:,:,:)
 vdz=aux(26,:,:,:)
 wdx=aux(27,:,:,:)
 wdy=aux(28,:,:,:)
 wdz=aux(29,:,:,:)
 tdx=aux(30,:,:,:)
 tdy=aux(31,:,:,:)
 tdz=aux(32,:,:,:)
 invf=aux(33:37,:,:,:)
 invg=aux(38:42,:,:,:)
 invh=aux(43:47,:,:,:)
 visf=aux(48:52,:,:,:)
 visg=aux(53:57,:,:,:)
 vish=aux(58:62,:,:,:)
 bigu_xi=aux(63,:,:,:)
 bigu_eta=aux(64,:,:,:)
 bigu_zeta=aux(65,:,:,:)
end subroutine sf_stage_core

subroutine sf_project_global
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global
 use MPI_Global,only:npx,npx0
 implicit none
 real(8)::force(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 integer::i,j,k
 force=0.d0
 force(1,:,:,:)=rho_inf;force(2,:,:,:)=u_inf;force(3,:,:,:)=v_inf
 force(4,:,:,:)=w_inf;force(5,:,:,:)=p_inf
 if(AnalysisType == Unsteady_NS_Analysis)then
 force(1,:,:,:)=rho_free;force(2,:,:,:)=u_free;force(3,:,:,:)=v_free
 force(4,:,:,:)=w_free;force(5,:,:,:)=p_free
 force(6,:,:,:)=rho_pert_tau;force(7,:,:,:)=u_pert_tau;force(8,:,:,:)=v_pert_tau
 force(9,:,:,:)=w_pert_tau;force(10,:,:,:)=p_pert_tau
 endif
 call sf_halo_surface(shockh,nx_local,nz_local,overlap,1)
 call sf_halo_surface(shockv,nx_local,nz_local,overlap,1)
 call sf_halo_vector(ucons0,nx_local,ny,nz_local,overlap,1)
 call sf_project_given_normal(ucons0,shockv,shocknormalx,shocknormaly,shocknormalz, &
   wallnormalx,wallnormaly,wallnormalz,force(1,:,:,:),force(2,:,:,:),force(3,:,:,:),force(4,:,:,:),force(5,:,:,:), &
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
 real(8)::force(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::forced(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::qin(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),hin(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),vin(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),qb(5, &
 & 1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::normalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),normaly(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),normalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap), &
 & xt(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::aux(65,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 qin=ucons0_steady;hin=shockh_steady;vin=shockv_steady
 force=0.d0;forced=0.d0
 force(1,:,:,:)=rho_inf;force(2,:,:,:)=u_inf;force(3,:,:,:)=v_inf
 force(4,:,:,:)=w_inf;force(5,:,:,:)=p_inf
 forced(1,:,:,:)=rho_free-rho_inf;forced(2,:,:,:)=u_free-u_inf;forced(3,:,:,:)=v_free-v_inf
 forced(4,:,:,:)=w_free-w_inf;forced(5,:,:,:)=p_free-p_inf
 forced(6,:,:,:)=rho_pert_tau;forced(7,:,:,:)=u_pert_tau;forced(8,:,:,:)=v_pert_tau
 forced(9,:,:,:)=w_pert_tau;forced(10,:,:,:)=p_pert_tau
 call sf_coupled_primal_d( &
 & qin,qind,hin,hind,vin, &
 & vind,force(1,:,:,:),forced(1,:,:,:),force(2,:,:,:),forced(2,:,:,:), &
 & force(3,:,:,:),forced(3,:,:,:),force(4,:,:,:),forced(4,:,:,:),force(5,:,:,:), &
 & forced(5,:,:,:),force(6,:,:,:),forced(6,:,:,:),force(7,:,:,:),forced(7,:,:,:), &
 & force(8,:,:,:),forced(8,:,:,:),force(9,:,:,:),forced(9,:,:,:),force(10,:,:,:), &
 & forced(10,:,:,:),nx_local,ny,nz_local,overlap, &
 & gamma,mach_ref,re_ref,csthlnd_ref,pr_ref, &
 & laxfrismall,wallsx,wallsy,wallsz,wallsxdxi, &
 & wallsydxi,wallszdxi,wallsxdzeta,wallsydzeta,wallszdzeta, &
 & wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi,wallnormalydxi, &
 & wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta, &
 & hetadxi,hetadeta,hetadzeta,ModelType,npx, &
 & npx0,Select_Scheme,twall,rr,rrd, &
 & aa,aad,normalx,normalxd,normaly, &
 & normalyd,normalz,normalzd,xt,xtd, &
 & qb,qbd,aux)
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
 real(8)::force(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::forced(10,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::qin(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),hin(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),vin(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),qb(5, &
 & 1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::normalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),normaly(1-overlap:nx_local+overlap, &
 & 1-overlap:nz_local+overlap),normalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap), &
 & xt(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 real(8)::aux(65,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 qin=uconsOld;hin=shockh_old;vin=shockv_old
 force=0.d0;forced=0.d0
 force(1,:,:,:)=rho_inf;force(2,:,:,:)=u_inf;force(3,:,:,:)=v_inf
 force(4,:,:,:)=w_inf;force(5,:,:,:)=p_inf
 call sf_coupled_primal_d( &
 & qin,qind,hin,hind,vin, &
 & vind,force(1,:,:,:),forced(1,:,:,:),force(2,:,:,:),forced(2,:,:,:), &
 & force(3,:,:,:),forced(3,:,:,:),force(4,:,:,:),forced(4,:,:,:),force(5,:,:,:), &
 & forced(5,:,:,:),force(6,:,:,:),forced(6,:,:,:),force(7,:,:,:),forced(7,:,:,:), &
 & force(8,:,:,:),forced(8,:,:,:),force(9,:,:,:),forced(9,:,:,:),force(10,:,:,:), &
 & forced(10,:,:,:),nx_local,ny,nz_local,overlap, &
 & gamma,mach_ref,re_ref,csthlnd_ref,pr_ref, &
 & laxfrismall,wallsx,wallsy,wallsz,wallsxdxi, &
 & wallsydxi,wallszdxi,wallsxdzeta,wallsydzeta,wallszdzeta, &
 & wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi,wallnormalydxi, &
 & wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta, &
 & hetadxi,hetadeta,hetadzeta,ModelType,npx, &
 & npx0,Select_Scheme,twall,rr,rrd, &
 & aa,aad,normalx,normalxd,normaly, &
 & normalyd,normalz,normalzd,xt,xtd, &
 & qb,qbd,aux)
end subroutine sf_implicit_tangent
