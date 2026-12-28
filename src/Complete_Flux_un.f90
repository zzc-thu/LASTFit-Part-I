! LastFit - Complete_Flux_un.f90
! Shared nonlinear/AD primal, derived only from dd59.
subroutine sf_coupled_primal(ucons_in,shockh,shockv,rho_free,u_free,v_free, &
 &w_free,p_free,rho_pert_tau,u_pert_tau,v_pert_tau,w_pert_tau, &
 &p_pert_tau,nx_local,ny_local,nz_local,overlap,gamma, &
 &mach_ref,re_ref,csthlnd_ref,pr_ref,laxfrismall,wallsx, &
 &wallsy,wallsz,wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta, &
 &wallsydzeta,wallszdzeta,wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi, &
 &wallnormalydxi,wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta, &
 &hetadxi,hetadeta,hetadzeta,model,px,pxcount, &
 &scheme,twall,r,shockac,shocknormalx,shocknormaly, &
 &shocknormalz,shockxtau,ucons0,publish,geometry_ready,surfaces_ready)
use FD5_Order,only:centered_x_slab,centered_y_slab,centered_z_slab
use FD5_Order,only:xi_planes,eta_planes,zeta_planes,CO_FD_Upwind,CO_FD_Dowind,CO_FD_Center
use FD1st_order,only:zero_derivative_halo
use SF_CFD_Global,only:Select_Scheme
use MPI_Global,only:exchange_boundary_z_numvar,npz0,rk_x_mode,begin_x_numvar,finish_x_numvar
use SF_Constant,only:DPLUR_Methods,RK4_Methods
use SF_CFD_Global,only:Select_Kind_Solver,accepted_lf_alpha,global_nx=>Nx
use SF_CFD_Global,only: g_x_grid=>x_grid, g_y_grid=>y_grid, g_z_grid=>z_grid, g_shockytau=>shockytau
use SF_CFD_Global,only: g_shockztau=>shockztau, g_shockvn=>shockvn, g_ax_tau=>ax_tau, g_ay_tau=>ay_tau
use SF_CFD_Global,only: g_az_tau=>az_tau, g_jaco=>jaco, g_invjacodt=>invjacodt, g_dxdxi=>dxdxi
use SF_CFD_Global,only: g_dydxi=>dydxi, g_dzdxi=>dzdxi, g_dxdeta=>dxdeta, g_dydeta=>dydeta
use SF_CFD_Global,only: g_dzdeta=>dzdeta, g_dxdzeta=>dxdzeta, g_dydzeta=>dydzeta, g_dzdzeta=>dzdzeta
use SF_CFD_Global,only: g_dxidx=>dxidx, g_dxidy=>dxidy, g_dxidz=>dxidz, g_dxidt=>dxidt
use SF_CFD_Global,only: g_detadx=>detadx, g_detady=>detady, g_detadz=>detadz, g_detadt=>detadt
use SF_CFD_Global,only: g_dzetadx=>dzetadx, g_dzetady=>dzetady, g_dzetadz=>dzetadz, g_dzetadt=>dzetadt
use SF_CFD_Global,only: g_nablaxi=>nablaxi, g_nablaeta=>nablaeta, g_nablazeta=>nablazeta, g_rho=>rho
use SF_CFD_Global,only: g_u=>u, g_v=>v, g_w=>w, g_p=>p
use SF_CFD_Global,only: g_t=>t, g_cs=>cs, g_mu=>mu, g_bigu_xi=>bigu_xi
use SF_CFD_Global,only: g_bigu_eta=>bigu_eta, g_bigu_zeta=>bigu_zeta, g_udx=>udx, g_udy=>udy
use SF_CFD_Global,only: g_udz=>udz, g_vdx=>vdx, g_vdy=>vdy, g_vdz=>vdz
use SF_CFD_Global,only: g_wdx=>wdx, g_wdy=>wdy, g_wdz=>wdz, g_tdx=>tdx
use SF_CFD_Global,only: g_tdy=>tdy, g_tdz=>tdz
use SF_CFD_Global,only: g_f_im=>F_IM, g_g_im=>G_IM, g_h_im=>H_IM
use SF_CFD_Global,only: g_shocknormalx=>shocknormalx, g_shocknormaly=>shocknormaly, g_shocknormalz=>shocknormalz,&
      & g_shockxtau=>shockxtau
    implicit none
logical,intent(in)::publish,geometry_ready,surfaces_ready
    integer,intent(in) :: nx_local,ny_local,nz_local,overlap,model,px,pxcount,scheme
    real(8),intent(in) :: twall
    real(8),intent(in) :: ucons_in(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(inout) :: shockh(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(inout) :: shockv(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: gamma,mach_ref,re_ref,csthlnd_ref,pr_ref,laxfrismall    
    real(8),intent(in) :: wallsx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsy(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsxdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsydxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallszdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsxdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsydzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallszdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormaly(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalxdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalydxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalzdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalxdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalydzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalzdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: heta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: hetadxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: hetadeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: hetadzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: Rho_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: U_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: V_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: W_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: P_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: Rho_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: U_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: V_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: W_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: P_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out):: r(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out):: shockac(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    
    real(8),intent(out) :: ucons0(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormaly(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shockxtau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    logical :: thin_rhs,plane_grad
    integer :: kg
    real(8) :: raw_f(5),raw_g(5),raw_h(5),hat_f(5),hat_g(5),hat_h(5)
    real(8) :: speed_xi,speed_eta,speed_zeta
    integer :: pad,req_x(4)
    real(8),allocatable :: outdxi(:,:,:,:)
    logical :: cache_dplur
    integer::i,j,k,l
    real(8),pointer,contiguous :: lf_sigma(:,:,:,:)
    real(8) :: lf_alpha(3),gcl_dot

    ! Non-overlapping lifetimes: metrics, LF speeds, split fluxes, then viscous gradients.
    ! Each slot holds one halo-padded scalar field. Keep the pool across RK stages only.
    real(8),allocatable,target,save :: stage_work(:,:,:,:)
    real(8),dimension(:,:,:),  allocatable, save::jaco,invjacodt
    real(8),dimension(:,:,:),  allocatable, save::dxidx,dxidy,dxidz,detadx,detady,detadz,dzetadx,dzetady,dzetadz
    real(8),dimension(:,:,:),  allocatable, save::nablaxi,nablaeta,nablazeta

    real(8),dimension(:,:,:),  allocatable, save::dxidt,detadt,dzetadt
    real(8),dimension(:,:),    allocatable, save::shockytau,shockztau
    real(8),dimension(:,:),    allocatable, save::shockvn
    real(8),dimension(:,:),    allocatable, save::ax_tau,ay_tau,az_tau
    real(8),dimension(:,:,:),  allocatable, save::rho,u,v,w,p,t,cs
    real(8),dimension(:,:,:),  allocatable, save::bigu_xi,bigu_eta,bigu_zeta
    real(8),dimension(:,:,:,:),allocatable, target, save::invf,invg
    real(8),dimension(:,:,:,:),allocatable, save::invh,invfhat,invghat,invhhat
    real(8),dimension(:,:,:,:),allocatable, save::gm
    real(8),dimension(:,:,:,:),pointer,contiguous::fp,gp,hp,fm,hm
    real(8),dimension(:,:,:,:),allocatable::fpdxi,fmdxi,gpdeta
    real(8),dimension(:,:,:,:),pointer,contiguous::gmdeta,hpdzeta,hmdzeta
    real(8),dimension(:,:,:,:),allocatable::invflux
    real(8),dimension(:,:,:),  pointer,contiguous::udxi,vdxi,wdxi,tdxi,udeta,vdeta,wdeta,tdeta,udzeta,vdzeta,wdzeta,tdzeta,mu
    real(8) :: udx, udy, udz, vdx, vdy, vdz, wdx, wdy, wdz, tdx, tdy, tdz
    real(8) :: visf(5), visg(5), vish(5), l5(5)
    real(8),allocatable :: visfhat(:,:,:,:), visghat(:,:,:,:), vishhat(:,:,:,:)
    real(8),dimension(:,:,:,:),pointer,contiguous::visfhatdxi
    real(8),dimension(:,:,:,:),allocatable::visghatdeta,vishhatdzeta
    real(8),dimension(5)::cv_free,fcv_free,gcv_free,hcv_free
    real(8),dimension(5)::cv_free_tau,fcv_free_tau,gcv_free_tau,hcv_free_tau
    real(8),dimension(5)::fgcv_free_tau
    
    real(8)::xxitau,yxitau,zxitau,xetatau,yetatau,zetatau,xzetatau,yzetatau,zzetatau
    real(8)::temp,x_tau,y_tau,z_tau
    real(8)::shockxtaudxi,shockytaudxi,shockztaudxi,shockxtaudzeta,shockytaudzeta,shockztaudzeta
    real(8)::tempax,tempay,tempaz
    real(8)::cs_xi,cs_eta,cs_zeta,sigma_xi,sigma_eta,sigma_zeta
    real(8)::local_temp,div_vel,tauxx,tauyy,tauzz,tauxy,tauxz,tauyz
    real(8)::ray_g(3,nx_local,nz_local)
    real(8),dimension(nx_local,nz_local)::rs,rb,rsd,rbd
    integer ray_d
    real(8)::locrho,locu,locv,locw,locp,locc,locuns,lam5,sum_l5_u,sum_l5_fg,fg,sum_l5_fg_f,fg_f

    
    ! Preserve full published metrics and the complete shock plane.
    thin_rhs=rk_x_mode>0.and..not.publish.and.Select_Kind_Solver==RK4_Methods.and.model==1 &
             .and.npz0==1.and.pxcount>1.and.global_nx>=5*pxcount
    ucons0=ucons_in
! Only halo points of the caller-owned shock fields are updated.
    call zero_derivative_halo(r)
    shockac=0.d0
if(.not.surfaces_ready)then
    call sf_halo_surface(shockh,nx_local,nz_local,overlap,1)
    call sf_halo_surface(shockv,nx_local,nz_local,overlap,1)
endif
    ! Keep RK stages on the same rank-local pages. No values carry over.
    ! The split/viscous phase temporaries retain their shorter lifetimes.
    if (allocated(jaco)) then
      if (any(shape(jaco) /= [nx_local+2*overlap,ny_local,nz_local+2*overlap]) .or. &
          lbound(jaco,1) /= 1-overlap) then
        deallocate(stage_work,jaco,invjacodt,dxidx,dxidy,dxidz,detadx,detady,detadz,dzetadx,dzetady,dzetadz, &
                   nablaxi,nablaeta,nablazeta,dxidt,detadt,dzetadt,shockytau,shockztau,shockvn,ax_tau,ay_tau,az_tau, &
                   rho,u,v,w,p,t,cs,bigu_xi,bigu_eta,bigu_zeta,invf,invg,invh,invfhat,invghat,invhhat,gm)
      end if
    end if
    if (.not.allocated(jaco)) then
      allocate(stage_work(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap,25))
      allocate(jaco(1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap))
      allocate(invjacodt,dxidx,dxidy,dxidz,detadx,detady,detadz,dzetadx,dzetady,dzetadz, &
               nablaxi,nablaeta,nablazeta,dxidt,detadt,dzetadt,mold=jaco)
      allocate(shockytau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
      allocate(shockztau,shockvn,ax_tau,ay_tau,az_tau,mold=shockytau)
      allocate(rho,u,v,w,p,t,cs,bigu_xi,bigu_eta,bigu_zeta,mold=jaco)
      allocate(invf(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap))
      allocate(invg,invh,invfhat,invghat,invhhat,gm,mold=invf)
    end if


    
if(geometry_ready.and.model/=2.and.model/=4)then
    jaco=g_jaco
    invjacodt=g_invjacodt
    dxidx=g_dxidx
    dxidy=g_dxidy
    dxidz=g_dxidz
    dxidt=g_dxidt
    detadx=g_detadx
    detady=g_detady
    detadz=g_detadz
    detadt=g_detadt
    dzetadx=g_dzetadx
    dzetady=g_dzetady
    dzetadz=g_dzetadz
    dzetadt=g_dzetadt
    nablaxi=g_nablaxi
    nablaeta=g_nablaeta
    nablazeta=g_nablazeta
    shocknormalx=g_shocknormalx
    shocknormaly=g_shocknormaly
    shocknormalz=g_shocknormalz
    shockxtau=g_shockxtau
    shockytau=g_shockytau
    shockztau=g_shockztau
    shockvn=g_shockvn
    ax_tau=g_ax_tau
    ay_tau=g_ay_tau
    az_tau=g_az_tau
else
    ! Primitive fields are filled only after geometry has been published.
    block
    real(8),pointer,contiguous :: gcl_vol(:,:,:),gcl_vt(:,:,:),gcl_b(:,:,:,:)
    real(8),pointer,contiguous :: gcl_a(:,:,:,:,:),gcl_dr(:,:,:,:,:)
    ! Reuse two flux buffers until geometry is complete. No flux is live here.
    real(8),pointer,contiguous :: gcl_at(:,:,:,:),gcl_w(:,:,:,:)
    gcl_at(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap,1:5)=>invf
    gcl_w(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap,1:3)=>invg
    gcl_a(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap,1:3,1:3) => stage_work(:,:,:,1:9)
    gcl_dr(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap,1:3,1:3) => stage_work(:,:,:,10:18)
    gcl_vol(1-overlap:,1:,1-overlap:)=>stage_work(:,:,:,22)
    gcl_vt(1-overlap:,1:,1-overlap:)=>stage_work(:,:,:,23)
    gcl_b(1-overlap:,1:,1-overlap:,1:)=>stage_work(:,:,:,19:21)
    associate(x_grid=>rho,y_grid=>u,z_grid=>v)
    do k=1-overlap,nz_local+overlap
    do j=1,ny_local
    do i=1-overlap,nx_local+overlap
      x_grid(i,j,k)=wallsx(i,k)+wallnormalx(i,k)*shockh(i,k)*heta(i,j,k)
      y_grid(i,j,k)=wallsy(i,k)+wallnormaly(i,k)*shockh(i,k)*heta(i,j,k)
      z_grid(i,j,k)=wallsz(i,k)+wallnormalz(i,k)*shockh(i,k)*heta(i,j,k)
      gcl_w(i,j,k,1)=wallnormalx(i,k)*shockv(i,k)*heta(i,j,k)
      gcl_w(i,j,k,2)=wallnormaly(i,k)*shockv(i,k)*heta(i,j,k)
      gcl_w(i,j,k,3)=wallnormalz(i,k)*shockv(i,k)*heta(i,j,k)
    enddo
    enddo
    enddo
    if(model==2.or.model==4)then
    call sf_ray_geometry(nx_local,ny_local,nz_local,overlap,shockh,shockv,shockh,shockv,.false., &
      gcl_a,gcl_at,gcl_vol,gcl_vt,gcl_b,ray_g)
    call sf_ray_speed(nx_local,ny_local,nz_local,overlap,shockh,shockv,shockh,shockv,.false., &
      gcl_a,gcl_at,gcl_a,gcl_at,ray_g,rs,rb,rsd,rbd)
    if(publish)then
    do ray_d=1,3
      call sf_metric_grad(gcl_dr(:,:,:,1,ray_d),x_grid,ray_d,1,1,nx_local,ny_local,nz_local,overlap)
      call sf_metric_grad(gcl_dr(:,:,:,2,ray_d),y_grid,ray_d,1,1,nx_local,ny_local,nz_local,overlap)
      call sf_metric_grad(gcl_dr(:,:,:,3,ray_d),z_grid,ray_d,1,1,nx_local,ny_local,nz_local,overlap)
    enddo
    endif
    else
    call sf_gcl_geometry_stage(x_grid,y_grid,z_grid,gcl_w(:,:,:,1),gcl_w(:,:,:,2),gcl_w(:,:,:,3), nx_local,ny_local, &
      & nz_local,overlap,gcl_a,gcl_at,gcl_vol,gcl_vt,gcl_b,gcl_dr,publish,model==1,thin_rhs)
    endif
    if(.not.thin_rhs)then
    jaco=1.d0/gcl_vol
    invjacodt=gcl_vt
    dxidx=jaco*gcl_a(:,:,:,1,1)
    dxidy=jaco*gcl_a(:,:,:,1,2)
    dxidz=jaco*gcl_a(:,:,:,1,3)
    dxidt=jaco*gcl_b(:,:,:,1)
    detadx=jaco*gcl_a(:,:,:,2,1)
    detady=jaco*gcl_a(:,:,:,2,2)
    detadz=jaco*gcl_a(:,:,:,2,3)
    detadt=jaco*gcl_b(:,:,:,2)
    dzetadx=jaco*gcl_a(:,:,:,3,1)
    dzetady=jaco*gcl_a(:,:,:,3,2)
    dzetadz=jaco*gcl_a(:,:,:,3,3)
    dzetadt=jaco*gcl_b(:,:,:,3)
    do k=1-overlap,nz_local+overlap
    do j=1,ny_local
    do i=1-overlap,nx_local+overlap
      nablaxi(i,j,k)=sqrt(dxidx(i,j,k)**2+dxidy(i,j,k)**2+dxidz(i,j,k)**2)
      nablaeta(i,j,k)=sqrt(detadx(i,j,k)**2+detady(i,j,k)**2+detadz(i,j,k)**2)
      nablazeta(i,j,k)=sqrt(dzetadx(i,j,k)**2+dzetady(i,j,k)**2+dzetadz(i,j,k)**2)
    enddo
    enddo
    enddo
    else
    do k=1,nz_local
    do j=1,ny_local
    do i=1,nx_local
      jaco(i,j,k)=1.d0/gcl_vol(i,j,k)
      invjacodt(i,j,k)=gcl_vt(i,j,k)
      dxidx(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,1,1)
      dxidy(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,1,2)
      dxidz(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,1,3)
      dxidt(i,j,k)=jaco(i,j,k)*gcl_b(i,j,k,1)
      detadx(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,2,1)
      detady(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,2,2)
      detadz(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,2,3)
      detadt(i,j,k)=jaco(i,j,k)*gcl_b(i,j,k,2)
      dzetadx(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,3,1)
      dzetady(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,3,2)
      dzetadz(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,3,3)
      dzetadt(i,j,k)=jaco(i,j,k)*gcl_b(i,j,k,3)
      nablaxi(i,j,k)=sqrt(dxidx(i,j,k)**2+dxidy(i,j,k)**2+dxidz(i,j,k)**2)
      nablaeta(i,j,k)=sqrt(detadx(i,j,k)**2+detady(i,j,k)**2+detadz(i,j,k)**2)
      nablazeta(i,j,k)=sqrt(dzetadx(i,j,k)**2+dzetady(i,j,k)**2+dzetadz(i,j,k)**2)
    enddo
    enddo
    enddo
    ! Only eta and the inverse volume enter the shock-normal update.
      j=ny_local
      do k=1-overlap,nz_local+overlap
      do i=1-overlap,nx_local+overlap
        if(i>=1.and.i<=nx_local.and.k>=1.and.k<=nz_local)cycle
        jaco(i,j,k)=1.d0/gcl_vol(i,j,k)
        detadx(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,2,1)
        detady(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,2,2)
        detadz(i,j,k)=jaco(i,j,k)*gcl_a(i,j,k,2,3)
        detadt(i,j,k)=jaco(i,j,k)*gcl_b(i,j,k,2)
        nablaeta(i,j,k)=sqrt(detadx(i,j,k)**2+detady(i,j,k)**2+detadz(i,j,k)**2)
      enddo
      enddo
    endif
    j=ny_local
    do k=1-overlap,nz_local+overlap
    do i=1-overlap,nx_local+overlap
      shocknormalx(i,k)=detadx(i,j,k)/nablaeta(i,j,k)
      shocknormaly(i,k)=detady(i,j,k)/nablaeta(i,j,k)
      shocknormalz(i,k)=detadz(i,j,k)/nablaeta(i,j,k)
      shockxtau(i,k)=wallnormalx(i,k)*shockv(i,k)
      shockytau(i,k)=wallnormaly(i,k)*shockv(i,k)
      shockztau(i,k)=wallnormalz(i,k)*shockv(i,k)
    if(model==2.or.model==4)then
      shockvn(i,k)=-detadt(i,j,k)/nablaeta(i,j,k)
    else
      shockvn(i,k)=shocknormalx(i,k)*shockxtau(i,k)+shocknormaly(i,k)*shockytau(i,k)+shocknormalz(i,k)*shockztau(i,k)
    endif
      gcl_dot=shocknormalx(i,k)*gcl_at(i,j,k,2)+shocknormaly(i,k)*gcl_at(i,j,k,4)+shocknormalz(i,k)*gcl_at(i,j,k,5)
      ax_tau(i,k)=jaco(i,j,k)*(gcl_at(i,j,k,2)-shocknormalx(i,k)*gcl_dot)/nablaeta(i,j,k)
      ay_tau(i,k)=jaco(i,j,k)*(gcl_at(i,j,k,4)-shocknormaly(i,k)*gcl_dot)/nablaeta(i,j,k)
      az_tau(i,k)=jaco(i,j,k)*(gcl_at(i,j,k,5)-shocknormalz(i,k)*gcl_dot)/nablaeta(i,j,k)
    enddo
    enddo
    if(publish)then
    g_x_grid=x_grid
    g_y_grid=y_grid
    g_z_grid=z_grid
    g_dxdxi=gcl_dr(:,:,:,1,1)
    g_dydxi=gcl_dr(:,:,:,2,1)
    g_dzdxi=gcl_dr(:,:,:,3,1)
    g_dxdeta=gcl_dr(:,:,:,1,2)
    g_dydeta=gcl_dr(:,:,:,2,2)
    g_dzdeta=gcl_dr(:,:,:,3,2)
    g_dxdzeta=gcl_dr(:,:,:,1,3)
    g_dydzeta=gcl_dr(:,:,:,2,3)
    g_dzdzeta=gcl_dr(:,:,:,3,3)
    endif
    end associate
    end block
endif
    call sf_project_given_normal(ucons0,merge(shockvn,shockv,model==2.or.model==4),shocknormalx,shocknormaly,shocknormalz, &
      wallnormalx,wallnormaly,wallnormalz,rho_free,u_free,v_free,w_free,p_free, &
      nx_local,ny_local,nz_local,overlap,gamma,mach_ref,twall,model,px,pxcount,scheme)
    call sf_halo_vector(ucons0,nx_local,ny_local,nz_local,overlap,1)
    plane_grad=Select_Kind_Solver==RK4_Methods.and.model==1.and.Select_Scheme==5
    ! Primitive variables and physical fluxes are also needed at the shock.
    lf_sigma(1:3,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap) => stage_work(:,:,:,1:3)
    do k=1-overlap, nz_local+overlap
        do j=1,ny_local
            ! Directional gradients need face velocities and temperature only.
            pad=merge(0,overlap,thin_rhs.and.(k<1.or.k>nz_local))
            do i=1-pad,nx_local+pad
               rho(i,j,k) = ucons0(1,i,j,k)
                 u(i,j,k) = ucons0(2,i,j,k)/ucons0(1,i,j,k)
                 v(i,j,k) = ucons0(3,i,j,k)/ucons0(1,i,j,k)
                 w(i,j,k) = ucons0(4,i,j,k)/ucons0(1,i,j,k)
                 p(i,j,k) = (gamma-1.d0)*(ucons0(5,i,j,k)-0.5d0*rho(i,j,k)*(u(i,j,k)**2.d0+v(i,j,k)**2.d0+w(i,j,k)**2.d0))
                 t(i,j,k) = gamma * mach_ref * mach_ref * p(i,j,k) / rho(i,j,k)
                if(thin_rhs.and.(i<1.or.i>nx_local.or.k<1.or.k>nz_local))cycle
                cs(i,j,k) = sqrt(gamma * p(i,j,k) / rho(i,j,k))
                speed_xi = u(i,j,k)*  dxidx(i,j,k) &
                              &+ v(i,j,k)*  dxidy(i,j,k) &
                              &+ w(i,j,k)*  dxidz(i,j,k) + dxidt(i,j,k)
               speed_eta = u(i,j,k)* detadx(i,j,k) &
                              &+ v(i,j,k)* detady(i,j,k) &
                              &+ w(i,j,k)* detadz(i,j,k) + detadt(i,j,k)
              speed_zeta = u(i,j,k)* dzetadx(i,j,k) &
                              &+ v(i,j,k)* dzetady(i,j,k) &
                              &+ w(i,j,k)* dzetadz(i,j,k) + dzetadt(i,j,k)
                
               if(publish)then
                 bigu_xi(i,j,k)=speed_xi
                 bigu_eta(i,j,k)=speed_eta
                 bigu_zeta(i,j,k)=speed_zeta
               endif
               if(i<1.or.i>nx_local.or.k<1.or.k>nz_local)cycle
                cs_xi   = cs(i,j,k) * nablaxi(i,j,k)
                cs_eta  = cs(i,j,k) * nablaeta(i,j,k)
                cs_zeta = cs(i,j,k) * nablazeta(i,j,k)
                
                sigma_xi  =(sqrt( speed_xi*  speed_xi &
                      &+ laxfrismall * laxfrismall * cs_xi  *  cs_xi) + cs_xi)/jaco(i,j,k);
                
                sigma_eta =(sqrt( speed_eta* speed_eta &
                      &+ laxfrismall * laxfrismall * cs_eta * cs_eta) + cs_eta)/jaco(i,j,k);

                sigma_zeta=(sqrt(speed_zeta*speed_zeta &
                      &+ laxfrismall * laxfrismall * cs_zeta*cs_zeta) + cs_zeta)/jaco(i,j,k);
                              
               lf_sigma(1,i,j,k)=sigma_xi
               lf_sigma(2,i,j,k)=sigma_eta
               lf_sigma(3,i,j,k)=sigma_zeta
               if(.not.plane_grad)then
                 call utoflux_cpg3d1(rho(i,j,k),u(i,j,k),v(i,j,k),w(i,j,k),p(i,j,k),&
                                    &invf(1:5,i,j,k),invg(1:5,i,j,k),invh(1:5,i,j,k),gamma)

                 do l=1,5
                     invfhat(l,i,j,k) = (invf(l,i,j,k) * dxidx(i,j,k) + &
                                         invg(l,i,j,k) * dxidy(i,j,k) + &
                                         invh(l,i,j,k) * dxidz(i,j,k) + &
                                       ucons0(l,i,j,k) * dxidt(i,j,k))/ jaco(i,j,k)

                     invghat(l,i,j,k) = (invf(l,i,j,k) * detadx(i,j,k) + &
                                         invg(l,i,j,k) * detady(i,j,k) + &
                                         invh(l,i,j,k) * detadz(i,j,k) + &
                                       ucons0(l,i,j,k) * detadt(i,j,k))/jaco(i,j,k)

                     invhhat(l,i,j,k) = (invf(l,i,j,k) * dzetadx(i,j,k) + &
                                         invg(l,i,j,k) * dzetady(i,j,k) + &
                                         invh(l,i,j,k) * dzetadz(i,j,k) + &
                                       ucons0(l,i,j,k) * dzetadt(i,j,k))/jaco(i,j,k)

                 enddo
               endif
            enddo
        enddo
    enddo

    
    
    call sf_lf_bounds(lf_alpha,lf_sigma,nx_local,ny_local,nz_local,overlap)
    nullify(lf_sigma)
    fp(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap) => stage_work(:,:,:,1:5)
    fm(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap) => stage_work(:,:,:,6:10)
    gp(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap) => stage_work(:,:,:,11:15)
    hp(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap) => stage_work(:,:,:,16:20)
    hm(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap) => stage_work(:,:,:,21:25)
    ! Spatially frozen smooth LF bound; constants have identically zero dissipation.
    if(plane_grad)then
      ! LF bounds are global. Form physical and metric fluxes after the reductions,
      ! so the interior fluxes go straight into the split stencils.
      do k=1,nz_local
        do j=1,ny_local
          do i=1,nx_local
            call utoflux_cpg3d1(rho(i,j,k),u(i,j,k),v(i,j,k),w(i,j,k),p(i,j,k),&
                               &raw_f,raw_g,raw_h,gamma)

            ! Only the shock and streamwise boundary closures need these vectors later.
            if(j==ny_local.or.i==1.or.i==nx_local)then
              invf(:,i,j,k)=raw_f
              invg(:,i,j,k)=raw_g
              invh(:,i,j,k)=raw_h
            endif
            do l=1,5
                hat_f(l) = (raw_f(l) * dxidx(i,j,k) + &
                                    raw_g(l) * dxidy(i,j,k) + &
                                    raw_h(l) * dxidz(i,j,k) + &
                                  ucons0(l,i,j,k) * dxidt(i,j,k))/ jaco(i,j,k)

                hat_g(l) = (raw_f(l) * detadx(i,j,k) + &
                                    raw_g(l) * detady(i,j,k) + &
                                    raw_h(l) * detadz(i,j,k) + &
                                  ucons0(l,i,j,k) * detadt(i,j,k))/jaco(i,j,k)

                hat_h(l) = (raw_f(l) * dzetadx(i,j,k) + &
                                    raw_g(l) * dzetady(i,j,k) + &
                                    raw_h(l) * dzetadz(i,j,k) + &
                                  ucons0(l,i,j,k) * dzetadt(i,j,k))/jaco(i,j,k)

            enddo
            fp(:,i,j,k)=.5d0*(hat_f+lf_alpha(1)*ucons0(:,i,j,k))
            fm(:,i,j,k)=.5d0*(hat_f-lf_alpha(1)*ucons0(:,i,j,k))
            sigma_eta=lf_alpha(2)*sign(1.d0,jaco(i,j,k))
            sigma_zeta=lf_alpha(3)*sign(1.d0,jaco(i,j,k))
            gp(:,i,j,1)=.5d0*(hat_g+sigma_eta*ucons0(:,i,j,k))
            gm(:,i,j,1)=.5d0*(hat_g-sigma_eta*ucons0(:,i,j,k))
            hp(:,i,j,k)=.5d0*(hat_h+sigma_zeta*ucons0(:,i,j,k))
            hm(:,i,j,k)=.5d0*(hat_h-sigma_zeta*ucons0(:,i,j,k))
          enddo
        enddo
        ! The Hhat storage and the pending RHS are free for the eta derivatives.
        call eta_planes(invhhat(:,:,:,k:k),gp(:,:,:,1:1),CO_FD_Upwind,1)
        call eta_planes(r(:,:,:,k:k),gm(:,:,:,1:1),CO_FD_Dowind,1)
      enddo
    else
      do k=1,nz_local
        do j=1,ny_local
          do i=1,nx_local
            fp(:,i,j,k)=.5d0*(invfhat(:,i,j,k)+lf_alpha(1)*ucons0(:,i,j,k))
            fm(:,i,j,k)=.5d0*(invfhat(:,i,j,k)-lf_alpha(1)*ucons0(:,i,j,k))
            sigma_eta=lf_alpha(2)*sign(1.d0,jaco(i,j,k))
            sigma_zeta=lf_alpha(3)*sign(1.d0,jaco(i,j,k))
            gp(:,i,j,k)=.5d0*(invghat(:,i,j,k)+sigma_eta*ucons0(:,i,j,k))
            gm(:,i,j,k)=.5d0*(invghat(:,i,j,k)-sigma_eta*ucons0(:,i,j,k))
            hp(:,i,j,k)=.5d0*(invhhat(:,i,j,k)+sigma_zeta*ucons0(:,i,j,k))
            hm(:,i,j,k)=.5d0*(invhhat(:,i,j,k)-sigma_zeta*ucons0(:,i,j,k))
          enddo
        enddo
      enddo
    endif
    call exchange_boundary_z_numvar(hp,faces_only=.true.)
    call exchange_boundary_z_numvar(hm,faces_only=.true.)
    ! Recycle after the last read. Stencils write physical points only.
    call move_alloc(invfhat, fpdxi)
    call move_alloc(invghat, fmdxi)
    call move_alloc(invhhat, gpdeta)
    if(thin_rhs.and.rk_x_mode==2)then
      ! Neither independent derivative touches the pending exchange buffers.
      call begin_x_numvar(fp,req_x)
      if(.not.plane_grad)call sf_up_y(gpdeta,gp,nx_local,ny_local,nz_local,overlap)
      call finish_x_numvar(fp,req_x)
      call begin_x_numvar(fm,req_x)
      call sf_up_x(fpdxi,fp,nx_local,ny_local,nz_local,overlap)
      call finish_x_numvar(fm,req_x)
    else
      call sf_halo_x_vector(fp,nx_local,ny_local,nz_local,overlap,1)
      call sf_halo_x_vector(fm,nx_local,ny_local,nz_local,overlap,1)
      call sf_up_x(fpdxi,fp,nx_local,ny_local,nz_local,overlap)
      if(.not.plane_grad)call sf_up_y(gpdeta,gp,nx_local,ny_local,nz_local,overlap)
    endif
    call sf_down_x(fmdxi,fm,nx_local,ny_local,nz_local,overlap)
    if(.not.plane_grad)then
      gmdeta => fp
      nullify(fp)
      call sf_down_y(gmdeta,gm,nx_local,ny_local,nz_local,overlap)

      hpdzeta => fm
      nullify(fm)
      call sf_up_z(hpdzeta,hp,nx_local,ny_local,nz_local,overlap)
      hmdzeta => gp
      nullify(gp)
      call sf_down_z(hmdzeta,hm,nx_local,ny_local,nz_local,overlap)


      nullify(hp, hm)
    endif
    call move_alloc(gm, outdxi)
    call sf_outlet(ucons0,rho,u,v,w,p,cs,jaco,invf,invg,invh, &
      dxidx,dxidy,dxidz,dxidt,fpdxi,fmdxi,nx_local,ny_local,nz_local,overlap, &
      gamma,mach_ref,px,pxcount,model,scheme,outdxi)
    if(px == pxcount-1) then
      fpdxi(:,nx_local,2:ny_local-1,1:nz_local)=outdxi(:,nx_local,2:ny_local-1,1:nz_local) &
        -fmdxi(:,nx_local,2:ny_local-1,1:nz_local)
    endif
    if(model == 1 .and. scheme == 5 .and. px == 0) then
      fpdxi(:,1,2:ny_local-1,1:nz_local)=outdxi(:,1,2:ny_local-1,1:nz_local) &
        -fmdxi(:,1,2:ny_local-1,1:nz_local)
    endif
    call move_alloc(outdxi, invflux)
    ! No stencil consumes the padding of these derivatives.
    if(plane_grad)then
      ! The xi splits are dead after Dxi. Reuse a plane of each for Dzeta.
      do k=1,nz_local
        call zeta_planes(fp(:,:,:,1:1),hp(:,:,:,k-overlap:k+overlap),CO_FD_Upwind,1)
        call zeta_planes(fm(:,:,:,1:1),hm(:,:,:,k-overlap:k+overlap),CO_FD_Dowind,1)
        do j=1,ny_local
          invflux(:,1:nx_local,j,k) = fpdxi(:,1:nx_local,j,k) + gpdeta(:,1:nx_local,j,k) + &
              fp(:,1:nx_local,j,1) + fmdxi(:,1:nx_local,j,k) + r(:,1:nx_local,j,k) + fm(:,1:nx_local,j,1)
        enddo
      enddo
      nullify(fp,fm,gp,hp,hm)
    else
      do k=1,nz_local
        do j=1,ny_local
          invflux(:,1:nx_local,j,k) = fpdxi(:,1:nx_local,j,k) + gpdeta(:,1:nx_local,j,k) + &
              hpdzeta(:,1:nx_local,j,k) + fmdxi(:,1:nx_local,j,k) + gmdeta(:,1:nx_local,j,k) + hmdzeta(:,1:nx_local,j,k)
        enddo
      enddo


      ! Keep the six-term inviscid sum in its original order before recycling.
      nullify(gmdeta, hpdzeta, hmdzeta)
    endif
    if(model==2.or.model==4)call sf_ray_flux_split(nx_local,ny_local,nz_local,overlap,shockh,shockh,.false.,invf,invg,invh,invflux)
    call move_alloc(fpdxi, visfhat)
    call move_alloc(fmdxi, visghat)
    call move_alloc(gpdeta, vishhat)
    udxi(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,1)
    vdxi(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,2)
    wdxi(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,3)
    tdxi(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,4)
    udeta(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,5)
    vdeta(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,6)
    wdeta(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,7)
    tdeta(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,8)
    udzeta(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,9)
    vdzeta(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,10)
    wdzeta(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,11)
    tdzeta(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,12)
    mu(1-overlap:,1:,1-overlap:) => stage_work(:,:,:,13)
    if(.not.thin_rhs)mu = 0.d0
    ! Consume all twelve derivatives before reusing their first physical plane.
    if(.not.plane_grad)then
    call sf_grad_x(udxi,u,nx_local,ny_local,nz_local,overlap)
    call sf_grad_x(vdxi,v,nx_local,ny_local,nz_local,overlap)
    call sf_grad_x(wdxi,w,nx_local,ny_local,nz_local,overlap)
    call sf_grad_x(tdxi,t,nx_local,ny_local,nz_local,overlap)
    
    call sf_grad_y(udeta,u,nx_local,ny_local,nz_local,overlap)
    call sf_grad_y(vdeta,v,nx_local,ny_local,nz_local,overlap)
    call sf_grad_y(wdeta,w,nx_local,ny_local,nz_local,overlap)
    call sf_grad_y(tdeta,t,nx_local,ny_local,nz_local,overlap)
    
    call sf_grad_z(udzeta,u,nx_local,ny_local,nz_local,overlap)
    call sf_grad_z(vdzeta,v,nx_local,ny_local,nz_local,overlap)
    call sf_grad_z(wdzeta,w,nx_local,ny_local,nz_local,overlap)
    call sf_grad_z(tdzeta,t,nx_local,ny_local,nz_local,overlap)
    endif
    
    
    
    ! Published halo gradients were zero and halo viscous fluxes vanished.
    cache_dplur=publish.and.Select_Kind_Solver==DPLUR_Methods.and.allocated(g_f_im)
    if(cache_dplur)then
        g_udx=0.d0
        g_udy=0.d0
        g_udz=0.d0
        g_vdx=0.d0
        g_vdy=0.d0
        g_vdz=0.d0
        g_wdx=0.d0
        g_wdy=0.d0
        g_wdz=0.d0
        g_tdx=0.d0
        g_tdy=0.d0
        g_tdz=0.d0
        g_f_im=0.d0
        g_g_im=0.d0
        g_h_im=0.d0
    endif
    local_temp = (pr_ref * (gamma - 1.d0) * mach_ref * mach_ref);
    
     do k=1,nz_local
        kg=merge(1,k,plane_grad)
        if(plane_grad)then
           call centered_x_slab(udxi(:,:,1:1),u,ny_local,.false.,k,k)
           call centered_y_slab(udeta(:,:,1:1),u,.false.,k,k)
           call centered_z_slab(udzeta(:,:,1:1),u,ny_local,.false.,k,k)
           call centered_x_slab(vdxi(:,:,1:1),v,ny_local,.false.,k,k)
           call centered_y_slab(vdeta(:,:,1:1),v,.false.,k,k)
           call centered_z_slab(vdzeta(:,:,1:1),v,ny_local,.false.,k,k)
           call centered_x_slab(wdxi(:,:,1:1),w,ny_local,.false.,k,k)
           call centered_y_slab(wdeta(:,:,1:1),w,.false.,k,k)
           call centered_z_slab(wdzeta(:,:,1:1),w,ny_local,.false.,k,k)
           call centered_x_slab(tdxi(:,:,1:1),t,ny_local,.false.,k,k)
           call centered_y_slab(tdeta(:,:,1:1),t,.false.,k,k)
           call centered_z_slab(tdzeta(:,:,1:1),t,ny_local,.false.,k,k)
        endif
        do j=1,ny_local
            do i=1,nx_local
               mu(i,j,k) = (t(i,j,k)**1.5d0)*(1.d0+csthlnd_ref)/(t(i,j,k) + csthlnd_ref);
               mu(i,j,k) =  mu(i,j,k)/re_ref;
               
               udx = udxi(i,j,kg)   * dxidx(i,j,k)  + &
                            udeta(i,j,kg)  * detadx(i,j,k) + &
                            udzeta(i,j,kg) * dzetadx(i,j,k);

               vdx = vdxi(i,j,kg)   * dxidx(i,j,k)  + &
                            vdeta(i,j,kg)  * detadx(i,j,k) + &
                            vdzeta(i,j,kg) * dzetadx(i,j,k);

               wdx = wdxi(i,j,kg)   * dxidx(i,j,k)  + &
                            wdeta(i,j,kg)  * detadx(i,j,k) + &
                            wdzeta(i,j,kg) * dzetadx(i,j,k);

               tdx = tdxi(i,j,kg)   * dxidx(i,j,k)  + &
                            tdeta(i,j,kg)  * detadx(i,j,k) + &
                            tdzeta(i,j,kg) * dzetadx(i,j,k);

               udy = udxi(i,j,kg)   * dxidy(i,j,k)  + &
                            udeta(i,j,kg)  * detady(i,j,k) + &
                            udzeta(i,j,kg) * dzetady(i,j,k);

               vdy = vdxi(i,j,kg)   * dxidy(i,j,k)  + &
                            vdeta(i,j,kg)  * detady(i,j,k) + &
                            vdzeta(i,j,kg) * dzetady(i,j,k);

               wdy = wdxi(i,j,kg)   * dxidy(i,j,k)  + &
                            wdeta(i,j,kg)  * detady(i,j,k) + &
                            wdzeta(i,j,kg) * dzetady(i,j,k);

               tdy = tdxi(i,j,kg)   * dxidy(i,j,k)  + &
                            tdeta(i,j,kg)  * detady(i,j,k) + &
                            tdzeta(i,j,kg) * dzetady(i,j,k);

               udz = udxi(i,j,kg)   * dxidz(i,j,k)  + &
                            udeta(i,j,kg)  * detadz(i,j,k) + &
                            udzeta(i,j,kg) * dzetadz(i,j,k);

               vdz = vdxi(i,j,kg)   * dxidz(i,j,k)  + &
                            vdeta(i,j,kg)  * detadz(i,j,k) + &
                            vdzeta(i,j,kg) * dzetadz(i,j,k);

               wdz = wdxi(i,j,kg)   * dxidz(i,j,k)  + &
                            wdeta(i,j,kg)  * detadz(i,j,k) + &
                            wdzeta(i,j,kg) * dzetadz(i,j,k);

               tdz = tdxi(i,j,kg)   * dxidz(i,j,k)  + &
                            tdeta(i,j,kg)  * detadz(i,j,k) + &
                            tdzeta(i,j,kg) * dzetadz(i,j,k);
               
               div_vel = udx + vdy + wdz;
               
               tauxx = 2.d0 * mu(i,j,k) * (udx - 1.d0 / 3.d0 * div_vel);
               tauyy = 2.d0 * mu(i,j,k) * (vdy - 1.d0 / 3.d0 * div_vel);
               tauzz = 2.d0 * mu(i,j,k) * (wdz - 1.d0 / 3.d0 * div_vel);
               tauxy = mu(i,j,k) * (udy + vdx);
               tauxz = mu(i,j,k) * (udz + wdx);
               tauyz = mu(i,j,k) * (vdz + wdy);
               
               visf(1) = 0.d0;
               visf(2) = tauxx;
               visf(3) = tauxy;
               visf(4) = tauxz;
               visf(5) = u(i,j,k) * tauxx &
                            &+ v(i,j,k) * tauxy &
                            &+ w(i,j,k) * tauxz &
                            &+ mu(i,j,k) * tdx / local_temp;
               
               visg(1) = 0.d0;
               visg(2) = tauxy;
               visg(3) = tauyy;
               visg(4) = tauyz;
               visg(5) = u(i,j,k) * tauxy &
                            &+ v(i,j,k) * tauyy &
                            &+ w(i,j,k) * tauyz &
                            &+ mu(i,j,k) * tdy / local_temp;
               
               vish(1) = 0.d0;
               vish(2) = tauxz;
               vish(3) = tauyz;
               vish(4) = tauzz;
               vish(5) = u(i,j,k) * tauxz &
                            &+ v(i,j,k) * tauyz &
                            &+ w(i,j,k) * tauzz &
                            &+ mu(i,j,k) * tdz / local_temp;
              
        if(cache_dplur)then
            g_udx(i,j,k)=udx
            g_udy(i,j,k)=udy
            g_udz(i,j,k)=udz
            g_vdx(i,j,k)=vdx
            g_vdy(i,j,k)=vdy
            g_vdz(i,j,k)=vdz
            g_wdx(i,j,k)=wdx
            g_wdy(i,j,k)=wdy
            g_wdz(i,j,k)=wdz
            g_tdx(i,j,k)=tdx
            g_tdy(i,j,k)=tdy
            g_tdz(i,j,k)=tdz
            g_f_im(:,i,j,k)=invf(:,i,j,k)-visf
            g_g_im(:,i,j,k)=invg(:,i,j,k)-visg
            g_h_im(:,i,j,k)=invh(:,i,j,k)-vish
        endif
              visfhat(1,i,j,k) = 0.d0
              visghat(1,i,j,kg) = 0.d0
              vishhat(1,i,j,k) = 0.d0
              do l = 2,5
               visfhat(l,i,j,k) =(visf(l)*  dxidx(i,j,k) +&
                                  visg(l)*  dxidy(i,j,k) +&
                                  vish(l)*  dxidz(i,j,k))/jaco(i,j,k);

               visghat(l,i,j,kg) =(visf(l)* detadx(i,j,k) +&
                                  visg(l)* detady(i,j,k) +&
                                  vish(l)* detadz(i,j,k))/jaco(i,j,k);

               vishhat(l,i,j,k) =(visf(l)*dzetadx(i,j,k) +&
                                  visg(l)*dzetady(i,j,k) +&
                                  vish(l)*dzetadz(i,j,k))/jaco(i,j,k);
              enddo
            enddo
        enddo
        ! D- has been consumed. Reuse the RHS for the eta viscous derivative.
        if(plane_grad)call eta_planes(r(:,:,:,k:k),visghat(:,:,:,1:1),CO_FD_Center,1)
     enddo

      
    nullify(udxi, vdxi, wdxi, tdxi)
    nullify(udeta, vdeta, wdeta, tdeta)
    nullify(udzeta, vdzeta, wdzeta, tdzeta)
    call sf_halo_x_vector(visfhat,nx_local,ny_local,nz_local,overlap,1)
    call exchange_boundary_z_numvar(vishhat,faces_only=.true.)
    visfhatdxi(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap) => stage_work(:,:,:,1:5)
    if(plane_grad)then
      ! After the two exchanges, consume each xi/zeta derivative immediately.
      do k = 1,nz_local
         call xi_planes(visfhatdxi(:,:,:,1:1),visfhat(:,:,:,k:k),CO_FD_Center,1)
         call zeta_planes(visghat(:,:,:,1:1),vishhat(:,:,:,k-overlap:k+overlap),CO_FD_Center,1)
         do j = 1,ny_local
           do i = 1,nx_local
               do l = 1,5
                   r(l,i,j,k) = (-invflux(l,i,j,k) + (visfhatdxi(l,i,j,1) + r(l,i,j,k) + &
                       visghat(l,i,j,1)) - ucons0(l,i,j,k) * invjacodt(i,j,k)) * jaco(i,j,k)
               enddo
           enddo
         enddo
     enddo
      nullify(visfhatdxi)
      call move_alloc(visfhat,invfhat)
      call move_alloc(visghat,invghat)
      call move_alloc(vishhat,invhhat)
    else
       call sf_center_x(visfhatdxi,visfhat,nx_local,ny_local,nz_local,overlap)
      call move_alloc(visfhat, visghatdeta)
       call sf_center_y(visghatdeta,visghat,nx_local,ny_local,nz_local,overlap)
      call move_alloc(visghat, vishhatdzeta)
       call sf_center_z(vishhatdzeta,vishhat,nx_local,ny_local,nz_local,overlap)
      call move_alloc(vishhat,invhhat)
     do k = 1,nz_local
         do j = 1,ny_local
           do i = 1,nx_local
               do l = 1,5
                   r(l,i,j,k) = (-invflux(l,i,j,k) + (visfhatdxi(l,i,j,k) + visghatdeta(l,i,j,k) + &
                       vishhatdzeta(l,i,j,k)) - ucons0(l,i,j,k) * invjacodt(i,j,k)) * jaco(i,j,k)
               enddo
           enddo
         enddo
     enddo
      nullify(visfhatdxi)
      call move_alloc(visghatdeta,invfhat)
      call move_alloc(vishhatdzeta,invghat)
    endif
    call move_alloc(invflux,gm)
    l5 = 0.d0

   

  j = ny_local
  do k = 1,nz_local
   do i = 1,nx_local
    locrho = rho(i,j,k);
    locu   =   u(i,j,k);
    locv   =   v(i,j,k);
    locw   =   w(i,j,k);
    locp   =   p(i,j,k);
    locc   = sqrt(gamma * locp / locrho);
    locuns = locu * shocknormalx(i,k) + locv * shocknormaly(i,k) + locw * shocknormalz(i,k);
    lam5   = locuns - shockvn(i,k) + locc;

    l5(1) = 0.5d0 * (gamma - 1.d0)*( locu * locu + locv * locv + locw * locw ) - locuns * locc; 
    l5(2) =        -(gamma - 1.d0)* locu + shocknormalx(i,k) * locc;
    l5(3) =        -(gamma - 1.d0)* locv + shocknormaly(i,k) * locc;
    l5(4) =        -(gamma - 1.d0)* locw + shocknormalz(i,k) * locc;
    l5(5) =         (gamma - 1.d0);

    sum_l5_u  = 0.d0;
    sum_l5_fg = 0.d0;
    sum_l5_fg_f = 0.d0;

    call utocv_cpg1(rho_free(i,j,k),u_free(i,j,k),v_free(i,j,k),w_free(i,j,k),p_free(i,j,k),cv_free(:),gamma)
    call utoflux_cpg3d1(rho_free(i,j,k),u_free(i,j,k),v_free(i,j,k),w_free(i,j,k),p_free(i,j,k),&
         &fcv_free(:),gcv_free(:),hcv_free(:),gamma)
    call utocv_tau1(rho_free(i,j,k),u_free(i,j,k),v_free(i,j,k),w_free(i,j,k),&
           &rho_pert_tau(i,j,k),u_pert_tau(i,j,k),v_pert_tau(i,j,k),w_pert_tau(i,j,k),p_pert_tau(i,j,k),cv_free_tau(:),gamma)
    call utoflux_tau1(rho_free(i,j,k),u_free(i,j,k),v_free(i,j,k),w_free(i,j,k),p_free(i,j,k),&
           &rho_pert_tau(i,j,k),u_pert_tau(i,j,k),v_pert_tau(i,j,k),w_pert_tau(i,j,k),p_pert_tau(i,j,k),&
           &fcv_free_tau(:),gcv_free_tau(:),hcv_free_tau(:),gamma)
    
    do l = 1,5
      fg = lam5 * r(l,i,j,k) + ax_tau(i,k) * (invf(l,i,j,k) - fcv_free(l)) &
                             + ay_tau(i,k) * (invg(l,i,j,k) - gcv_free(l)) &
                             + az_tau(i,k) * (invh(l,i,j,k) - hcv_free(l));

      fgcv_free_tau(l) = (shocknormalx(i,k)* fcv_free_tau(l)) + &
                             & (shocknormaly(i,k)* gcv_free_tau(l)) + &
                             & (shocknormalz(i,k)* hcv_free_tau(l));
      fg_f = fgcv_free_tau(l) - shockvn(i,k) * cv_free_tau(l);
      
      sum_l5_u    = sum_l5_u    + l5(l) * (ucons0(l,i,j,k) - cv_free(l));
      sum_l5_fg   = sum_l5_fg   + l5(l) * fg;     
      sum_l5_fg_f = sum_l5_fg_f + l5(l) * fg_f;
    enddo

    if(model==2.or.model==4)then
      shockac(i,k)=((sum_l5_fg-sum_l5_fg_f)/sum_l5_u-rb(i,k))/rs(i,k)
    else
    shockac(i,k) = sum_l5_fg/sum_l5_u - (ax_tau(i,k) * shockxtau(i,k) &
                                     &+  ay_tau(i,k) * shockytau(i,k) &
                                     &+  az_tau(i,k) * shockztau(i,k))&
                                     &-  (sum_l5_fg_f/sum_l5_u);

    shockac(i,k) = shockac(i,k)/( wallnormalx(i,k) * shocknormalx(i,k) &
                               &+ wallnormaly(i,k) * shocknormaly(i,k) &
                               &+ wallnormalz(i,k) * shocknormalz(i,k));
    endif
   enddo
  enddo

  
! Publish the remaining accepted fields. Intermediate RK stages keep their state private.
if(publish)then
    accepted_lf_alpha=lf_alpha
    g_shockytau=shockytau
    g_shockztau=shockztau
    g_shockvn=shockvn
    g_ax_tau=ax_tau
    g_ay_tau=ay_tau
    g_az_tau=az_tau
    g_jaco=jaco
    g_invjacodt=invjacodt
    g_dxidx=dxidx
    g_dxidy=dxidy
    g_dxidz=dxidz
    g_dxidt=dxidt
    g_detadx=detadx
    g_detady=detady
    g_detadz=detadz
    g_detadt=detadt
    g_dzetadx=dzetadx
    g_dzetady=dzetady
    g_dzetadz=dzetadz
    g_dzetadt=dzetadt
    g_nablaxi=nablaxi
    g_nablaeta=nablaeta
    g_nablazeta=nablazeta
    g_rho=rho
    g_u=u
    g_v=v
    g_w=w
    g_p=p
    g_t=t
    g_cs=cs
    g_mu=mu
    g_bigu_xi=bigu_xi
    g_bigu_eta=bigu_eta
    g_bigu_zeta=bigu_zeta
endif
    ! Release storage before the implicit solver or its Krylov workspaces run.
    if (Select_Kind_Solver /= RK4_Methods) then
      deallocate(stage_work,jaco,invjacodt,dxidx,dxidy,dxidz,detadx,detady,detadz,dzetadx,dzetady,dzetadz, &
                   nablaxi,nablaeta,nablazeta,dxidt,detadt,dzetadt,shockytau,shockztau,shockvn,ax_tau,ay_tau,az_tau, &
                   rho,u,v,w,p,t,cs,bigu_xi,bigu_eta,bigu_zeta,invf,invg,invh,invfhat,invghat,invhhat,gm)
    end if
  
end subroutine sf_coupled_primal

subroutine utoflux_cpg3d1(rho,u,v,w,p,f,g,h,gamma)
    implicit none
    real(8),intent(in)::rho,u,v,w,p,gamma
    real(8),intent(out)::f(1:5),g(1:5),h(1:5)

    f(1) = rho * u
    f(2) = rho * u * u + p
    f(3) = rho * u * v
    f(4) = rho * u * w
    f(5) = (p/(gamma - 1.d0) + 0.5d0 * rho * (u*u + v*v + w*w) + p) * u

    g(1) = rho * v
    g(2) = rho * v * u
    g(3) = rho * v * v + p
    g(4) = rho * v * w
    g(5) = (p/(gamma - 1.d0) + 0.5d0 * rho * (u*u + v*v + w*w) + p) * v

    h(1) = rho * w
    h(2) = rho * w * u
    h(3) = rho * w * v
    h(4) = rho * w * w + p
    h(5) = (p/(gamma - 1.d0) + 0.5d0 * rho * (u*u + v*v + w*w) + p) * w

end subroutine utoflux_cpg3d1        
    
    subroutine utocv_cpg1(rho,u,v,w,p,cv,gamma)
    ! transform primitive variables to consevative variables
    implicit none
    real( kind = 8 ),intent(in)::rho,u,v,w,p,gamma
    real( kind = 8 ),intent(out)::cv(1:5)

    cv(1)=rho
    cv(2)=rho*u
    cv(3)=rho*v
    cv(4)=rho*w
    cv(5)=p/(gamma-1.d0)+0.5d0*rho*(u*u+v*v+w*w)

end subroutine utocv_cpg1
    subroutine utocv_tau1(rho,u,v,w,rho_tau,u_tau,v_tau,w_tau,p_tau,cv,gamma)
    implicit none
    real(8),intent(in)::rho,u,v,w,rho_tau,u_tau,v_tau,w_tau,p_tau,gamma
    real(8),intent(out)::cv(5)
    
     cv(1)=rho_tau
     cv(2)=rho * u_tau + u * rho_tau
     cv(3)=rho * v_tau + v * rho_tau
     cv(4)=rho * w_tau + w * rho_tau
     cv(5)=p_tau/(gamma-1.d0)+0.5d0*rho_tau*(u*u+v*v+w*w)+rho*(u_tau*u+v_tau*v+w_tau*w)
     
    end subroutine utocv_tau1
    
    subroutine utoflux_tau1(rho,u,v,w,p,rho_tau,u_tau,v_tau,w_tau,p_tau,f,g,h,gamma)
    implicit none
    real(8),intent(in)::rho,u,v,w,p,rho_tau,u_tau,v_tau,w_tau,p_tau,gamma
    real(8),intent(out)::f(5),g(5),h(5)
  
     f(1) = rho * u_tau + u * rho_tau
     f(2) = rho_tau * u * u + rho * 2 * u * u_tau + p_tau
     f(3) = rho_tau * u * v + rho * u_tau * v + rho * u * v_tau
     f(4) = rho_tau * u * w + rho * u_tau * w + rho * u * w_tau
     f(5) = (p_tau/(gamma - 1.0) + 0.5d0 * rho_tau * (u*u + v*v + w*w) + rho *(u_tau*u+v_tau*v+w_tau*w) + p_tau) * u &
         &+ (p/(gamma - 1.0) + 0.5d0 * rho * (u*u + v*v + w*w) + p) * u_tau
     
     g(1) = rho * v_tau + v * rho_tau
     g(2) = rho_tau * v * u + rho * v_tau * u + rho * v * u_tau
     g(3) = rho_tau * v * v + rho * 2 * v * v_tau + p_tau
     g(4) = rho_tau * v * w + rho * v_tau * w + rho * v * w_tau
     g(5) = (p_tau/(gamma - 1.0) + 0.5d0 * rho_tau * (u*u + v*v + w*w) + rho *(u_tau*u+v_tau*v+w_tau*w) + p_tau) * v &
         &+ (p/(gamma - 1.0) + 0.5d0 * rho * (u*u + v*v + w*w) + p) * v_tau
  
     h(1) = rho * w_tau + w * rho_tau
     h(2) = rho_tau * w * u + rho * w_tau * u + rho * w * u_tau
     h(3) = rho_tau * w * v + rho * w_tau * v + rho * w * v_tau
     h(4) = rho_tau * w * w + rho * 2 * w * w_tau + p_tau
     h(5) = (p_tau/(gamma - 1.0) + 0.5d0 * rho_tau * (u*u + v*v + w*w) + rho *(u_tau*u+v_tau*v+w_tau*w) + p_tau) * w &
         &+ (p/(gamma - 1.0) + 0.5d0 * rho * (u*u + v*v + w*w) + p) * w_tau
     
     end subroutine utoflux_tau1
subroutine sf_outlet(ucons0,rho,u,v,w,p, &
 &cs,jaco,invf,invg,invh,dxidx, &
 &dxidy,dxidz,dxidt,fpdxi,fmdxi,nx_local, &
 &ny,nz_local,overlap,gamma,mach_ref,px, &
 &pxcount,model,scheme,invFhatdxi_new)
 implicit none
 integer,intent(in)::nx_local,ny,nz_local,overlap,px,pxcount,model,scheme
 real(8),intent(in)::gamma,mach_ref
 real(8)::p_inf
 real(8),intent(in)::rho(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::u(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::v(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::w(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::p(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::cs(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::jaco(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::dxidx(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::dxidy(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::dxidz(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::dxidt(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::ucons0(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::invf(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::invg(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::invh(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::fpdxi(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(in)::fmdxi(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8),intent(out)::invFhatdxi_new(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(8)::n(3),vel(3),un,cs0,rho0,mn,pinf,coeff(5),right(5),z(5),g(5),dm(4),ell(5),chi,target,normxi
 integer::i,j,k,l,m,side,ii
 pinf=1.d0/(gamma*mach_ref**2)
 do side=-1,1,2
 if(side == -1)then
   if(model /= 1.or.scheme /= 5.or.px /= 0)cycle
   i=1
 else
   if(px /= pxcount-1)cycle
   i=nx_local
 endif
 do k=1,nz_local
 do j=2,ny-1
   invFhatdxi_new(:,i,j,k)=fpdxi(:,i,j,k)+fmdxi(:,i,j,k)
   ! Avoid array constructor temporaries under /heap-arrays.
   n(1)=dxidx(i,j,k)
   n(2)=dxidy(i,j,k)
   n(3)=dxidz(i,j,k)
   normxi=sqrt(sum(n*n))
   n=real(side,8)*n/normxi
   vel(1)=u(i,j,k)
   vel(2)=v(i,j,k)
   vel(3)=w(i,j,k)
   un=sum(vel*n)
   ! ALE shifts eigenvalues by xi_t/|grad xi|, not Euler eigenvectors.
   cs0=cs(i,j,k);rho0=rho(i,j,k);mn=(un+real(side,8)*dxidt(i,j,k)/normxi)/cs0
   if(mn < 1.d0)then
     dm=0.d0
     do m=0,4
       if(m == 0)then
         chi=25.d0/12.d0
       else if(m == 1)then
         chi=-4.d0
       else if(m == 2)then
         chi=3.d0
       else if(m == 3)then
         chi=-4.d0/3.d0
       else
         chi=.25d0
       endif
       ! D_xi is backward at the upper end and forward at the lower end.
       ! The outward characteristic normal is side*grad(xi)/|grad(xi)|.
       ii=i-side*m
       dm(1)=dm(1)+real(side,8)*chi*dxidx(ii,j,k)/jaco(ii,j,k)
       dm(2)=dm(2)+real(side,8)*chi*dxidy(ii,j,k)/jaco(ii,j,k)
       dm(3)=dm(3)+real(side,8)*chi*dxidz(ii,j,k)/jaco(ii,j,k)
       dm(4)=dm(4)+real(side,8)*chi*dxidt(ii,j,k)/jaco(ii,j,k)
     enddo
     g=invf(:,i,j,k)*dm(1)+invg(:,i,j,k)*dm(2)+invh(:,i,j,k)*dm(3)+ucons0(:,i,j,k)*dm(4)
     z=jaco(i,j,k)*(invFhatdxi_new(:,i,j,k)-g)
     ell(1)=cs0/rho0*((gamma-1.d0)*sum(vel**2)/(2.d0*cs0**2)+un/cs0)
     ell(2:4)=-(n+(gamma-1.d0)*vel/cs0)/rho0
     ell(5)=(gamma-1.d0)/(rho0*cs0)
     chi=sum(ell*z)
     target=.25d0*(1.d0-mn**2)*(p(i,j,k)-pinf)/(rho0*cs0)
     right(1)=rho0/(2.d0*cs0)
     right(2:4)=right(1)*(vel-cs0*n)
     right(5)=right(1)*(.5d0*sum(vel**2)+cs0**2/(gamma-1.d0)-cs0*un)
     invFhatdxi_new(:,i,j,k)=invFhatdxi_new(:,i,j,k)+right*(target-chi)/jaco(i,j,k)
   endif
 enddo
 enddo
 enddo ! two physical streamwise ends
end subroutine sf_outlet

! Residual using the analytic metrics and pointwise flux splitting of the baseflow.
subroutine sf_baseflow_residual(ucons_in,shockh_in,shockv_in,rho_free,u_free,v_free, &
 &w_free,p_free,rho_pert_tau,u_pert_tau,v_pert_tau,w_pert_tau, &
 &p_pert_tau,nx_local,ny_local,nz_local,overlap,gamma, &
 &mach_ref,re_ref,csthlnd_ref,pr_ref,laxfrismall,wallsx, &
 &wallsy,wallsz,wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta, &
 &wallsydzeta,wallszdzeta,wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi, &
 &wallnormalydxi,wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta, &
 &hetadxi,hetadeta,hetadzeta,model,px,pxcount, &
 &scheme,twall,r,shockac,shocknormalx,shocknormaly, &
 &shocknormalz,shockxtau,q_boundary,diag,measure_cfl,cfl_rate, &
&phase_outlet_mode,incoming_reference)
    implicit none
    integer,intent(in) :: nx_local,ny_local,nz_local,overlap,model,px,pxcount,scheme
 integer,intent(in) :: phase_outlet_mode
 real(8),intent(inout) :: incoming_reference(6,ny_local,nz_local)
    real(8),intent(in) :: twall
    real(8),intent(in) :: ucons_in(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: shockh_in(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: shockv_in(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)    
    real(8),intent(in) :: gamma,mach_ref,re_ref,csthlnd_ref,pr_ref,laxfrismall    
    real(8),intent(in) :: wallsx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsy(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsxdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsydxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallszdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsxdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallsydzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallszdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormaly(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalxdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalydxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalzdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalxdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalydzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: wallnormalzdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(in) :: heta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: hetadxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: hetadeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: hetadzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: Rho_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: U_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: V_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: W_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: P_free(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: Rho_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: U_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: V_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: W_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(in) :: P_pert_tau(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out):: r(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out):: shockac(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    
    real(8) :: ucons0(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out)::diag(3),cfl_rate
    logical,intent(in)::measure_cfl
    real(8)::viscous_rate
    real(8) :: shockh(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8) :: shockv(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: q_boundary(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormaly(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shockxtau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),allocatable::gcl_a(:,:,:,:,:)
    real(8),allocatable::gcl_at(:,:,:,:,:)
    real(8),allocatable::gcl_b(:,:,:,:)
    real(8),allocatable::gcl_vol(:,:,:)
    real(8),allocatable::gcl_vt(:,:,:)
    real(8),allocatable::gcl_dr(:,:,:,:,:)
    real(8),allocatable::gcl_w(:,:,:,:)
    real(8),allocatable::lf_sigma(:,:,:,:)
    integer :: i,j,k,l
    real(8) :: lf_alpha(3),gcl_dot

    real(8),dimension(:,:,:),  allocatable::x_grid,y_grid,z_grid
    real(8),dimension(:,:),    allocatable::shockhdzeta,shockhdxi,shockvdzeta,shockvdxi
    real(8),dimension(:,:,:),  allocatable::dxdxi,dydxi,dzdxi,dxdeta,dydeta,dzdeta,dxdzeta,dydzeta,dzdzeta
    real(8),dimension(:,:,:),  allocatable::jaco,invjacodt
    real(8),dimension(:,:,:),  allocatable::dxidx,dxidy,dxidz,detadx,detady,detadz,dzetadx,dzetady,dzetadz
    real(8),dimension(:,:,:),  allocatable::nablaxi,nablaeta,nablazeta

    real(8),dimension(:,:,:),  allocatable::dxidt,detadt,dzetadt
    real(8),dimension(:,:),    allocatable::shockytau,shockztau
    real(8),dimension(:,:),    allocatable::shockvn
    real(8),dimension(:,:),    allocatable::ax_tau,ay_tau,az_tau
    real(8),dimension(:,:,:),  allocatable::rho,u,v,w,p,t,cs
    real(8),dimension(:,:,:),  allocatable::bigu_xi,bigu_eta,bigu_zeta
    real(8),dimension(:,:,:,:),allocatable::invf,invg,invh,invfhat,invghat,invhhat
    real(8),dimension(:,:,:,:),allocatable::fp,gp,hp,fm,gm,hm 
    real(8),dimension(:,:,:,:),allocatable::fpdxi,fmdxi,gpdeta,gmdeta,hpdzeta,hmdzeta
    real(8),dimension(:,:,:,:),allocatable::invflux
    real(8),dimension(:,:,:),  allocatable::udxi,vdxi,wdxi,tdxi,udeta,vdeta,wdeta,tdeta,udzeta,vdzeta,wdzeta,tdzeta,mu
    real(8),dimension(:,:,:),  allocatable::udx,vdx,wdx,tdx,udy,vdy,wdy,tdy,udz,vdz,wdz,tdz
    real(8),dimension(:,:,:,:),allocatable::visf,visg,vish,visfhat,visghat,vishhat
    real(8),dimension(:,:,:,:),allocatable::visfhatdxi,visghatdeta,vishhatdzeta
    real(8),dimension(:,:,:,:),allocatable::visflux  
    real(8),dimension(:),      allocatable::l5
    real(8),dimension(:,:,:,:),allocatable::cv_free,fcv_free,gcv_free,hcv_free
    real(8),dimension(:,:,:,:),allocatable::cv_free_tau,fcv_free_tau,gcv_free_tau,hcv_free_tau
    real(8),dimension(:,:,:,:),allocatable::fgcv_free_tau
    
    real(8)::xxitau,yxitau,zxitau,xetatau,yetatau,zetatau,xzetatau,yzetatau,zzetatau
    real(8)::temp,x_tau,y_tau,z_tau
    real(8)::shockxtaudxi,shockytaudxi,shockztaudxi,shockxtaudzeta,shockytaudzeta,shockztaudzeta
    real(8)::tempax,tempay,tempaz
    real(8)::cs_xi,cs_eta,cs_zeta,sigma_xi,sigma_eta,sigma_zeta
    real(8)::local_temp,div_vel,tauxx,tauyy,tauzz,tauxy,tauxz,tauyz
    real(8)::locrho,locu,locv,locw,locp,locc,locuns,lam5,sum_l5_u,sum_l5_fg,fg,sum_l5_fg_f,fg_f

    
    ucons0=ucons_in
    shockh=shockh_in
    shockv=shockv_in
    r=0.d0
    cfl_rate=0.d0
    shockac=0.d0
    shocknormalx=0.d0
    shocknormaly=0.d0
    shocknormalz=0.d0
    shockxtau=0.d0
    call sf_halo_vector(ucons0,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_surface(shockh,nx_local,nz_local,overlap,1)
    call sf_halo_surface(shockv,nx_local,nz_local,overlap,1)
allocate(shockhdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockhdxi = 0.d0
    call sf_surf_x(shockhdxi,shockh,nx_local,nz_local,overlap)
    call sf_halo_surface(shockhdxi,nx_local,nz_local,overlap,-1)
allocate(shockvdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockvdxi = 0.d0
    call sf_surf_x(shockvdxi,shockv,nx_local,nz_local,overlap)
    call sf_halo_surface(shockvdxi,nx_local,nz_local,overlap,-1)
    
allocate(shockhdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockhdzeta = 0.d0
    call sf_surf_z(shockhdzeta,shockh,nx_local,nz_local,overlap)
    call sf_halo_surface(shockhdzeta,nx_local,nz_local,overlap,1)
allocate(shockvdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockvdzeta = 0.d0
    call sf_surf_z(shockvdzeta,shockv,nx_local,nz_local,overlap)
    call sf_halo_surface(shockvdzeta,nx_local,nz_local,overlap,1)
   
 
allocate(dxdxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dxdxi = 0.d0
allocate(dydxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dydxi = 0.d0
allocate(dzdxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dzdxi = 0.d0
allocate(dxdeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dxdeta = 0.d0
allocate(dydeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dydeta = 0.d0
allocate(dzdeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dzdeta = 0.d0
allocate(dxdzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dxdzeta = 0.d0
allocate(dydzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dydzeta = 0.d0
allocate(dzdzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dzdzeta = 0.d0
allocate(jaco(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    jaco = 0.d0
allocate(invjacodt(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    invjacodt = 0.d0
allocate(dxidx(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dxidx = 0.d0
allocate(dxidy(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dxidy = 0.d0
allocate(dxidz(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dxidz = 0.d0
allocate(detadx(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    detadx = 0.d0
allocate(detady(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    detady = 0.d0
allocate(detadz(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    detadz = 0.d0
allocate(dzetadx(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dzetadx = 0.d0
allocate(dzetady(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dzetady = 0.d0
allocate(dzetadz(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dzetadz = 0.d0
allocate(nablaxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    nablaxi = 0.d0
allocate(nablaeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    nablaeta = 0.d0
allocate(nablazeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    nablazeta = 0.d0
    do k=1-overlap, nz_local+overlap
        do j=1, ny_local
             do i=1-overlap, nx_local+overlap
            dxdxi(i,j,k) = wallsxdxi(i,k) + (wallnormalxdxi(i,k)*shockh(i,k) + &
                                          & wallnormalx(i,k)*shockhdxi(i,k)) * heta(i,j,k) &
                                          + wallnormalx(i,k) * shockh(i,k) * hetadxi(i,j,k);
            
            xxitau =                       (wallnormalxdxi(i,k)*shockv(i,k) + &
                                          & wallnormalx(i,k)*shockvdxi(i,k)) * heta(i,j,k) &
                                          + wallnormalx(i,k) * shockv(i,k) * hetadxi(i,j,k)
            
            dydxi(i,j,k) = wallsydxi(i,k) + (wallnormalydxi(i,k)*shockh(i,k) + &
                                          & wallnormaly(i,k)*shockhdxi(i,k)) * heta(i,j,k) &
                                          + wallnormaly(i,k) * shockh(i,k) * hetadxi(i,j,k);
            
            yxitau =                       (wallnormalydxi(i,k)*shockv(i,k) + &
                                          & wallnormaly(i,k)*shockvdxi(i,k)) * heta(i,j,k) &
                                          + wallnormaly(i,k) * shockv(i,k) * hetadxi(i,j,k)
            
            dzdxi(i,j,k) = wallszdxi(i,k) + (wallnormalzdxi(i,k)*shockh(i,k) + &
                                          & wallnormalz(i,k)*shockhdxi(i,k)) * heta(i,j,k) &
                                          + wallnormalz(i,k) * shockh(i,k) * hetadxi(i,j,k); 
            
            zxitau =                       (wallnormalzdxi(i,k)*shockv(i,k) + &
                                          & wallnormalz(i,k)*shockvdxi(i,k)) * heta(i,j,k) &
                                          + wallnormalz(i,k) * shockv(i,k) * hetadxi(i,j,k)
            
            dxdeta(i,j,k) = wallnormalx(i,k) * shockh(i,k) * hetadeta(i,j,k);
            dydeta(i,j,k) = wallnormaly(i,k) * shockh(i,k) * hetadeta(i,j,k);
            dzdeta(i,j,k) = wallnormalz(i,k) * shockh(i,k) * hetadeta(i,j,k);
            
            xetatau = wallnormalx(i,k) * shockv(i,k) * hetadeta(i,j,k);
            yetatau = wallnormaly(i,k) * shockv(i,k) * hetadeta(i,j,k);
            zetatau = wallnormalz(i,k) * shockv(i,k) * hetadeta(i,j,k);
            
            dxdzeta(i,j,k) = wallsxdzeta(i,k) + (wallnormalxdzeta(i,k)*shockh(i,k) + &
                                          & wallnormalx(i,k)*shockhdzeta(i,k)) * heta(i,j,k) &
                                          + wallnormalx(i,k) * shockh(i,k) * hetadzeta(i,j,k);
            
            xzetatau =                     (wallnormalxdzeta(i,k)*shockv(i,k) + &
                                          & wallnormalx(i,k)*shockvdzeta(i,k)) * heta(i,j,k) &
                                          + wallnormalx(i,k) * shockv(i,k) * hetadzeta(i,j,k);
            
            dydzeta(i,j,k) = wallsydzeta(i,k) + (wallnormalydzeta(i,k)*shockh(i,k) + &
                                          & wallnormaly(i,k)*shockhdzeta(i,k)) * heta(i,j,k) &
                                          + wallnormaly(i,k) * shockh(i,k) * hetadzeta(i,j,k);
            
            yzetatau =                     (wallnormalydzeta(i,k)*shockv(i,k) + &
                                          & wallnormaly(i,k)*shockvdzeta(i,k)) * heta(i,j,k) &
                                          + wallnormaly(i,k) * shockv(i,k) * hetadzeta(i,j,k);
            
            dzdzeta(i,j,k) = wallszdzeta(i,k) + (wallnormalzdzeta(i,k)*shockh(i,k) + &
                                          & wallnormalz(i,k)*shockhdzeta(i,k)) * heta(i,j,k) &
                                          + wallnormalz(i,k) * shockh(i,k) * hetadzeta(i,j,k);
            
            zzetatau =                     (wallnormalzdzeta(i,k)*shockv(i,k) + &
                                          & wallnormalz(i,k)*shockvdzeta(i,k)) * heta(i,j,k) &
                                          + wallnormalz(i,k) * shockv(i,k) * hetadzeta(i,j,k);
            
            temp =      dxdxi(i,j,k) * (dydeta(i,j,k) * dzdzeta(i,j,k) - dzdeta(i,j,k) * dydzeta(i,j,k)) &
                   & + dxdeta(i,j,k) * (dydzeta(i,j,k)* dzdxi(i,j,k)   - dydxi(i,j,k)  * dzdzeta(i,j,k)) &
                  & + dxdzeta(i,j,k) * (dydxi(i,j,k)  * dzdeta(i,j,k)  - dydeta(i,j,k) * dzdxi(i,j,k))
            
            jaco(i,j,k) = 1.0d0/temp;
            
            invjacodt(i,j,k) = & 
                               &     xxitau * (  dydeta(i,j,k)* dzdzeta(i,j,k) - dzdeta(i,j,k)* dydzeta(i,j,k)) &
                               & +  xetatau * ( dydzeta(i,j,k)*   dzdxi(i,j,k) -  dydxi(i,j,k)* dzdzeta(i,j,k)) &
                               & + xzetatau * (   dydxi(i,j,k) * dzdeta(i,j,k) - dydeta(i,j,k)*   dzdxi(i,j,k)) &
                               & +   dxdxi(i,j,k) * (  yetatau * dzdzeta(i,j,k) - zetatau* dydzeta(i,j,k)) &
                               & +  dxdeta(i,j,k) * (  yzetatau*   dzdxi(i,j,k) -  yxitau* dzdzeta(i,j,k)) &
                               & + dxdzeta(i,j,k) * (   yxitau *  dzdeta(i,j,k) - yetatau*   dzdxi(i,j,k)) &
                               & +   dxdxi(i,j,k) * ( dydeta(i,j,k)* zzetatau - dzdeta(i,j,k)* yzetatau) &
                               & +  dxdeta(i,j,k) * (dydzeta(i,j,k)*   zxitau -  dydxi(i,j,k)* zzetatau) &
                               & + dxdzeta(i,j,k) * (  dydxi(i,j,k)*  zetatau - dydeta(i,j,k)*   zxitau)        
            
              dxidx(i,j,k) =  jaco(i,j,k) * (dydeta(i,j,k)*dzdzeta(i,j,k) - dydzeta(i,j,k)*dzdeta(i,j,k));
              dxidy(i,j,k) = -jaco(i,j,k) * (dxdeta(i,j,k)*dzdzeta(i,j,k) - dzdeta(i,j,k)*dxdzeta(i,j,k));
              dxidz(i,j,k) =  jaco(i,j,k) * (dxdeta(i,j,k)*dydzeta(i,j,k) - dydeta(i,j,k)*dxdzeta(i,j,k)); 
             detadx(i,j,k) = -jaco(i,j,k) * ( dydxi(i,j,k)*dzdzeta(i,j,k) - dzdxi(i,j,k)*dydzeta(i,j,k));  
             detady(i,j,k) =  jaco(i,j,k) * ( dxdxi(i,j,k)*dzdzeta(i,j,k) - dzdxi(i,j,k)*dxdzeta(i,j,k));
             detadz(i,j,k) = -jaco(i,j,k) * ( dxdxi(i,j,k)*dydzeta(i,j,k) - dydxi(i,j,k)*dxdzeta(i,j,k));
            dzetadx(i,j,k) =  jaco(i,j,k) * ( dydxi(i,j,k)*dzdeta(i,j,k) - dzdxi(i,j,k)*dydeta(i,j,k));  
            dzetady(i,j,k) = -jaco(i,j,k) * ( dxdxi(i,j,k)*dzdeta(i,j,k) - dzdxi(i,j,k)*dxdeta(i,j,k));
            dzetadz(i,j,k) =  jaco(i,j,k) * ( dxdxi(i,j,k)*dydeta(i,j,k) - dydxi(i,j,k)*dxdeta(i,j,k));  
            
           nablaxi(i,j,k)=sqrt(  dxidx(i,j,k)  *  dxidx(i,j,k) &
                             &+  dxidy(i,j,k)  *  dxidy(i,j,k) &
                             &+  dxidz(i,j,k)  *  dxidz(i,j,k))
    
           nablaeta(i,j,k)=sqrt( detadx(i,j,k) *  detadx(i,j,k) &
                              &+ detady(i,j,k) *  detady(i,j,k) &
                              &+ detadz(i,j,k) *  detadz(i,j,k))
    
          nablazeta(i,j,k)=sqrt( dzetadx(i,j,k) * dzetadx(i,j,k) &
                              &+ dzetady(i,j,k) * dzetady(i,j,k) &
                              &+ dzetadz(i,j,k) * dzetadz(i,j,k))
            
         enddo
       enddo
   enddo
    deallocate(shockhdzeta)
    deallocate(shockhdxi)
    deallocate(dxdeta)
    deallocate(dydeta)
    deallocate(dzdeta)
      
  j = ny_local
  do k = 1-overlap, nz_local+overlap
     do i = 1-overlap, nx_local+overlap
      shocknormalx(i,k) = detadx(i,j,k) / nablaeta(i,j,k)
      shocknormaly(i,k) = detady(i,j,k) / nablaeta(i,j,k)
      shocknormalz(i,k) = detadz(i,j,k) / nablaeta(i,j,k)
     enddo
  enddo         
   
allocate(dxidt(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dxidt = 0.d0
allocate(detadt(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    detadt = 0.d0
allocate(dzetadt(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    dzetadt = 0.d0
allocate(shockytau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockytau = 0.d0
allocate(shockztau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockztau = 0.d0
   do k=1-overlap, nz_local+overlap
       do i=1-overlap, nx_local+overlap
           do j=1, ny_local
               x_tau = wallnormalx(i,k) * shockv(i,k) * heta(i,j,k);
               y_tau = wallnormaly(i,k) * shockv(i,k) * heta(i,j,k);
               z_tau = wallnormalz(i,k) * shockv(i,k) * heta(i,j,k);
               
               dxidt(i,j,k) = 0.d0
              detadt(i,j,k) = -( detadx(i,j,k)*x_tau + detady(i,j,k)*y_tau + detadz(i,j,k)*z_tau);
             dzetadt(i,j,k) = 0.d0
           enddo
           shockxtau(i,k) = wallnormalx(i,k) * shockv(i,k);
           shockytau(i,k) = wallnormaly(i,k) * shockv(i,k);
           shockztau(i,k) = wallnormalz(i,k) * shockv(i,k);
        enddo
   enddo
   
   j = ny_local
allocate(shockvn(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockvn = 0.d0
allocate(ax_tau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    ax_tau = 0.d0
allocate(ay_tau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    ay_tau = 0.d0
allocate(az_tau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    az_tau = 0.d0
   do k = 1-overlap, nz_local+overlap
      do i = 1-overlap, nx_local+overlap
   
               shockxtaudxi = wallnormalxdxi(i,k) * shockv(i,k) + wallnormalx(i,k) * shockvdxi(i,k);
               shockytaudxi = wallnormalydxi(i,k) * shockv(i,k) + wallnormaly(i,k) * shockvdxi(i,k);
               shockztaudxi = wallnormalzdxi(i,k)*shockv(i,k) + wallnormalz(i,k)*shockvdxi(i,k);
               
               shockxtaudzeta = wallnormalxdzeta(i,k)*shockv(i,k) + wallnormalx(i,k)*shockvdzeta(i,k);
               shockytaudzeta = wallnormalydzeta(i,k)*shockv(i,k) + wallnormaly(i,k)*shockvdzeta(i,k);
               shockztaudzeta = wallnormalzdzeta(i,k)*shockv(i,k) + wallnormalz(i,k)*shockvdzeta(i,k);
               
               tempax = shockytaudzeta * dzdxi(i,j,k) + shockztaudxi * dydzeta(i,j,k) - &
                      & shockytaudxi   * dzdzeta(i,j,k) - shockztaudzeta * dydxi(i,j,k);
               tempay = shockxtaudxi   * dzdzeta(i,j,k) + shockztaudzeta * dxdxi(i,j,k) - &
                      & shockxtaudzeta * dzdxi(i,j,k) - shockztaudxi * dxdzeta(i,j,k);
               tempaz = shockxtaudzeta * dydxi(i,j,k) + shockytaudxi * dxdzeta(i,j,k) - &
                      & shockxtaudxi   * dydzeta(i,j,k) - shockytaudzeta * dxdxi(i,j,k);
               
              shockvn(i,k) = -detadt(i,j,k)      /nablaeta(i,j,k);
               ax_tau(i,k) = jaco(i,j,k) * tempax/nablaeta(i,j,k);
               ay_tau(i,k) = jaco(i,j,k) * tempay/nablaeta(i,j,k);
               az_tau(i,k) = jaco(i,j,k) * tempaz/nablaeta(i,j,k);
      enddo
   enddo
    deallocate(shockvdzeta)
    deallocate(shockvdxi)
    deallocate(dxdxi)
    deallocate(dydxi)
    deallocate(dzdxi)
    deallocate(dxdzeta)
    deallocate(dydzeta)
    deallocate(dzdzeta)

    diag(1)=minval(jaco(1:nx_local,:,1:nz_local))
    call sf_project_given_normal(ucons0,merge(shockvn,shockv,model==2.or.model==4),shocknormalx,shocknormaly,shocknormalz, &
      wallnormalx,wallnormaly,wallnormalz,rho_free,u_free,v_free,w_free,p_free, &
      nx_local,ny_local,nz_local,overlap,gamma,mach_ref,twall,model,px,pxcount,scheme)
    call sf_halo_vector(ucons0,nx_local,ny_local,nz_local,overlap,1)
    q_boundary=ucons0
allocate(rho(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    rho = 0.d0
allocate(u(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    u = 0.d0
allocate(v(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    v = 0.d0
allocate(w(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    w = 0.d0
allocate(p(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    p = 0.d0
allocate(t(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    t = 0.d0
allocate(cs(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    cs = 0.d0
allocate(bigu_xi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    bigu_xi = 0.d0
allocate(bigu_eta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    bigu_eta = 0.d0
allocate(bigu_zeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    bigu_zeta = 0.d0
allocate(invf(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    invf = 0.d0
allocate(invg(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    invg = 0.d0
allocate(invh(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    invh = 0.d0
allocate(invfhat(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    invfhat = 0.d0
allocate(invghat(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    invghat = 0.d0
allocate(invhhat(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    invhhat = 0.d0
allocate(fp(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    fp = 0.d0
allocate(gp(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    gp = 0.d0
allocate(hp(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    hp = 0.d0
allocate(fm(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    fm = 0.d0
allocate(gm(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    gm = 0.d0
allocate(hm(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    hm = 0.d0
    do k=1-overlap, nz_local+overlap
        do j=1,ny_local
            do i=1-overlap, nx_local+overlap
               rho(i,j,k) = ucons0(1,i,j,k)
                 u(i,j,k) = ucons0(2,i,j,k)/ucons0(1,i,j,k)
                 v(i,j,k) = ucons0(3,i,j,k)/ucons0(1,i,j,k)
                 w(i,j,k) = ucons0(4,i,j,k)/ucons0(1,i,j,k)
                 p(i,j,k) = (gamma-1.d0)*(ucons0(5,i,j,k)-0.5d0*rho(i,j,k)*(u(i,j,k)**2.d0+v(i,j,k)**2.d0+w(i,j,k)**2.d0))
                 t(i,j,k) = gamma * mach_ref * mach_ref * p(i,j,k) / rho(i,j,k)
                cs(i,j,k) = sqrt(gamma * p(i,j,k) / rho(i,j,k))
                bigu_xi(i,j,k) = u(i,j,k)*  dxidx(i,j,k) &
                              &+ v(i,j,k)*  dxidy(i,j,k) &
                              &+ w(i,j,k)*  dxidz(i,j,k) + dxidt(i,j,k)
               bigu_eta(i,j,k) = u(i,j,k)* detadx(i,j,k) &
                              &+ v(i,j,k)* detady(i,j,k) &
                              &+ w(i,j,k)* detadz(i,j,k) + detadt(i,j,k)
              bigu_zeta(i,j,k) = u(i,j,k)* dzetadx(i,j,k) &
                              &+ v(i,j,k)* dzetady(i,j,k) &
                              &+ w(i,j,k)* dzetadz(i,j,k) + dzetadt(i,j,k)
                
               call utoflux_cpg3d1(rho(i,j,k),u(i,j,k),v(i,j,k),w(i,j,k),p(i,j,k),&
                                  &invf(1:5,i,j,k),invg(1:5,i,j,k),invh(1:5,i,j,k),gamma)

                cs_xi   = cs(i,j,k) * nablaxi(i,j,k)
                cs_eta  = cs(i,j,k) * nablaeta(i,j,k)
                cs_zeta = cs(i,j,k) * nablazeta(i,j,k)
                
                sigma_xi  =(sqrt( bigu_xi(i,j,k)*  bigu_xi(i,j,k) &
                      &+ laxfrismall * laxfrismall * cs_xi  *  cs_xi) + cs_xi)/jaco(i,j,k);
                
                sigma_eta =(sqrt( bigu_eta(i,j,k)* bigu_eta(i,j,k) &
                      &+ laxfrismall * laxfrismall * cs_eta * cs_eta) + cs_eta)/jaco(i,j,k);

                sigma_zeta=(sqrt(bigu_zeta(i,j,k)*bigu_zeta(i,j,k) &
                      &+ laxfrismall * laxfrismall * cs_zeta*cs_zeta) + cs_zeta)/jaco(i,j,k);
                if(measure_cfl.and.i>=1.and.i<=nx_local.and.k>=1.and.k<=nz_local)then
                    viscous_rate=max(4.d0/3.d0,gamma/pr_ref)*(t(i,j,k)**1.5d0)*(1.d0+csthlnd_ref) &
                                 /((t(i,j,k)+csthlnd_ref)*re_ref*rho(i,j,k))
                    cfl_rate=max(cfl_rate,(sigma_xi+sigma_eta+sigma_zeta)*jaco(i,j,k)+ &
                         2.d0*viscous_rate*(nablaxi(i,j,k)**2+nablaeta(i,j,k)**2+nablazeta(i,j,k)**2)+ &
                         abs(jaco(i,j,k)*invjacodt(i,j,k)))
                endif
                              
               do l=1,5
                   invfhat(l,i,j,k) = (invf(l,i,j,k) * dxidx(i,j,k) + &
                                       invg(l,i,j,k) * dxidy(i,j,k) + &
                                       invh(l,i,j,k) * dxidz(i,j,k) + &
                                     ucons0(l,i,j,k) * dxidt(i,j,k))/ jaco(i,j,k)
                   
                   invghat(l,i,j,k) = (invf(l,i,j,k) * detadx(i,j,k) + &
                                       invg(l,i,j,k) * detady(i,j,k) + &
                                       invh(l,i,j,k) * detadz(i,j,k) + &
                                     ucons0(l,i,j,k) * detadt(i,j,k))/jaco(i,j,k)
                   
                   invhhat(l,i,j,k) = (invf(l,i,j,k) * dzetadx(i,j,k) + &
                                       invg(l,i,j,k) * dzetady(i,j,k) + &
                                       invh(l,i,j,k) * dzetadz(i,j,k) + &
                                     ucons0(l,i,j,k) * dzetadt(i,j,k))/jaco(i,j,k)
                   
                   fp(l,i,j,k) = 0.5d0 * (invfhat(l,i,j,k) + sigma_xi   * ucons0(l,i,j,k));
                   gp(l,i,j,k) = 0.5d0 * (invghat(l,i,j,k) + sigma_eta  * ucons0(l,i,j,k));
                   hp(l,i,j,k) = 0.5d0 * (invhhat(l,i,j,k) + sigma_zeta * ucons0(l,i,j,k));
                   
                   fm(l,i,j,k) = 0.5d0 * (invfhat(l,i,j,k) - sigma_xi   * ucons0(l,i,j,k));
                   gm(l,i,j,k) = 0.5d0 * (invghat(l,i,j,k) - sigma_eta  * ucons0(l,i,j,k));  
                   hm(l,i,j,k) = 0.5d0 * (invhhat(l,i,j,k) - sigma_zeta * ucons0(l,i,j,k));
               
               enddo
            enddo
        enddo
    enddo
    deallocate(nablaxi)
    deallocate(nablaeta)
    deallocate(nablazeta)
    deallocate(detadt)
    deallocate(dzetadt)
    deallocate(bigu_xi)
    deallocate(bigu_eta)
    deallocate(bigu_zeta)
    deallocate(invfhat)
    deallocate(invghat)
    deallocate(invhhat)

    
    
    call sf_halo_scalar(u,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(v,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(w,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(t,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_vector(fp,nx_local,ny_local,nz_local,overlap,0)
    call sf_halo_vector(fm,nx_local,ny_local,nz_local,overlap,0)
    call sf_halo_vector(gp,nx_local,ny_local,nz_local,overlap,0)
    call sf_halo_vector(gm,nx_local,ny_local,nz_local,overlap,0)
    call sf_halo_vector(hp,nx_local,ny_local,nz_local,overlap,0)
    call sf_halo_vector(hm,nx_local,ny_local,nz_local,overlap,0)
allocate(fpdxi(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    fpdxi = 0.d0
    call sf_up_x(fpdxi,fp,nx_local,ny_local,nz_local,overlap)
    deallocate(fp)
allocate(fmdxi(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    fmdxi = 0.d0
    call sf_down_x(fmdxi,fm,nx_local,ny_local,nz_local,overlap)
    deallocate(fm)
    
allocate(gpdeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    gpdeta = 0.d0
    call sf_up_y(gpdeta,gp,nx_local,ny_local,nz_local,overlap)
    deallocate(gp)
allocate(gmdeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    gmdeta = 0.d0
    call sf_down_y(gmdeta,gm,nx_local,ny_local,nz_local,overlap)
    deallocate(gm)
    
allocate(hpdzeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    hpdzeta = 0.d0
    call sf_up_z(hpdzeta,hp,nx_local,ny_local,nz_local,overlap)
    deallocate(hp)
allocate(hmdzeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    hmdzeta = 0.d0
    call sf_down_z(hmdzeta,hm,nx_local,ny_local,nz_local,overlap)
    deallocate(hm)
    
    
allocate(invflux(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    invflux = 0.d0
    invflux = fpdxi + gpdeta + hpdzeta + fmdxi + gmdeta + hmdzeta;
 if(phase_outlet_mode/=0.and.px==pxcount-1)call apply_phase_outlet
 deallocate(dxidt)
 deallocate(cs)
    deallocate(fpdxi)
    deallocate(fmdxi)
    deallocate(gpdeta)
    deallocate(gmdeta)
    deallocate(hpdzeta)
    deallocate(hmdzeta)

    
allocate(udxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    udxi = 0.d0
    call sf_grad_x(udxi,u,nx_local,ny_local,nz_local,overlap)
allocate(vdxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vdxi = 0.d0
    call sf_grad_x(vdxi,v,nx_local,ny_local,nz_local,overlap)
allocate(wdxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    wdxi = 0.d0
    call sf_grad_x(wdxi,w,nx_local,ny_local,nz_local,overlap)
allocate(tdxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    tdxi = 0.d0
    call sf_grad_x(tdxi,t,nx_local,ny_local,nz_local,overlap)
    
allocate(udeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    udeta = 0.d0
    call sf_grad_y(udeta,u,nx_local,ny_local,nz_local,overlap)
allocate(vdeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vdeta = 0.d0
    call sf_grad_y(vdeta,v,nx_local,ny_local,nz_local,overlap)
allocate(wdeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    wdeta = 0.d0
    call sf_grad_y(wdeta,w,nx_local,ny_local,nz_local,overlap)
allocate(tdeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    tdeta = 0.d0
    call sf_grad_y(tdeta,t,nx_local,ny_local,nz_local,overlap)
    
allocate(udzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    udzeta = 0.d0
    call sf_grad_z(udzeta,u,nx_local,ny_local,nz_local,overlap)
allocate(vdzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vdzeta = 0.d0
    call sf_grad_z(vdzeta,v,nx_local,ny_local,nz_local,overlap)
allocate(wdzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    wdzeta = 0.d0
    call sf_grad_z(wdzeta,w,nx_local,ny_local,nz_local,overlap)
allocate(tdzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    tdzeta = 0.d0
    call sf_grad_z(tdzeta,t,nx_local,ny_local,nz_local,overlap)
    
    
    
    call sf_halo_scalar(udxi,nx_local,ny_local,nz_local,overlap,-1)
    call sf_halo_scalar(udeta,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(udzeta,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(vdxi,nx_local,ny_local,nz_local,overlap,-1)
    call sf_halo_scalar(vdeta,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(vdzeta,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(wdxi,nx_local,ny_local,nz_local,overlap,-1)
    call sf_halo_scalar(wdeta,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(wdzeta,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(tdxi,nx_local,ny_local,nz_local,overlap,-1)
    call sf_halo_scalar(tdeta,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(tdzeta,nx_local,ny_local,nz_local,overlap,1)
    local_temp = (pr_ref * (gamma - 1.d0) * mach_ref * mach_ref);
    
allocate(mu(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    mu = 0.d0
allocate(udx(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    udx = 0.d0
allocate(udy(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    udy = 0.d0
allocate(udz(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    udz = 0.d0
allocate(vdx(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vdx = 0.d0
allocate(vdy(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vdy = 0.d0
allocate(vdz(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vdz = 0.d0
allocate(wdx(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    wdx = 0.d0
allocate(wdy(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    wdy = 0.d0
allocate(wdz(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    wdz = 0.d0
allocate(tdx(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    tdx = 0.d0
allocate(tdy(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    tdy = 0.d0
allocate(tdz(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    tdz = 0.d0
allocate(visf(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visf = 0.d0
allocate(visg(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visg = 0.d0
allocate(vish(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vish = 0.d0
allocate(visfhat(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visfhat = 0.d0
allocate(visghat(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visghat = 0.d0
allocate(vishhat(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vishhat = 0.d0
     do k=1-overlap,nz_local+overlap
        do j=1,ny_local
            do i=1-overlap,nx_local+overlap
               mu(i,j,k) = (t(i,j,k)**1.5d0)*(1.d0+csthlnd_ref)/(t(i,j,k) + csthlnd_ref);
               mu(i,j,k) =  mu(i,j,k)/re_ref;
               
               udx(i,j,k) = udxi(i,j,k)   * dxidx(i,j,k)  + &
                            udeta(i,j,k)  * detadx(i,j,k) + &
                            udzeta(i,j,k) * dzetadx(i,j,k);
               
               vdx(i,j,k) = vdxi(i,j,k)   * dxidx(i,j,k)  + &
                            vdeta(i,j,k)  * detadx(i,j,k) + &
                            vdzeta(i,j,k) * dzetadx(i,j,k);     
               
               wdx(i,j,k) = wdxi(i,j,k)   * dxidx(i,j,k)  + &
                            wdeta(i,j,k)  * detadx(i,j,k) + &
                            wdzeta(i,j,k) * dzetadx(i,j,k);
               
               tdx(i,j,k) = tdxi(i,j,k)   * dxidx(i,j,k)  + &
                            tdeta(i,j,k)  * detadx(i,j,k) + &
                            tdzeta(i,j,k) * dzetadx(i,j,k);
               
               udy(i,j,k) = udxi(i,j,k)   * dxidy(i,j,k)  + &
                            udeta(i,j,k)  * detady(i,j,k) + &
                            udzeta(i,j,k) * dzetady(i,j,k);
               
               vdy(i,j,k) = vdxi(i,j,k)   * dxidy(i,j,k)  + &
                            vdeta(i,j,k)  * detady(i,j,k) + &
                            vdzeta(i,j,k) * dzetady(i,j,k);      
               
               wdy(i,j,k) = wdxi(i,j,k)   * dxidy(i,j,k)  + &
                            wdeta(i,j,k)  * detady(i,j,k) + &
                            wdzeta(i,j,k) * dzetady(i,j,k);
               
               tdy(i,j,k) = tdxi(i,j,k)   * dxidy(i,j,k)  + &
                            tdeta(i,j,k)  * detady(i,j,k) + &
                            tdzeta(i,j,k) * dzetady(i,j,k);
               
               udz(i,j,k) = udxi(i,j,k)   * dxidz(i,j,k)  + &
                            udeta(i,j,k)  * detadz(i,j,k) + &
                            udzeta(i,j,k) * dzetadz(i,j,k);
               
               vdz(i,j,k) = vdxi(i,j,k)   * dxidz(i,j,k)  + &
                            vdeta(i,j,k)  * detadz(i,j,k) + &
                            vdzeta(i,j,k) * dzetadz(i,j,k);     
               
               wdz(i,j,k) = wdxi(i,j,k)   * dxidz(i,j,k)  + &
                            wdeta(i,j,k)  * detadz(i,j,k) + &
                            wdzeta(i,j,k) * dzetadz(i,j,k);
               
               tdz(i,j,k) = tdxi(i,j,k)   * dxidz(i,j,k)  + &
                            tdeta(i,j,k)  * detadz(i,j,k) + &
                            tdzeta(i,j,k) * dzetadz(i,j,k);
               
               div_vel = udx(i,j,k) + vdy(i,j,k) + wdz(i,j,k);
               
               tauxx = 2.d0 * mu(i,j,k) * (udx(i,j,k) - 1.d0 / 3.d0 * div_vel);
               tauyy = 2.d0 * mu(i,j,k) * (vdy(i,j,k) - 1.d0 / 3.d0 * div_vel);
               tauzz = 2.d0 * mu(i,j,k) * (wdz(i,j,k) - 1.d0 / 3.d0 * div_vel);
               tauxy = mu(i,j,k) * (udy(i,j,k) + vdx(i,j,k));
               tauxz = mu(i,j,k) * (udz(i,j,k) + wdx(i,j,k));
               tauyz = mu(i,j,k) * (vdz(i,j,k) + wdy(i,j,k));
               
               visf(1,i,j,k) = 0.d0;
               visf(2,i,j,k) = tauxx;
               visf(3,i,j,k) = tauxy;
               visf(4,i,j,k) = tauxz;
               visf(5,i,j,k) = u(i,j,k) * tauxx &
                            &+ v(i,j,k) * tauxy &
                            &+ w(i,j,k) * tauxz &
                            &+ mu(i,j,k) * tdx(i,j,k) / local_temp;
               
               visg(1,i,j,k) = 0.d0;
               visg(2,i,j,k) = tauxy;
               visg(3,i,j,k) = tauyy;
               visg(4,i,j,k) = tauyz;
               visg(5,i,j,k) = u(i,j,k) * tauxy &
                            &+ v(i,j,k) * tauyy &
                            &+ w(i,j,k) * tauyz &
                            &+ mu(i,j,k) * tdy(i,j,k) / local_temp;
               
               vish(1,i,j,k) = 0.d0;
               vish(2,i,j,k) = tauxz;
               vish(3,i,j,k) = tauyz;
               vish(4,i,j,k) = tauzz;
               vish(5,i,j,k) = u(i,j,k) * tauxz &
                            &+ v(i,j,k) * tauyz &
                            &+ w(i,j,k) * tauzz &
                            &+ mu(i,j,k) * tdz(i,j,k) / local_temp;
              
              do l = 2,5
               visfhat(l,i,j,k) =(visf(l,i,j,k)*  dxidx(i,j,k) +&
                                  visg(l,i,j,k)*  dxidy(i,j,k) +&
                                  vish(l,i,j,k)*  dxidz(i,j,k))/jaco(i,j,k);

               visghat(l,i,j,k) =(visf(l,i,j,k)* detadx(i,j,k) +&
                                  visg(l,i,j,k)* detady(i,j,k) +&
                                  vish(l,i,j,k)* detadz(i,j,k))/jaco(i,j,k);

               vishhat(l,i,j,k) =(visf(l,i,j,k)*dzetadx(i,j,k) +&
                                  visg(l,i,j,k)*dzetady(i,j,k) +&
                                  vish(l,i,j,k)*dzetadz(i,j,k))/jaco(i,j,k);
              enddo
            enddo
        enddo
     enddo
    deallocate(dxidx)
    deallocate(dxidy)
    deallocate(dxidz)
    deallocate(detadx)
    deallocate(detady)
    deallocate(detadz)
    deallocate(dzetadx)
    deallocate(dzetady)
    deallocate(dzetadz)
    deallocate(t)
    deallocate(udxi)
    deallocate(udeta)
    deallocate(udzeta)
    deallocate(vdxi)
    deallocate(vdeta)
    deallocate(vdzeta)
    deallocate(wdxi)
    deallocate(wdeta)
    deallocate(wdzeta)
    deallocate(tdxi)
    deallocate(tdeta)
    deallocate(tdzeta)
    deallocate(mu)
    deallocate(udx)
    deallocate(udy)
    deallocate(udz)
    deallocate(vdx)
    deallocate(vdy)
    deallocate(vdz)
    deallocate(wdx)
    deallocate(wdy)
    deallocate(wdz)
    deallocate(tdx)
    deallocate(tdy)
    deallocate(tdz)
    deallocate(visf)
    deallocate(visg)
    deallocate(vish)

      
    call sf_halo_vector(visfhat,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_vector(visghat,nx_local,ny_local,nz_local,overlap,-1)
    call sf_halo_vector(vishhat,nx_local,ny_local,nz_local,overlap,-1)
allocate(visfhatdxi(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visfhatdxi = 0.d0
     call sf_center_x(visfhatdxi,visfhat,nx_local,ny_local,nz_local,overlap)
    deallocate(visfhat)
allocate(visghatdeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visghatdeta = 0.d0
     call sf_center_y(visghatdeta,visghat,nx_local,ny_local,nz_local,overlap)
    deallocate(visghat)
allocate(vishhatdzeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vishhatdzeta = 0.d0
     call sf_center_z(vishhatdzeta,vishhat,nx_local,ny_local,nz_local,overlap)
    deallocate(vishhat)
     
allocate(visflux(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visflux = 0.d0
     visflux = visfhatdxi + visghatdeta + vishhatdzeta;
    deallocate(visfhatdxi)
    deallocate(visghatdeta)
    deallocate(vishhatdzeta)
     
   do k = 1,nz_local
       do j = 1,ny_local
         do i = 1,nx_local
             do l = 1,5
                 r(l,i,j,k) = (-invflux(l,i,j,k) + visflux(l,i,j,k) - ucons0(l,i,j,k) * invjacodt(i,j,k)) * jaco(i,j,k);
             enddo
         enddo
       enddo
   enddo
    deallocate(jaco)
    deallocate(invjacodt)
    deallocate(invflux)
    deallocate(visflux)

   

  j = ny_local
allocate(l5(1:5))
    l5 = 0.d0
allocate(cv_free(1:5,1-overlap:nx_local+overlap,ny_local:ny_local,1-overlap:nz_local+overlap))
    cv_free = 0.d0
allocate(fcv_free(1:5,1-overlap:nx_local+overlap,ny_local:ny_local,1-overlap:nz_local+overlap))
    fcv_free = 0.d0
allocate(gcv_free(1:5,1-overlap:nx_local+overlap,ny_local:ny_local,1-overlap:nz_local+overlap))
    gcv_free = 0.d0
allocate(hcv_free(1:5,1-overlap:nx_local+overlap,ny_local:ny_local,1-overlap:nz_local+overlap))
    hcv_free = 0.d0
allocate(cv_free_tau(1:5,1-overlap:nx_local+overlap,ny_local:ny_local,1-overlap:nz_local+overlap))
    cv_free_tau = 0.d0
allocate(fcv_free_tau(1:5,1-overlap:nx_local+overlap,ny_local:ny_local,1-overlap:nz_local+overlap))
    fcv_free_tau = 0.d0
allocate(gcv_free_tau(1:5,1-overlap:nx_local+overlap,ny_local:ny_local,1-overlap:nz_local+overlap))
    gcv_free_tau = 0.d0
allocate(hcv_free_tau(1:5,1-overlap:nx_local+overlap,ny_local:ny_local,1-overlap:nz_local+overlap))
    hcv_free_tau = 0.d0
allocate(fgcv_free_tau(1:5,1-overlap:nx_local+overlap,ny_local:ny_local,1-overlap:nz_local+overlap))
    fgcv_free_tau = 0.d0
  do k = 1,nz_local
   do i = 1,nx_local
    locrho = rho(i,j,k);
    locu   =   u(i,j,k);
    locv   =   v(i,j,k);
    locw   =   w(i,j,k);
    locp   =   p(i,j,k);
    locc   = sqrt(gamma * locp / locrho);
    locuns = locu * shocknormalx(i,k) + locv * shocknormaly(i,k) + locw * shocknormalz(i,k);
    lam5   = locuns - shockvn(i,k) + locc;

    l5(1) = 0.5d0 * (gamma - 1.d0)*( locu * locu + locv * locv + locw * locw ) - locuns * locc; 
    l5(2) =        -(gamma - 1.d0)* locu + shocknormalx(i,k) * locc;
    l5(3) =        -(gamma - 1.d0)* locv + shocknormaly(i,k) * locc;
    l5(4) =        -(gamma - 1.d0)* locw + shocknormalz(i,k) * locc;
    l5(5) =         (gamma - 1.d0);

    sum_l5_u  = 0.d0;
    sum_l5_fg = 0.d0;
    sum_l5_fg_f = 0.d0;

    call utocv_cpg1(rho_free(i,j,k),u_free(i,j,k),v_free(i,j,k),w_free(i,j,k),p_free(i,j,k),cv_free(:,i,j,k),gamma)
    call utoflux_cpg3d1(rho_free(i,j,k),u_free(i,j,k),v_free(i,j,k),w_free(i,j,k),p_free(i,j,k),&
         &fcv_free(:,i,j,k),gcv_free(:,i,j,k),hcv_free(:,i,j,k),gamma)
    call utocv_tau1(rho_free(i,j,k),u_free(i,j,k),v_free(i,j,k),w_free(i,j,k),&
           &rho_pert_tau(i,j,k),u_pert_tau(i,j,k),v_pert_tau(i,j,k),w_pert_tau(i,j,k),p_pert_tau(i,j,k),cv_free_tau(:, &
 & i,j,k),gamma)
    call utoflux_tau1(rho_free(i,j,k),u_free(i,j,k),v_free(i,j,k),w_free(i,j,k),p_free(i,j,k),&
           &rho_pert_tau(i,j,k),u_pert_tau(i,j,k),v_pert_tau(i,j,k),w_pert_tau(i,j,k),p_pert_tau(i,j,k),&
           &fcv_free_tau(:,i,j,k),gcv_free_tau(:,i,j,k),hcv_free_tau(:,i,j,k),gamma)
    
    do l = 1,5
      fg = lam5 * r(l,i,j,k) + ax_tau(i,k) * (invf(l,i,j,k) - fcv_free(l,i,j,k)) &
                             + ay_tau(i,k) * (invg(l,i,j,k) - gcv_free(l,i,j,k)) &
                             + az_tau(i,k) * (invh(l,i,j,k) - hcv_free(l,i,j,k));

      fgcv_free_tau(l,i,j,k) = (shocknormalx(i,k)* fcv_free_tau(l,i,j,k)) + &
                             & (shocknormaly(i,k)* gcv_free_tau(l,i,j,k)) + &
                             & (shocknormalz(i,k)* hcv_free_tau(l,i,j,k));
      fg_f = fgcv_free_tau(l,i,j,k) - shockvn(i,k) * cv_free_tau(l,i,j,k);
      
      sum_l5_u    = sum_l5_u    + l5(l) * (ucons0(l,i,j,k) - cv_free(l,i,j,k));
      sum_l5_fg   = sum_l5_fg   + l5(l) * fg;     
      sum_l5_fg_f = sum_l5_fg_f + l5(l) * fg_f;
    enddo

    shockac(i,k) = sum_l5_fg/sum_l5_u - (ax_tau(i,k) * shockxtau(i,k) &
                                     &+  ay_tau(i,k) * shockytau(i,k) &
                                     &+  az_tau(i,k) * shockztau(i,k))&
                                     &-  (sum_l5_fg_f/sum_l5_u);

    shockac(i,k) = shockac(i,k)/( wallnormalx(i,k) * shocknormalx(i,k) &
                               &+ wallnormaly(i,k) * shocknormaly(i,k) &
                               &+ wallnormalz(i,k) * shocknormalz(i,k));
   enddo
  enddo
    deallocate(shockytau)
    deallocate(shockztau)
    deallocate(shockvn)
    deallocate(ax_tau)
    deallocate(ay_tau)
    deallocate(az_tau)
    deallocate(u)
    deallocate(v)
    deallocate(w)
    deallocate(invf)
    deallocate(invg)
    deallocate(invh)
    deallocate(l5)
    deallocate(cv_free)
    deallocate(fcv_free)
    deallocate(gcv_free)
    deallocate(hcv_free)
    deallocate(cv_free_tau)
    deallocate(fcv_free_tau)
    deallocate(gcv_free_tau)
    deallocate(hcv_free_tau)
    deallocate(fgcv_free_tau)

  
    diag(2)=minval(rho(1:nx_local,:,1:nz_local))
    deallocate(rho)
    diag(3)=minval(p(1:nx_local,:,1:nz_local))
    deallocate(p)
    call sf_halo_vector(r,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_surface(shockac,nx_local,nz_local,overlap,1)
contains
 subroutine apply_phase_outlet
  ! Mode 1 records the unforced steady characteristic derivatives.
  ! Mode 2 restores only the incoming part at each nonlinear RK stage.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: i,j,k,m,ii
  real(8),parameter :: backward(0:4)=[25.d0/12.d0,-4.d0,3.d0,-4.d0/3.d0,.25d0]
  real(8) :: n(3),vel(3),normxi,un,cs0,rho0,mn,dm(4),g(5),z(5),delta(5)
  real(8) :: pressure_delta,acoustic_plus,right(5),ell(5),chi

  i=nx_local
  do k=1,nz_local
   do j=2,ny_local-1
    n=[dxidx(i,j,k),dxidy(i,j,k),dxidz(i,j,k)]
    normxi=sqrt(sum(n*n))
    if(.not.all(ieee_is_finite([normxi,cs(i,j,k),rho(i,j,k)])))cycle
    if(normxi<=0.d0.or.cs(i,j,k)<=0.d0.or.rho(i,j,k)<=0.d0)cycle
    n=n/normxi
    vel=[u(i,j,k),v(i,j,k),w(i,j,k)]
    un=sum(vel*n)
    cs0=cs(i,j,k)
    rho0=rho(i,j,k)
    ! Grid velocity shifts the eigenvalues, not the Euler eigenvectors.
    mn=(un+dxidt(i,j,k)/normxi)/cs0
    if(phase_outlet_mode==2.and.(mn==0.d0.or.mn>=1.d0))cycle

    ! Remove the derivative of the metrics before projecting the flux.
    dm=0.d0
    do m=0,4
     ii=i-m
     dm=dm+backward(m)*[dxidx(ii,j,k),dxidy(ii,j,k),dxidz(ii,j,k),dxidt(ii,j,k)]/jaco(ii,j,k)
    enddo
    g=invf(:,i,j,k)*dm(1)+invg(:,i,j,k)*dm(2)+invh(:,i,j,k)*dm(3)+ucons0(:,i,j,k)*dm(4)
    z=jaco(i,j,k)*(fpdxi(:,i,j,k)+fmdxi(:,i,j,k)-g)
    if(phase_outlet_mode==2.and.mn<0.d0)then
     delta=incoming_reference(2:6,j,k)-z
     if(mn>=-1.d0)then
      ! Preserve the outgoing plus acoustic wave.
      pressure_delta=(gamma-1.d0)*(delta(5)-dot_product(vel,delta(2:4))+.5d0*sum(vel**2)*delta(1))
      acoustic_plus=(pressure_delta+cs0*(dot_product(n,delta(2:4))-un*delta(1)))/(2.d0*cs0**2)
      right(1)=1.d0
      right(2:4)=vel+cs0*n
      right(5)=.5d0*sum(vel**2)+cs0**2/(gamma-1.d0)+cs0*un
      delta=delta-acoustic_plus*right
     endif
    else
     ell(1)=cs0/rho0*((gamma-1.d0)*sum(vel**2)/(2.d0*cs0**2)+un/cs0)
     ell(2:4)=-(n+(gamma-1.d0)*vel/cs0)/rho0
     ell(5)=(gamma-1.d0)/(rho0*cs0)
     chi=sum(ell*z)
     if(phase_outlet_mode==1)then
      incoming_reference(1,j,k)=chi
      incoming_reference(2:6,j,k)=z
      cycle
     endif
     right(1)=rho0/(2.d0*cs0)
     right(2:4)=right(1)*(vel-cs0*n)
     right(5)=right(1)*(.5d0*sum(vel**2)+cs0**2/(gamma-1.d0)-cs0*un)
     delta=right*(incoming_reference(1,j,k)-chi)
    endif
    invflux(:,i,j,k)=invflux(:,i,j,k)+delta/jaco(i,j,k)
   enddo
  enddo
 end subroutine apply_phase_outlet
end subroutine sf_baseflow_residual
