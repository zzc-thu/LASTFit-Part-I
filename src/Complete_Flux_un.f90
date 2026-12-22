! Shared nonlinear/AD primal, derived only from dd59.
subroutine sf_coupled_primal(ucons_in,shockh_in,shockv_in,rho_free,u_free,v_free, &
 &w_free,p_free,rho_pert_tau,u_pert_tau,v_pert_tau,w_pert_tau, &
 &p_pert_tau,nx_local,ny_local,nz_local,overlap,gamma, &
 &mach_ref,re_ref,csthlnd_ref,pr_ref,laxfrismall,wallsx, &
 &wallsy,wallsz,wallsxdxi,wallsydxi,wallszdxi,wallsxdzeta, &
 &wallsydzeta,wallszdzeta,wallnormalx,wallnormaly,wallnormalz,wallnormalxdxi, &
 &wallnormalydxi,wallnormalzdxi,wallnormalxdzeta,wallnormalydzeta,wallnormalzdzeta,heta, &
 &hetadxi,hetadeta,hetadzeta,model,px,pxcount, &
 &scheme,twall,r,shockac,shocknormalx,shocknormaly, &
 &shocknormalz,shockxtau,q_boundary,flow_aux)
    implicit none
    integer,intent(in) :: nx_local,ny_local,nz_local,overlap,model,px,pxcount,scheme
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
    real(8),intent(out)::flow_aux(65,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    real(8) :: shockh(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8) :: shockv(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: q_boundary(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormalx(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormaly(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shocknormalz(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8),intent(out):: shockxtau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    real(8) :: outdxi(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    integer::i,j,k,l
    real(8)::gcl_a(3,3,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap),gcl_at(3,3, &
      & 1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap),gcl_b(3,1-overlap:nx_local+overlap,ny_local, &
      & 1-overlap:nz_local+overlap)
    real(8)::gcl_vol(1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap),gcl_vt(1-overlap:nx_local+overlap, &
      & ny_local,1-overlap:nz_local+overlap),gcl_dr(3,3,1-overlap:nx_local+overlap,ny_local, &
      & 1-overlap:nz_local+overlap),gcl_w(3,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap)
    real(8)::lf_sigma(3,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap),lf_alpha(3),gcl_dot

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
    shockac=0.d0
    shocknormalx=0.d0
    shocknormaly=0.d0
    shocknormalz=0.d0
    shockxtau=0.d0
    outdxi=0.d0
    call sf_halo_vector(ucons0,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_surface(shockh,nx_local,nz_local,overlap,1)
    call sf_halo_surface(shockv,nx_local,nz_local,overlap,1)
    allocate(x_grid(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    x_grid = 0.d0

    allocate(y_grid(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    y_grid = 0.d0

    allocate(z_grid(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    z_grid = 0.d0

    allocate(shockhdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockhdzeta = 0.d0

    allocate(shockhdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockhdxi = 0.d0

    allocate(shockvdzeta(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockvdzeta = 0.d0

    allocate(shockvdxi(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockvdxi = 0.d0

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

    allocate(shockvn(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    shockvn = 0.d0

    allocate(ax_tau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    ax_tau = 0.d0

    allocate(ay_tau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    ay_tau = 0.d0

    allocate(az_tau(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
    az_tau = 0.d0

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

    allocate(fpdxi(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    fpdxi = 0.d0

    allocate(fmdxi(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    fmdxi = 0.d0

    allocate(gpdeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    gpdeta = 0.d0

    allocate(gmdeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    gmdeta = 0.d0

    allocate(hpdzeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    hpdzeta = 0.d0

    allocate(hmdzeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    hmdzeta = 0.d0

    allocate(invflux(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    invflux = 0.d0

    allocate(udxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    udxi = 0.d0

    allocate(udeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    udeta = 0.d0

    allocate(udzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    udzeta = 0.d0

    allocate(vdxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vdxi = 0.d0

    allocate(vdeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vdeta = 0.d0

    allocate(vdzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vdzeta = 0.d0

    allocate(wdxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    wdxi = 0.d0

    allocate(wdeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    wdeta = 0.d0

    allocate(wdzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    wdzeta = 0.d0

    allocate(tdxi(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    tdxi = 0.d0

    allocate(tdeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    tdeta = 0.d0

    allocate(tdzeta(1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    tdzeta = 0.d0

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

    allocate(visfhatdxi(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visfhatdxi = 0.d0

    allocate(visghatdeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visghatdeta = 0.d0

    allocate(vishhatdzeta(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    vishhatdzeta = 0.d0

    allocate(visflux(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    visflux = 0.d0

    allocate(l5(1:5))
    l5 = 0.d0

    allocate(cv_free(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    cv_free = 0.d0

    allocate(fcv_free(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    fcv_free = 0.d0

    allocate(gcv_free(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    gcv_free = 0.d0

    allocate(hcv_free(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    hcv_free = 0.d0

    allocate(cv_free_tau(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    cv_free_tau = 0.d0

    allocate(fcv_free_tau(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    fcv_free_tau = 0.d0

    allocate(gcv_free_tau(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    gcv_free_tau = 0.d0

    allocate(hcv_free_tau(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    hcv_free_tau = 0.d0

    allocate(fgcv_free_tau(1:5,1-overlap:nx_local+overlap,1:ny_local,1-overlap:nz_local+overlap))
    fgcv_free_tau = 0.d0

    
    do k=1-overlap,nz_local+overlap
    do j=1,ny_local
    do i=1-overlap,nx_local+overlap
      x_grid(i,j,k)=wallsx(i,k)+wallnormalx(i,k)*shockh(i,k)*heta(i,j,k)
      y_grid(i,j,k)=wallsy(i,k)+wallnormaly(i,k)*shockh(i,k)*heta(i,j,k)
      z_grid(i,j,k)=wallsz(i,k)+wallnormalz(i,k)*shockh(i,k)*heta(i,j,k)
      gcl_w(1,i,j,k)=wallnormalx(i,k)*shockv(i,k)*heta(i,j,k)
      gcl_w(2,i,j,k)=wallnormaly(i,k)*shockv(i,k)*heta(i,j,k)
      gcl_w(3,i,j,k)=wallnormalz(i,k)*shockv(i,k)*heta(i,j,k)
    enddo
    enddo
    enddo
    call sf_gcl_geometry(x_grid,y_grid,z_grid,gcl_w(1,:,:,:),gcl_w(2,:,:,:),gcl_w(3,:,:,:), &
      nx_local,ny_local,nz_local,overlap,gcl_a,gcl_at,gcl_vol,gcl_vt,gcl_b,gcl_dr)
    jaco=1.d0/gcl_vol
    invjacodt=gcl_vt
    dxdxi=gcl_dr(1,1,:,:,:)
    dydxi=gcl_dr(2,1,:,:,:)
    dzdxi=gcl_dr(3,1,:,:,:)
    dxdeta=gcl_dr(1,2,:,:,:)
    dydeta=gcl_dr(2,2,:,:,:)
    dzdeta=gcl_dr(3,2,:,:,:)
    dxdzeta=gcl_dr(1,3,:,:,:)
    dydzeta=gcl_dr(2,3,:,:,:)
    dzdzeta=gcl_dr(3,3,:,:,:)
    dxidx=jaco*gcl_a(1,1,:,:,:)
    dxidy=jaco*gcl_a(1,2,:,:,:)
    dxidz=jaco*gcl_a(1,3,:,:,:)
    dxidt=jaco*gcl_b(1,:,:,:)
    detadx=jaco*gcl_a(2,1,:,:,:)
    detady=jaco*gcl_a(2,2,:,:,:)
    detadz=jaco*gcl_a(2,3,:,:,:)
    detadt=jaco*gcl_b(2,:,:,:)
    dzetadx=jaco*gcl_a(3,1,:,:,:)
    dzetady=jaco*gcl_a(3,2,:,:,:)
    dzetadz=jaco*gcl_a(3,3,:,:,:)
    dzetadt=jaco*gcl_b(3,:,:,:)
    do k=1-overlap,nz_local+overlap
    do j=1,ny_local
    do i=1-overlap,nx_local+overlap
      nablaxi(i,j,k)=sqrt(dxidx(i,j,k)**2+dxidy(i,j,k)**2+dxidz(i,j,k)**2)
      nablaeta(i,j,k)=sqrt(detadx(i,j,k)**2+detady(i,j,k)**2+detadz(i,j,k)**2)
      nablazeta(i,j,k)=sqrt(dzetadx(i,j,k)**2+dzetady(i,j,k)**2+dzetadz(i,j,k)**2)
    enddo
    enddo
    enddo
    call sf_surf_x(shockhdxi,shockh,nx_local,nz_local,overlap)
    call sf_halo_surface(shockhdxi,nx_local,nz_local,overlap,-1)
    call sf_surf_z(shockhdzeta,shockh,nx_local,nz_local,overlap)
    call sf_halo_surface(shockhdzeta,nx_local,nz_local,overlap,1)
    call sf_surf_x(shockvdxi,shockv,nx_local,nz_local,overlap)
    call sf_halo_surface(shockvdxi,nx_local,nz_local,overlap,-1)
    call sf_surf_z(shockvdzeta,shockv,nx_local,nz_local,overlap)
    call sf_halo_surface(shockvdzeta,nx_local,nz_local,overlap,1)
    j=ny_local
    do k=1-overlap,nz_local+overlap
    do i=1-overlap,nx_local+overlap
      shocknormalx(i,k)=detadx(i,j,k)/nablaeta(i,j,k)
      shocknormaly(i,k)=detady(i,j,k)/nablaeta(i,j,k)
      shocknormalz(i,k)=detadz(i,j,k)/nablaeta(i,j,k)
      shockxtau(i,k)=wallnormalx(i,k)*shockv(i,k)
      shockytau(i,k)=wallnormaly(i,k)*shockv(i,k)
      shockztau(i,k)=wallnormalz(i,k)*shockv(i,k)
      shockvn(i,k)=shocknormalx(i,k)*shockxtau(i,k)+shocknormaly(i,k)*shockytau(i,k)+shocknormalz(i,k)*shockztau(i,k)
      gcl_dot=shocknormalx(i,k)*gcl_at(2,1,i,j,k)+shocknormaly(i,k)*gcl_at(2,2,i,j,k)+shocknormalz(i,k)*gcl_at(2,3,i,j,k)
      ax_tau(i,k)=jaco(i,j,k)*(gcl_at(2,1,i,j,k)-shocknormalx(i,k)*gcl_dot)/nablaeta(i,j,k)
      ay_tau(i,k)=jaco(i,j,k)*(gcl_at(2,2,i,j,k)-shocknormaly(i,k)*gcl_dot)/nablaeta(i,j,k)
      az_tau(i,k)=jaco(i,j,k)*(gcl_at(2,3,i,j,k)-shocknormalz(i,k)*gcl_dot)/nablaeta(i,j,k)
    enddo
    enddo
    call sf_project_given_normal(ucons0,shockv,shocknormalx,shocknormaly,shocknormalz, &
      wallnormalx,wallnormaly,wallnormalz,rho_free,u_free,v_free,w_free,p_free, &
      nx_local,ny_local,nz_local,overlap,gamma,mach_ref,twall,model,px,pxcount,scheme)
    call sf_halo_vector(ucons0,nx_local,ny_local,nz_local,overlap,1)
    q_boundary=ucons0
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
                              
               lf_sigma(1,i,j,k)=sigma_xi
               lf_sigma(2,i,j,k)=sigma_eta
               lf_sigma(3,i,j,k)=sigma_zeta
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

    
    
    call sf_lf_bound(lf_alpha(1),lf_sigma(1,:,:,:),nx_local,ny_local,nz_local,overlap)
    call sf_lf_bound(lf_alpha(2),lf_sigma(2,:,:,:),nx_local,ny_local,nz_local,overlap)
    call sf_lf_bound(lf_alpha(3),lf_sigma(3,:,:,:),nx_local,ny_local,nz_local,overlap)
    ! Spatially frozen smooth LF bound; constants have identically zero dissipation.
    do k=1-overlap,nz_local+overlap
    do j=1,ny_local
    do i=1-overlap,nx_local+overlap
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
    call sf_halo_scalar(u,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(v,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(w,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_scalar(t,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_vector(fp,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_vector(fm,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_vector(gp,nx_local,ny_local,nz_local,overlap,-1)
    call sf_halo_vector(gm,nx_local,ny_local,nz_local,overlap,-1)
    call sf_halo_vector(hp,nx_local,ny_local,nz_local,overlap,-1)
    call sf_halo_vector(hm,nx_local,ny_local,nz_local,overlap,-1)
    call sf_up_x(fpdxi,fp,nx_local,ny_local,nz_local,overlap)
    call sf_down_x(fmdxi,fm,nx_local,ny_local,nz_local,overlap)
    
    call sf_up_y(gpdeta,gp,nx_local,ny_local,nz_local,overlap)
    call sf_down_y(gmdeta,gm,nx_local,ny_local,nz_local,overlap)
    
    call sf_up_z(hpdzeta,hp,nx_local,ny_local,nz_local,overlap)
    call sf_down_z(hmdzeta,hm,nx_local,ny_local,nz_local,overlap)
    
    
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
    invflux = fpdxi + gpdeta + hpdzeta + fmdxi + gmdeta + hmdzeta;

    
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

      
    call sf_halo_vector(visfhat,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_vector(visghat,nx_local,ny_local,nz_local,overlap,-1)
    call sf_halo_vector(vishhat,nx_local,ny_local,nz_local,overlap,-1)
     call sf_center_x(visfhatdxi,visfhat,nx_local,ny_local,nz_local,overlap)
     call sf_center_y(visghatdeta,visghat,nx_local,ny_local,nz_local,overlap)
     call sf_center_z(vishhatdzeta,vishhat,nx_local,ny_local,nz_local,overlap)
     
     visflux = visfhatdxi + visghatdeta + vishhatdzeta;
     
   do k = 1,nz_local
       do j = 1,ny_local
         do i = 1,nx_local
             do l = 1,5
                 r(l,i,j,k) = (-invflux(l,i,j,k) + visflux(l,i,j,k) - ucons0(l,i,j,k) * invjacodt(i,j,k)) * jaco(i,j,k);
             enddo
         enddo
       enddo
   enddo

   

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

  
      flow_aux(1,:,:,:)=rho
    flow_aux(2,:,:,:)=u
    flow_aux(3,:,:,:)=v
    flow_aux(4,:,:,:)=w
    flow_aux(5,:,:,:)=p
    flow_aux(6,:,:,:)=t
    flow_aux(7,:,:,:)=cs
    flow_aux(8,:,:,:)=mu
    flow_aux(9,:,:,:)=udxi
    flow_aux(10,:,:,:)=udeta
    flow_aux(11,:,:,:)=udzeta
    flow_aux(12,:,:,:)=vdxi
    flow_aux(13,:,:,:)=vdeta
    flow_aux(14,:,:,:)=vdzeta
    flow_aux(15,:,:,:)=wdxi
    flow_aux(16,:,:,:)=wdeta
    flow_aux(17,:,:,:)=wdzeta
    flow_aux(18,:,:,:)=tdxi
    flow_aux(19,:,:,:)=tdeta
    flow_aux(20,:,:,:)=tdzeta
    flow_aux(21,:,:,:)=udx
    flow_aux(22,:,:,:)=udy
    flow_aux(23,:,:,:)=udz
    flow_aux(24,:,:,:)=vdx
    flow_aux(25,:,:,:)=vdy
    flow_aux(26,:,:,:)=vdz
    flow_aux(27,:,:,:)=wdx
    flow_aux(28,:,:,:)=wdy
    flow_aux(29,:,:,:)=wdz
    flow_aux(30,:,:,:)=tdx
    flow_aux(31,:,:,:)=tdy
    flow_aux(32,:,:,:)=tdz
    flow_aux(33:37,:,:,:)=invf
    flow_aux(38:42,:,:,:)=invg
    flow_aux(43:47,:,:,:)=invh
    flow_aux(48:52,:,:,:)=visf
    flow_aux(53:57,:,:,:)=visg
    flow_aux(58:62,:,:,:)=vish
    flow_aux(63,:,:,:)=bigu_xi
    flow_aux(64,:,:,:)=bigu_eta
    flow_aux(65,:,:,:)=bigu_zeta
    call sf_halo_vector(r,nx_local,ny_local,nz_local,overlap,1)
    call sf_halo_surface(shockac,nx_local,nz_local,overlap,1)
  deallocate(x_grid,y_grid,z_grid)
    deallocate(shockhdxi,shockhdzeta,shockvdxi,shockvdzeta)
    deallocate(dxdxi,dxdeta,dxdzeta,dydxi,dydeta,dydzeta,dzdxi,dzdeta,dzdzeta)
    deallocate(jaco,invjacodt,dxidx,dxidy,dxidz,detadx,detady,detadz,dzetadx,dzetady,dzetadz)
    deallocate(nablaxi,nablaeta,nablazeta)

    deallocate(dxidt,detadt,dzetadt)
    deallocate(shockytau,shockztau)
    deallocate(shockvn,ax_tau,ay_tau,az_tau)
    deallocate(rho,u,v,w,p,t,cs)
    deallocate(bigu_xi,bigu_eta,bigu_zeta)
    deallocate(invf,invg,invh,invfhat,invghat,invhhat)
    deallocate(fp,fm,gp,gm,hp,hm)
    deallocate(fpdxi,fmdxi,gpdeta,gmdeta,hpdzeta,hmdzeta)
    deallocate(invflux)
    deallocate(udxi,udeta,udzeta,vdxi,vdeta,vdzeta,wdxi,wdeta,wdzeta,tdxi,tdeta,tdzeta,mu)
    deallocate(udx,udy,udz,vdx,vdy,vdz,wdx,wdy,wdz,tdx,tdy,tdz,visf,visg,vish,visfhat,visghat,vishhat)
    deallocate(visfhatdxi,visghatdeta,vishhatdzeta,visflux)
    deallocate(l5)
    deallocate(cv_free,fcv_free,gcv_free,hcv_free)
    deallocate(cv_free_tau,fcv_free_tau,gcv_free_tau,hcv_free_tau)
    deallocate(fgcv_free_tau)
  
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
 invFhatdxi_new=fpdxi+fmdxi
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
   n=[dxidx(i,j,k),dxidy(i,j,k),dxidz(i,j,k)]
   normxi=sqrt(sum(n*n))
   n=real(side,8)*n/normxi
   vel=[u(i,j,k),v(i,j,k),w(i,j,k)]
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
       dm=dm+real(side,8)*chi*[dxidx(ii,j,k),dxidy(ii,j,k),dxidz(ii,j,k),dxidt(ii,j,k)]/jaco(ii,j,k)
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
 &shocknormalz,shockxtau,q_boundary,diag,measure_cfl,cfl_rate)
    implicit none
    integer,intent(in) :: nx_local,ny_local,nz_local,overlap,model,px,pxcount,scheme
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
    real(8),allocatable::outdxi(:,:,:,:)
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
    allocate(outdxi(5,1-overlap:nx_local+overlap,ny_local,1-overlap:nz_local+overlap))
    outdxi=0.d0
    deallocate(outdxi)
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
    call sf_project_given_normal(ucons0,shockv,shocknormalx,shocknormaly,shocknormalz, &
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
    deallocate(dxidt)
    deallocate(detadt)
    deallocate(dzetadt)
    deallocate(cs)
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
end subroutine sf_baseflow_residual
