! LastFit - Calculate_Jaco.f90
subroutine Calculate_Jaco
 use SF_Constant,only:overlap
 use SF_CFD_Global
 implicit none
 integer::i,j,k
    real(8)::ray_g(3,nx_local,nz_local)
    integer ray_d
    real(8)::gcl_a(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,3,3),gcl_at(1-overlap:nx_local+overlap, &
      & ny,1-overlap:nz_local+overlap,5),gcl_b(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,3)
    real(8)::gcl_vol(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap),gcl_vt(1-overlap:nx_local+overlap,ny, &
      & 1-overlap:nz_local+overlap),gcl_dr(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,3,3), &
      & gcl_w(1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap,3)
real(8)::gcl_dot
accepted_lf_alpha=0.d0
    call sf_halo_surface(shockh,nx_local,nz_local,overlap,1)
    call sf_halo_surface(shockv,nx_local,nz_local,overlap,1)
    do k=1-overlap,nz_local+overlap
    do j=1,ny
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
    if(modeltype==2.or.modeltype==4)then
    call sf_ray_geometry(nx_local,ny,nz_local,overlap,shockh,shockv,shockh,shockv,.false., &
      gcl_a,gcl_at,gcl_vol,gcl_vt,gcl_b,ray_g)
    do ray_d=1,3
      call sf_metric_grad(gcl_dr(:,:,:,1,ray_d),x_grid,ray_d,1,1,nx_local,ny,nz_local,overlap)
      call sf_metric_grad(gcl_dr(:,:,:,2,ray_d),y_grid,ray_d,1,1,nx_local,ny,nz_local,overlap)
      call sf_metric_grad(gcl_dr(:,:,:,3,ray_d),z_grid,ray_d,1,1,nx_local,ny,nz_local,overlap)
    enddo
    else
    call sf_gcl_geometry(x_grid,y_grid,z_grid,gcl_w(:,:,:,1),gcl_w(:,:,:,2),gcl_w(:,:,:,3), nx_local,ny,nz_local, &
      & overlap,gcl_a,gcl_at,gcl_vol,gcl_vt,gcl_b,gcl_dr,.true.,modeltype==1)
    endif
    jaco=1.d0/gcl_vol
    invjacodt=gcl_vt
    dxdxi=gcl_dr(:,:,:,1,1)
    dydxi=gcl_dr(:,:,:,2,1)
    dzdxi=gcl_dr(:,:,:,3,1)
    dxdeta=gcl_dr(:,:,:,1,2)
    dydeta=gcl_dr(:,:,:,2,2)
    dzdeta=gcl_dr(:,:,:,3,2)
    dxdzeta=gcl_dr(:,:,:,1,3)
    dydzeta=gcl_dr(:,:,:,2,3)
    dzdzeta=gcl_dr(:,:,:,3,3)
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
    nablaxi=sqrt(dxidx**2+dxidy**2+dxidz**2)
    nablaeta=sqrt(detadx**2+detady**2+detadz**2)
    nablazeta=sqrt(dzetadx**2+dzetady**2+dzetadz**2)
    j=ny
    do k=1-overlap,nz_local+overlap
    do i=1-overlap,nx_local+overlap
      shocknormalx(i,k)=detadx(i,j,k)/nablaeta(i,j,k)
      shocknormaly(i,k)=detady(i,j,k)/nablaeta(i,j,k)
      shocknormalz(i,k)=detadz(i,j,k)/nablaeta(i,j,k)
      shockxtau(i,k)=wallnormalx(i,k)*shockv(i,k)
      shockytau(i,k)=wallnormaly(i,k)*shockv(i,k)
      shockztau(i,k)=wallnormalz(i,k)*shockv(i,k)
    if(modeltype==2.or.modeltype==4)then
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

 if(AnalysisType==3)then
   shocknormalx_steady=shocknormalx;shocknormaly_steady=shocknormaly;shocknormalz_steady=shocknormalz
   shockxtau_steady=shockxtau
 endif
end subroutine Calculate_Jaco

subroutine Calculate_Jaco_Implicit
  ! This is the subroutine that calculate the derivatives with respect to the shock Height
  ! This is used in the implicit method
  use SF_Constant,  only: ik,rk,overLAP
  use SF_CFD_Global,only: nx_local,nz_local,Ny,ModelType
  use MPI_GLOBAL,   only: MyID

  ! some arrays are defined in SF_CFD_Global
  use SF_CFD_Global,only: X_grid,Y_grid,Z_grid, &
                          dxdxi,dxdeta,dxdzeta,dxidx,dxidy,dxidz,nablaxi, &
                          dydxi,dydeta,dydzeta,detadx,detady,detadz,nablaeta, &
                          dzdxi,dzdeta,dzdzeta,dzetadx,dzetady,dzetadz,Jaco,nablazeta, &
                          WallSX,WallSY,WallSZ,WallSXdxi,WallSYdxi,WallSZdxi,&
                          WallSXdzeta,WallSYdzeta,WallSZdzeta,&
                          WallNormalX,WallNormalY,WallNormalZ,&
                          WallNormalXdxi,WallNormalYdxi,WallNormalZdxi,&
                          WallNormalXdzeta,WallNormalYdzeta,WallNormalZdzeta,&
                          ShockH,ShockHdxi,ShockHdzeta,ShockNormalX,ShockNormalY,ShockNormalZ,&
                          ShockV,ShockVdxi,ShockVdzeta,Heta,HetaDxi,HetaDeta,HetaDzeta,&
                          ShockXtau,ShockYtau,ShockZtau,dxidt,detadt,dzetadt,&
                          invJacodt,shockVN,ax_tau,ay_tau,az_tau,DxixJDH,DxiyJDH,DxizJDH,&
                          DetaxJDH,DetayJDH,DetazJDH,DzetaxJDH,DzetayJDH,DzetazJDH,DJDH,DetatDH,DetatJDH,&
                          DetaxJDHxi,  DetayJDHxi,  DetazJDHxi,  DetatJDHxi,DetatJDV,&
                          DetaxJDHzeta,DetayJDHzeta,DetazJDHzeta,DetatJDHzeta,&
                          DzetaxJDHxi,   DzetayJDHxi,   DzetazJDHxi,&
                          DxixJDHzeta, DxiyJDHzeta, DxizJDHzeta,DJDHxi,DJDHzeta
  ! some subroutines
  use MPI_GLOBAL,    only: Parallel_Exchange_Surface,Parallel_Exchange
  use OutputParaView,only: output_jacobian
  use FD5_Order,     only: Cal_Deri_SurfDxi_5th_ce,Cal_Deri_SurfDzeta_5th_ce,Cal_Deri_Deta_5th_ce
  implicit none
  ! local variables
  integer( kind = ik ) :: ic, jc, kc
  real( kind = rk ) :: temp,tempax,tempay,tempaz
  real( kind = rk ) :: X_tau,Y_tau,Z_tau
  real( kind = rk ) :: ShockXtaudxi,ShockYtaudxi,ShockZtaudxi
  real( kind = rk ) :: ShockXtaudzeta,ShockYtaudzeta,ShockZtaudzeta

  real( kind = rk ) :: xxiH,xetaH,xzetaH
  real( kind = rk ) :: yxiH,yetaH,yzetaH
  real( kind = rk ) :: zxiH,zetaH,zzetaH
  
  real( kind = rk ) :: xxiHxi,yxiHxi,zxiHxi
  real( kind = rk ) :: xzetaHzeta,yzetaHzeta,zzetaHzeta
  real( kind = rk ) :: xxitau,xetatau,xzetatau
  real( kind = rk ) :: yxitau,yetatau,yzetatau
  real( kind = rk ) :: zxitau,zetatau,zzetatau
  
    if(ModelType /= 1)then
    call Singular_Calculate_Jaco_Implicit
    return
  endif
  ! remeshing
    ! calculate the ShockHdxi and ShockHdzeta
    call Parallel_Exchange_Surface(ShockH)
    call Cal_Deri_SurfDxi_5th_ce(ShockHdxi,    ShockH)
    call Cal_Deri_SurfDzeta_5th_ce(ShockHdzeta,ShockH)
  
    call Parallel_Exchange_Surface(ShockV)
    call Cal_Deri_SurfDxi_5th_ce(ShockVdxi,    ShockV)
    call Cal_Deri_SurfDzeta_5th_ce(ShockVdzeta,ShockV)

  ! Here we do not use finite difference to calculate
  ! the dxdxi, dxdeta, dxdzeta, dydxi, dydeta, dydzeta
  ! dzdxi, dzdeta, dzdzeta, because we have already known
  ! the analytical expression of surface grid and the 
  ! mapping function.
  ! only the derivative with respect to shock height is
  ! calculated by finite difference.
  
    
  do kc = 1, nz_local
    do jc = 1, Ny
      do ic = 1, nx_local
        dxdxi(ic,jc,kc) = WallSXdxi(ic,kc) + (WallNormalXdxi(ic,kc)*ShockH(ic,kc) + &
                                            & WallNormalX(ic,kc)*ShockHdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalX(ic,kc) * ShockH(ic,kc) * HetaDxi(ic,jc,kc);

        xxitau =                             (WallNormalXdxi(ic,kc)*ShockV(ic,kc) + &
                                              & WallNormalX(ic,kc)*ShockVdxi(ic,kc)) * Heta(ic,jc,kc) &
                                              + WallNormalX(ic,kc) * ShockV(ic,kc) * HetaDxi(ic,jc,kc)

        xxiH = WallNormalXdxi(ic,kc) * Heta(ic,jc,kc) + WallNormalX(ic,kc) * HetaDxi(ic,jc,kc); 

        xxiHxi = WallNormalX(ic,kc) * Heta(ic,jc,kc);

        dydxi(ic,jc,kc) = WallSYdxi(ic,kc) + (WallNormalYdxi(ic,kc)*ShockH(ic,kc) + &
                                            & WallNormalY(ic,kc)*ShockHdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalY(ic,kc) * ShockH(ic,kc) * HetaDxi(ic,jc,kc);
        
        yxitau =                             (WallNormalYdxi(ic,kc)*ShockV(ic,kc) + &
                                            & WallNormalY(ic,kc)*ShockVdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalY(ic,kc) * ShockV(ic,kc) * HetaDxi(ic,jc,kc)
                                           
        yxiH = WallNormalYdxi(ic,kc) * Heta(ic,jc,kc) + WallNormalY(ic,kc) * HetaDxi(ic,jc,kc);

        yxiHxi = WallNormalY(ic,kc) * Heta(ic,jc,kc);
        
        dzdxi(ic,jc,kc) = WallSZdxi(ic,kc) + (WallNormalZdxi(ic,kc)*ShockH(ic,kc) + &
                                            & WallNormalZ(ic,kc)*ShockHdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalZ(ic,kc) * ShockH(ic,kc) * HetaDxi(ic,jc,kc);
        
        zxitau =                             (WallNormalZdxi(ic,kc)*ShockV(ic,kc) + &
                                            & WallNormalZ(ic,kc)*ShockVdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalZ(ic,kc) * ShockV(ic,kc) * HetaDxi(ic,jc,kc)

        zxiH = WallNormalZdxi(ic,kc) * Heta(ic,jc,kc) + WallNormalZ(ic,kc) * HetaDxi(ic,jc,kc);

        zxiHxi = WallNormalZ(ic,kc) * Heta(ic,jc,kc);
        
        dxdeta(ic,jc,kc) = WallNormalX(ic,kc) * ShockH(ic,kc) * HetaDeta(ic,jc,kc);
        dydeta(ic,jc,kc) = WallNormalY(ic,kc) * ShockH(ic,kc) * HetaDeta(ic,jc,kc);
        dzdeta(ic,jc,kc) = WallNormalZ(ic,kc) * ShockH(ic,kc) * HetaDeta(ic,jc,kc);

        xetaH = WallNormalX(ic,kc) * HetaDeta(ic,jc,kc);
        yetaH = WallNormalY(ic,kc) * HetaDeta(ic,jc,kc);
        zetaH = WallNormalZ(ic,kc) * HetaDeta(ic,jc,kc);

        xetatau = WallNormalX(ic,kc) * ShockV(ic,kc) * HetaDeta(ic,jc,kc);
        yetatau = WallNormalY(ic,kc) * ShockV(ic,kc) * HetaDeta(ic,jc,kc);
        zetatau = WallNormalZ(ic,kc) * ShockV(ic,kc) * HetaDeta(ic,jc,kc);

        dxdzeta(ic,jc,kc) = WallSXdzeta(ic,kc) + (WallNormalXdzeta(ic,kc)*ShockH(ic,kc) + &
                                                & WallNormalX(ic,kc)*ShockHdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                               + WallNormalX(ic,kc) * ShockH(ic,kc) * HetaDzeta(ic,jc,kc);
        
        xzetatau =                               (WallNormalXdzeta(ic,kc)*ShockV(ic,kc) + &
                                                & WallNormalX(ic,kc)*ShockVdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                               + WallNormalX(ic,kc) * ShockV(ic,kc) * HetaDzeta(ic,jc,kc);

        xzetaH = WallNormalXdzeta(ic,kc) * Heta(ic,jc,kc) + WallNormalX(ic,kc) * HetaDzeta(ic,jc,kc);

        xzetaHzeta = WallNormalX(ic,kc) * Heta(ic,jc,kc);

        dydzeta(ic,jc,kc) = WallSYdzeta(ic,kc) + (WallNormalYdzeta(ic,kc)*ShockH(ic,kc) + &
                                                & WallNormalY(ic,kc)*ShockHdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                               + WallNormalY(ic,kc) * ShockH(ic,kc) * HetaDzeta(ic,jc,kc);
        
        yzetatau =                              (WallNormalYdzeta(ic,kc)*ShockV(ic,kc) + &
                                                & WallNormalY(ic,kc)*ShockVdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                                + WallNormalY(ic,kc) * ShockV(ic,kc) * HetaDzeta(ic,jc,kc);

        yzetaH = WallNormalYdzeta(ic,kc) * Heta(ic,jc,kc) + WallNormalY(ic,kc) * HetaDzeta(ic,jc,kc);

        yzetaHzeta = WallNormalY(ic,kc) * Heta(ic,jc,kc);

        dzdzeta(ic,jc,kc) = WallSZdzeta(ic,kc) + (WallNormalZdzeta(ic,kc)*ShockH(ic,kc) + &
                                                & WallNormalZ(ic,kc)*ShockHdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                               + WallNormalZ(ic,kc) * ShockH(ic,kc) * HetaDzeta(ic,jc,kc);
        
        zzetatau =                              (WallNormalZdzeta(ic,kc)*ShockV(ic,kc) + &
                                                & WallNormalZ(ic,kc)*ShockVdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                                + WallNormalZ(ic,kc) * ShockV(ic,kc) * HetaDzeta(ic,jc,kc);

        zzetaH = WallNormalZdzeta(ic,kc) * Heta(ic,jc,kc) + WallNormalZ(ic,kc) * HetaDzeta(ic,jc,kc);

        zzetaHzeta = WallNormalZ(ic,kc) * Heta(ic,jc,kc);

        temp =    dxdxi(ic,jc,kc) * (  dydeta(ic,jc,kc)* dzdzeta(ic,jc,kc) - dzdeta(ic,jc,kc)* dydzeta(ic,jc,kc)) &
             & + dxdeta(ic,jc,kc) * ( dydzeta(ic,jc,kc)*   dzdxi(ic,jc,kc) -  dydxi(ic,jc,kc)* dzdzeta(ic,jc,kc)) &
             & +dxdzeta(ic,jc,kc) * (   dydxi(ic,jc,kc) * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*   dzdxi(ic,jc,kc))

        Jaco(ic,jc,kc)= 1.d0/temp;          

          dxidx(ic,jc,kc)=  Jaco(ic,jc,kc) * (dydeta(ic,jc,kc)*dzdzeta(ic,jc,kc) - dydzeta(ic,jc,kc)* dzdeta(ic,jc,kc));
          dxidy(ic,jc,kc)= -Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dzdzeta(ic,jc,kc) -  dzdeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
          dxidz(ic,jc,kc)=  Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dydzeta(ic,jc,kc) -  dydeta(ic,jc,kc)*dxdzeta(ic,jc,kc)); 
         detadx(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dydzeta(ic,jc,kc));  
         detady(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
         detadz(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dydzeta(ic,jc,kc) -   dydxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
        dzetadx(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dydeta(ic,jc,kc));  
        dzetady(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dxdeta(ic,jc,kc));
        dzetadz(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dydeta(ic,jc,kc) -   dydxi(ic,jc,kc)* dxdeta(ic,jc,kc));

          nablaxi(ic,jc,kc)=sqrt(  dxidx(ic,jc,kc) *  dxidx(ic,jc,kc) &
                               &+  dxidy(ic,jc,kc) *  dxidy(ic,jc,kc) &
                               &+  dxidz(ic,jc,kc) *  dxidz(ic,jc,kc))

         nablaeta(ic,jc,kc)=sqrt( detadx(ic,jc,kc) * detadx(ic,jc,kc) &
                               &+ detady(ic,jc,kc) * detady(ic,jc,kc) &
                               &+ detadz(ic,jc,kc) * detadz(ic,jc,kc))

        nablazeta(ic,jc,kc)=sqrt(dzetadx(ic,jc,kc) *dzetadx(ic,jc,kc) &
                               &+dzetady(ic,jc,kc) *dzetady(ic,jc,kc) &
                               &+dzetadz(ic,jc,kc) *dzetadz(ic,jc,kc))

        ! d(1/J)/dt = d(temp)/dt 
        invJacodt(ic,jc,kc) = & 
             &    xxitau * (  dydeta(ic,jc,kc)* dzdzeta(ic,jc,kc) - dzdeta(ic,jc,kc)* dydzeta(ic,jc,kc)) &
             & + xetatau * ( dydzeta(ic,jc,kc)*   dzdxi(ic,jc,kc) -  dydxi(ic,jc,kc)* dzdzeta(ic,jc,kc)) &
             & +xzetatau * (   dydxi(ic,jc,kc) * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*   dzdxi(ic,jc,kc)) &
             & +  dxdxi(ic,jc,kc) * (  yetatau * dzdzeta(ic,jc,kc) - zetatau* dydzeta(ic,jc,kc)) &
             & + dxdeta(ic,jc,kc) * (  yzetatau*   dzdxi(ic,jc,kc) -  yxitau* dzdzeta(ic,jc,kc)) &
             & +dxdzeta(ic,jc,kc) * (   yxitau *  dzdeta(ic,jc,kc) - yetatau*   dzdxi(ic,jc,kc)) &
             & +  dxdxi(ic,jc,kc) * ( dydeta(ic,jc,kc)* zzetatau - dzdeta(ic,jc,kc)* yzetatau) &
             & + dxdeta(ic,jc,kc) * (dydzeta(ic,jc,kc)*   zxitau -  dydxi(ic,jc,kc)* zzetatau) &
             & +dxdzeta(ic,jc,kc) * (  dydxi(ic,jc,kc)*  zetatau - dydeta(ic,jc,kc)*   zxitau)     
        
        ! This part calculate the   d(xix/J)/dH,   d(xiy/J)/dH,   d(xiz/J)/dH
        !                          d(etax/J)/dH,  d(etay/J)/dH,  d(etaz/J)/dH
        !                         d(zetax/J)/dH, d(zetay/J)/dH, d(zetaz/J)/dH 
        !dxidx(ic,jc,kc)=  Jaco(ic,jc,kc) * (dydeta(ic,jc,kc)*dzdzeta(ic,jc,kc) - dydzeta(ic,jc,kc)* dzdeta(ic,jc,kc));
         DxixJDH(ic,jc,kc) = (  yetaH*dzdzeta(ic,jc,kc) +  dydeta(ic,jc,kc)*  zzetaH &
                           -   yzetaH* dzdeta(ic,jc,kc) - dydzeta(ic,jc,kc)*   zetaH)
        
        !dxidy(ic,jc,kc)= -Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dzdzeta(ic,jc,kc) -  dzdeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
         DxiyJDH(ic,jc,kc) =-(  xetaH*dzdzeta(ic,jc,kc) +  dxdeta(ic,jc,kc)*  zzetaH &
                           -    zetaH*dxdzeta(ic,jc,kc) -  dzdeta(ic,jc,kc)*  xzetaH)
        
        !dxidz(ic,jc,kc)=  Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dydzeta(ic,jc,kc) -  dydeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
         DxizJDH(ic,jc,kc) = (  xetaH*dydzeta(ic,jc,kc) +  dxdeta(ic,jc,kc)*  yzetaH &
                           -    yetaH*dxdzeta(ic,jc,kc) -  dydeta(ic,jc,kc)*  xzetaH)
        
        !detadx(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dydzeta(ic,jc,kc));
        DetaxJDH(ic,jc,kc) =-(   yxiH*dzdzeta(ic,jc,kc) +   dydxi(ic,jc,kc)*  zzetaH &
                           -     zxiH*dydzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*  yzetaH)
        
        !detady(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
        DetayJDH(ic,jc,kc) = (   xxiH*dzdzeta(ic,jc,kc) +   dxdxi(ic,jc,kc)*  zzetaH &
                           -     zxiH*dxdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*  xzetaH)
        
        !detadz(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dydzeta(ic,jc,kc) -   dydxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
        DetazJDH(ic,jc,kc) =-(   xxiH*dydzeta(ic,jc,kc) +   dxdxi(ic,jc,kc)*  yzetaH &
                           -     yxiH*dxdzeta(ic,jc,kc) -   dydxi(ic,jc,kc)*  xzetaH)
       
       !dzetadx(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dydeta(ic,jc,kc));
       DzetaxJDH(ic,jc,kc) = (   yxiH* dzdeta(ic,jc,kc) +   dydxi(ic,jc,kc)*   zetaH &
                           -     zxiH* dydeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*   yetaH)
       
       !dzetady(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dxdeta(ic,jc,kc));
       DzetayJDH(ic,jc,kc) =-(   xxiH* dzdeta(ic,jc,kc) +   dxdxi(ic,jc,kc)*   zetaH &
                           -     zxiH* dxdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*   xetaH) 
       
       !dzetadz(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dydeta(ic,jc,kc) -   dydxi(ic,jc,kc)* dxdeta(ic,jc,kc));
       DzetazJDH(ic,jc,kc) = (   xxiH* dydeta(ic,jc,kc) +   dxdxi(ic,jc,kc)*   yetaH &
                           -     yxiH* dxdeta(ic,jc,kc) -   dydxi(ic,jc,kc)*   xetaH)
            
            ! J = 1/temp, DJ/DH = -Dtemp/DH/(temp*temp)
            !             DJ/DHxi = -Dtemp/DHxi/(temp*temp)
            !             DJ/DHzeta = -Dtemp/DHzeta/(temp*temp)
            DJDH(ic,jc,kc) = xxiH * (  dydeta(ic,jc,kc)* dzdzeta(ic,jc,kc) - dzdeta(ic,jc,kc)* dydzeta(ic,jc,kc)) &
                        & + xetaH * ( dydzeta(ic,jc,kc)*   dzdxi(ic,jc,kc) -  dydxi(ic,jc,kc)* dzdzeta(ic,jc,kc)) &
                        & +xzetaH * (   dydxi(ic,jc,kc) * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*   dzdxi(ic,jc,kc)) &
                        & +  dxdxi(ic,jc,kc) * (  yetaH* dzdzeta(ic,jc,kc) - zetaH* dydzeta(ic,jc,kc)) &
                        & + dxdeta(ic,jc,kc) * ( yzetaH*   dzdxi(ic,jc,kc) -  yxiH* dzdzeta(ic,jc,kc)) &
                        & +dxdzeta(ic,jc,kc) * (   yxiH * dzdeta(ic,jc,kc) - yetaH*   dzdxi(ic,jc,kc)) &
                        & +  dxdxi(ic,jc,kc) * (  dydeta(ic,jc,kc)* zzetaH - dzdeta(ic,jc,kc)* yzetaH) &
                        & + dxdeta(ic,jc,kc) * ( dydzeta(ic,jc,kc)*   zxiH -  dydxi(ic,jc,kc)* zzetaH) &
                        & +dxdzeta(ic,jc,kc) * (   dydxi(ic,jc,kc) * zetaH - dydeta(ic,jc,kc)*   zxiH)
            
            DJDH(ic,jc,kc) = - DJDH(ic,jc,kc) / (temp * temp);

            DJDHxi(ic,jc,kc) = xxiHxi * (  dydeta(ic,jc,kc)* dzdzeta(ic,jc,kc) - dzdeta(ic,jc,kc)* dydzeta(ic,jc,kc)) &
                          & + dxdeta(ic,jc,kc) * ( dydzeta(ic,jc,kc)*  zxiHxi -  yxiHxi* dzdzeta(ic,jc,kc)) &
                          & +dxdzeta(ic,jc,kc) * (   yxiHxi * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*   zxiHxi)
            
            DJDHxi(ic,jc,kc) = - DJDHxi(ic,jc,kc) / (temp * temp);

            DJDHzeta(ic,jc,kc) = dxdxi(ic,jc,kc) * (  dydeta(ic,jc,kc)* zzetaHzeta - dzdeta(ic,jc,kc)* yzetaHzeta) &
                          & +  dxdeta(ic,jc,kc) * ( yzetaHzeta *   dzdxi(ic,jc,kc) -  dydxi(ic,jc,kc)* zzetaHzeta) &
                          & +xzetaHzeta * ( dydxi(ic,jc,kc) * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*dzdxi(ic,jc,kc)) 
            
            DJDHzeta(ic,jc,kc) = - DJDHzeta(ic,jc,kc) / (temp * temp);

            X_tau = WallNormalX(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);
            Y_tau = WallNormalY(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);
            Z_tau = WallNormalZ(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);

            !
            detadt(ic,jc,kc) = -(detadx(ic,jc,kc)*X_tau + detady(ic,jc,kc)*Y_tau + detadz(ic,jc,kc)*Z_tau);

            DetatJDH(ic,jc,kc) = -(DetaxJDH(ic,jc,kc)*X_tau + DetayJDH(ic,jc,kc)*Y_tau + DetazJDH(ic,jc,kc)*Z_tau);

            DetatJDV(ic,jc,kc) = -(detadx(ic,jc,kc) * WallNormalX(ic,kc) * Heta(ic,jc,kc) +&
                                 & detady(ic,jc,kc) * WallNormalY(ic,kc) * Heta(ic,jc,kc) +&
                                 & detadz(ic,jc,kc) * WallNormalZ(ic,kc) * Heta(ic,jc,kc))/jaco(ic,jc,kc);

           !dxidx(ic,jc,kc)=  Jaco(ic,jc,kc) * (dydeta(ic,jc,kc)*dzdzeta(ic,jc,kc) - dydzeta(ic,jc,kc)* dzdeta(ic,jc,kc));
           !dxidy(ic,jc,kc)= -Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dzdzeta(ic,jc,kc) -  dzdeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
           !dxidz(ic,jc,kc)=  Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dydzeta(ic,jc,kc) -  dydeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
            DxixJDHzeta(ic,jc,kc) = ( dydeta(ic,jc,kc)*zzetaHzeta - yzetaHzeta* dzdeta(ic,jc,kc) )

            DxiyJDHzeta(ic,jc,kc) =-( dxdeta(ic,jc,kc)*zzetaHzeta -  dzdeta(ic,jc,kc)*xzetaHzeta )

            DxizJDHzeta(ic,jc,kc) = ( dxdeta(ic,jc,kc)*yzetaHzeta -  dydeta(ic,jc,kc)*xzetaHzeta )

           !detadx(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dydzeta(ic,jc,kc));
           !detady(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
           !detadz(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dydzeta(ic,jc,kc) -   dydxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
              DetaxJDHxi(ic,jc,kc) =-(   yxiHxi * dzdzeta(ic,jc,kc) - zxiHxi * dydzeta(ic,jc,kc))
            DetaxJDHzeta(ic,jc,kc) =-(   dydxi(ic,jc,kc)*  zzetaHzeta - dzdxi(ic,jc,kc) * yzetaHzeta)
            
              DetayJDHxi(ic,jc,kc) = (   xxiHxi * dzdzeta(ic,jc,kc) - zxiHxi * dxdzeta(ic,jc,kc))
            DetayJDHzeta(ic,jc,kc) = (   dxdxi(ic,jc,kc)*  zzetaHzeta - dzdxi(ic,jc,kc) * xzetaHzeta)
            
              DetazJDHxi(ic,jc,kc) =-(   xxiHxi * dydzeta(ic,jc,kc) - yxiHxi * dxdzeta(ic,jc,kc))
            DetazJDHzeta(ic,jc,kc) =-(   dxdxi(ic,jc,kc)*  yzetaHzeta - dydxi(ic,jc,kc) * xzetaHzeta)
           
           !dzetadx(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dydeta(ic,jc,kc));
           !dzetady(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dxdeta(ic,jc,kc));
           !dzetadz(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dydeta(ic,jc,kc) -   dydxi(ic,jc,kc)* dxdeta(ic,jc,kc));
              DzetaxJDHxi(ic,jc,kc) = (   yxiHxi * dzdeta(ic,jc,kc) - zxiHxi * dydeta(ic,jc,kc))

              DzetayJDHxi(ic,jc,kc) =-(   xxiHxi * dzdeta(ic,jc,kc) + zxiHxi * dxdeta(ic,jc,kc))
            
              DzetazJDHxi(ic,jc,kc) = (   xxiHxi * dydeta(ic,jc,kc) + yxiHxi * dxdeta(ic,jc,kc))
           
           !etat related variables 
              DetatJDHxi(ic,jc,kc) = -(  DetaxJDHxi(ic,jc,kc)*X_tau +   DetayJDHxi(ic,jc,kc)*Y_tau +   DetazJDHxi(ic, &
      & jc,kc)*Z_tau);

            DetatJDHzeta(ic,jc,kc) = -(DetaxJDHzeta(ic,jc,kc)*X_tau + DetayJDHzeta(ic,jc,kc)*Y_tau + DetazJDHzeta(ic, &
      & jc,kc)*Z_tau);

           !Then the etat related variables with respect to V and Vxi, Vzeta
           ! Vxi and Vzeta term are only appear at the shock boundary conditions
          
      end do
    end do
  end do
! calculate the Shock Normal directions
  ! only along the jc = Ny surface
  jc = Ny
  do kc = 1, nz_local
    do ic = 1, nx_local
      ShockNormalX(ic,kc) = detadx(ic,jc,kc) / nablaeta(ic,jc,kc)
      ShockNormalY(ic,kc) = detady(ic,jc,kc) / nablaeta(ic,jc,kc)
      ShockNormalZ(ic,kc) = detadz(ic,jc,kc) / nablaeta(ic,jc,kc)
    enddo
  enddo

  do kc = 1,nz_local
    do ic = 1,nx_local
      do jc = 1,Ny
       X_tau = WallNormalX(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);
       Y_tau = WallNormalY(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);
       Z_tau = WallNormalZ(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);

        dxidt(ic,jc,kc) =  -(  dxidx(ic,jc,kc)*X_tau +  dxidy(ic,jc,kc)*Y_tau +  dxidz(ic,jc,kc)*Z_tau);
         !dxidt(ic,jc,kc) =   0.d0;

        detadt(ic,jc,kc) =  -( detadx(ic,jc,kc)*X_tau + detady(ic,jc,kc)*Y_tau + detadz(ic,jc,kc)*Z_tau);

        dzetadt(ic,jc,kc) =  -(dzetadx(ic,jc,kc)*X_tau +dzetady(ic,jc,kc)*Y_tau +dzetadz(ic,jc,kc)*Z_tau);
       !dzetadt(ic,jc,kc) =   0.d0;
       
       !detadt_invJ(ic,jc,kc) = detadt(ic,jc,kc)/Jaco(ic,jc,kc);
      enddo
      ShockXtau(ic,kc) = WallNormalX(ic,kc) * ShockV(ic,kc)
      ShockYtau(ic,kc) = WallNormalY(ic,kc) * ShockV(ic,kc)
      ShockZtau(ic,kc) = WallNormalZ(ic,kc) * ShockV(ic,kc)
    enddo
  enddo

  jc = Ny
   do ic = 1,nx_local
    do kc = 1,nz_local
      ShockXtaudxi = WallNormalXdxi(ic,kc) * ShockV(ic,kc) + WallNormalX(ic,kc) * ShockVdxi(ic,kc)
      ShockYtaudxi = WallNormalYdxi(ic,kc) * ShockV(ic,kc) + WallNormalY(ic,kc) * ShockVdxi(ic,kc)
      ShockZtaudxi = WallNormalZdxi(ic,kc) * ShockV(ic,kc) + WallNormalZ(ic,kc) * ShockVdxi(ic,kc)

      ShockXtaudzeta = WallNormalX(ic,kc) * ShockVdzeta(ic,kc)
      ShockYtaudzeta = WallNormalY(ic,kc) * ShockVdzeta(ic,kc)
      ShockZtaudzeta = WallNormalZ(ic,kc) * ShockVdzeta(ic,kc)

      tempax = ShockYtaudzeta*dzdxi(ic,jc,kc) + ShockZtaudxi*dydzeta(ic,jc,kc) - &
             & ShockYtaudxi  *dzdzeta(ic,jc,kc) - ShockZtaudzeta*dydxi(ic,jc,kc)
      
      tempay = ShockXtaudxi  *dzdzeta(ic,jc,kc) + ShockZtaudzeta*dxdxi(ic,jc,kc) - &
             & ShockXtaudzeta*dzdxi(ic,jc,kc) - ShockZtaudxi*dxdzeta(ic,jc,kc)        
      
      tempaz = ShockXtaudzeta*dydxi(ic,jc,kc) + ShockYtaudxi*dxdzeta(ic,jc,kc) - &
             & ShockXtaudxi*dydzeta(ic,jc,kc) - ShockYtaudzeta*dxdxi(ic,jc,kc)         

     shockVN(ic,kc) = -detadt(ic,jc,kc)       /nablaeta(ic,jc,kc);
      ax_tau(ic,kc) =    Jaco(ic,jc,kc)*tempax/nablaeta(ic,jc,kc);
      ay_tau(ic,kc) =    Jaco(ic,jc,kc)*tempay/nablaeta(ic,jc,kc);        
      az_tau(ic,kc) =    Jaco(ic,jc,kc)*tempaz/nablaeta(ic,jc,kc);
    enddo
   enddo


! We need to check the Jacobian to see if every thing is correct
!#ifdef DEBUG
!  if(MyID == 0) then
!    write(*,*)"You are debugging the Jacobian"
!    write(*,*)"Output the Jacobian info for testing"
!  endif
!  ! We need to output the Jacobian to see if every thing is correct
!  call output_jacobian
!#endif

end subroutine Calculate_Jaco_Implicit

subroutine Singular_Calculate_Jaco
 call Calculate_Jaco
end subroutine Singular_Calculate_Jaco
    
subroutine Singular_Calculate_Jaco_Implicit
  ! This is the subroutine that calculate the derivatives with respect to the shock Height
  ! This is used in the implicit method
  use SF_Constant,  only: ik,rk,overLAP
  use SF_CFD_Global,only: nx_local,nz_local,Ny
  use MPI_GLOBAL,   only: MyID

  ! some arrays are defined in SF_CFD_Global
  use SF_CFD_Global,only: X_grid,Y_grid,Z_grid, &
                          dxdxi,dxdeta,dxdzeta,dxidx,dxidy,dxidz,nablaxi, &
                          dydxi,dydeta,dydzeta,detadx,detady,detadz,nablaeta, &
                          dzdxi,dzdeta,dzdzeta,dzetadx,dzetady,dzetadz,Jaco,nablazeta, &
                          WallSX,WallSY,WallSZ,WallSXdxi,WallSYdxi,WallSZdxi,&
                          WallSXdzeta,WallSYdzeta,WallSZdzeta,&
                          WallNormalX,WallNormalY,WallNormalZ,&
                          WallNormalXdxi,WallNormalYdxi,WallNormalZdxi,&
                          WallNormalXdzeta,WallNormalYdzeta,WallNormalZdzeta,&
                          ShockH,ShockHdxi,ShockHdzeta,ShockNormalX,ShockNormalY,ShockNormalZ,&
                          ShockV,ShockVdxi,ShockVdzeta,Heta,HetaDxi,HetaDeta,HetaDzeta,&
                          ShockXtau,ShockYtau,ShockZtau,dxidt,detadt,dzetadt,&
                          invJacodt,shockVN,ax_tau,ay_tau,az_tau,DxixJDH,DxiyJDH,DxizJDH,&
                          DetaxJDH,DetayJDH,DetazJDH,DzetaxJDH,DzetayJDH,DzetazJDH,DJDH,DetatDH,DetatJDH,&
                          DetaxJDHxi,  DetayJDHxi,  DetazJDHxi,  DetatJDHxi,DetatJDV,&
                          DetaxJDHzeta,DetayJDHzeta,DetazJDHzeta,DetatJDHzeta,&
                          DzetaxJDHxi,   DzetayJDHxi,   DzetazJDHxi,&
                          DxixJDHzeta, DxiyJDHzeta, DxizJDHzeta,DJDHxi,DJDHzeta,&
                          ShockNormalX_steady,ShockNormalY_steady,ShockNormalZ_steady,AnalysisType,shockXtau_steady
 
  ! some subroutines
  use OutputParaView,only: output_jacobian
  use FD5_Order,     only: Cal_Deri_SurfDxi_5th_ce,Cal_Deri_SurfDzeta_5th_ce,Cal_Deri_Deta_5th_ce
  implicit none
  ! local variables
  integer( kind = ik ) :: ic, jc, kc
  real( kind = rk ) :: temp,tempax,tempay,tempaz
  real( kind = rk ) :: X_tau,Y_tau,Z_tau
  real( kind = rk ) :: ShockXtaudxi,ShockYtaudxi,ShockZtaudxi
  real( kind = rk ) :: ShockXtaudzeta,ShockYtaudzeta,ShockZtaudzeta

  real( kind = rk ) :: xxiH,xetaH,xzetaH
  real( kind = rk ) :: yxiH,yetaH,yzetaH
  real( kind = rk ) :: zxiH,zetaH,zzetaH
  
  real( kind = rk ) :: xxiHxi,yxiHxi,zxiHxi
  real( kind = rk ) :: xzetaHzeta,yzetaHzeta,zzetaHzeta
  real( kind = rk ) :: xxitau,xetatau,xzetatau
  real( kind = rk ) :: yxitau,yetatau,yzetatau
  real( kind = rk ) :: zxitau,zetatau,zzetatau
  
    ! remeshing
    ! calculate the ShockHdxi and ShockHdzeta
call sf_halo_surface(ShockH,nx_local,nz_local,overlap,1)
  call Cal_Deri_SurfDxi_5th_ce(ShockHdxi,    ShockH)
  call Cal_Deri_SurfDzeta_5th_ce(ShockHdzeta,ShockH)
  
  
call sf_halo_surface(ShockV,nx_local,nz_local,overlap,1)
  call Cal_Deri_SurfDxi_5th_ce(ShockVdxi,    ShockV)
  call Cal_Deri_SurfDzeta_5th_ce(ShockVdzeta,ShockV)
  

  ! Here we do not use finite difference to calculate
  ! the dxdxi, dxdeta, dxdzeta, dydxi, dydeta, dydzeta
  ! dzdxi, dzdeta, dzdzeta, because we have already known
  ! the analytical expression of surface grid and the 
  ! mapping function.
  ! only the derivative with respect to shock height is
  ! calculated by finite difference.
  
    
  do kc = 1, nz_local
    do jc = 1, Ny
      do ic = 1, nx_local
        dxdxi(ic,jc,kc) = WallSXdxi(ic,kc) + (WallNormalXdxi(ic,kc)*ShockH(ic,kc) + &
                                            & WallNormalX(ic,kc)*ShockHdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalX(ic,kc) * ShockH(ic,kc) * HetaDxi(ic,jc,kc);

        xxitau =                             (WallNormalXdxi(ic,kc)*ShockV(ic,kc) + &
                                              & WallNormalX(ic,kc)*ShockVdxi(ic,kc)) * Heta(ic,jc,kc) &
                                              + WallNormalX(ic,kc) * ShockV(ic,kc) * HetaDxi(ic,jc,kc)

        xxiH = WallNormalXdxi(ic,kc) * Heta(ic,jc,kc) + WallNormalX(ic,kc) * HetaDxi(ic,jc,kc); 

        xxiHxi = WallNormalX(ic,kc) * Heta(ic,jc,kc);

        dydxi(ic,jc,kc) = WallSYdxi(ic,kc) + (WallNormalYdxi(ic,kc)*ShockH(ic,kc) + &
                                            & WallNormalY(ic,kc)*ShockHdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalY(ic,kc) * ShockH(ic,kc) * HetaDxi(ic,jc,kc);
        
        yxitau =                             (WallNormalYdxi(ic,kc)*ShockV(ic,kc) + &
                                            & WallNormalY(ic,kc)*ShockVdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalY(ic,kc) * ShockV(ic,kc) * HetaDxi(ic,jc,kc)
                                           
        yxiH = WallNormalYdxi(ic,kc) * Heta(ic,jc,kc) + WallNormalY(ic,kc) * HetaDxi(ic,jc,kc);

        yxiHxi = WallNormalY(ic,kc) * Heta(ic,jc,kc);
        
        dzdxi(ic,jc,kc) = WallSZdxi(ic,kc) + (WallNormalZdxi(ic,kc)*ShockH(ic,kc) + &
                                            & WallNormalZ(ic,kc)*ShockHdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalZ(ic,kc) * ShockH(ic,kc) * HetaDxi(ic,jc,kc);
        
        zxitau =                             (WallNormalZdxi(ic,kc)*ShockV(ic,kc) + &
                                            & WallNormalZ(ic,kc)*ShockVdxi(ic,kc)) * Heta(ic,jc,kc) &
                                           + WallNormalZ(ic,kc) * ShockV(ic,kc) * HetaDxi(ic,jc,kc)

        zxiH = WallNormalZdxi(ic,kc) * Heta(ic,jc,kc) + WallNormalZ(ic,kc) * HetaDxi(ic,jc,kc);

        zxiHxi = WallNormalZ(ic,kc) * Heta(ic,jc,kc);
        
        dxdeta(ic,jc,kc) = WallNormalX(ic,kc) * ShockH(ic,kc) * HetaDeta(ic,jc,kc);
        dydeta(ic,jc,kc) = WallNormalY(ic,kc) * ShockH(ic,kc) * HetaDeta(ic,jc,kc);
        dzdeta(ic,jc,kc) = WallNormalZ(ic,kc) * ShockH(ic,kc) * HetaDeta(ic,jc,kc);

        xetaH = WallNormalX(ic,kc) * HetaDeta(ic,jc,kc);
        yetaH = WallNormalY(ic,kc) * HetaDeta(ic,jc,kc);
        zetaH = WallNormalZ(ic,kc) * HetaDeta(ic,jc,kc);

        xetatau = WallNormalX(ic,kc) * ShockV(ic,kc) * HetaDeta(ic,jc,kc);
        yetatau = WallNormalY(ic,kc) * ShockV(ic,kc) * HetaDeta(ic,jc,kc);
        zetatau = WallNormalZ(ic,kc) * ShockV(ic,kc) * HetaDeta(ic,jc,kc);

        dxdzeta(ic,jc,kc) = WallSXdzeta(ic,kc) + (WallNormalXdzeta(ic,kc)*ShockH(ic,kc) + &
                                                & WallNormalX(ic,kc)*ShockHdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                               + WallNormalX(ic,kc) * ShockH(ic,kc) * HetaDzeta(ic,jc,kc);
        
        xzetatau =                               (WallNormalXdzeta(ic,kc)*ShockV(ic,kc) + &
                                                & WallNormalX(ic,kc)*ShockVdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                               + WallNormalX(ic,kc) * ShockV(ic,kc) * HetaDzeta(ic,jc,kc);

        xzetaH = WallNormalXdzeta(ic,kc) * Heta(ic,jc,kc) + WallNormalX(ic,kc) * HetaDzeta(ic,jc,kc);

        xzetaHzeta = WallNormalX(ic,kc) * Heta(ic,jc,kc);

        dydzeta(ic,jc,kc) = WallSYdzeta(ic,kc) + (WallNormalYdzeta(ic,kc)*ShockH(ic,kc) + &
                                                & WallNormalY(ic,kc)*ShockHdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                               + WallNormalY(ic,kc) * ShockH(ic,kc) * HetaDzeta(ic,jc,kc);
        
        yzetatau =                              (WallNormalYdzeta(ic,kc)*ShockV(ic,kc) + &
                                                & WallNormalY(ic,kc)*ShockVdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                                + WallNormalY(ic,kc) * ShockV(ic,kc) * HetaDzeta(ic,jc,kc);

        yzetaH = WallNormalYdzeta(ic,kc) * Heta(ic,jc,kc) + WallNormalY(ic,kc) * HetaDzeta(ic,jc,kc);

        yzetaHzeta = WallNormalY(ic,kc) * Heta(ic,jc,kc);

        dzdzeta(ic,jc,kc) = WallSZdzeta(ic,kc) + (WallNormalZdzeta(ic,kc)*ShockH(ic,kc) + &
                                                & WallNormalZ(ic,kc)*ShockHdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                               + WallNormalZ(ic,kc) * ShockH(ic,kc) * HetaDzeta(ic,jc,kc);
        
        zzetatau =                              (WallNormalZdzeta(ic,kc)*ShockV(ic,kc) + &
                                                & WallNormalZ(ic,kc)*ShockVdzeta(ic,kc)) * Heta(ic,jc,kc) &
                                                + WallNormalZ(ic,kc) * ShockV(ic,kc) * HetaDzeta(ic,jc,kc);

        zzetaH = WallNormalZdzeta(ic,kc) * Heta(ic,jc,kc) + WallNormalZ(ic,kc) * HetaDzeta(ic,jc,kc);

        zzetaHzeta = WallNormalZ(ic,kc) * Heta(ic,jc,kc);

        temp =    dxdxi(ic,jc,kc) * (  dydeta(ic,jc,kc)* dzdzeta(ic,jc,kc) - dzdeta(ic,jc,kc)* dydzeta(ic,jc,kc)) &
             & + dxdeta(ic,jc,kc) * ( dydzeta(ic,jc,kc)*   dzdxi(ic,jc,kc) -  dydxi(ic,jc,kc)* dzdzeta(ic,jc,kc)) &
             & +dxdzeta(ic,jc,kc) * (   dydxi(ic,jc,kc) * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*   dzdxi(ic,jc,kc))

        Jaco(ic,jc,kc)= 1.d0/temp;          

          dxidx(ic,jc,kc)=  Jaco(ic,jc,kc) * (dydeta(ic,jc,kc)*dzdzeta(ic,jc,kc) - dydzeta(ic,jc,kc)* dzdeta(ic,jc,kc));
          dxidy(ic,jc,kc)= -Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dzdzeta(ic,jc,kc) -  dzdeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
          dxidz(ic,jc,kc)=  Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dydzeta(ic,jc,kc) -  dydeta(ic,jc,kc)*dxdzeta(ic,jc,kc)); 
         detadx(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dydzeta(ic,jc,kc));  
         detady(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
         detadz(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dydzeta(ic,jc,kc) -   dydxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
        dzetadx(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dydeta(ic,jc,kc));  
        dzetady(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dxdeta(ic,jc,kc));
        dzetadz(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dydeta(ic,jc,kc) -   dydxi(ic,jc,kc)* dxdeta(ic,jc,kc));

          nablaxi(ic,jc,kc)=sqrt(  dxidx(ic,jc,kc) *  dxidx(ic,jc,kc) &
                               &+  dxidy(ic,jc,kc) *  dxidy(ic,jc,kc) &
                               &+  dxidz(ic,jc,kc) *  dxidz(ic,jc,kc))

         nablaeta(ic,jc,kc)=sqrt( detadx(ic,jc,kc) * detadx(ic,jc,kc) &
                               &+ detady(ic,jc,kc) * detady(ic,jc,kc) &
                               &+ detadz(ic,jc,kc) * detadz(ic,jc,kc))

        nablazeta(ic,jc,kc)=sqrt(dzetadx(ic,jc,kc) *dzetadx(ic,jc,kc) &
                               &+dzetady(ic,jc,kc) *dzetady(ic,jc,kc) &
                               &+dzetadz(ic,jc,kc) *dzetadz(ic,jc,kc))

        ! d(1/J)/dt = d(temp)/dt 
        invJacodt(ic,jc,kc) = & 
             &    xxitau * (  dydeta(ic,jc,kc)* dzdzeta(ic,jc,kc) - dzdeta(ic,jc,kc)* dydzeta(ic,jc,kc)) &
             & + xetatau * ( dydzeta(ic,jc,kc)*   dzdxi(ic,jc,kc) -  dydxi(ic,jc,kc)* dzdzeta(ic,jc,kc)) &
             & +xzetatau * (   dydxi(ic,jc,kc) * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*   dzdxi(ic,jc,kc)) &
             & +  dxdxi(ic,jc,kc) * (  yetatau * dzdzeta(ic,jc,kc) - zetatau* dydzeta(ic,jc,kc)) &
             & + dxdeta(ic,jc,kc) * (  yzetatau*   dzdxi(ic,jc,kc) -  yxitau* dzdzeta(ic,jc,kc)) &
             & +dxdzeta(ic,jc,kc) * (   yxitau *  dzdeta(ic,jc,kc) - yetatau*   dzdxi(ic,jc,kc)) &
             & +  dxdxi(ic,jc,kc) * ( dydeta(ic,jc,kc)* zzetatau - dzdeta(ic,jc,kc)* yzetatau) &
             & + dxdeta(ic,jc,kc) * (dydzeta(ic,jc,kc)*   zxitau -  dydxi(ic,jc,kc)* zzetatau) &
             & +dxdzeta(ic,jc,kc) * (  dydxi(ic,jc,kc)*  zetatau - dydeta(ic,jc,kc)*   zxitau)     
        
        ! This part calculate the   d(xix/J)/dH,   d(xiy/J)/dH,   d(xiz/J)/dH
        !                          d(etax/J)/dH,  d(etay/J)/dH,  d(etaz/J)/dH
        !                         d(zetax/J)/dH, d(zetay/J)/dH, d(zetaz/J)/dH 
        !dxidx(ic,jc,kc)=  Jaco(ic,jc,kc) * (dydeta(ic,jc,kc)*dzdzeta(ic,jc,kc) - dydzeta(ic,jc,kc)* dzdeta(ic,jc,kc));
         DxixJDH(ic,jc,kc) = (  yetaH*dzdzeta(ic,jc,kc) +  dydeta(ic,jc,kc)*  zzetaH &
                           -   yzetaH* dzdeta(ic,jc,kc) - dydzeta(ic,jc,kc)*   zetaH)
        
        !dxidy(ic,jc,kc)= -Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dzdzeta(ic,jc,kc) -  dzdeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
         DxiyJDH(ic,jc,kc) =-(  xetaH*dzdzeta(ic,jc,kc) +  dxdeta(ic,jc,kc)*  zzetaH &
                           -    zetaH*dxdzeta(ic,jc,kc) -  dzdeta(ic,jc,kc)*  xzetaH)
        
        !dxidz(ic,jc,kc)=  Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dydzeta(ic,jc,kc) -  dydeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
         DxizJDH(ic,jc,kc) = (  xetaH*dydzeta(ic,jc,kc) +  dxdeta(ic,jc,kc)*  yzetaH &
                           -    yetaH*dxdzeta(ic,jc,kc) -  dydeta(ic,jc,kc)*  xzetaH)
        
        !detadx(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dydzeta(ic,jc,kc));
        DetaxJDH(ic,jc,kc) =-(   yxiH*dzdzeta(ic,jc,kc) +   dydxi(ic,jc,kc)*  zzetaH &
                           -     zxiH*dydzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*  yzetaH)
        
        !detady(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
        DetayJDH(ic,jc,kc) = (   xxiH*dzdzeta(ic,jc,kc) +   dxdxi(ic,jc,kc)*  zzetaH &
                           -     zxiH*dxdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*  xzetaH)
        
        !detadz(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dydzeta(ic,jc,kc) -   dydxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
        DetazJDH(ic,jc,kc) =-(   xxiH*dydzeta(ic,jc,kc) +   dxdxi(ic,jc,kc)*  yzetaH &
                           -     yxiH*dxdzeta(ic,jc,kc) -   dydxi(ic,jc,kc)*  xzetaH)
       
       !dzetadx(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dydeta(ic,jc,kc));
       DzetaxJDH(ic,jc,kc) = (   yxiH* dzdeta(ic,jc,kc) +   dydxi(ic,jc,kc)*   zetaH &
                           -     zxiH* dydeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*   yetaH)
       
       !dzetady(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dxdeta(ic,jc,kc));
       DzetayJDH(ic,jc,kc) =-(   xxiH* dzdeta(ic,jc,kc) +   dxdxi(ic,jc,kc)*   zetaH &
                           -     zxiH* dxdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*   xetaH) 
       
       !dzetadz(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dydeta(ic,jc,kc) -   dydxi(ic,jc,kc)* dxdeta(ic,jc,kc));
       DzetazJDH(ic,jc,kc) = (   xxiH* dydeta(ic,jc,kc) +   dxdxi(ic,jc,kc)*   yetaH &
                           -     yxiH* dxdeta(ic,jc,kc) -   dydxi(ic,jc,kc)*   xetaH)
            
            ! J = 1/temp, DJ/DH = -Dtemp/DH/(temp*temp)
            !             DJ/DHxi = -Dtemp/DHxi/(temp*temp)
            !             DJ/DHzeta = -Dtemp/DHzeta/(temp*temp)
            DJDH(ic,jc,kc) = xxiH * (  dydeta(ic,jc,kc)* dzdzeta(ic,jc,kc) - dzdeta(ic,jc,kc)* dydzeta(ic,jc,kc)) &
                        & + xetaH * ( dydzeta(ic,jc,kc)*   dzdxi(ic,jc,kc) -  dydxi(ic,jc,kc)* dzdzeta(ic,jc,kc)) &
                        & +xzetaH * (   dydxi(ic,jc,kc) * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*   dzdxi(ic,jc,kc)) &
                        & +  dxdxi(ic,jc,kc) * (  yetaH* dzdzeta(ic,jc,kc) - zetaH* dydzeta(ic,jc,kc)) &
                        & + dxdeta(ic,jc,kc) * ( yzetaH*   dzdxi(ic,jc,kc) -  yxiH* dzdzeta(ic,jc,kc)) &
                        & +dxdzeta(ic,jc,kc) * (   yxiH * dzdeta(ic,jc,kc) - yetaH*   dzdxi(ic,jc,kc)) &
                        & +  dxdxi(ic,jc,kc) * (  dydeta(ic,jc,kc)* zzetaH - dzdeta(ic,jc,kc)* yzetaH) &
                        & + dxdeta(ic,jc,kc) * ( dydzeta(ic,jc,kc)*   zxiH -  dydxi(ic,jc,kc)* zzetaH) &
                        & +dxdzeta(ic,jc,kc) * (   dydxi(ic,jc,kc) * zetaH - dydeta(ic,jc,kc)*   zxiH)
            
            DJDH(ic,jc,kc) = - DJDH(ic,jc,kc) / (temp * temp);

            DJDHxi(ic,jc,kc) = xxiHxi * (  dydeta(ic,jc,kc)* dzdzeta(ic,jc,kc) - dzdeta(ic,jc,kc)* dydzeta(ic,jc,kc)) &
                          & + dxdeta(ic,jc,kc) * ( dydzeta(ic,jc,kc)*  zxiHxi -  yxiHxi* dzdzeta(ic,jc,kc)) &
                          & +dxdzeta(ic,jc,kc) * (   yxiHxi * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*   zxiHxi)
            
            DJDHxi(ic,jc,kc) = - DJDHxi(ic,jc,kc) / (temp * temp);

            DJDHzeta(ic,jc,kc) = dxdxi(ic,jc,kc) * (  dydeta(ic,jc,kc)* zzetaHzeta - dzdeta(ic,jc,kc)* yzetaHzeta) &
                          & +  dxdeta(ic,jc,kc) * ( yzetaHzeta *   dzdxi(ic,jc,kc) -  dydxi(ic,jc,kc)* zzetaHzeta) &
                          & +xzetaHzeta * ( dydxi(ic,jc,kc) * dzdeta(ic,jc,kc) - dydeta(ic,jc,kc)*dzdxi(ic,jc,kc)) 
            
            DJDHzeta(ic,jc,kc) = - DJDHzeta(ic,jc,kc) / (temp * temp);

            X_tau = WallNormalX(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);
            Y_tau = WallNormalY(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);
            Z_tau = WallNormalZ(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);

            !
            detadt(ic,jc,kc) = -(detadx(ic,jc,kc)*X_tau + detady(ic,jc,kc)*Y_tau + detadz(ic,jc,kc)*Z_tau);

            DetatJDH(ic,jc,kc) = -(DetaxJDH(ic,jc,kc)*X_tau + DetayJDH(ic,jc,kc)*Y_tau + DetazJDH(ic,jc,kc)*Z_tau);

            DetatJDV(ic,jc,kc) = -(detadx(ic,jc,kc) * WallNormalX(ic,kc) * Heta(ic,jc,kc) +&
                                 & detady(ic,jc,kc) * WallNormalY(ic,kc) * Heta(ic,jc,kc) +&
                                 & detadz(ic,jc,kc) * WallNormalZ(ic,kc) * Heta(ic,jc,kc))/jaco(ic,jc,kc);

           !dxidx(ic,jc,kc)=  Jaco(ic,jc,kc) * (dydeta(ic,jc,kc)*dzdzeta(ic,jc,kc) - dydzeta(ic,jc,kc)* dzdeta(ic,jc,kc));
           !dxidy(ic,jc,kc)= -Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dzdzeta(ic,jc,kc) -  dzdeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
           !dxidz(ic,jc,kc)=  Jaco(ic,jc,kc) * (dxdeta(ic,jc,kc)*dydzeta(ic,jc,kc) -  dydeta(ic,jc,kc)*dxdzeta(ic,jc,kc));
            DxixJDHzeta(ic,jc,kc) = ( dydeta(ic,jc,kc)*zzetaHzeta - yzetaHzeta* dzdeta(ic,jc,kc) )

            DxiyJDHzeta(ic,jc,kc) =-( dxdeta(ic,jc,kc)*zzetaHzeta -  dzdeta(ic,jc,kc)*xzetaHzeta )

            DxizJDHzeta(ic,jc,kc) = ( dxdeta(ic,jc,kc)*yzetaHzeta -  dydeta(ic,jc,kc)*xzetaHzeta )

           !detadx(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dydzeta(ic,jc,kc));
           !detady(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dzdzeta(ic,jc,kc) -   dzdxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
           !detadz(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)*dydzeta(ic,jc,kc) -   dydxi(ic,jc,kc)*dxdzeta(ic,jc,kc));
              DetaxJDHxi(ic,jc,kc) =-(   yxiHxi * dzdzeta(ic,jc,kc) - zxiHxi * dydzeta(ic,jc,kc))
            DetaxJDHzeta(ic,jc,kc) =-(   dydxi(ic,jc,kc)*  zzetaHzeta - dzdxi(ic,jc,kc) * yzetaHzeta)
            
              DetayJDHxi(ic,jc,kc) = (   xxiHxi * dzdzeta(ic,jc,kc) - zxiHxi * dxdzeta(ic,jc,kc))
            DetayJDHzeta(ic,jc,kc) = (   dxdxi(ic,jc,kc)*  zzetaHzeta - dzdxi(ic,jc,kc) * xzetaHzeta)
            
              DetazJDHxi(ic,jc,kc) =-(   xxiHxi * dydzeta(ic,jc,kc) - yxiHxi * dxdzeta(ic,jc,kc))
            DetazJDHzeta(ic,jc,kc) =-(   dxdxi(ic,jc,kc)*  yzetaHzeta - dydxi(ic,jc,kc) * xzetaHzeta)
           
           !dzetadx(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dydxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dydeta(ic,jc,kc));
           !dzetady(ic,jc,kc)= -Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dzdeta(ic,jc,kc) -   dzdxi(ic,jc,kc)* dxdeta(ic,jc,kc));
           !dzetadz(ic,jc,kc)=  Jaco(ic,jc,kc) * ( dxdxi(ic,jc,kc)* dydeta(ic,jc,kc) -   dydxi(ic,jc,kc)* dxdeta(ic,jc,kc));
              DzetaxJDHxi(ic,jc,kc) = (   yxiHxi * dzdeta(ic,jc,kc) - zxiHxi * dydeta(ic,jc,kc))

              DzetayJDHxi(ic,jc,kc) =-(   xxiHxi * dzdeta(ic,jc,kc) + zxiHxi * dxdeta(ic,jc,kc))
            
              DzetazJDHxi(ic,jc,kc) = (   xxiHxi * dydeta(ic,jc,kc) + yxiHxi * dxdeta(ic,jc,kc))
           
           !etat related variables 
              DetatJDHxi(ic,jc,kc) = -(  DetaxJDHxi(ic,jc,kc)*X_tau +   DetayJDHxi(ic,jc,kc)*Y_tau +   DetazJDHxi(ic, &
      & jc,kc)*Z_tau);

            DetatJDHzeta(ic,jc,kc) = -(DetaxJDHzeta(ic,jc,kc)*X_tau + DetayJDHzeta(ic,jc,kc)*Y_tau + DetazJDHzeta(ic, &
      & jc,kc)*Z_tau);

           !Then the etat related variables with respect to V and Vxi, Vzeta
           ! Vxi and Vzeta term are only appear at the shock boundary conditions
          
      end do
    end do
  end do
! calculate the Shock Normal directions
  ! only along the jc = Ny surface
  jc = Ny
  do kc = 1, nz_local
    do ic = 1, nx_local
      ShockNormalX(ic,kc) = detadx(ic,jc,kc) / nablaeta(ic,jc,kc)
      ShockNormalY(ic,kc) = detady(ic,jc,kc) / nablaeta(ic,jc,kc)
      ShockNormalZ(ic,kc) = detadz(ic,jc,kc) / nablaeta(ic,jc,kc)
    enddo
  enddo

    if (AnalysisType == 3) then    
      ShockNormalX_steady = ShockNormalX
      ShockNormalY_steady = ShockNormalY
      ShockNormalZ_steady = ShockNormalZ
  endif
  
  do kc = 1,nz_local
    do ic = 1,nx_local
      do jc = 1,Ny
       X_tau = WallNormalX(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);
       Y_tau = WallNormalY(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);
       Z_tau = WallNormalZ(ic,kc) * ShockV(ic,kc) * Heta(ic,jc,kc);

        dxidt(ic,jc,kc) =  -(  dxidx(ic,jc,kc)*X_tau +  dxidy(ic,jc,kc)*Y_tau +  dxidz(ic,jc,kc)*Z_tau);

        detadt(ic,jc,kc) =  -( detadx(ic,jc,kc)*X_tau + detady(ic,jc,kc)*Y_tau + detadz(ic,jc,kc)*Z_tau);

        dzetadt(ic,jc,kc) =  -(dzetadx(ic,jc,kc)*X_tau +dzetady(ic,jc,kc)*Y_tau +dzetadz(ic,jc,kc)*Z_tau);
       
       !detadt_invJ(ic,jc,kc) = detadt(ic,jc,kc)/Jaco(ic,jc,kc);
      enddo
      ShockXtau(ic,kc) = WallNormalX(ic,kc) * ShockV(ic,kc)
      ShockYtau(ic,kc) = WallNormalY(ic,kc) * ShockV(ic,kc)
      ShockZtau(ic,kc) = WallNormalZ(ic,kc) * ShockV(ic,kc)
    enddo
  enddo

  if (AnalysisType == 3) then    
      ShockXtau_steady = ShockXtau
  endif
  
  jc = Ny
   do ic = 1,nx_local
    do kc = 1,nz_local
      ShockXtaudxi = WallNormalXdxi(ic,kc) * ShockV(ic,kc) + WallNormalX(ic,kc) * ShockVdxi(ic,kc)
      ShockYtaudxi = WallNormalYdxi(ic,kc) * ShockV(ic,kc) + WallNormalY(ic,kc) * ShockVdxi(ic,kc)
      ShockZtaudxi = WallNormalZdxi(ic,kc) * ShockV(ic,kc) + WallNormalZ(ic,kc) * ShockVdxi(ic,kc)

      ShockXtaudzeta = WallNormalXdzeta(ic,kc) * ShockV(ic,kc) + WallNormalX(ic,kc) * ShockVdzeta(ic,kc)
      ShockYtaudzeta = WallNormalYdzeta(ic,kc) * ShockV(ic,kc) + WallNormalY(ic,kc) * ShockVdzeta(ic,kc)
      ShockZtaudzeta = WallNormalZdzeta(ic,kc) * ShockV(ic,kc) + WallNormalZ(ic,kc) * ShockVdzeta(ic,kc)

      tempax = ShockYtaudzeta*dzdxi(ic,jc,kc) + ShockZtaudxi*dydzeta(ic,jc,kc) - &
             & ShockYtaudxi  *dzdzeta(ic,jc,kc) - ShockZtaudzeta*dydxi(ic,jc,kc)
      
      tempay = ShockXtaudxi  *dzdzeta(ic,jc,kc) + ShockZtaudzeta*dxdxi(ic,jc,kc) - &
             & ShockXtaudzeta*dzdxi(ic,jc,kc) - ShockZtaudxi*dxdzeta(ic,jc,kc)        
      
      tempaz = ShockXtaudzeta*dydxi(ic,jc,kc) + ShockYtaudxi*dxdzeta(ic,jc,kc) - &
             & ShockXtaudxi*dydzeta(ic,jc,kc) - ShockYtaudzeta*dxdxi(ic,jc,kc)         

     shockVN(ic,kc) = -detadt(ic,jc,kc)       /nablaeta(ic,jc,kc);
      ax_tau(ic,kc) =    Jaco(ic,jc,kc)*tempax/nablaeta(ic,jc,kc);
      ay_tau(ic,kc) =    Jaco(ic,jc,kc)*tempay/nablaeta(ic,jc,kc);        
      az_tau(ic,kc) =    Jaco(ic,jc,kc)*tempaz/nablaeta(ic,jc,kc);
    enddo
   enddo


! We need to check the Jacobian to see if every thing is correct
!#ifdef DEBUG
!  if(MyID == 0) then
!    write(*,*)"You are debugging the Jacobian"
!    write(*,*)"Output the Jacobian info for testing"
!  endif
!  ! We need to output the Jacobian to see if every thing is correct
!  call output_jacobian
!#endif

end subroutine Singular_Calculate_Jaco_Implicit

! Conservative space/time metric primal; Cartesian component x is the volume potential.
! All discrete curls use the SAME tensor-product derivative as the flux centre.
subroutine sf_gcl_geometry(x,y,z,wx,wy,wz,nx,ny,nz,overlap,a,at,volume,volumet,b,dr,need_dr,fixed_z)
 use SF_CFD_Global, only: modeltype
 use MPI_Global,only:exchange_metric_x,exchange_metric_z_inputs,exchange_metric_outputs
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 ! fixed_z is a grid property shared by all ranks. Initial_Grid sets
 ! WallNormalZ=0, so the z component of the grid velocity vanishes
 ! for any shock motion. This says nothing about spanwise flow variation.
 logical,intent(in)::need_dr,fixed_z
 ! Store the spatial dimensions first so that each scalar field is contiguous.
 ! at(1:3) is defined everywhere. Only the shock plane j=ny is defined
 ! for the eta components at(4:5) on regular grids, including its corners.
 real(8),intent(in)::x(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),y(1-overlap:nx+overlap,ny,1-overlap:nz+overlap), &
      & z(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),wx(1-overlap:nx+overlap,ny,1-overlap:nz+overlap), &
      & wy(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),wz(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::a(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3,3),at(1-overlap:nx+overlap,ny, &
      & 1-overlap:nz+overlap,5),volume(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),volumet(1-overlap:nx+overlap,ny, &
      & 1-overlap:nz+overlap),b(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3),dr(1-overlap:nx+overlap,ny, &
      & 1-overlap:nz+overlap,3,3)
 call sf_gcl_geometry_stage(x,y,z,wx,wy,wz,nx,ny,nz,overlap,a,at,volume,volumet,b,dr,need_dr,fixed_z,.false.)
end subroutine sf_gcl_geometry

subroutine sf_gcl_geometry_stage(x,y,z,wx,wy,wz,nx,ny,nz,overlap,a,at,volume,volumet,b,dr,need_dr,fixed_z,thin_rhs)
 use SF_CFD_Global, only: modeltype
 use MPI_Global,only:exchange_metric_surface,exchange_metric_x,exchange_metric_z_inputs,exchange_metric_outputs
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 ! fixed_z is a grid property shared by all ranks. Initial_Grid sets
 ! WallNormalZ=0, so the z component of the grid velocity vanishes
 ! for any shock motion. This says nothing about spanwise flow variation.
 logical,intent(in)::need_dr,fixed_z,thin_rhs
 ! Store the spatial dimensions first so that each scalar field is contiguous.
 ! at(1:3) is defined everywhere. Only the shock plane j=ny is defined
 ! for the eta components at(4:5) on regular grids, including its corners.
 real(8),intent(in)::x(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),y(1-overlap:nx+overlap,ny,1-overlap:nz+overlap), &
      & z(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),wx(1-overlap:nx+overlap,ny,1-overlap:nz+overlap), &
      & wy(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),wz(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::a(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3,3),at(1-overlap:nx+overlap,ny, &
      & 1-overlap:nz+overlap,5),volume(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),volumet(1-overlap:nx+overlap,ny, &
      & 1-overlap:nz+overlap),b(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3),dr(1-overlap:nx+overlap,ny, &
      & 1-overlap:nz+overlap,3,3)
 real(8),allocatable::dwz(:,:,:,:)
 real(8)::pot(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3),tpot(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3), &
      & da(1-overlap:nx+overlap,ny,1-overlap:nz+overlap), &
      & dt(1-overlap:nx+overlap,ny,1-overlap:nz+overlap), s(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 integer::d,p0,coord_mode,pad_mode,j0
 ! On regular grids the shock and wall halos already supply x, y and
 ! grid velocities. Never wrap raw z, which may be affine-periodic.
 pad_mode=merge(3,2,modeltype==1)
 coord_mode=merge(1,3,need_dr.and.modeltype/=1)
 j0=merge(ny,1,modeltype==1)
 if(.not.fixed_z)allocate(dwz(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3))
 do d=1,3
   if(need_dr)call sf_metric_grad(dr(:,:,:,1,d),x,d,1,coord_mode,nx,ny,nz,overlap)
   call sf_metric_grad(dr(:,:,:,2,d),y,d,1,coord_mode,nx,ny,nz,overlap)
   call sf_metric_grad(dr(:,:,:,3,d),z,d,1,coord_mode,nx,ny,nz,overlap)
   ! Two spatial curls share grad z. Publish each derivative once.
   ! Without dr output only the transverse faces for y,z are needed.
   if(modeltype==1)then
     if(need_dr)then
       call exchange_metric_outputs(dr(:,:,:,:,d))
     else
       if(d/=1)call exchange_metric_x(dr(:,:,:,2:3,d),2)
       if(d/=3)call exchange_metric_z_inputs(dr(:,:,:,2:3,d))
     endif
   endif
   if(.not.fixed_z)call sf_metric_grad(dwz(:,:,:,d),wz,d,1,pad_mode,nx,ny,nz,overlap)
 enddo
 ! A_x=curl(y grad z), A_y=-curl(x grad z), A_z=curl(x grad y).
 ! Avoid multiplying by unwrapped z itself, so regular periodic extrusion is valid.
 do d=1,3
   pot(:,:,:,d)=y*dr(:,:,:,3,d)
   if(fixed_z)then
     tpot(:,:,:,d)=wy*dr(:,:,:,3,d)
   else
     tpot(:,:,:,d)=wy*dr(:,:,:,3,d)+y*dwz(:,:,:,d)
   endif
 enddo
 call sf_metric_curl(pot,nx,ny,nz,overlap,a(:,:,:,:,1),.true.)
 call sf_metric_curl(tpot,nx,ny,nz,overlap,at(:,:,:,1:3),fixed_z)
 ! T_t=wy grad z+y grad wz-grad(y wz); curl(T_t)=d A_x/dt exactly.
 ! The subtracted discrete gradient restores the correct continuum grid flux.
 ! On the extrusion wy*grad z and x*wy*grad z already have their
 ! transverse faces. Retain both curls and the discrete derivative of z.
 if(.not.fixed_z)s=y*wz
 do d=1,3
   if(fixed_z)then
     pot(:,:,:,d)=x*tpot(:,:,:,d)
   else
     call sf_metric_grad(da,s,d,1,pad_mode,nx,ny,nz,overlap)
     pot(:,:,:,d)=x*(tpot(:,:,:,d)-da)
   endif
 enddo
 call sf_metric_curl_stage(pot,nx,ny,nz,overlap,b,fixed_z,thin_rhs)
 do d=1,3
   pot(:,:,:,d)=-x*dr(:,:,:,3,d)
   if(d/=2)then
     if(fixed_z)then
       tpot(:,ny,:,d)=-wx(:,ny,:)*dr(:,ny,:,3,d)
     else
       tpot(:,j0:ny,:,d)=-wx(:,j0:ny,:)*dr(:,j0:ny,:,3,d)-x(:,j0:ny,:)*dwz(:,j0:ny,:,d)
     endif
   endif
 enddo
 call sf_metric_curl_stage(pot,nx,ny,nz,overlap,a(:,:,:,:,2),.true.,thin_rhs)
 call sf_metric_shock_eta(tpot,nx,ny,nz,overlap,at(:,:,:,4),fixed_z)
 do d=1,3
   pot(:,:,:,d)=x*dr(:,:,:,2,d)
   if(d/=2)then
     call sf_metric_shock_grad(da,wy,d,nx,ny,nz,overlap)
     tpot(:,j0:ny,:,d)=wx(:,j0:ny,:)*dr(:,j0:ny,:,2,d)+x(:,j0:ny,:)*da(:,j0:ny,:)
   endif
 enddo
 call sf_metric_curl_stage(pot,nx,ny,nz,overlap,a(:,:,:,:,3),.true.,thin_rhs)
 call sf_metric_shock_eta(tpot,nx,ny,nz,overlap,at(:,:,:,5),.false.)
 ! V=div(x A_x). Differentiate this exact DISCRETE definition in time.
 volume=0.d0;volumet=0.d0
 do d=1,3
   p0=-1
   if(d==1)p0=1
   s=x*a(:,:,:,d,1)
   call sf_metric_grad(da,s,d,p0,pad_mode,nx,ny,nz,overlap)
   s=wx*a(:,:,:,d,1)+x*at(:,:,:,d)
   call sf_metric_grad(dt,s,d,p0,pad_mode,nx,ny,nz,overlap)
   if(thin_rhs)then
     volume(1:nx,:,1:nz)=volume(1:nx,:,1:nz)+da(1:nx,:,1:nz)
     volumet(1:nx,:,1:nz)=volumet(1:nx,:,1:nz)+dt(1:nx,:,1:nz)
   else
     volume=volume+da;volumet=volumet+dt
   endif
 enddo
 ! A_x and its rate retain all halos for both discrete divergences.
 ! In a regular RK RHS the remaining halo reads are confined to j=ny.
 if(thin_rhs)then
   call exchange_metric_surface(volume(:,ny,:))
   call exchange_metric_surface(a(:,ny,:,2,2))
   call exchange_metric_surface(a(:,ny,:,2,3))
   do d=1,3
     b(1:nx,:,1:nz,d)=-wx(1:nx,:,1:nz)*a(1:nx,:,1:nz,d,1) &
                     -x(1:nx,:,1:nz)*at(1:nx,:,1:nz,d)+b(1:nx,:,1:nz,d)
   enddo
   return
 endif
 ! Each summand has odd pole parity after differentiation. The same
 ! linear halo extension applies to the sum, including at physical ends.
 call sf_metric_finish(volume,-1,nx,ny,nz,overlap)
 call sf_metric_finish(volumet,-1,nx,ny,nz,overlap)
 do d=1,3
   b(:,:,:,d)=-wx*a(:,:,:,d,1)-x*at(:,:,:,d)+b(:,:,:,d)
 enddo
end subroutine sf_gcl_geometry_stage

! Curl inputs are disposable products. Exchange only the directions
! needed by the next stencil, without copying each product into a scratch field.
subroutine sf_metric_curl(p,nx,ny,nz,overlap,c,inputs_ready)
 use MPI_Global,only:exchange_metric_inputs,exchange_metric_outputs
 use SF_CFD_Global,only:modeltype
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(inout)::p(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3)
 real(8),intent(out)::c(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3)
 logical,intent(in)::inputs_ready

 call sf_metric_curl_stage(p,nx,ny,nz,overlap,c,inputs_ready,.false.)
end subroutine sf_metric_curl

subroutine sf_metric_curl_stage(p,nx,ny,nz,overlap,c,inputs_ready,physical_only)
 use MPI_Global,only:exchange_metric_inputs,exchange_metric_outputs
 use SF_CFD_Global,only:modeltype,Select_Scheme
 use FD5_Order,only:centered_x_core,centered_y_core,centered_z_core
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(inout)::p(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3)
 real(8),intent(out)::c(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3)
 real(8),allocatable::b(:,:,:)
 logical,intent(in)::inputs_ready,physical_only

 logical :: separate

 ! The pole requires component-specific parity and a different exchange order.
 if(modeltype/=1)then
   call sf_metric_curl_pole(p,nx,ny,nz,overlap,c)
   return
 endif
 if(.not.inputs_ready)call exchange_metric_inputs(p)

 ! Keep the temporary for low order and overlapping one-sided closures.
 separate = Select_Scheme==1 .or. nx<6 .or. ny<6
 if(separate)allocate(b(1-overlap:nx+overlap,ny,1-overlap:nz+overlap))
 call sf_grad_y(c(:,:,:,1),p(:,:,:,3),nx,ny,nz,overlap)
 if(separate)then
   call sf_grad_z(b,p(:,:,:,2),nx,ny,nz,overlap)
   c(1:nx,:,1:nz,1)=c(1:nx,:,1:nz,1)-b(1:nx,:,1:nz)
 else
   call centered_z_core(c(:,:,:,1),p(:,:,:,2),ny,.true.)
 endif
 call sf_grad_z(c(:,:,:,2),p(:,:,:,1),nx,ny,nz,overlap)
 if(separate)then
   call sf_grad_x(b,p(:,:,:,3),nx,ny,nz,overlap)
   c(1:nx,:,1:nz,2)=c(1:nx,:,1:nz,2)-b(1:nx,:,1:nz)
 else
   call centered_x_core(c(:,:,:,2),p(:,:,:,3),ny,.true.)
 endif
 call sf_grad_x(c(:,:,:,3),p(:,:,:,2),nx,ny,nz,overlap)
 if(separate)then
   call sf_grad_y(b,p(:,:,:,1),nx,ny,nz,overlap)
   c(1:nx,:,1:nz,3)=c(1:nx,:,1:nz,3)-b(1:nx,:,1:nz)
 else
   call centered_y_core(c(:,:,:,3),p(:,:,:,1),.true.)
 endif
 if(.not.physical_only)call exchange_metric_outputs(c)
end subroutine sf_metric_curl_stage

! The shock normal rate needs only tangential derivatives at j=ny.
! Reuse the volume stencils (including the one-sided xi closures).
subroutine sf_metric_shock_grad(df,f,d,nx,ny,nz,overlap)
 use SF_CFD_Global,only:modeltype
 implicit none
 integer,intent(in)::d,nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8)::plane(1-overlap:nx+overlap,1,1-overlap:nz+overlap),der(1-overlap:nx+overlap,1,1-overlap:nz+overlap)
 if(modeltype/=1)then
   call sf_metric_grad(df,f,d,1,2,nx,ny,nz,overlap)
   return
 endif
 plane(:,1,:)=f(:,ny,:)
 if(d==1)then
   call sf_grad_x(der,plane,nx,1,nz,overlap)
 else
   call sf_grad_z(der,plane,nx,1,nz,overlap)
 endif
 df(:,ny,:)=der(:,1,:)
end subroutine sf_metric_shock_grad

subroutine sf_metric_shock_eta(p,nx,ny,nz,overlap,c,inputs_ready)
 use MPI_Global,only:exchange_boundary_x_surface,exchange_boundary_z_surface,exchange_metric_surface
 use SF_CFD_Global,only:modeltype
 implicit none
 logical,intent(in)::inputs_ready
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(inout)::p(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3)
 real(8),intent(out)::c(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8)::plane(1-overlap:nx+overlap,1,1-overlap:nz+overlap),dx(1-overlap:nx+overlap,1,1-overlap:nz+overlap), &
          dz(1-overlap:nx+overlap,1,1-overlap:nz+overlap)
 if(modeltype/=1)then
   call sf_metric_curl_eta(p,nx,ny,nz,overlap,c)
   return
 endif
 plane(:,1,:)=p(:,ny,:,1)
 if(.not.inputs_ready)call exchange_boundary_z_surface(plane)
 call sf_grad_z(dz,plane,nx,1,nz,overlap)
 plane(:,1,:)=p(:,ny,:,3)
 if(.not.inputs_ready)call exchange_boundary_x_surface(plane)
 call sf_grad_x(dx,plane,nx,1,nz,overlap)
 dz=dz-dx
 call exchange_metric_surface(dz)
 c(:,ny,:)=dz(:,1,:)
end subroutine sf_metric_shock_eta

subroutine sf_metric_curl_pole(p,nx,ny,nz,overlap,c)
 use MPI_Global,only:exchange_boundary_z
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(inout)::p(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3)
 real(8),intent(out)::c(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3)
 real(8)::a(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),b(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_grad_y(a,p(:,:,:,3),nx,ny,nz,overlap)
 call exchange_boundary_z(p(:,:,:,2),faces_only=.true.)
 call sf_grad_z(b,p(:,:,:,2),nx,ny,nz,overlap)
 c(:,:,:,1)=a-b
 call sf_metric_finish(c(:,:,:,1),1,nx,ny,nz,overlap)
 call sf_metric_curl_eta(p,nx,ny,nz,overlap,c(:,:,:,2))
 call sf_halo_x_scalar(p(:,:,:,2),nx,ny,nz,overlap,1)
 call sf_grad_x(a,p(:,:,:,2),nx,ny,nz,overlap)
 call sf_grad_y(b,p(:,:,:,1),nx,ny,nz,overlap)
 c(:,:,:,3)=a-b
 call sf_metric_finish(c(:,:,:,3),-1,nx,ny,nz,overlap)
end subroutine sf_metric_curl_pole

subroutine sf_metric_curl_eta(p,nx,ny,nz,overlap,c)
 use MPI_Global,only:exchange_boundary_z
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(inout)::p(1-overlap:nx+overlap,ny,1-overlap:nz+overlap,3)
 real(8),intent(out)::c(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8)::b(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call exchange_boundary_z(p(:,:,:,1),faces_only=.true.)
 call sf_grad_z(c,p(:,:,:,1),nx,ny,nz,overlap)
 call sf_halo_x_scalar(p(:,:,:,3),nx,ny,nz,overlap,1)
 call sf_grad_x(b,p(:,:,:,3),nx,ny,nz,overlap)
 c=c-b
 call sf_metric_finish(c,-1,nx,ny,nz,overlap)
end subroutine sf_metric_curl_eta

! MPI/FD callbacks with exact tangent actions; no differentiated solver state.
subroutine sf_metric_grad(df,f,dir,parity,raw,nx,ny,nz,overlap)
use MPI_Global,only:exchange_boundary_z
 implicit none
 integer,intent(in)::dir,parity,raw,nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),allocatable::tmp(:,:,:)
integer::pout
! Bit 0 selects already padded inputs. Bit 1 defers the output halo
! until the next product or the completed divergence.
select case(dir)
case(1)
    if(btest(raw,0))then
        call sf_grad_x(df,f,nx,ny,nz,overlap)
    else
        allocate(tmp(1-overlap:nx+overlap,ny,1-overlap:nz+overlap))
        tmp=f
        call sf_halo_x_scalar(tmp,nx,ny,nz,overlap,parity)
        call sf_grad_x(df,tmp,nx,ny,nz,overlap)
    endif
case(2)
    call sf_grad_y(df,f,nx,ny,nz,overlap)
case(3)
    if(btest(raw,0))then
        call sf_grad_z(df,f,nx,ny,nz,overlap)
    else
        allocate(tmp(1-overlap:nx+overlap,ny,1-overlap:nz+overlap))
        tmp=f
        call exchange_boundary_z(tmp,faces_only=.true.)
        call sf_grad_z(df,tmp,nx,ny,nz,overlap)
    endif
end select
if(btest(raw,1))return
 pout=parity
 if(dir==1)pout=-parity
call sf_metric_finish(df,pout,nx,ny,nz,overlap)
end subroutine sf_metric_grad

subroutine sf_metric_finish(df,pout,nx,ny,nz,overlap)
use SF_CFD_Global,only:modeltype
use MPI_Global,only:npx,npx0
implicit none
integer,intent(in)::pout,nx,ny,nz,overlap
real(8),intent(inout)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
integer::g
 call sf_halo_scalar(df,nx,ny,nz,overlap,pout)
 ! Physical radial end ghosts are not used by the one-sided closures, but
 ! must remain finite when geometric products/primitive fluxes are formed.
 ! This linear extension does not change ANY physical metric row.
 if(npx==0 .and. modeltype==1)then
   do g=1,overlap
     df(1-g,:,:)=df(1,:,:)
   enddo
 endif
 if(npx==npx0-1)then
   do g=1,overlap
     df(nx+g,:,:)=df(nx,:,:)
   enddo
 endif
end subroutine

subroutine sf_metric_grad_d(df,dfd,f,fd,dir,parity,raw,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::dir,parity,raw,nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_metric_grad(df,f,dir,parity,raw,nx,ny,nz,overlap)
 call sf_metric_grad(dfd,fd,dir,parity,raw,nx,ny,nz,overlap)
end subroutine

subroutine sf_lf_bounds(alpha,sigma,nx,ny,nz,overlap)
 use SF_CFD_Global,only:global_nx=>nx,global_ny=>ny,global_nz=>nz
 use MPI_Global,only:MPI_DOUBLE_PRECISION,MPI_MAX,MPI_SUM,MPI_COMM_WORLD,ierr
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::sigma(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::alpha(3)
 integer::power,d
 real(8)::localmax(3),scale(3),localsum(3),totalsum(3)
 power=max(16,2*ceiling(log(real(global_nx,8)*global_ny*global_nz)/log(2.d0)))
 ! Smooth mesh-dependent lp bound >= every point speed, constant in the differenced direction.
 ! power >= 2 log2(N) bounds the norm inflation by sqrt(2), uniformly in mesh size.
 ! max is ONLY a scaling device; the lp result is smooth and its derivative below
 ! includes all ranks. No numerical flux coefficient is frozen in differentiation.
 do d=1,3
   localmax(d)=maxval(abs(sigma(d,1:nx,:,1:nz)))
 enddo
 call MPI_Allreduce(localmax,scale,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 localsum=0.d0
 do d=1,3
   if(scale(d)>0.d0)localsum(d)=sum((sigma(d,1:nx,:,1:nz)/scale(d))**power)
 enddo
 call MPI_Allreduce(localsum,totalsum,3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 alpha=scale*totalsum**(1.d0/power)
end subroutine

subroutine sf_lf_bounds_d(alpha,alphad,sigma,sigmad,nx,ny,nz,overlap)
use SF_CFD_Global,only:global_nx=>nx,global_ny=>ny,global_nz=>nz, &
    lf_linearizing,lf_linear_ready,lf_linear_scale,lf_linear_alpha,lf_linear_factor
use MPI_Global,only:MPI_DOUBLE_PRECISION,MPI_SUM,MPI_MAX,MPI_COMM_WORLD,ierr
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::sigma(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(in)::sigmad(3,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::alpha(3),alphad(3)
 integer::power,d
real(8)::localmax(3),scale(3),factor(3),part(6),total(6)
logical::reuse
power=max(16,2*ceiling(log(real(global_nx,8)*global_ny*global_nz)/log(2.d0)))
reuse=lf_linearizing.and.lf_linear_ready
if(reuse)then
    scale=lf_linear_scale
    alpha=lf_linear_alpha
    factor=lf_linear_factor
else
    do d=1,3
        localmax(d)=maxval(abs(sigma(d,1:nx,:,1:nz)))
    enddo
    call MPI_Allreduce(localmax,scale,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
endif
! With S = sum((sigma/scale)**p), d(alpha) is the directional sum
! times S**(1/p-1). Only the directional sum depends on the Krylov vector.
part=0.d0
do d=1,3
    if(scale(d)<=0.d0)cycle
    part(d)=sum((sigma(d,1:nx,:,1:nz)/scale(d))**(power-1)*sigmad(d,1:nx,:,1:nz))
    if(.not.reuse)part(d+3)=sum((sigma(d,1:nx,:,1:nz)/scale(d))**power)
enddo
call MPI_Allreduce(part,total,merge(3,6,reuse),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
if(.not.reuse)then
    alpha=scale*total(4:6)**(1.d0/power)
    factor=0.d0
    do d=1,3
        if(total(d+3)>0.d0)factor(d)=total(d+3)**(1.d0/power-1.d0)
    enddo
    if(lf_linearizing)then
        lf_linear_scale=scale
        lf_linear_alpha=alpha
        lf_linear_factor=factor
        lf_linear_ready=.true.
    endif
endif
alphad=total(1:3)*factor
end subroutine

subroutine sf_global_lf_rates(alpha)
 use SF_Constant,only:overlap,LaxFriSmall
 use SF_CFD_Global,only:nx_local,ny,nz_local,cs,bigu_xi,bigu_eta,bigu_zeta,nablaxi,nablaeta,nablazeta,jaco
use SF_CFD_Global,only:accepted_lf_alpha
 implicit none
 real(8),intent(out)::alpha(3)
 real(8)::speed(3,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
! The accepted implicit residual already reduced these same three speeds.
! Calculate_Jaco and sf_project_global invalidate them when the state changes.
if(all(accepted_lf_alpha>0.d0))then
    alpha=accepted_lf_alpha
    return
endif
 speed(1,:,:,:)=(sqrt(bigu_xi**2+(LaxFriSmall*cs*nablaxi)**2)+cs*nablaxi)/jaco
 speed(2,:,:,:)=(sqrt(bigu_eta**2+(LaxFriSmall*cs*nablaeta)**2)+cs*nablaeta)/jaco
 speed(3,:,:,:)=(sqrt(bigu_zeta**2+(LaxFriSmall*cs*nablazeta)**2)+cs*nablazeta)/jaco
 call sf_lf_bounds(alpha,speed,nx_local,ny,nz_local,overlap)
end subroutine


! Wall-normal ray map X = W + q b, q = H heta. Integrate the cofactors
! along each straight ray before taking the *same* tensor derivatives.
! A^eta = W_z cross W_x + D_z P_x - D_x P_z. A^x = D_y P_z,
! A^z = -D_y P_x.  Omega = D_y F, B^eta = -F_t, B^x = B^z = 0.
! No discrete Leibniz rule is needed. Linear mode differentiates every term.
subroutine sf_ray_geometry(nx,ny,nz,o,h,v,hd,vd,linear,a,at,vol,vt,bt,gg)
use MPI_Global,only:npx,npx0
use FD5_Order,only:CO_FD_Center
use SF_CFD_Global,only:Select_Scheme,ModelType
 use SF_CFD_Global,only:WallSXdxi,WallSYdxi,WallSZdxi,WallSXdzeta,WallSYdzeta,WallSZdzeta, &
  WallNormalX,WallNormalY,WallNormalZ,WallNormalXdxi,WallNormalYdxi,WallNormalZdxi, &
  WallNormalXdzeta,WallNormalYdzeta,WallNormalZdzeta,heta
 implicit none
 integer,intent(in):: nx,ny,nz,o
 logical,intent(in):: linear
 real(8),dimension(1-o:nx+o,1-o:nz+o),intent(in)::h,v,hd,vd
 real(8),intent(out)::a(1-o:nx+o,ny,1-o:nz+o,3,3),at(1-o:nx+o,ny,1-o:nz+o,5), &
   bt(1-o:nx+o,ny,1-o:nz+o,3),gg(3,nx,nz)
 real(8),dimension(1-o:nx+o,ny,1-o:nz+o),intent(out)::vol,vt
 real(8),dimension(1-o:nx+o,ny,1-o:nz+o)::f,r,px,pz
 real(8),dimension(1-o:nx+o,1-o:nz+o)::tx,tz,rx,rz
 real(8),dimension(3,nx,nz)::cx,cz,ux,uz,aw
 real(8),dimension(3)::b,x,z,bx,bz
 integer i,j,k,l,d,m
 integer,parameter::slot(3)=[2,4,5]
 real(8) q,qt,qd,qtd,g,gp
real(8) cpair(1-o:nx+o,1-o:nz+o,3,2),s(1-o:nx+o,ny,1-o:nz+o,2),t(1-o:nx+o,1-o:nz+o,2)
real(8) wc(2)
integer ip,ib
logical split
split=(ModelType==2.or.ModelType==4).and.Select_Scheme==5
if(split)call sf_pair_fields(nx,ny,nz,o,h,v,hd,vd,linear,.false.,cpair,s,t)
 bt=0.d0;at=0.d0
 f=0.d0;px=0.d0;pz=0.d0
 do k=1,nz
 do i=1,nx
   b=[wallnormalx(i,k),wallnormaly(i,k),wallnormalz(i,k)]
   bx=[wallnormalxdxi(i,k),wallnormalydxi(i,k),wallnormalzdxi(i,k)]
   bz=[wallnormalxdzeta(i,k),wallnormalydzeta(i,k),wallnormalzdzeta(i,k)]
   x=[wallsxdxi(i,k),wallsydxi(i,k),wallszdxi(i,k)]
   z=[wallsxdzeta(i,k),wallsydzeta(i,k),wallszdzeta(i,k)]
   aw(:,i,k)=cross(z,x)
   cx(:,i,k)=cross(b,x);cz(:,i,k)=cross(b,z)
   ux(:,i,k)=cross(b,bx);uz(:,i,k)=cross(b,bz)
   gg(:,i,k)=[sum(b*aw(:,i,k)),sum(b*(cross(bz,x)+cross(z,bx))),sum(b*cross(bz,bx))]
 enddo
 enddo
 do k=1,nz
 do j=1,ny
 do i=1,nx
   q=heta(i,j,k)*h(i,k);qt=heta(i,j,k)*v(i,k)
   g=gg(1,i,k)+q*(gg(2,i,k)+q*gg(3,i,k))
   if(linear)then
     qd=heta(i,j,k)*hd(i,k);qtd=heta(i,j,k)*vd(i,k)
     gp=gg(2,i,k)+2.d0*q*gg(3,i,k)
     f(i,j,k)=qd*g
     bt(i,j,k,2)=-qtd*g-qt*qd*gp
   else
     f(i,j,k)=q*(gg(1,i,k)+q*(0.5d0*gg(2,i,k)+q*gg(3,i,k)/3.d0))
     bt(i,j,k,2)=-qt*g
   endif
 enddo
 enddo
 enddo
 call sf_metric_grad(vol,f,2,-1,2,nx,ny,nz,o)
 call sf_metric_finish(vol,-1,nx,ny,nz,o)
 call sf_metric_finish(bt(:,:,:,2),-1,nx,ny,nz,o)
 call sf_metric_grad(vt,bt(:,:,:,2),2,-1,2,nx,ny,nz,o)
 vt(1:nx,:,1:nz)=-vt(1:nx,:,1:nz)
 call sf_metric_finish(vt,-1,nx,ny,nz,o)
 do l=1,3
   m=slot(l)
   tx=0.d0;tz=0.d0
   do k=1,nz
   do j=1,ny
   do i=1,nx
     q=heta(i,j,k)*h(i,k)
     if(linear)then
       qd=heta(i,j,k)*hd(i,k)
       px(i,j,k)=qd*(cx(l,i,k)+q*ux(l,i,k))
       pz(i,j,k)=qd*(cz(l,i,k)+q*uz(l,i,k))
     else
       px(i,j,k)=q*(cx(l,i,k)+0.5d0*q*ux(l,i,k))
       pz(i,j,k)=q*(cz(l,i,k)+0.5d0*q*uz(l,i,k))
     endif
   enddo
   enddo
   do i=1,nx
     q=h(i,k);qt=v(i,k)
     if(linear)then
       tx(i,k)=vd(i,k)*(cx(l,i,k)+q*ux(l,i,k))+qt*hd(i,k)*ux(l,i,k)
       tz(i,k)=vd(i,k)*(cz(l,i,k)+q*uz(l,i,k))+qt*hd(i,k)*uz(l,i,k)
     else
       tx(i,k)=qt*(cx(l,i,k)+q*ux(l,i,k))
       tz(i,k)=qt*(cz(l,i,k)+q*uz(l,i,k))
     endif
   enddo
   enddo
   call sf_metric_grad(a(:,:,:,1,l),pz,2,1,2,nx,ny,nz,o)
   call sf_metric_grad(a(:,:,:,3,l),px,2,-1,2,nx,ny,nz,o)
   a(1:nx,:,1:nz,3,l)=-a(1:nx,:,1:nz,3,l)
   call sf_metric_grad(a(:,:,:,2,l),px,3,-1,2,nx,ny,nz,o)
   call sf_metric_grad(r,pz,1,1,2,nx,ny,nz,o)
   call sf_halo_surface(tx,nx,nz,o,-1)
   call sf_halo_surface(tz,nx,nz,o,1)
   call sf_surf_z(rz,tx,nx,nz,o)
   call sf_surf_x(rx,tz,nx,nz,o)
 if(split)then
  ! Keep the original one-sided outlet closure in both operators.
  do k=1,nz
   do i=1,nx-merge(3,0,npx==npx0-1)
    do ib=-3,3
     if(ib==0)cycle
     ip=i+ib
     wc=CO_FD_Center(ib)*(cpair(i,k,l,:)-cpair(ip,k,l,:))
     rx(i,k)=rx(i,k)+dot_product(wc,t(ip,k,:)-t(i,k,:))
     do j=1,ny
      r(i,j,k)=r(i,j,k)+dot_product(wc,s(ip,j,k,:)-s(i,j,k,:))
     enddo
    enddo
   enddo
  enddo
 endif
   do k=1,nz
     at(1:nx,ny,k,m)=rz(1:nx,k)-rx(1:nx,k)
     do j=1,ny
       a(1:nx,j,k,2,l)=a(1:nx,j,k,2,l)-r(1:nx,j,k)
       if(.not.linear)a(1:nx,j,k,2,l)=a(1:nx,j,k,2,l)+aw(l,:,k)
     enddo
   enddo
   do d=1,3
     call sf_metric_finish(a(:,:,:,d,l),merge(1,-1,d==1),nx,ny,nz,o)
   enddo
   call sf_metric_finish(at(:,:,:,m),-1,nx,ny,nz,o)
 enddo
contains
 pure function cross(u,w)result(y)
 real(8),intent(in)::u(3),w(3)
 real(8) y(3)
 y=[u(2)*w(3)-u(3)*w(2),u(3)*w(1)-u(1)*w(3),u(1)*w(2)-u(2)*w(1)]
 end function
end subroutine

! Speed s = -eta_t/|grad eta| = scale*V. Its derivative is
! scale*H_tt + bias. Retain the area variation even when H_tt=0.
subroutine sf_ray_speed(nx,ny,nz,o,h,v,hd,vd,linear,a,at,ad,atd,gg,scale,bias,ds,db)
 implicit none
 integer,intent(in)::nx,ny,nz,o
 logical,intent(in)::linear
 real(8),dimension(1-o:nx+o,1-o:nz+o),intent(in)::h,v,hd,vd
 real(8),dimension(1-o:nx+o,ny,1-o:nz+o,3,3),intent(in)::a,ad
 real(8),dimension(1-o:nx+o,ny,1-o:nz+o,5),intent(in)::at,atd
 real(8),intent(in)::gg(3,nx,nz)
 real(8),dimension(nx,nz),intent(out)::scale,bias,ds,db
 integer i,k
 real(8) c(3),ct(3),cd(3),ctd(3),g,p,q,u,ar,t,r,td,inv
 do k=1,nz
 do i=1,nx
   c=a(i,ny,k,2,:);ct=at(i,ny,k,[2,4,5])
   q=h(i,k);u=v(i,k)
   g=gg(1,i,k)+q*(gg(2,i,k)+q*gg(3,i,k))
   p=gg(2,i,k)+2.d0*q*gg(3,i,k)
   ar=sum(c*c);inv=sign(1.d0,g)/sqrt(ar)
   t=sum(c*ct)/ar
   scale(i,k)=g*inv
   bias(i,k)=u*(u*p*inv-scale(i,k)*t)
   if(linear)then
     cd=ad(i,ny,k,2,:);ctd=atd(i,ny,k,[2,4,5])
     r=sum(c*cd)/ar
     td=(sum(cd*ct)+sum(c*ctd))/ar-2.d0*r*t
     ds(i,k)=p*hd(i,k)*inv-scale(i,k)*r
     db(i,k)=inv*(2.d0*u*vd(i,k)*p+u*u*(2.d0*gg(3,i,k)*hd(i,k)-p*r)) &
       -(vd(i,k)*scale(i,k)+u*ds(i,k))*t-u*scale(i,k)*td
   endif
 enddo
 enddo
end subroutine

! A centered product derivative avoids differentiating the radius times
! a shock perturbation as a single interpolant at the staggered pole.
! For C=B x W_z or B x B_z and S=q or q^2/2 respectively,
! delta = C Dx S + S Dx C - Dx(C S)
!       = sum_p D_ip (C_i-C_p)(S_p-S_i).
! The time derivative uses the same formula at eta=1.  The physical
! Cartesian components and the two scalars are even across the pole.
subroutine sf_pair_fields(nx,ny,nz,o,h,v,hd,vd,linear,flux,c,s,t)
use SF_CFD_Global,only:WallSXdzeta,WallSYdzeta,WallSZdzeta,WallNormalX,WallNormalY,WallNormalZ, &
                       WallNormalXdzeta,WallNormalYdzeta,WallNormalZdzeta,heta
implicit none
integer,intent(in)::nx,ny,nz,o
logical,intent(in)::linear,flux
real(8),dimension(1-o:nx+o,1-o:nz+o),intent(in)::h,v,hd,vd
real(8),intent(out)::c(1-o:nx+o,1-o:nz+o,3,2),s(1-o:nx+o,ny,1-o:nz+o,2),t(1-o:nx+o,1-o:nz+o,2)
real(8) b(3),z(3),bz(3),q,qd,tmp(1-o:nx+o,ny,1-o:nz+o)
integer i,j,k,l,m
c=0.d0;s=0.d0;t=0.d0
do k=1,nz
 do i=1,nx
  b=[wallnormalx(i,k),wallnormaly(i,k),wallnormalz(i,k)]
  z=[wallsxdzeta(i,k),wallsydzeta(i,k),wallszdzeta(i,k)]
  bz=[wallnormalxdzeta(i,k),wallnormalydzeta(i,k),wallnormalzdzeta(i,k)]
  c(i,k,:,1)=cross(b,z)
  c(i,k,:,2)=cross(b,bz)
  if(linear)then
   t(i,k,:)=[vd(i,k),vd(i,k)*h(i,k)+v(i,k)*hd(i,k)]
  else
   t(i,k,:)=[v(i,k),v(i,k)*h(i,k)]
  endif
 enddo
 do j=1,ny
  do i=1,nx
   q=heta(i,j,k)*h(i,k)
   if(linear)then
    qd=heta(i,j,k)*hd(i,k)
    s(i,j,k,:)=[qd,qd*q]
   else
    s(i,j,k,:)=[q,0.5d0*q*q]
   endif
  enddo
 enddo
enddo
do m=1,2
 do l=1,3
  call sf_halo_surface(c(:,:,l,m),nx,nz,o,1)
 enddo
 if(flux)then
  call sf_metric_grad(tmp,s(:,:,:,m),2,1,2,nx,ny,nz,o)
  s(1:nx,:,1:nz,m)=tmp(1:nx,:,1:nz)
 else
  call sf_halo_surface(t(:,:,m),nx,nz,o,1)
 endif
 call sf_halo_x_scalar(s(:,:,:,m),nx,ny,nz,o,1)
enddo
contains
pure function cross(a,w)result(y)
real(8),intent(in)::a(3),w(3)
real(8) y(3)
y=[a(2)*w(3)-a(3)*w(2),a(3)*w(1)-a(1)*w(3),a(1)*w(2)-a(2)*w(1)]
end function
end subroutine sf_pair_fields

! A_eta loses delta. Add D_eta delta in the xi flux with the same
! symmetric two-point coefficients. A constant Cartesian flux thus
! tests the spatial metric identity of the actual divergence.
subroutine sf_ray_flux_split(nx,ny,nz,o,h,hd,linear,fx,fy,fz,div)
use MPI_Global,only:npx,npx0
use FD5_Order,only:CO_FD_Center
use SF_CFD_Global,only:Select_Scheme,ModelType
implicit none
integer,intent(in)::nx,ny,nz,o
logical,intent(in)::linear
real(8),dimension(1-o:nx+o,1-o:nz+o),intent(in)::h,hd
real(8),dimension(5,1-o:nx+o,ny,1-o:nz+o),intent(inout)::fx,fy,fz,div
real(8) c(1-o:nx+o,1-o:nz+o,3,2),s(1-o:nx+o,ny,1-o:nz+o,2),t(1-o:nx+o,1-o:nz+o,2)
real(8) w(3),d1(3),d2(3)
integer i,k,j,b,p
if((ModelType/=2.and.ModelType/=4).or.Select_Scheme/=5)return
call sf_pair_fields(nx,ny,nz,o,h,h,hd,hd,linear,.true.,c,s,t)
call sf_halo_x_vector(fx,nx,ny,nz,o,1)
call sf_halo_x_vector(fy,nx,ny,nz,o,1)
call sf_halo_x_vector(fz,nx,ny,nz,o,1)
do k=1,nz
 do i=1,nx-merge(3,0,npx==npx0-1)
  do b=-3,3
   if(b==0)cycle
   p=i+b
   d1=0.5d0*CO_FD_Center(b)*(c(i,k,:,1)-c(p,k,:,1))
   d2=0.5d0*CO_FD_Center(b)*(c(i,k,:,2)-c(p,k,:,2))
   do j=1,ny
    w=d1*(s(p,j,k,1)-s(i,j,k,1))+d2*(s(p,j,k,2)-s(i,j,k,2))
    div(:,i,j,k)=div(:,i,j,k)+w(1)*(fx(:,i,j,k)+fx(:,p,j,k)) &
                  +w(2)*(fy(:,i,j,k)+fy(:,p,j,k))+w(3)*(fz(:,i,j,k)+fz(:,p,j,k))
   enddo
  enddo
 enddo
enddo
end subroutine sf_ray_flux_split

