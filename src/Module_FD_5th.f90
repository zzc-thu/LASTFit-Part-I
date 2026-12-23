MODULE FD5_Order
  ! This is the module that contains all the subs and dates
  ! used for 5th order upwind/downwind and 6th order finite
  ! difference methods
  use SF_Constant,  only: ik, rk, NumVar, overLap
  use SF_CFD_Global,only: nx_local,Ny,nz_local,Nz,ModelType
  use MPI_Global,   only: if_parallel, MyId, NumProcess, MPI_COMM_WORLD, ierr,&
                        & npx,npx0,npz,npz0

  use FD1st_order, only: zero_derivative_halo
  implicit none
  private :: zero_derivative_halo
  ! in order to improve the calculation speed, all the coefficients for finite
  ! difference calculation are used as constants
  
  real( kind = rk ), parameter::BC1(1:5) =(/ -25.d0/12.d0,      4.d0,  -3.d0, 4.d0/3.d0,    -0.25d0 /) 
  real( kind = rk ), parameter::BC2(1:5) =(/      -0.25d0,-5.d0/6.d0,  1.5d0,    -0.5d0, 1.d0/12.d0 /) 
  real( kind = rk ), parameter::BC3(1:5) =(/   1.d0/12.d0,-2.d0/3.d0,   0.d0, 2.d0/3.d0,-1.d0/12.d0 /)
  real( kind = rk ), parameter::BI = 60.d0;
  real( kind = rk ), parameter::alpha_up = -6.d0 
  real( kind = rk ), parameter::CO_FD_Upwind(-3:3) = (/( -1.d0 + 1.d0 / 12.d0 * alpha_up) / BI, &
                                                    &  (  9.d0 - 0.5d0 * alpha_up) / BI, &
                                                    &  (-45.d0 + 1.25d0 * alpha_up)/ BI, & 
                                                    &  ( -5.D0 / 3.D0 * alpha_up)/     BI, &
                                                    &  ( 45.d0 + 1.25d0 * alpha_up)/ BI, & 
                                                    &  ( -9.D0 - 0.5D0 * alpha_up) / BI, &
                                                    &  (  1.D0 + 1.D0 / 12.D0 * alpha_up) / BI/)

  real( kind = rk ), parameter::alpha_ce =  0.d0
  real( kind = rk ), parameter::CO_FD_Center(-3:3) = (/( -1.d0 + 1.d0 / 12.d0 * alpha_ce) / BI, &
                                                    &  (  9.d0 - 0.5d0 * alpha_ce) / BI, &
                                                    &  (-45.d0 + 1.25d0 * alpha_ce)/ BI, & 
                                                    &  ( -5.D0 / 3.D0 * alpha_ce)/     BI, &
                                                    &  ( 45.d0 + 1.25d0 * alpha_ce)/ BI, & 
                                                    &  ( -9.D0 - 0.5D0 * alpha_ce) / BI, &
                                                    &  (  1.D0 + 1.D0 / 12.D0 * alpha_ce) / BI/)

  real( kind = rk ), parameter::alpha_do =  6.d0 
  real( kind = rk ), parameter::CO_FD_Dowind(-3:3) = (/( -1.d0 + 1.d0 / 12.d0 * alpha_do) / BI, &
                                                    &  (  9.d0 - 0.5d0 * alpha_do) / BI, &
                                                    &  (-45.d0 + 1.25d0 * alpha_do)/ BI, & 
                                                    &  ( -5.D0 / 3.D0 * alpha_do)/BI     , &
                                                    &  ( 45.d0 + 1.25d0 * alpha_do)/ BI, & 
                                                    &  ( -9.D0 - 0.5D0 * alpha_do) / BI, &
                                                    &  (  1.D0 + 1.D0 / 12.D0 * alpha_do) / BI/) 

  private :: stencil_xi_row,stencil_eta_row,stencil_zeta_row
  contains

  ! Sequence association folds (variable,x) into one contiguous row.
  ! A unit step advances one component, a NumVar step one x point.
  ! The caller has cleared the halos and handles one-sided closures.
  subroutine stencil_xi_row(out,f,c)
    real(rk),intent(inout)::out(1-NumVar*overlap:NumVar*(nx_local+overlap),Ny,1-overlap:nz_local+overlap)
    real(rk),intent(in)::f(1-NumVar*overlap:NumVar*(nx_local+overlap),Ny,1-overlap:nz_local+overlap),c(-3:3)
    integer(ik) q,j,k
    do k=1,nz_local
      do j=1,Ny
        do q=1+NumVar*merge(3,0,ModelType==1 .and. npx==0),NumVar*(nx_local-merge(3,0,npx==npx0-1))
          out(q,j,k) = c(-3)*f(q-3*NumVar,j,k) &
                       + c(-2)*f(q-2*NumVar,j,k) &
                       + c(-1)*f(q-1*NumVar,j,k) &
                       + c( 0)*f(q,j,k) &
                       + c( 1)*f(q+1*NumVar,j,k) &
                       + c( 2)*f(q+2*NumVar,j,k) &
                       + c( 3)*f(q+3*NumVar,j,k)
        enddo
      enddo
    enddo
  end subroutine

  subroutine stencil_eta_row(out,f,c)
    real(rk),intent(inout)::out(1-NumVar*overlap:NumVar*(nx_local+overlap),Ny,1-overlap:nz_local+overlap)
    real(rk),intent(in)::f(1-NumVar*overlap:NumVar*(nx_local+overlap),Ny,1-overlap:nz_local+overlap),c(-3:3)
    integer(ik) q,j,k
    do k=1,nz_local
      do j=4,Ny-3
        do q=1,NumVar*nx_local
          out(q,j,k) = c(-3)*f(q,j-3,k) &
                       + c(-2)*f(q,j-2,k) &
                       + c(-1)*f(q,j-1,k) &
                       + c( 0)*f(q,j,k) &
                       + c( 1)*f(q,j+1,k) &
                       + c( 2)*f(q,j+2,k) &
                       + c( 3)*f(q,j+3,k)
        enddo
      enddo
    enddo
  end subroutine

  subroutine stencil_zeta_row(out,f,c)
    real(rk),intent(inout)::out(1-NumVar*overlap:NumVar*(nx_local+overlap),Ny,1-overlap:nz_local+overlap)
    real(rk),intent(in)::f(1-NumVar*overlap:NumVar*(nx_local+overlap),Ny,1-overlap:nz_local+overlap),c(-3:3)
    integer(ik) q,j,k
    do k=1,nz_local
      do j=1,Ny
        do q=1,NumVar*nx_local
          out(q,j,k) = c(-3)*f(q,j,k-3) &
                       + c(-2)*f(q,j,k-2) &
                       + c(-1)*f(q,j,k-1) &
                       + c( 0)*f(q,j,k) &
                       + c( 1)*f(q,j,k+1) &
                       + c( 2)*f(q,j,k+2) &
                       + c( 3)*f(q,j,k+3)
        enddo
      enddo
    enddo
  end subroutine


! Xi direction normal derivatives f(:,:,:,:)
subroutine Cal_Deri_Dxi_5th_up_numvar(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc,iVar 

   call zero_derivative_halo(df)
   call stencil_xi_row(df,f_loc,CO_FD_Upwind)

   if( ModelType == 1)then 
   if(npx == 0) then
    do kc = 1,nz_local
     do jc = 1,Ny
      ic = 1
      do iVar = 1, NumVar            
      df(iVar,ic,jc,kc) = BC1(1) * f_loc(iVar,ic  ,jc,kc) &
                       &+ BC1(2) * f_loc(iVar,ic+1,jc,kc) &
                       &+ BC1(3) * f_loc(iVar,ic+2,jc,kc) &
                       &+ BC1(4) * f_loc(iVar,ic+3,jc,kc) &
                       &+ BC1(5) * f_loc(iVar,ic+4,jc,kc)
      enddo
                  
      ic = 2
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC2(1) * f_loc(iVar,ic-1,jc,kc) &
                       &+ BC2(2) * f_loc(iVar,ic  ,jc,kc) &
                       &+ BC2(3) * f_loc(iVar,ic+1,jc,kc) &
                       &+ BC2(4) * f_loc(iVar,ic+2,jc,kc) &
                       &+ BC2(5) * f_loc(iVar,ic+3,jc,kc)
      enddo
    
      ic = 3
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = BC3(1) * f_loc(iVar,ic-2,jc,kc) &
                       &+ BC3(2) * f_loc(iVar,ic-1,jc,kc) &
                       &+ BC3(3) * f_loc(iVar,ic  ,jc,kc) &
                       &+ BC3(4) * f_loc(iVar,ic+1,jc,kc) &
                       &+ BC3(5) * f_loc(iVar,ic+2,jc,kc)
      enddo
     enddo 
    enddo
   endif
   endif
   
   if(npx == npx0 - 1) then
    do kc = 1,nz_local
     do jc = 1,Ny
      ic = nx_local
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC1(1) * f_loc(iVar,ic  ,jc,kc) &
                        &- BC1(2) * f_loc(iVar,ic-1,jc,kc) &
                        &- BC1(3) * f_loc(iVar,ic-2,jc,kc) &
                        &- BC1(4) * f_loc(iVar,ic-3,jc,kc) &
                        &- BC1(5) * f_loc(iVar,ic-4,jc,kc)
      enddo

      ic = nx_local-1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC2(1) * f_loc(iVar,ic+1,jc,kc) &
                        &- BC2(2) * f_loc(iVar,ic  ,jc,kc) &
                        &- BC2(3) * f_loc(iVar,ic-1,jc,kc) &
                        &- BC2(4) * f_loc(iVar,ic-2,jc,kc) &
                        &- BC2(5) * f_loc(iVar,ic-3,jc,kc)
      enddo

      ic = nx_local-2
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = -BC3(1) * f_loc(iVar,ic+2,jc,kc) &
                        &- BC3(2) * f_loc(iVar,ic+1,jc,kc) &
                        &- BC3(3) * f_loc(iVar,ic  ,jc,kc) &
                        &- BC3(4) * f_loc(iVar,ic-1,jc,kc) &
                        &- BC3(5) * f_loc(iVar,ic-2,jc,kc)
      enddo
     enddo 
    enddo
   endif
end subroutine Cal_Deri_Dxi_5th_up_numvar

subroutine Cal_Deri_Dxi_5th_ce_numvar(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc,iVar 

   call zero_derivative_halo(df)
   call stencil_xi_row(df,f_loc,CO_FD_Center)

   
   if( ModelType == 1)then 
   if(npx == 0) then
    do kc = 1,nz_local
     do jc = 1,Ny
      ic = 1
      do iVar = 1, NumVar  
      df(iVar,ic,jc,kc) = BC1(1) * f_loc(iVar,ic  ,jc,kc) &
                       &+ BC1(2) * f_loc(iVar,ic+1,jc,kc) &
                       &+ BC1(3) * f_loc(iVar,ic+2,jc,kc) &
                       &+ BC1(4) * f_loc(iVar,ic+3,jc,kc) &
                       &+ BC1(5) * f_loc(iVar,ic+4,jc,kc)
    
      enddo
         
      ic = 2
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC2(1) * f_loc(iVar,ic-1,jc,kc) &
                       &+ BC2(2) * f_loc(iVar,ic  ,jc,kc) &
                       &+ BC2(3) * f_loc(iVar,ic+1,jc,kc) &
                       &+ BC2(4) * f_loc(iVar,ic+2,jc,kc) &
                       &+ BC2(5) * f_loc(iVar,ic+3,jc,kc)
      enddo
    
      ic = 3
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = BC3(1) * f_loc(iVar,ic-2,jc,kc) &
                       &+ BC3(2) * f_loc(iVar,ic-1,jc,kc) &
                       &+ BC3(3) * f_loc(iVar,ic  ,jc,kc) &
                       &+ BC3(4) * f_loc(iVar,ic+1,jc,kc) &
                       &+ BC3(5) * f_loc(iVar,ic+2,jc,kc)
      enddo
     enddo 
    enddo
   endif
   endif
   
   if(npx == npx0 - 1) then
    do kc = 1,nz_local
     do jc = 1,Ny
      ic = nx_local
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC1(1) * f_loc(iVar,ic  ,jc,kc) &
                        &- BC1(2) * f_loc(iVar,ic-1,jc,kc) &
                        &- BC1(3) * f_loc(iVar,ic-2,jc,kc) &
                        &- BC1(4) * f_loc(iVar,ic-3,jc,kc) &
                        &- BC1(5) * f_loc(iVar,ic-4,jc,kc)
      enddo

      ic = nx_local-1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC2(1) * f_loc(iVar,ic+1,jc,kc) &
                   &- BC2(2) * f_loc(iVar,ic  ,jc,kc) &
                   &- BC2(3) * f_loc(iVar,ic-1,jc,kc) &
                   &- BC2(4) * f_loc(iVar,ic-2,jc,kc) &
                   &- BC2(5) * f_loc(iVar,ic-3,jc,kc)
      enddo

      ic = nx_local-2
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = -BC3(1) * f_loc(iVar,ic+2,jc,kc) &
                   &- BC3(2) * f_loc(iVar,ic+1,jc,kc) &
                   &- BC3(3) * f_loc(iVar,ic  ,jc,kc) &
                   &- BC3(4) * f_loc(iVar,ic-1,jc,kc) &
                   &- BC3(5) * f_loc(iVar,ic-2,jc,kc)
      enddo
     enddo 
    enddo
   endif
   
   
end subroutine Cal_Deri_Dxi_5th_ce_numvar

subroutine Cal_Deri_Dxi_5th_do_numvar(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc,iVar 

   call zero_derivative_halo(df)
   call stencil_xi_row(df,f_loc,CO_FD_Dowind)
   
   if( ModelType == 1)then  
   if(npx == 0) then
    do kc = 1,nz_local
     do jc = 1,Ny
      ic = 1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC1(1) * f_loc(iVar,ic  ,jc,kc) &
                       &+ BC1(2) * f_loc(iVar,ic+1,jc,kc) &
                       &+ BC1(3) * f_loc(iVar,ic+2,jc,kc) &
                       &+ BC1(4) * f_loc(iVar,ic+3,jc,kc) &
                       &+ BC1(5) * f_loc(iVar,ic+4,jc,kc)    
      enddo
      ic = 2
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC2(1) * f_loc(iVar,ic-1,jc,kc) &
                       &+ BC2(2) * f_loc(iVar,ic  ,jc,kc) &
                       &+ BC2(3) * f_loc(iVar,ic+1,jc,kc) &
                       &+ BC2(4) * f_loc(iVar,ic+2,jc,kc) &
                       &+ BC2(5) * f_loc(iVar,ic+3,jc,kc)
      enddo
    
      ic = 3
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = BC3(1) * f_loc(iVar,ic-2,jc,kc) &
                       &+ BC3(2) * f_loc(iVar,ic-1,jc,kc) &
                       &+ BC3(3) * f_loc(iVar,ic  ,jc,kc) &
                       &+ BC3(4) * f_loc(iVar,ic+1,jc,kc) &
                       &+ BC3(5) * f_loc(iVar,ic+2,jc,kc)
      enddo
     enddo 
    enddo
   endif
   endif
   
   if(npx == npx0 - 1) then
    do kc = 1,nz_local
     do jc = 1,Ny
      ic = nx_local
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC1(1) * f_loc(iVar,ic  ,jc,kc) &
                        &- BC1(2) * f_loc(iVar,ic-1,jc,kc) &
                        &- BC1(3) * f_loc(iVar,ic-2,jc,kc) &
                        &- BC1(4) * f_loc(iVar,ic-3,jc,kc) &
                        &- BC1(5) * f_loc(iVar,ic-4,jc,kc)
      enddo

      ic = nx_local-1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC2(1) * f_loc(iVar,ic+1,jc,kc) &
                        &- BC2(2) * f_loc(iVar,ic  ,jc,kc) &
                        &- BC2(3) * f_loc(iVar,ic-1,jc,kc) &
                        &- BC2(4) * f_loc(iVar,ic-2,jc,kc) &
                        &- BC2(5) * f_loc(iVar,ic-3,jc,kc)
      enddo

      ic = nx_local-2
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) =- BC3(1) * f_loc(iVar,ic+2,jc,kc) &
                        &- BC3(2) * f_loc(iVar,ic+1,jc,kc) &
                        &- BC3(3) * f_loc(iVar,ic  ,jc,kc) &
                        &- BC3(4) * f_loc(iVar,ic-1,jc,kc) &
                        &- BC3(5) * f_loc(iVar,ic-2,jc,kc)
      enddo
     enddo 
    enddo
   endif
  
   
end subroutine Cal_Deri_Dxi_5th_do_numvar

! Xi direction normal derivatives f(:,:,:) 
!subroutine Cal_Deri_Dxi_5th_up(df,f_loc)
!   implicit none
!   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
!   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
!   
!   integer( kind = ik )::ic,jc,kc 
!
!   df = 0.d0;
!   ! To ensure the memory consist 
!   do kc = 1, nz_local
!     do jc = 1, Ny
!       do ic = 1, nx_local
!        df(ic,jc,kc) = CO_FD_Upwind(-3) * f_loc(ic - 3,jc,kc) &
!                    &+ CO_FD_Upwind(-2) * f_loc(ic - 2,jc,kc) &
!                    &+ CO_FD_Upwind(-1) * f_loc(ic - 1,jc,kc) &
!                    &+ CO_FD_Upwind( 0) * f_loc(ic    ,jc,kc) &
!                    &+ CO_FD_Upwind( 1) * f_loc(ic + 1,jc,kc) &
!                    &+ CO_FD_Upwind( 2) * f_loc(ic + 2,jc,kc) &
!                    &+ CO_FD_Upwind( 3) * f_loc(ic + 3,jc,kc)
!       enddo
!     enddo
!   enddo
!   
! if( ModelType == 1)then 
!   if(npx == 0) then
!    do kc = 1,nz_local
!     do jc = 1,Ny
!      ic = 1
!      df(ic,jc,kc) = BC1(1) * f_loc(ic  ,jc,kc) &
!                  &+ BC1(2) * f_loc(ic+1,jc,kc) &
!                  &+ BC1(3) * f_loc(ic+2,jc,kc) &
!                  &+ BC1(4) * f_loc(ic+3,jc,kc) &
!                  &+ BC1(5) * f_loc(ic+4,jc,kc)
!      
!      ic = 2
!      df(ic,jc,kc) = BC2(1) * f_loc(ic-1,jc,kc) &
!                  &+ BC2(2) * f_loc(ic  ,jc,kc) &
!                  &+ BC2(3) * f_loc(ic+1,jc,kc) &
!                  &+ BC2(4) * f_loc(ic+2,jc,kc) &
!                  &+ BC2(5) * f_loc(ic+3,jc,kc)
!    
!    
!      ic = 3                                
!      df(ic,jc,kc) = BC3(1) * f_loc(ic-2,jc,kc) &
!                  &+ BC3(2) * f_loc(ic-1,jc,kc) &
!                  &+ BC3(3) * f_loc(ic  ,jc,kc) &
!                  &+ BC3(4) * f_loc(ic+1,jc,kc) &
!                  &+ BC3(5) * f_loc(ic+2,jc,kc)
!     enddo 
!    enddo
!   endif
!endif
!   if(npx == npx0 - 1) then
!    do kc = 1,nz_local
!     do jc = 1,Ny
!      ic = nx_local
!      df(ic,jc,kc) =- BC1(1) * f_loc(ic  ,jc,kc) &
!                   &- BC1(2) * f_loc(ic-1,jc,kc) &
!                   &- BC1(3) * f_loc(ic-2,jc,kc) &
!                   &- BC1(4) * f_loc(ic-3,jc,kc) &
!                   &- BC1(5) * f_loc(ic-4,jc,kc)
!
!      ic = nx_local-1
!      df(ic,jc,kc) =- BC2(1) * f_loc(ic+1,jc,kc) &
!                   &- BC2(2) * f_loc(ic  ,jc,kc) &
!                   &- BC2(3) * f_loc(ic-1,jc,kc) &
!                   &- BC2(4) * f_loc(ic-2,jc,kc) &
!                   &- BC2(5) * f_loc(ic-3,jc,kc)
!
!      ic = nx_local-2                                
!      df(ic,jc,kc) = -BC3(1) * f_loc(ic+2,jc,kc) &
!                   &- BC3(2) * f_loc(ic+1,jc,kc) &
!                   &- BC3(3) * f_loc(ic  ,jc,kc) &
!                   &- BC3(4) * f_loc(ic-1,jc,kc) &
!                   &- BC3(5) * f_loc(ic-2,jc,kc)
!     enddo 
!    enddo
!   endif
! 
!end subroutine Cal_Deri_Dxi_5th_up

subroutine Cal_Deri_Dxi_5th_ce(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   call Cal_Deri_Dxi_5th_ce_rows(df,f_loc,Ny)
end subroutine Cal_Deri_Dxi_5th_ce

subroutine Cal_Deri_Dxi_5th_ce_rows(df,f_loc,nrows)
   implicit none
   integer(ik), intent(in)::nrows
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   call centered_x_core(df,f_loc,nrows,.false.)
end subroutine Cal_Deri_Dxi_5th_ce_rows

subroutine centered_x_core(df,f_loc,nrows,subtract)
   implicit none
   integer(ik), intent(in)::nrows
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(inout)::  df(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   

   logical, intent(in) :: subtract
   if(.not.subtract)call zero_derivative_halo(df)
   call centered_x_slab(df(:,:,1:nz_local),f_loc,nrows,subtract,1,nz_local)
end subroutine centered_x_core

! The input retains the full stencil. The caller owns output halo initialization.
subroutine centered_x_slab(df,f_loc,nrows,subtract,kfirst,klast)
   implicit none
   integer(ik),intent(in)::kfirst,klast
   integer(ik), intent(in)::nrows
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(inout)::  df(1-overLap:nx_local+overLap,1:nrows,kfirst:klast)

   integer( kind = ik )::ic,jc,kc 

   logical, intent(in) :: subtract
   real(rk) :: deriv
   do kc = kfirst,klast
     do jc = 1, nrows
       do ic = merge(4,1,ModelType==1 .and. npx==0), nx_local-merge(3,0,npx==npx0-1)
        deriv = CO_FD_Center(-3) * f_loc(ic - 3,jc,kc) &
                    &+ CO_FD_Center(-2) * f_loc(ic - 2,jc,kc) &
                    &+ CO_FD_Center(-1) * f_loc(ic - 1,jc,kc) &
                    &+ CO_FD_Center( 0) * f_loc(ic    ,jc,kc) &
                    &+ CO_FD_Center( 1) * f_loc(ic + 1,jc,kc) &
                    &+ CO_FD_Center( 2) * f_loc(ic + 2,jc,kc) &
                    &+ CO_FD_Center( 3) * f_loc(ic + 3,jc,kc)
        if(subtract)deriv=df(ic,jc,kc)-deriv
        df(ic,jc,kc)=deriv
       enddo
     enddo
   enddo
   
  if( ModelType == 1)then
   if(npx == 0) then
    do kc = kfirst,klast
     do jc = 1,nrows
      ic = 1
      deriv = BC1(1) * f_loc(ic  ,jc,kc) &
                  &+ BC1(2) * f_loc(ic+1,jc,kc) &
                  &+ BC1(3) * f_loc(ic+2,jc,kc) &
                  &+ BC1(4) * f_loc(ic+3,jc,kc) &
                  &+ BC1(5) * f_loc(ic+4,jc,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv
  
      ic = 2
      deriv = BC2(1) * f_loc(ic-1,jc,kc) &
                  &+ BC2(2) * f_loc(ic  ,jc,kc) &
                  &+ BC2(3) * f_loc(ic+1,jc,kc) &
                  &+ BC2(4) * f_loc(ic+2,jc,kc) &
                  &+ BC2(5) * f_loc(ic+3,jc,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv
  
  
      ic = 3                                
      deriv = BC3(1) * f_loc(ic-2,jc,kc) &
                  &+ BC3(2) * f_loc(ic-1,jc,kc) &
                  &+ BC3(3) * f_loc(ic  ,jc,kc) &
                  &+ BC3(4) * f_loc(ic+1,jc,kc) &
                  &+ BC3(5) * f_loc(ic+2,jc,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv
     enddo 
    enddo
   endif
  
  endif
  
   if(npx == npx0 - 1) then
    do kc = kfirst,klast
     do jc = 1,nrows
      ic = nx_local
      deriv =- BC1(1) * f_loc(ic  ,jc,kc) &
                   &- BC1(2) * f_loc(ic-1,jc,kc) &
                   &- BC1(3) * f_loc(ic-2,jc,kc) &
                   &- BC1(4) * f_loc(ic-3,jc,kc) &
                   &- BC1(5) * f_loc(ic-4,jc,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv

      ic = nx_local-1
      deriv =- BC2(1) * f_loc(ic+1,jc,kc) &
                   &- BC2(2) * f_loc(ic  ,jc,kc) &
                   &- BC2(3) * f_loc(ic-1,jc,kc) &
                   &- BC2(4) * f_loc(ic-2,jc,kc) &
                   &- BC2(5) * f_loc(ic-3,jc,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv

      ic = nx_local-2                                
      deriv = -BC3(1) * f_loc(ic+2,jc,kc) &
                   &- BC3(2) * f_loc(ic+1,jc,kc) &
                   &- BC3(3) * f_loc(ic  ,jc,kc) &
                   &- BC3(4) * f_loc(ic-1,jc,kc) &
                   &- BC3(5) * f_loc(ic-2,jc,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv
     enddo 
    enddo
   endif
  
  
end subroutine centered_x_slab

!subroutine Cal_Deri_Dxi_5th_do(df,f_loc)
!   implicit none
!   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
!   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
!   
!   integer( kind = ik )::ic,jc,kc 
!
!   df = 0.d0;
!   ! To ensure the memory consist 
!   do kc = 1, nz_local
!     do jc = 1, Ny
!       do ic = 1, nx_local
!        df(ic,jc,kc) = CO_FD_Dowind(-3) * f_loc(ic - 3,jc,kc) &
!                    &+ CO_FD_Dowind(-2) * f_loc(ic - 2,jc,kc) &
!                    &+ CO_FD_Dowind(-1) * f_loc(ic - 1,jc,kc) &
!                    &+ CO_FD_Dowind( 0) * f_loc(ic    ,jc,kc) &
!                    &+ CO_FD_Dowind( 1) * f_loc(ic + 1,jc,kc) &
!                    &+ CO_FD_Dowind( 2) * f_loc(ic + 2,jc,kc) &
!                    &+ CO_FD_Dowind( 3) * f_loc(ic + 3,jc,kc)
!       enddo
!     enddo
!   enddo
!
!   
!   if( ModelType == 1)then  
!   if(npx == 0) then
!    do kc = 1,nz_local
!     do jc = 1,Ny
!      ic = 1  
!      df(ic,jc,kc) = BC1(1) * f_loc(ic  ,jc,kc) &
!                  &+ BC1(2) * f_loc(ic+1,jc,kc) &
!                  &+ BC1(3) * f_loc(ic+2,jc,kc) &
!                  &+ BC1(4) * f_loc(ic+3,jc,kc) &
!                  &+ BC1(5) * f_loc(ic+4,jc,kc)
!      
!      ic = 2
!      df(ic,jc,kc) = BC2(1) * f_loc(ic-1,jc,kc) &
!                  &+ BC2(2) * f_loc(ic  ,jc,kc) &
!                  &+ BC2(3) * f_loc(ic+1,jc,kc) &
!                  &+ BC2(4) * f_loc(ic+2,jc,kc) &
!                  &+ BC2(5) * f_loc(ic+3,jc,kc)
!
!
!      ic = 3                                
!      df(ic,jc,kc) = BC3(1) * f_loc(ic-2,jc,kc) &
!                  &+ BC3(2) * f_loc(ic-1,jc,kc) &
!                  &+ BC3(3) * f_loc(ic  ,jc,kc) &
!                  &+ BC3(4) * f_loc(ic+1,jc,kc) &
!                  &+ BC3(5) * f_loc(ic+2,jc,kc)
!     enddo 
!    enddo
!   endif
!   endif
!   
!   if(npx == npx0 - 1) then
!    do kc = 1,nz_local
!     do jc = 1,Ny
!      ic = nx_local
!      df(ic,jc,kc) =- BC1(1) * f_loc(ic  ,jc,kc) &
!                   &- BC1(2) * f_loc(ic-1,jc,kc) &
!                   &- BC1(3) * f_loc(ic-2,jc,kc) &
!                   &- BC1(4) * f_loc(ic-3,jc,kc) &
!                   &- BC1(5) * f_loc(ic-4,jc,kc)
!
!      ic = nx_local-1
!      df(ic,jc,kc) =- BC2(1) * f_loc(ic+1,jc,kc) &
!                   &- BC2(2) * f_loc(ic  ,jc,kc) &
!                   &- BC2(3) * f_loc(ic-1,jc,kc) &
!                   &- BC2(4) * f_loc(ic-2,jc,kc) &
!                   &- BC2(5) * f_loc(ic-3,jc,kc)
!
!      ic = nx_local-2                                
!      df(ic,jc,kc) = -BC3(1) * f_loc(ic+2,jc,kc) &
!                   &- BC3(2) * f_loc(ic+1,jc,kc) &
!                   &- BC3(3) * f_loc(ic  ,jc,kc) &
!                   &- BC3(4) * f_loc(ic-1,jc,kc) &
!                   &- BC3(5) * f_loc(ic-2,jc,kc)
!     enddo 
!    enddo
!   endif
!   
!   
!end subroutine Cal_Deri_Dxi_5th_do

! Eta direction normal derivatives f(:,:,:,:)
subroutine Cal_Deri_Deta_5th_up_numvar(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc,iVar 

   call zero_derivative_halo(df)
   call stencil_eta_row(df,f_loc,CO_FD_Upwind)

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = 1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC1(1) * f_loc(iVar,ic,jc  ,kc) &
                       &+ BC1(2) * f_loc(iVar,ic,jc+1,kc) &
                       &+ BC1(3) * f_loc(iVar,ic,jc+2,kc) &
                       &+ BC1(4) * f_loc(iVar,ic,jc+3,kc) &
                       &+ BC1(5) * f_loc(iVar,ic,jc+4,kc)
      enddo 
      jc = 2
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC2(1) * f_loc(iVar,ic,jc-1,kc) &
                       &+ BC2(2) * f_loc(iVar,ic,jc  ,kc) &
                       &+ BC2(3) * f_loc(iVar,ic,jc+1,kc) &
                       &+ BC2(4) * f_loc(iVar,ic,jc+2,kc) &
                       &+ BC2(5) * f_loc(iVar,ic,jc+3,kc)
      enddo

      jc = 3
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = BC3(1) * f_loc(iVar,ic,jc-2,kc) &
                       &+ BC3(2) * f_loc(iVar,ic,jc-1,kc) &
                       &+ BC3(3) * f_loc(iVar,ic,jc  ,kc) &
                       &+ BC3(4) * f_loc(iVar,ic,jc+1,kc) &
                       &+ BC3(5) * f_loc(iVar,ic,jc+2,kc)
      enddo
     enddo 
    enddo

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = Ny
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC1(1) * f_loc(iVar,ic,jc  ,kc) &
                        &- BC1(2) * f_loc(iVar,ic,jc-1,kc) &
                        &- BC1(3) * f_loc(iVar,ic,jc-2,kc) &
                        &- BC1(4) * f_loc(iVar,ic,jc-3,kc) &
                        &- BC1(5) * f_loc(iVar,ic,jc-4,kc)
      enddo

      jc = Ny - 1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC2(1) * f_loc(iVar,ic,jc+1,kc) &
                        &- BC2(2) * f_loc(iVar,ic,jc  ,kc) &
                        &- BC2(3) * f_loc(iVar,ic,jc-1,kc) &
                        &- BC2(4) * f_loc(iVar,ic,jc-2,kc) &
                        &- BC2(5) * f_loc(iVar,ic,jc-3,kc)
      enddo

      jc = Ny - 2
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = -BC3(1) * f_loc(iVar,ic,jc+2,kc) &
                        &- BC3(2) * f_loc(iVar,ic,jc+1,kc) &
                        &- BC3(3) * f_loc(iVar,ic,jc  ,kc) &
                        &- BC3(4) * f_loc(iVar,ic,jc-1,kc) &
                        &- BC3(5) * f_loc(iVar,ic,jc-2,kc)
      enddo
     enddo 
    enddo
end subroutine Cal_Deri_Deta_5th_up_numvar

subroutine Cal_Deri_Deta_5th_ce_numvar(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc,iVar 

   call zero_derivative_halo(df)
   call stencil_eta_row(df,f_loc,CO_FD_Center)

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = 1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC1(1) * f_loc(iVar,ic,jc  ,kc) &
                       &+ BC1(2) * f_loc(iVar,ic,jc+1,kc) &
                       &+ BC1(3) * f_loc(iVar,ic,jc+2,kc) &
                       &+ BC1(4) * f_loc(iVar,ic,jc+3,kc) &
                       &+ BC1(5) * f_loc(iVar,ic,jc+4,kc)
      enddo 
      jc = 2
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC2(1) * f_loc(iVar,ic,jc-1,kc) &
                       &+ BC2(2) * f_loc(iVar,ic,jc  ,kc) &
                       &+ BC2(3) * f_loc(iVar,ic,jc+1,kc) &
                       &+ BC2(4) * f_loc(iVar,ic,jc+2,kc) &
                       &+ BC2(5) * f_loc(iVar,ic,jc+3,kc)
      enddo

      jc = 3
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = BC3(1) * f_loc(iVar,ic,jc-2,kc) &
                       &+ BC3(2) * f_loc(iVar,ic,jc-1,kc) &
                       &+ BC3(3) * f_loc(iVar,ic,jc  ,kc) &
                       &+ BC3(4) * f_loc(iVar,ic,jc+1,kc) &
                       &+ BC3(5) * f_loc(iVar,ic,jc+2,kc)
      enddo
     enddo 
    enddo

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = Ny
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC1(1) * f_loc(iVar,ic,jc  ,kc) &
                        &- BC1(2) * f_loc(iVar,ic,jc-1,kc) &
                        &- BC1(3) * f_loc(iVar,ic,jc-2,kc) &
                        &- BC1(4) * f_loc(iVar,ic,jc-3,kc) &
                        &- BC1(5) * f_loc(iVar,ic,jc-4,kc)
      enddo

      jc = Ny - 1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC2(1) * f_loc(iVar,ic,jc+1,kc) &
                        &- BC2(2) * f_loc(iVar,ic,jc  ,kc) &
                        &- BC2(3) * f_loc(iVar,ic,jc-1,kc) &
                        &- BC2(4) * f_loc(iVar,ic,jc-2,kc) &
                        &- BC2(5) * f_loc(iVar,ic,jc-3,kc)
      enddo

      jc = Ny - 2
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = -BC3(1) * f_loc(iVar,ic,jc+2,kc) &
                        &- BC3(2) * f_loc(iVar,ic,jc+1,kc) &
                        &- BC3(3) * f_loc(iVar,ic,jc  ,kc) &
                        &- BC3(4) * f_loc(iVar,ic,jc-1,kc) &
                        &- BC3(5) * f_loc(iVar,ic,jc-2,kc)
      enddo
     enddo 
    enddo
end subroutine Cal_Deri_Deta_5th_ce_numvar

subroutine Cal_Deri_Deta_5th_do_numvar(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc,iVar 

   call zero_derivative_halo(df)
   call stencil_eta_row(df,f_loc,CO_FD_Dowind)

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = 1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC1(1) * f_loc(iVar,ic,jc  ,kc) &
                       &+ BC1(2) * f_loc(iVar,ic,jc+1,kc) &
                       &+ BC1(3) * f_loc(iVar,ic,jc+2,kc) &
                       &+ BC1(4) * f_loc(iVar,ic,jc+3,kc) &
                       &+ BC1(5) * f_loc(iVar,ic,jc+4,kc)
      enddo 
      jc = 2
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) = BC2(1) * f_loc(iVar,ic,jc-1,kc) &
                       &+ BC2(2) * f_loc(iVar,ic,jc  ,kc) &
                       &+ BC2(3) * f_loc(iVar,ic,jc+1,kc) &
                       &+ BC2(4) * f_loc(iVar,ic,jc+2,kc) &
                       &+ BC2(5) * f_loc(iVar,ic,jc+3,kc)
      enddo

      jc = 3
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = BC3(1) * f_loc(iVar,ic,jc-2,kc) &
                       &+ BC3(2) * f_loc(iVar,ic,jc-1,kc) &
                       &+ BC3(3) * f_loc(iVar,ic,jc  ,kc) &
                       &+ BC3(4) * f_loc(iVar,ic,jc+1,kc) &
                       &+ BC3(5) * f_loc(iVar,ic,jc+2,kc)
      enddo
     enddo 
    enddo

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = Ny
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC1(1) * f_loc(iVar,ic,jc  ,kc) &
                        &- BC1(2) * f_loc(iVar,ic,jc-1,kc) &
                        &- BC1(3) * f_loc(iVar,ic,jc-2,kc) &
                        &- BC1(4) * f_loc(iVar,ic,jc-3,kc) &
                        &- BC1(5) * f_loc(iVar,ic,jc-4,kc)
      enddo

      jc = Ny - 1
      do iVar = 1, NumVar
      df(iVar,ic,jc,kc) =- BC2(1) * f_loc(iVar,ic,jc+1,kc) &
                        &- BC2(2) * f_loc(iVar,ic,jc  ,kc) &
                        &- BC2(3) * f_loc(iVar,ic,jc-1,kc) &
                        &- BC2(4) * f_loc(iVar,ic,jc-2,kc) &
                        &- BC2(5) * f_loc(iVar,ic,jc-3,kc)
      enddo

      jc = Ny - 2
      do iVar = 1, NumVar                                
      df(iVar,ic,jc,kc) = -BC3(1) * f_loc(iVar,ic,jc+2,kc) &
                        &- BC3(2) * f_loc(iVar,ic,jc+1,kc) &
                        &- BC3(3) * f_loc(iVar,ic,jc  ,kc) &
                        &- BC3(4) * f_loc(iVar,ic,jc-1,kc) &
                        &- BC3(5) * f_loc(iVar,ic,jc-2,kc)
      enddo
     enddo 
    enddo
end subroutine Cal_Deri_Deta_5th_do_numvar

! Eta direction normal derivatives f(:,:,:)
subroutine Cal_Deri_Deta_5th_up(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc 

   call zero_derivative_halo(df)
   ! To ensure the memory consist 
   do kc = 1, nz_local
     do jc = 4, Ny-3
       do ic = 1, nx_local
        df(ic,jc,kc) = CO_FD_Upwind(-3) * f_loc(ic,jc - 3,kc) &
                    &+ CO_FD_Upwind(-2) * f_loc(ic,jc - 2,kc) &
                    &+ CO_FD_Upwind(-1) * f_loc(ic,jc - 1,kc) &
                    &+ CO_FD_Upwind( 0) * f_loc(ic,jc    ,kc) &
                    &+ CO_FD_Upwind( 1) * f_loc(ic,jc + 1,kc) &
                    &+ CO_FD_Upwind( 2) * f_loc(ic,jc + 2,kc) &
                    &+ CO_FD_Upwind( 3) * f_loc(ic,jc + 3,kc)
       enddo
     enddo
   enddo

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = 1
      df(ic,jc,kc) = BC1(1) * f_loc(ic,jc  ,kc) &
                  &+ BC1(2) * f_loc(ic,jc+1,kc) &
                  &+ BC1(3) * f_loc(ic,jc+2,kc) &
                  &+ BC1(4) * f_loc(ic,jc+3,kc) &
                  &+ BC1(5) * f_loc(ic,jc+4,kc)
                  
      jc = 2
      df(ic,jc,kc) = BC2(1) * f_loc(ic,jc-1,kc) &
                  &+ BC2(2) * f_loc(ic,jc  ,kc) &
                  &+ BC2(3) * f_loc(ic,jc+1,kc) &
                  &+ BC2(4) * f_loc(ic,jc+2,kc) &
                  &+ BC2(5) * f_loc(ic,jc+3,kc)

      jc = 3                                
      df(ic,jc,kc) = BC3(1) * f_loc(ic,jc-2,kc) &
                  &+ BC3(2) * f_loc(ic,jc-1,kc) &
                  &+ BC3(3) * f_loc(ic,jc  ,kc) &
                  &+ BC3(4) * f_loc(ic,jc+1,kc) &
                  &+ BC3(5) * f_loc(ic,jc+2,kc)
     enddo 
    enddo

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = Ny
      df(ic,jc,kc) =- BC1(1) * f_loc(ic,jc  ,kc) &
                   &- BC1(2) * f_loc(ic,jc-1,kc) &
                   &- BC1(3) * f_loc(ic,jc-2,kc) &
                   &- BC1(4) * f_loc(ic,jc-3,kc) &
                   &- BC1(5) * f_loc(ic,jc-4,kc)

      jc = Ny - 1
      df(ic,jc,kc) =- BC2(1) * f_loc(ic,jc+1,kc) &
                   &- BC2(2) * f_loc(ic,jc  ,kc) &
                   &- BC2(3) * f_loc(ic,jc-1,kc) &
                   &- BC2(4) * f_loc(ic,jc-2,kc) &
                   &- BC2(5) * f_loc(ic,jc-3,kc)

      jc = Ny - 2                                
      df(ic,jc,kc) =- BC3(1) * f_loc(ic,jc+2,kc) &
                   &- BC3(2) * f_loc(ic,jc+1,kc) &
                   &- BC3(3) * f_loc(ic,jc  ,kc) &
                   &- BC3(4) * f_loc(ic,jc-1,kc) &
                   &- BC3(5) * f_loc(ic,jc-2,kc)
     enddo 
    enddo
end subroutine Cal_Deri_Deta_5th_up

subroutine Cal_Deri_Deta_5th_ce(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   call centered_y_core(df,f_loc,.false.)
end subroutine Cal_Deri_Deta_5th_ce

subroutine centered_y_core(df,f_loc,subtract)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(inout)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   

   logical, intent(in) :: subtract
   if(.not.subtract)call zero_derivative_halo(df)
   call centered_y_slab(df(:,:,1:nz_local),f_loc,subtract,1,nz_local)
end subroutine centered_y_core

! The input retains the full stencil. The caller owns output halo initialization.
subroutine centered_y_slab(df,f_loc,subtract,kfirst,klast)
   implicit none
   integer(ik),intent(in)::kfirst,klast
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(inout)::  df(1-overLap:nx_local+overLap,1:Ny,kfirst:klast)

   integer( kind = ik )::ic,jc,kc 

   logical, intent(in) :: subtract
   real(rk) :: deriv
   do kc = kfirst,klast
     do jc = 4, Ny-3
       do ic = 1, nx_local
        deriv = CO_FD_Center(-3) * f_loc(ic,jc - 3,kc) &
                    &+ CO_FD_Center(-2) * f_loc(ic,jc - 2,kc) &
                    &+ CO_FD_Center(-1) * f_loc(ic,jc - 1,kc) &
                    &+ CO_FD_Center( 0) * f_loc(ic,jc    ,kc) &
                    &+ CO_FD_Center( 1) * f_loc(ic,jc + 1,kc) &
                    &+ CO_FD_Center( 2) * f_loc(ic,jc + 2,kc) &
                    &+ CO_FD_Center( 3) * f_loc(ic,jc + 3,kc)
        if(subtract)deriv=df(ic,jc,kc)-deriv
        df(ic,jc,kc)=deriv
       enddo
     enddo
   enddo

    do kc = kfirst,klast
     do ic = 1,nx_local
      jc = 1
      deriv = BC1(1) * f_loc(ic,jc  ,kc) &
                  &+ BC1(2) * f_loc(ic,jc+1,kc) &
                  &+ BC1(3) * f_loc(ic,jc+2,kc) &
                  &+ BC1(4) * f_loc(ic,jc+3,kc) &
                  &+ BC1(5) * f_loc(ic,jc+4,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv
                  
      jc = 2
      deriv = BC2(1) * f_loc(ic,jc-1,kc) &
                  &+ BC2(2) * f_loc(ic,jc  ,kc) &
                  &+ BC2(3) * f_loc(ic,jc+1,kc) &
                  &+ BC2(4) * f_loc(ic,jc+2,kc) &
                  &+ BC2(5) * f_loc(ic,jc+3,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv

      jc = 3                                
      deriv = BC3(1) * f_loc(ic,jc-2,kc) &
                  &+ BC3(2) * f_loc(ic,jc-1,kc) &
                  &+ BC3(3) * f_loc(ic,jc  ,kc) &
                  &+ BC3(4) * f_loc(ic,jc+1,kc) &
                  &+ BC3(5) * f_loc(ic,jc+2,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv
     enddo 
    enddo

    do kc = kfirst,klast
     do ic = 1,nx_local
      jc = Ny
      deriv =- BC1(1) * f_loc(ic,jc  ,kc) &
                   &- BC1(2) * f_loc(ic,jc-1,kc) &
                   &- BC1(3) * f_loc(ic,jc-2,kc) &
                   &- BC1(4) * f_loc(ic,jc-3,kc) &
                   &- BC1(5) * f_loc(ic,jc-4,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv

      jc = Ny - 1
      deriv =- BC2(1) * f_loc(ic,jc+1,kc) &
                   &- BC2(2) * f_loc(ic,jc  ,kc) &
                   &- BC2(3) * f_loc(ic,jc-1,kc) &
                   &- BC2(4) * f_loc(ic,jc-2,kc) &
                   &- BC2(5) * f_loc(ic,jc-3,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv

      jc = Ny - 2                                
      deriv = -BC3(1) * f_loc(ic,jc+2,kc) &
                   &- BC3(2) * f_loc(ic,jc+1,kc) &
                   &- BC3(3) * f_loc(ic,jc  ,kc) &
                   &- BC3(4) * f_loc(ic,jc-1,kc) &
                   &- BC3(5) * f_loc(ic,jc-2,kc)
      if(subtract)deriv=df(ic,jc,kc)-deriv
      df(ic,jc,kc)=deriv
     enddo 
    enddo
end subroutine centered_y_slab

subroutine Cal_Deri_Deta_5th_do(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc 

   call zero_derivative_halo(df)
   ! To ensure the memory consist 
   do kc = 1, nz_local
     do jc = 4, Ny-3
       do ic = 1, nx_local
        df(ic,jc,kc) = CO_FD_Dowind(-3) * f_loc(ic,jc - 3,kc) &
                    &+ CO_FD_Dowind(-2) * f_loc(ic,jc - 2,kc) &
                    &+ CO_FD_Dowind(-1) * f_loc(ic,jc - 1,kc) &
                    &+ CO_FD_Dowind( 0) * f_loc(ic,jc    ,kc) &
                    &+ CO_FD_Dowind( 1) * f_loc(ic,jc + 1,kc) &
                    &+ CO_FD_Dowind( 2) * f_loc(ic,jc + 2,kc) &
                    &+ CO_FD_Dowind( 3) * f_loc(ic,jc + 3,kc)
       enddo
     enddo
   enddo

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = 1
      df(ic,jc,kc) = BC1(1) * f_loc(ic,jc  ,kc) &
                  &+ BC1(2) * f_loc(ic,jc+1,kc) &
                  &+ BC1(3) * f_loc(ic,jc+2,kc) &
                  &+ BC1(4) * f_loc(ic,jc+3,kc) &
                  &+ BC1(5) * f_loc(ic,jc+4,kc)
                  
      jc = 2
      df(ic,jc,kc) = BC2(1) * f_loc(ic,jc-1,kc) &
                  &+ BC2(2) * f_loc(ic,jc  ,kc) &
                  &+ BC2(3) * f_loc(ic,jc+1,kc) &
                  &+ BC2(4) * f_loc(ic,jc+2,kc) &
                  &+ BC2(5) * f_loc(ic,jc+3,kc)

      jc = 3                                
      df(ic,jc,kc) = BC3(1) * f_loc(ic,jc-2,kc) &
                  &+ BC3(2) * f_loc(ic,jc-1,kc) &
                  &+ BC3(3) * f_loc(ic,jc  ,kc) &
                  &+ BC3(4) * f_loc(ic,jc+1,kc) &
                  &+ BC3(5) * f_loc(ic,jc+2,kc)
     enddo 
    enddo

    do kc = 1,nz_local
     do ic = 1,nx_local
      jc = Ny
      df(ic,jc,kc) =- BC1(1) * f_loc(ic,jc  ,kc) &
                   &- BC1(2) * f_loc(ic,jc-1,kc) &
                   &- BC1(3) * f_loc(ic,jc-2,kc) &
                   &- BC1(4) * f_loc(ic,jc-3,kc) &
                   &- BC1(5) * f_loc(ic,jc-4,kc)

      jc = Ny - 1
      df(ic,jc,kc) =- BC2(1) * f_loc(ic,jc+1,kc) &
                   &- BC2(2) * f_loc(ic,jc  ,kc) &
                   &- BC2(3) * f_loc(ic,jc-1,kc) &
                   &- BC2(4) * f_loc(ic,jc-2,kc) &
                   &- BC2(5) * f_loc(ic,jc-3,kc)

      jc = Ny - 2                                
      df(ic,jc,kc) = -BC3(1) * f_loc(ic,jc+2,kc) &
                   &- BC3(2) * f_loc(ic,jc+1,kc) &
                   &- BC3(3) * f_loc(ic,jc  ,kc) &
                   &- BC3(4) * f_loc(ic,jc-1,kc) &
                   &- BC3(5) * f_loc(ic,jc-2,kc)
     enddo 
    enddo
end subroutine Cal_Deri_Deta_5th_do

! Zeta direction normal derivatives f(:,:,:)
!subroutine Cal_Deri_Dzeta_5th_up(df,f_loc)
!   implicit none
!   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
!   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
!   
!   integer( kind = ik )::ic,jc,kc 
!
!   df = 0.d0;
!   ! To ensure the memory consist 
!   do kc = 1, nz_local
!     do jc = 1, Ny
!       do ic = 1, nx_local
!        df(ic,jc,kc) = CO_FD_Upwind(-3) * f_loc(ic,jc,kc - 3) &
!                    &+ CO_FD_Upwind(-2) * f_loc(ic,jc,kc - 2) &
!                    &+ CO_FD_Upwind(-1) * f_loc(ic,jc,kc - 1) &
!                    &+ CO_FD_Upwind( 0) * f_loc(ic,jc,kc    ) &
!                    &+ CO_FD_Upwind( 1) * f_loc(ic,jc,kc + 1) &
!                    &+ CO_FD_Upwind( 2) * f_loc(ic,jc,kc + 2) &
!                    &+ CO_FD_Upwind( 3) * f_loc(ic,jc,kc + 3)
!       enddo
!     enddo
!   enddo
!
!   if(npz == 0) then
!    do jc = 1,Ny
!     do ic = 1,nx_local
!      kc = 1
!      df(ic,jc,kc) = BC1(1) * f_loc(ic,jc,kc  ) &
!                  &+ BC1(2) * f_loc(ic,jc,kc+1) &
!                  &+ BC1(3) * f_loc(ic,jc,kc+2) &
!                  &+ BC1(4) * f_loc(ic,jc,kc+3) &
!                  &+ BC1(5) * f_loc(ic,jc,kc+4)
!                  
!      kc = 2
!      df(ic,jc,kc) = BC2(1) * f_loc(ic,jc,kc-1) &
!                  &+ BC2(2) * f_loc(ic,jc,kc  ) &
!                  &+ BC2(3) * f_loc(ic,jc,kc+1) &
!                  &+ BC2(4) * f_loc(ic,jc,kc+2) &
!                  &+ BC2(5) * f_loc(ic,jc,kc+3)
!
!      kc = 3                                
!      df(ic,jc,kc) = BC3(1) * f_loc(ic,jc,kc-2) &
!                  &+ BC3(2) * f_loc(ic,jc,kc-1) &
!                  &+ BC3(3) * f_loc(ic,jc,kc  ) &
!                  &+ BC3(4) * f_loc(ic,jc,kc+1) &
!                  &+ BC3(5) * f_loc(ic,jc,kc+2)
!     enddo 
!    enddo
!   endif
!
!   if(npz == npz0 - 1) then
!    do jc = 1,Ny
!     do ic = 1,nx_local
!      kc = nz_local
!      df(ic,jc,kc) =- BC1(1) * f_loc(ic,jc,kc  ) &
!                   &- BC1(2) * f_loc(ic,jc,kc-1) &
!                   &- BC1(3) * f_loc(ic,jc,kc-2) &
!                   &- BC1(4) * f_loc(ic,jc,kc-3) &
!                   &- BC1(5) * f_loc(ic,jc,kc-4)
!
!      kc = nz_local-1
!      df(ic,jc,kc) =- BC2(1) * f_loc(ic,jc,kc+1) &
!                   &- BC2(2) * f_loc(ic,jc,kc  ) &
!                   &- BC2(3) * f_loc(ic,jc,kc-1) &
!                   &- BC2(4) * f_loc(ic,jc,kc-2) &
!                   &- BC2(5) * f_loc(ic,jc,kc-3)
!
!      kc = nz_local-2                                
!      df(ic,jc,kc) = -BC3(1) * f_loc(ic,jc,kc+2) &
!                   &- BC3(2) * f_loc(ic,jc,kc+1) &
!                   &- BC3(3) * f_loc(ic,jc,kc  ) &
!                   &- BC3(4) * f_loc(ic,jc,kc-1) &
!                   &- BC3(5) * f_loc(ic,jc,kc-2)
!     enddo 
!    enddo
!   endif
!end subroutine Cal_Deri_Dzeta_5th_up

subroutine Cal_Deri_Dzeta_5th_ce(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc 

   call zero_derivative_halo(df)
   ! To ensure the memory consist 
   do kc = merge(4,1,npz==0), nz_local-merge(3,0,npz==npz0-1)
     do jc = 1, Ny
       do ic = 1, nx_local
        df(ic,jc,kc) = CO_FD_Center(-3) * f_loc(ic,jc,kc - 3) &
                    &+ CO_FD_Center(-2) * f_loc(ic,jc,kc - 2) &
                    &+ CO_FD_Center(-1) * f_loc(ic,jc,kc - 1) &
                    &+ CO_FD_Center( 0) * f_loc(ic,jc,kc    ) &
                    &+ CO_FD_Center( 1) * f_loc(ic,jc,kc + 1) &
                    &+ CO_FD_Center( 2) * f_loc(ic,jc,kc + 2) &
                    &+ CO_FD_Center( 3) * f_loc(ic,jc,kc + 3)
       enddo
     enddo
   enddo

   if(npz == 0) then
    do jc = 1,Ny
     do ic = 1,nx_local
      kc = 1
      df(ic,jc,kc) = BC1(1) * f_loc(ic,jc,kc  ) &
                  &+ BC1(2) * f_loc(ic,jc,kc+1) &
                  &+ BC1(3) * f_loc(ic,jc,kc+2) &
                  &+ BC1(4) * f_loc(ic,jc,kc+3) &
                  &+ BC1(5) * f_loc(ic,jc,kc+4)
                  
      kc = 2
      df(ic,jc,kc) = BC2(1) * f_loc(ic,jc,kc-1) &
                  &+ BC2(2) * f_loc(ic,jc,kc  ) &
                  &+ BC2(3) * f_loc(ic,jc,kc+1) &
                  &+ BC2(4) * f_loc(ic,jc,kc+2) &
                  &+ BC2(5) * f_loc(ic,jc,kc+3)

      kc = 3                                
      df(ic,jc,kc) = BC3(1) * f_loc(ic,jc,kc-2) &
                  &+ BC3(2) * f_loc(ic,jc,kc-1) &
                  &+ BC3(3) * f_loc(ic,jc,kc  ) &
                  &+ BC3(4) * f_loc(ic,jc,kc+1) &
                  &+ BC3(5) * f_loc(ic,jc,kc+2)
     enddo 
    enddo
   endif

   if(npz == npz0 - 1) then
    do jc = 1,Ny
     do ic = 1,nx_local
      kc = nz_local
      df(ic,jc,kc) =- BC1(1) * f_loc(ic,jc,kc  ) &
                   &- BC1(2) * f_loc(ic,jc,kc-1) &
                   &- BC1(3) * f_loc(ic,jc,kc-2) &
                   &- BC1(4) * f_loc(ic,jc,kc-3) &
                   &- BC1(5) * f_loc(ic,jc,kc-4)

      kc = nz_local-1
      df(ic,jc,kc) =- BC2(1) * f_loc(ic,jc,kc+1) &
                   &- BC2(2) * f_loc(ic,jc,kc  ) &
                   &- BC2(3) * f_loc(ic,jc,kc-1) &
                   &- BC2(4) * f_loc(ic,jc,kc-2) &
                   &- BC2(5) * f_loc(ic,jc,kc-3)

      kc = nz_local-2                                
      df(ic,jc,kc) = -BC3(1) * f_loc(ic,jc,kc+2) &
                   &- BC3(2) * f_loc(ic,jc,kc+1) &
                   &- BC3(3) * f_loc(ic,jc,kc  ) &
                   &- BC3(4) * f_loc(ic,jc,kc-1) &
                   &- BC3(5) * f_loc(ic,jc,kc-2)
     enddo 
    enddo
   endif
end subroutine Cal_Deri_Dzeta_5th_ce

!subroutine Cal_Deri_Dzeta_5th_do(df,f_loc)
!   implicit none
!   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
!   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
!   
!   integer( kind = ik )::ic,jc,kc 
!
!   df = 0.d0;
!   ! To ensure the memory consist 
!   do kc = 1, nz_local
!     do jc = 1, Ny
!       do ic = 1, nx_local
!        df(ic,jc,kc) = CO_FD_Dowind(-3) * f_loc(ic,jc,kc - 3) &
!                    &+ CO_FD_Dowind(-2) * f_loc(ic,jc,kc - 2) &
!                    &+ CO_FD_Dowind(-1) * f_loc(ic,jc,kc - 1) &
!                    &+ CO_FD_Dowind( 0) * f_loc(ic,jc,kc    ) &
!                    &+ CO_FD_Dowind( 1) * f_loc(ic,jc,kc + 1) &
!                    &+ CO_FD_Dowind( 2) * f_loc(ic,jc,kc + 2) &
!                    &+ CO_FD_Dowind( 3) * f_loc(ic,jc,kc + 3)
!       enddo
!     enddo
!   enddo
!
!   if(npz == 0) then
!    do jc = 1,Ny
!     do ic = 1,nx_local
!      kc = 1
!      df(ic,jc,kc) = BC1(1) * f_loc(ic,jc,kc  ) &
!                  &+ BC1(2) * f_loc(ic,jc,kc+1) &
!                  &+ BC1(3) * f_loc(ic,jc,kc+2) &
!                  &+ BC1(4) * f_loc(ic,jc,kc+3) &
!                  &+ BC1(5) * f_loc(ic,jc,kc+4)
!                  
!      kc = 2
!      df(ic,jc,kc) = BC2(1) * f_loc(ic,jc,kc-1) &
!                  &+ BC2(2) * f_loc(ic,jc,kc  ) &
!                  &+ BC2(3) * f_loc(ic,jc,kc+1) &
!                  &+ BC2(4) * f_loc(ic,jc,kc+2) &
!                  &+ BC2(5) * f_loc(ic,jc,kc+3)
!
!      kc = 3                                
!      df(ic,jc,kc) = BC3(1) * f_loc(ic,jc,kc-2) &
!                  &+ BC3(2) * f_loc(ic,jc,kc-1) &
!                  &+ BC3(3) * f_loc(ic,jc,kc  ) &
!                  &+ BC3(4) * f_loc(ic,jc,kc+1) &
!                  &+ BC3(5) * f_loc(ic,jc,kc+2)
!     enddo 
!    enddo
!   endif
!
!   if(npz == npz0 - 1) then
!    do jc = 1,Ny
!     do ic = 1,nx_local
!      kc = nz_local
!      df(ic,jc,kc) =- BC1(1) * f_loc(ic,jc,kc  ) &
!                   &- BC1(2) * f_loc(ic,jc,kc-1) &
!                   &- BC1(3) * f_loc(ic,jc,kc-2) &
!                   &- BC1(4) * f_loc(ic,jc,kc-3) &
!                   &- BC1(5) * f_loc(ic,jc,kc-4)
!
!      kc = nz_local-1
!      df(ic,jc,kc) =- BC2(1) * f_loc(ic,jc,kc+1) &
!                   &- BC2(2) * f_loc(ic,jc,kc  ) &
!                   &- BC2(3) * f_loc(ic,jc,kc-1) &
!                   &- BC2(4) * f_loc(ic,jc,kc-2) &
!                   &- BC2(5) * f_loc(ic,jc,kc-3)
!
!      kc = nz_local-2                                
!      df(ic,jc,kc) = -BC3(1) * f_loc(ic,jc,kc+2) &
!                   &- BC3(2) * f_loc(ic,jc,kc+1) &
!                   &- BC3(3) * f_loc(ic,jc,kc  ) &
!                   &- BC3(4) * f_loc(ic,jc,kc-1) &
!                   &- BC3(5) * f_loc(ic,jc,kc-2)
!     enddo 
!    enddo
!   endif
!end subroutine Cal_Deri_Dzeta_5th_do

! Zeta direction periodic derivatives f(:,:,:,:)
subroutine Cal_Deri_Dzeta_5th_up_per_numvar(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc,iVar 

   call zero_derivative_halo(df)
   call stencil_zeta_row(df,f_loc,CO_FD_Upwind)
end subroutine Cal_Deri_Dzeta_5th_up_per_numvar

subroutine Cal_Deri_Dzeta_5th_ce_per_numvar(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc,iVar 

   call zero_derivative_halo(df)
   call stencil_zeta_row(df,f_loc,CO_FD_Center)
end subroutine Cal_Deri_Dzeta_5th_ce_per_numvar

!subroutine cal_deri_dzeta_5th_ce_numvar(df,f_loc)
!   implicit none
!   real( kind = rk ), intent(in)::f_loc(1:numvar,1-overlap:nx_local+overlap,1:ny,1-overlap:nz_local+overlap)
!   real( kind = rk ), intent(out)::  df(1:numvar,1-overlap:nx_local+overlap,1:ny,1-overlap:nz_local+overlap)
!   
!   integer( kind = ik )::ic,jc,kc,ivar 
!
!   df = 0.d0;
!   ! to ensure the memory consist 
!   do kc = 1, nz_local
!     do jc = 1, ny
!       do ic = 1, nx_local
!        do ivar = 1,numvar
!        df(ivar,ic,jc,kc) = co_fd_center(-3) * f_loc(ivar,ic,jc,kc - 3) &
!                         &+ co_fd_center(-2) * f_loc(ivar,ic,jc,kc - 2) &
!                         &+ co_fd_center(-1) * f_loc(ivar,ic,jc,kc - 1) &
!                         &+ co_fd_center( 0) * f_loc(ivar,ic,jc,kc    ) &
!                         &+ co_fd_center( 1) * f_loc(ivar,ic,jc,kc + 1) &
!                         &+ co_fd_center( 2) * f_loc(ivar,ic,jc,kc + 2) &
!                         &+ co_fd_center( 3) * f_loc(ivar,ic,jc,kc + 3)
!        enddo
!       enddo
!     enddo
!   enddo
!   
!    if(npz == 0) then
!    do jc = 1,ny
!     do ic = 1,nx_local
!      kc = 1
!      do ivar = 1,numvar
!      df(ivar,ic,jc,kc) = bc1(1) * f_loc(ivar,ic,jc,kc  ) &
!                       &+ bc1(2) * f_loc(ivar,ic,jc,kc+1) &
!                       &+ bc1(3) * f_loc(ivar,ic,jc,kc+2) &
!                       &+ bc1(4) * f_loc(ivar,ic,jc,kc+3) &
!                       &+ bc1(5) * f_loc(ivar,ic,jc,kc+4)
!      enddo  
!      
!      kc = 2
!      do ivar = 1,numvar
!      df(ivar,ic,jc,kc) = bc2(1) * f_loc(ivar,ic,jc,kc-1) &
!                       &+ bc2(2) * f_loc(ivar,ic,jc,kc  ) &
!                       &+ bc2(3) * f_loc(ivar,ic,jc,kc+1) &
!                       &+ bc2(4) * f_loc(ivar,ic,jc,kc+2) &
!                       &+ bc2(5) * f_loc(ivar,ic,jc,kc+3)
!      enddo
!      kc = 3  
!      do ivar = 1,numvar
!      df(ivar,ic,jc,kc) = bc3(1) * f_loc(ivar,ic,jc,kc-2) &
!                       &+ bc3(2) * f_loc(ivar,ic,jc,kc-1) &
!                       &+ bc3(3) * f_loc(ivar,ic,jc,kc  ) &
!                       &+ bc3(4) * f_loc(ivar,ic,jc,kc+1) &
!                       &+ bc3(5) * f_loc(ivar,ic,jc,kc+2)
!      enddo
!     enddo 
!    enddo
!   endif
!
!   if(npz == npz0 - 1) then
!    do jc = 1,ny
!     do ic = 1,nx_local
!      kc = nz_local
!      do ivar = 1,numvar
!      df(ivar,ic,jc,kc) =- bc1(1) * f_loc(ivar,ic,jc,kc  ) &
!                        &- bc1(2) * f_loc(ivar,ic,jc,kc-1) &
!                        &- bc1(3) * f_loc(ivar,ic,jc,kc-2) &
!                        &- bc1(4) * f_loc(ivar,ic,jc,kc-3) &
!                        &- bc1(5) * f_loc(ivar,ic,jc,kc-4)
!      enddo
!      kc = nz_local-1
!      do ivar = 1,numvar
!      df(ivar,ic,jc,kc) =- bc2(1) * f_loc(ivar,ic,jc,kc+1) &
!                        &- bc2(2) * f_loc(ivar,ic,jc,kc  ) &
!                        &- bc2(3) * f_loc(ivar,ic,jc,kc-1) &
!                        &- bc2(4) * f_loc(ivar,ic,jc,kc-2) &
!                        &- bc2(5) * f_loc(ivar,ic,jc,kc-3)
!      enddo
!      kc = nz_local-2 
!      do ivar = 1,numvar
!      df(ivar,ic,jc,kc) = -bc3(1) * f_loc(ivar,ic,jc,kc+2) &
!                        &- bc3(2) * f_loc(ivar,ic,jc,kc+1) &
!                        &- bc3(3) * f_loc(ivar,ic,jc,kc  ) &
!                        &- bc3(4) * f_loc(ivar,ic,jc,kc-1) &
!                        &- bc3(5) * f_loc(ivar,ic,jc,kc-2)
!      enddo
!     enddo 
!    enddo
!   endif
!   
!   
!   
!end subroutine cal_deri_dzeta_5th_ce_numvar


subroutine Cal_Deri_Dzeta_5th_do_per_numvar(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc,iVar 

   call zero_derivative_halo(df)
   call stencil_zeta_row(df,f_loc,CO_FD_Dowind)
end subroutine Cal_Deri_Dzeta_5th_do_per_numvar

! Zeta direction periodic derivatives f(:,:,:)
subroutine Cal_Deri_Dzeta_5th_up_per(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc 

   call zero_derivative_halo(df)
   ! To ensure the memory consist 
   do kc = 1, nz_local
     do jc = 1, Ny
       do ic = 1, nx_local
        df(ic,jc,kc) = CO_FD_Upwind(-3) * f_loc(ic,jc,kc - 3) &
                    &+ CO_FD_Upwind(-2) * f_loc(ic,jc,kc - 2) &
                    &+ CO_FD_Upwind(-1) * f_loc(ic,jc,kc - 1) &
                    &+ CO_FD_Upwind( 0) * f_loc(ic,jc,kc    ) &
                    &+ CO_FD_Upwind( 1) * f_loc(ic,jc,kc + 1) &
                    &+ CO_FD_Upwind( 2) * f_loc(ic,jc,kc + 2) &
                    &+ CO_FD_Upwind( 3) * f_loc(ic,jc,kc + 3)
       enddo
     enddo
   enddo
end subroutine Cal_Deri_Dzeta_5th_up_per

subroutine Cal_Deri_Dzeta_5th_ce_per(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   call Cal_Deri_Dzeta_5th_ce_per_rows(df,f_loc,Ny)
end subroutine Cal_Deri_Dzeta_5th_ce_per

subroutine Cal_Deri_Dzeta_5th_ce_per_rows(df,f_loc,nrows)
   implicit none
   integer(ik), intent(in)::nrows
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   call centered_z_core(df,f_loc,nrows,.false.)
end subroutine Cal_Deri_Dzeta_5th_ce_per_rows

subroutine centered_z_core(df,f_loc,nrows,subtract)
   implicit none
   integer(ik), intent(in)::nrows
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(inout)::  df(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   

   logical, intent(in) :: subtract
   if(.not.subtract)call zero_derivative_halo(df)
   call centered_z_slab(df(:,:,1:nz_local),f_loc,nrows,subtract,1,nz_local)
end subroutine centered_z_core

! The input retains the full stencil. The caller owns output halo initialization.
subroutine centered_z_slab(df,f_loc,nrows,subtract,kfirst,klast)
   implicit none
   integer(ik),intent(in)::kfirst,klast
   integer(ik), intent(in)::nrows
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:nrows,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(inout)::  df(1-overLap:nx_local+overLap,1:nrows,kfirst:klast)

   integer( kind = ik )::ic,jc,kc 

   logical, intent(in) :: subtract
   real(rk) :: deriv
   do kc = kfirst,klast
     do jc = 1, nrows
       do ic = 1, nx_local
        deriv = CO_FD_Center(-3) * f_loc(ic,jc,kc - 3) &
                    &+ CO_FD_Center(-2) * f_loc(ic,jc,kc - 2) &
                    &+ CO_FD_Center(-1) * f_loc(ic,jc,kc - 1) &
                    &+ CO_FD_Center( 0) * f_loc(ic,jc,kc    ) &
                    &+ CO_FD_Center( 1) * f_loc(ic,jc,kc + 1) &
                    &+ CO_FD_Center( 2) * f_loc(ic,jc,kc + 2) &
                    &+ CO_FD_Center( 3) * f_loc(ic,jc,kc + 3)
        if(subtract)deriv=df(ic,jc,kc)-deriv
        df(ic,jc,kc)=deriv
       enddo
     enddo
   enddo
end subroutine centered_z_slab

subroutine Cal_Deri_Dzeta_5th_do_per(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,jc,kc 

   call zero_derivative_halo(df)
   ! To ensure the memory consist 
   do kc = 1, nz_local
     do jc = 1, Ny
       do ic = 1, nx_local
        df(ic,jc,kc) = CO_FD_Dowind(-3) * f_loc(ic,jc,kc - 3) &
                    &+ CO_FD_Dowind(-2) * f_loc(ic,jc,kc - 2) &
                    &+ CO_FD_Dowind(-1) * f_loc(ic,jc,kc - 1) &
                    &+ CO_FD_Dowind( 0) * f_loc(ic,jc,kc    ) &
                    &+ CO_FD_Dowind( 1) * f_loc(ic,jc,kc + 1) &
                    &+ CO_FD_Dowind( 2) * f_loc(ic,jc,kc + 2) &
                    &+ CO_FD_Dowind( 3) * f_loc(ic,jc,kc + 3)
       enddo
     enddo
   enddo
end subroutine Cal_Deri_Dzeta_5th_do_per

! 2D
! Xi direction normal derivatives f(:,:)
subroutine Cal_Deri_SurfDxi_5th_ce(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,kc 

   call zero_derivative_halo(df)
   ! To ensure the memory consist 
   do kc = 1, nz_local
     do ic = merge(4,1,ModelType==1 .and. npx==0), nx_local-merge(3,0,npx==npx0-1)
       df(ic,kc) = CO_FD_Center(-3) * f_loc(ic - 3,kc) &
                &+ CO_FD_Center(-2) * f_loc(ic - 2,kc) &
                &+ CO_FD_Center(-1) * f_loc(ic - 1,kc) &
                &+ CO_FD_Center( 0) * f_loc(ic    ,kc) &
                &+ CO_FD_Center( 1) * f_loc(ic + 1,kc) &
                &+ CO_FD_Center( 2) * f_loc(ic + 2,kc) &
                &+ CO_FD_Center( 3) * f_loc(ic + 3,kc)
     enddo
   enddo

   if( ModelType == 1)then
       
   if(npx == 0) then
    do kc = 1,nz_local
        
      ic = 1
      df(ic,kc) = BC1(1) * f_loc(ic  ,kc) &
               &+ BC1(2) * f_loc(ic+1,kc) &
               &+ BC1(3) * f_loc(ic+2,kc) &
               &+ BC1(4) * f_loc(ic+3,kc) &
               &+ BC1(5) * f_loc(ic+4,kc)
   
      ic = 2
      df(ic,kc) = BC2(1) * f_loc(ic-1,kc) &
               &+ BC2(2) * f_loc(ic  ,kc) &
               &+ BC2(3) * f_loc(ic+1,kc) &
               &+ BC2(4) * f_loc(ic+2,kc) &
               &+ BC2(5) * f_loc(ic+3,kc)
       
      ic = 3                                
      df(ic,kc) = BC3(1) * f_loc(ic-2,kc) &
               &+ BC3(2) * f_loc(ic-1,kc) &
               &+ BC3(3) * f_loc(ic  ,kc) &
               &+ BC3(4) * f_loc(ic+1,kc) &
               &+ BC3(5) * f_loc(ic+2,kc) 
    enddo
   endif
   endif
   !
   if(npx == npx0 - 1) then
    do kc = 1,nz_local
      ic = nx_local
      df(ic,kc) =- BC1(1) * f_loc(ic  ,kc) &
                &- BC1(2) * f_loc(ic-1,kc) &
                &- BC1(3) * f_loc(ic-2,kc) &
                &- BC1(4) * f_loc(ic-3,kc) &
                &- BC1(5) * f_loc(ic-4,kc)
      
      ic = nx_local-1
      df(ic,kc) =- BC2(1) * f_loc(ic+1,kc) &
                &- BC2(2) * f_loc(ic  ,kc) &
                &- BC2(3) * f_loc(ic-1,kc) &
                &- BC2(4) * f_loc(ic-2,kc) &
                &- BC2(5) * f_loc(ic-3,kc)
      
      ic = nx_local-2                                
      df(ic,kc) = -BC3(1) * f_loc(ic+2,kc) &
                &- BC3(2) * f_loc(ic+1,kc) &
                &- BC3(3) * f_loc(ic  ,kc) &
                &- BC3(4) * f_loc(ic-1,kc) &
                &- BC3(5) * f_loc(ic-2,kc)
    enddo
   endif
   
  
   
end subroutine Cal_Deri_SurfDxi_5th_ce

! Zeta direction normal derivatives f(:,:)
subroutine Cal_Deri_SurfDzeta_5th_ce(df,f_loc)
   implicit none
   real( kind = rk ), intent(in)::f_loc(1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)
   real( kind = rk ), intent(out)::  df(1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)
   
   integer( kind = ik )::ic,kc 

   call zero_derivative_halo(df)
   ! To ensure the memory consist 
   
   do kc = merge(4,1,ModelType==1 .and. npz==0), nz_local-merge(3,0,ModelType==1 .and. npz==npz0-1)
       do ic = 1, nx_local
           
           df(ic,kc) = CO_FD_Center(-3) * f_loc(ic,kc - 3) &
                    &+ CO_FD_Center(-2) * f_loc(ic,kc - 2) &
                    &+ CO_FD_Center(-1) * f_loc(ic,kc - 1) &
                    &+ CO_FD_Center( 0) * f_loc(ic,kc    ) &
                    &+ CO_FD_Center( 1) * f_loc(ic,kc + 1) &
                    &+ CO_FD_Center( 2) * f_loc(ic,kc + 2) &
                    &+ CO_FD_Center( 3) * f_loc(ic,kc + 3)
           
          
       enddo
   enddo
   
if (ModelType == 1)then
   if(npz == 0) then
     do ic = 1,nx_local
      kc = 1
      df(ic,kc) = BC1(1) * f_loc(ic,kc  ) &
               &+ BC1(2) * f_loc(ic,kc+1) &
               &+ BC1(3) * f_loc(ic,kc+2) &
               &+ BC1(4) * f_loc(ic,kc+3) &
               &+ BC1(5) * f_loc(ic,kc+4)
                  
      kc = 2
      df(ic,kc) = BC2(1) * f_loc(ic,kc-1) &
               &+ BC2(2) * f_loc(ic,kc  ) &
               &+ BC2(3) * f_loc(ic,kc+1) &
               &+ BC2(4) * f_loc(ic,kc+2) &
               &+ BC2(5) * f_loc(ic,kc+3)

      kc = 3                                
      df(ic,kc) = BC3(1) * f_loc(ic,kc-2) &
               &+ BC3(2) * f_loc(ic,kc-1) &
               &+ BC3(3) * f_loc(ic,kc  ) &
               &+ BC3(4) * f_loc(ic,kc+1) &
               &+ BC3(5) * f_loc(ic,kc+2) 
    enddo
   endif

   if(npz == npz0 - 1) then
     do ic = 1,nx_local
      kc = nz_local
      df(ic,kc) =- BC1(1) * f_loc(ic,kc  ) &
                &- BC1(2) * f_loc(ic,kc-1) &
                &- BC1(3) * f_loc(ic,kc-2) &
                &- BC1(4) * f_loc(ic,kc-3) &
                &- BC1(5) * f_loc(ic,kc-4)

      kc = nz_local-1
      df(ic,kc) =- BC2(1) * f_loc(ic,kc+1) &
                &- BC2(2) * f_loc(ic,kc  ) &
                &- BC2(3) * f_loc(ic,kc-1) &
                &- BC2(4) * f_loc(ic,kc-2) &
                &- BC2(5) * f_loc(ic,kc-3)

      kc = nz_local-2                                
      df(ic,kc) = -BC3(1) * f_loc(ic,kc+2) &
                &- BC3(2) * f_loc(ic,kc+1) &
                &- BC3(3) * f_loc(ic,kc  ) &!
                &- BC3(4) * f_loc(ic,kc-1) &
                &- BC3(5) * f_loc(ic,kc-2)
     enddo 
   endif
   
endif

end subroutine Cal_Deri_SurfDzeta_5th_ce



END MODULE FD5_Order

! Exact linear maps used by both the primal and its generated tangent.

subroutine sf_fill_pole_scalar(f,nx,ny,nz,overlap,parity)
use MPI_Global,only:npx
implicit none
integer,intent(in)::nx,ny,nz,overlap,parity
real(8),intent(inout)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
if(npx==0 .and. parity/=0)then
    block
        real(8)::opposite(overlap,ny,nz)
        call sf_pole_shift(f(1:overlap,:,1:nz),opposite,overlap*ny,nz)
        f(0:1-overlap:-1,:,1:nz)=parity*opposite
    end block
endif
end subroutine sf_fill_pole_scalar

subroutine sf_fill_pole_vector(f,nx,ny,nz,overlap,parity)
use MPI_Global,only:npx
implicit none
integer,intent(in)::nx,ny,nz,overlap,parity
real(8),intent(inout)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
if(npx==0 .and. parity/=0)then
    block
        real(8)::opposite(5,overlap,ny,nz)
        call sf_pole_shift(f(:,1:overlap,:,1:nz),opposite,5*overlap*ny,nz)
        f(:,0:1-overlap:-1,:,1:nz)=parity*opposite
    end block
endif
end subroutine sf_fill_pole_vector

subroutine sf_fill_pole_surface(f,nx,nz,overlap,parity)
use MPI_Global,only:npx
implicit none
integer,intent(in)::nx,nz,overlap,parity
real(8),intent(inout)::f(1-overlap:nx+overlap,1-overlap:nz+overlap)
if(npx==0 .and. parity/=0)then
    block
        real(8)::opposite(overlap,nz)
        call sf_pole_shift(f(1:overlap,1:nz),opposite,overlap,nz)
        f(0:1-overlap:-1,1:nz)=parity*opposite
    end block
endif
end subroutine sf_fill_pole_surface

subroutine sf_halo_scalar(f,nx,ny,nz,overlap,parity)
use SF_CFD_Global,only:modeltype
use MPI_Global,only:npx,Parallel_Exchange
implicit none
integer,intent(in)::nx,ny,nz,overlap,parity
real(8),intent(inout)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
if(npx==0 .and. modeltype/=1 .and. parity/=0)call sf_fill_pole_scalar(f,nx,ny,nz,overlap,parity)
call Parallel_Exchange(f)
end subroutine sf_halo_scalar

subroutine sf_halo_scalar_d(f,fd,nx,ny,nz,overlap,parity)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap,parity
 real(8),intent(inout)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_halo_scalar(f,nx,ny,nz,overlap,parity)
 call sf_halo_scalar(fd,nx,ny,nz,overlap,parity)
end subroutine sf_halo_scalar_d

subroutine sf_halo_vector(f,nx,ny,nz,overlap,parity)
use SF_CFD_Global,only:modeltype
use MPI_Global,only:npx,Parallel_Exchange_NumVar
implicit none
integer,intent(in)::nx,ny,nz,overlap,parity
real(8),intent(inout)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
if(npx==0 .and. modeltype/=1 .and. parity/=0)call sf_fill_pole_vector(f,nx,ny,nz,overlap,parity)
call Parallel_Exchange_NumVar(f)
end subroutine sf_halo_vector

subroutine sf_halo_vector_d(f,fd,nx,ny,nz,overlap,parity)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap,parity
 real(8),intent(inout)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_halo_vector(f,nx,ny,nz,overlap,parity)
 call sf_halo_vector(fd,nx,ny,nz,overlap,parity)
end subroutine sf_halo_vector_d

subroutine sf_halo_surface(f,nx,nz,overlap,parity)
use SF_CFD_Global,only:modeltype
use MPI_Global,only:npx,Parallel_Exchange_Surface
implicit none
integer,intent(in)::nx,nz,overlap,parity
real(8),intent(inout)::f(1-overlap:nx+overlap,1-overlap:nz+overlap)
if(npx==0 .and. modeltype/=1 .and. parity/=0)call sf_fill_pole_surface(f,nx,nz,overlap,parity)
call Parallel_Exchange_Surface(f)
end subroutine sf_halo_surface

subroutine sf_halo_surface_d(f,fd,nx,nz,overlap,parity)
 implicit none
 integer,intent(in)::nx,nz,overlap,parity
 real(8),intent(inout)::f(1-overlap:nx+overlap,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call sf_halo_surface(f,nx,nz,overlap,parity)
 call sf_halo_surface(fd,nx,nz,overlap,parity)
end subroutine sf_halo_surface_d

subroutine sf_surf_x(df,f,nx,nz,overlap)
 use FD5_Order,only: Cal_Deri_SurfDxi_5th_ce
 implicit none
 integer,intent(in)::nx,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call Cal_Deri_SurfDxi_5th_ce(df,f)
end subroutine sf_surf_x

subroutine sf_surf_x_d(df,dfd,f,fd,nx,nz,overlap)
 implicit none
 integer,intent(in)::nx,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call sf_surf_x(df,f,nx,nz,overlap)
 call sf_surf_x(dfd,fd,nx,nz,overlap)
end subroutine sf_surf_x_d

subroutine sf_surf_z(df,f,nx,nz,overlap)
 use FD5_Order,only: Cal_Deri_SurfDzeta_5th_ce
 implicit none
 integer,intent(in)::nx,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call Cal_Deri_SurfDzeta_5th_ce(df,f)
end subroutine sf_surf_z

subroutine sf_surf_z_d(df,dfd,f,fd,nx,nz,overlap)
 implicit none
 integer,intent(in)::nx,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,1-overlap:nz+overlap)
 call sf_surf_z(df,f,nx,nz,overlap)
 call sf_surf_z(dfd,fd,nx,nz,overlap)
end subroutine sf_surf_z_d

subroutine sf_grad_x(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dxi_5th_ce_rows
 use FD1st_order,only: Cal_Deri_Dxi_2nd_ce_rows
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dxi_2nd_ce_rows(df,f,ny)
 else
 call Cal_Deri_Dxi_5th_ce_rows(df,f,ny)
 endif
end subroutine sf_grad_x

subroutine sf_grad_x_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_grad_x(df,f,nx,ny,nz,overlap)
 call sf_grad_x(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_grad_x_d

subroutine sf_grad_y(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Deta_5th_ce
 use FD1st_order,only: Cal_Deri_Deta_2nd_ce
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Deta_2nd_ce(df,f)
 else
 call Cal_Deri_Deta_5th_ce(df,f)
 endif
end subroutine sf_grad_y

subroutine sf_grad_y_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_grad_y(df,f,nx,ny,nz,overlap)
 call sf_grad_y(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_grad_y_d

subroutine sf_grad_z(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dzeta_5th_ce_per_rows
 use FD1st_order,only: Cal_Deri_Dzeta_2nd_ce_per_rows
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dzeta_2nd_ce_per_rows(df,f,ny)
 else
 call Cal_Deri_Dzeta_5th_ce_per_rows(df,f,ny)
 endif
end subroutine sf_grad_z

subroutine sf_grad_z_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_grad_z(df,f,nx,ny,nz,overlap)
 call sf_grad_z(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_grad_z_d

subroutine sf_up_x(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dxi_5th_up_numvar
 use FD1st_order,only: Cal_Deri_Dxi_1st_up_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dxi_1st_up_numvar(df,f)
 else
 call Cal_Deri_Dxi_5th_up_numvar(df,f)
 endif
end subroutine sf_up_x

subroutine sf_up_x_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_up_x(df,f,nx,ny,nz,overlap)
 call sf_up_x(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_up_x_d

subroutine sf_down_x(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dxi_5th_do_numvar
 use FD1st_order,only: Cal_Deri_Dxi_1st_do_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dxi_1st_do_numvar(df,f)
 else
 call Cal_Deri_Dxi_5th_do_numvar(df,f)
 endif
end subroutine sf_down_x

subroutine sf_down_x_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_down_x(df,f,nx,ny,nz,overlap)
 call sf_down_x(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_down_x_d

subroutine sf_up_y(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Deta_5th_up_numvar
 use FD1st_order,only: Cal_Deri_Deta_1st_up_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Deta_1st_up_numvar(df,f)
 else
 call Cal_Deri_Deta_5th_up_numvar(df,f)
 endif
end subroutine sf_up_y

subroutine sf_up_y_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_up_y(df,f,nx,ny,nz,overlap)
 call sf_up_y(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_up_y_d

subroutine sf_down_y(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Deta_5th_do_numvar
 use FD1st_order,only: Cal_Deri_Deta_1st_do_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Deta_1st_do_numvar(df,f)
 else
 call Cal_Deri_Deta_5th_do_numvar(df,f)
 endif
end subroutine sf_down_y

subroutine sf_down_y_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_down_y(df,f,nx,ny,nz,overlap)
 call sf_down_y(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_down_y_d

subroutine sf_up_z(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dzeta_5th_up_per_numvar
 use FD1st_order,only: Cal_Deri_Dzeta_1st_up_per_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dzeta_1st_up_per_numvar(df,f)
 else
 call Cal_Deri_Dzeta_5th_up_per_numvar(df,f)
 endif
end subroutine sf_up_z

subroutine sf_up_z_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_up_z(df,f,nx,ny,nz,overlap)
 call sf_up_z(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_up_z_d

subroutine sf_down_z(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dzeta_5th_do_per_numvar
 use FD1st_order,only: Cal_Deri_Dzeta_1st_do_per_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dzeta_1st_do_per_numvar(df,f)
 else
 call Cal_Deri_Dzeta_5th_do_per_numvar(df,f)
 endif
end subroutine sf_down_z

subroutine sf_down_z_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_down_z(df,f,nx,ny,nz,overlap)
 call sf_down_z(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_down_z_d

subroutine sf_center_x(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dxi_5th_ce_numvar
 use FD1st_order,only: Cal_Deri_Dxi_2nd_ce_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dxi_2nd_ce_numvar(df,f)
 else
 call Cal_Deri_Dxi_5th_ce_numvar(df,f)
 endif
end subroutine sf_center_x

subroutine sf_center_x_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_center_x(df,f,nx,ny,nz,overlap)
 call sf_center_x(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_center_x_d

subroutine sf_center_y(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Deta_5th_ce_numvar
 use FD1st_order,only: Cal_Deri_Deta_2nd_ce_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Deta_2nd_ce_numvar(df,f)
 else
 call Cal_Deri_Deta_5th_ce_numvar(df,f)
 endif
end subroutine sf_center_y

subroutine sf_center_y_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_center_y(df,f,nx,ny,nz,overlap)
 call sf_center_y(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_center_y_d

subroutine sf_center_z(df,f,nx,ny,nz,overlap)
 use FD5_Order,only: Cal_Deri_Dzeta_5th_ce_per_numvar
 use FD1st_order,only: Cal_Deri_Dzeta_2nd_ce_per_numvar
 use SF_CFD_Global,only: Select_Scheme
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 if(Select_Scheme == 1)then
 call Cal_Deri_Dzeta_2nd_ce_per_numvar(df,f)
 else
 call Cal_Deri_Dzeta_5th_ce_per_numvar(df,f)
 endif
end subroutine sf_center_z

subroutine sf_center_z_d(df,dfd,f,fd,nx,ny,nz,overlap)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap
 real(8),intent(in)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),fd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(out)::df(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap),dfd(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 call sf_center_z(df,f,nx,ny,nz,overlap)
 call sf_center_z(dfd,fd,nx,ny,nz,overlap)
end subroutine sf_center_z_d

! Each pole ghost layer has exactly one donor. Exchange just the
! contiguous intervals on the opposite side, including uneven splits.
subroutine sf_pole_shift(src,dst,width,nlocal)
use SF_CFD_Global,only:Nz
use MPI_Global,only:npz0,s=>pole_send,r=>pole_recv,MPI_DOUBLE_PRECISION, &
                    MPI_STATUS_IGNORE,MPI_STATUSES_IGNORE,MPI_COMM_WORLD
implicit none
integer,intent(in)::width,nlocal
real(8),intent(in)::src(width,nlocal)
real(8),intent(out)::dst(width,nlocal)
integer::j,ier,req(2)
if(npz0==1)then
    dst=cshift(src,Nz/2,dim=2)
else if(s%n==1 .and. r%n==1)then
    call MPI_Sendrecv(src,width*nlocal,MPI_DOUBLE_PRECISION,s%peer(1),207, &
                      dst,width*nlocal,MPI_DOUBLE_PRECISION,r%peer(1),207,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ier)
else
    do j=1,r%n
        call MPI_Irecv(dst(1,r%first(j)),width*r%layers(j),MPI_DOUBLE_PRECISION, &
                       r%peer(j),207,MPI_COMM_WORLD,req(j),ier)
    enddo
    do j=1,s%n
        call MPI_Send(src(1,s%first(j)),width*s%layers(j),MPI_DOUBLE_PRECISION, &
                      s%peer(j),207,MPI_COMM_WORLD,ier)
    enddo
    call MPI_Waitall(r%n,req,MPI_STATUSES_IGNORE,ier)
endif
end subroutine sf_pole_shift

! Single-direction difference operators need only the matching face.
subroutine sf_halo_x_scalar(f,nx,ny,nz,overlap,parity)
use SF_CFD_Global,only:modeltype
use MPI_Global,only:npx,exchange_boundary_x
implicit none
integer,intent(in)::nx,ny,nz,overlap,parity
real(8),intent(inout)::f(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
if(npx==0 .and. modeltype/=1 .and. parity/=0)call sf_fill_pole_scalar(f,nx,ny,nz,overlap,parity)
call exchange_boundary_x(f)
end subroutine sf_halo_x_scalar

subroutine sf_halo_x_vector(f,nx,ny,nz,overlap,parity)
use SF_CFD_Global,only:modeltype
use MPI_Global,only:npx,exchange_boundary_x_numvar
implicit none
integer,intent(in)::nx,ny,nz,overlap,parity
real(8),intent(inout)::f(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
if(npx==0 .and. modeltype/=1 .and. parity/=0)call sf_fill_pole_vector(f,nx,ny,nz,overlap,parity)
call exchange_boundary_x_numvar(f)
end subroutine sf_halo_x_vector

subroutine sf_halo_x_surface_vector(f,nx,nz,overlap,parity)
use SF_CFD_Global,only:modeltype
use MPI_Global,only:npx,exchange_boundary_x_surface_numvar
implicit none
integer,intent(in)::nx,nz,overlap,parity
real(8),intent(inout)::f(5,1-overlap:nx+overlap,1-overlap:nz+overlap)
if(npx==0 .and. modeltype/=1 .and. parity/=0)then
    block
        real(8)::opposite(5,overlap,nz)
        call sf_pole_shift(f(:,1:overlap,1:nz),opposite,5*overlap,nz)
        f(:,0:1-overlap:-1,1:nz)=parity*opposite
    end block
endif
call exchange_boundary_x_surface_numvar(f)
end subroutine sf_halo_x_surface_vector
