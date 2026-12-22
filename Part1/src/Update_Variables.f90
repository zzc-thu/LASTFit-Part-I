! Apply the same projection differentiated inside the coupled primal.
subroutine Update_Variables
 implicit none
 call sf_project_global
end subroutine Update_Variables

! Conservative state projection shared by nonlinear and AD code.
subroutine sf_project_given_normal(q,sv,snx,sny,snz,wnx,wny,wnz, &
   rf,uf,vf,wf,pf,nx,ny,nz,overlap,gamma,mach,twall,model,px,pxcount,scheme)
 implicit none
 integer,intent(in)::nx,ny,nz,overlap,model,px,pxcount,scheme
 real(8),intent(in)::gamma,mach,twall
 real(8),intent(inout)::q(5,1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(in)::sv(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(in)::snx(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(in)::sny(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(in)::snz(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(in)::wnx(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(in)::wny(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(in)::wnz(1-overlap:nx+overlap,1-overlap:nz+overlap)
 real(8),intent(in)::rf(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(in)::uf(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(in)::vf(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(in)::wf(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8),intent(in)::pf(1-overlap:nx+overlap,ny,1-overlap:nz+overlap)
 real(8)::prim(6,nx,ny,nz),vn,delta,mn2,du,temp
 integer::i,j,k,l
 do k=1,nz
 do j=1,ny
 do i=1,nx
   prim(1,i,j,k)=q(1,i,j,k)
   prim(2:4,i,j,k)=q(2:4,i,j,k)/q(1,i,j,k)
   prim(5,i,j,k)=(gamma-1.d0)*(q(5,i,j,k)-sum(q(2:4,i,j,k)**2)/(2.d0*q(1,i,j,k)))
   prim(6,i,j,k)=gamma*mach**2*prim(5,i,j,k)/prim(1,i,j,k)
 enddo
 enddo
 enddo
 j=ny
 do k=1,nz
 do i=1,nx
   vn=sv(i,k)*(wnx(i,k)*snx(i,k)+wny(i,k)*sny(i,k)+wnz(i,k)*snz(i,k))
   delta=uf(i,j,k)*snx(i,k)+vf(i,j,k)*sny(i,k)+wf(i,j,k)*snz(i,k)-vn
   mn2=delta**2*rf(i,j,k)/(gamma*pf(i,j,k))
   du=2.d0*delta/(gamma+1.d0)*(1.d0/mn2-1.d0)
   prim(1,i,j,k)=rf(i,j,k)*(gamma+1.d0)*mn2/((gamma-1.d0)*mn2+2.d0)
   prim(2,i,j,k)=uf(i,j,k)+du*snx(i,k)
   prim(3,i,j,k)=vf(i,j,k)+du*sny(i,k)
   prim(4,i,j,k)=wf(i,j,k)+du*snz(i,k)
   prim(5,i,j,k)=pf(i,j,k)*(1.d0+2.d0*gamma/(gamma+1.d0)*(mn2-1.d0))
   prim(6,i,j,k)=gamma*mach**2*prim(5,i,j,k)/prim(1,i,j,k)
 enddo
 enddo
 if(scheme == 1 .and. px == pxcount-1)then
   do k=1,nz
   do j=2,ny-1
     prim(1:6,nx,j,k)=prim(1:6,nx-1,j,k)
   enddo
   enddo
 endif
 if(model == 1 .and. px == 0 .and. scheme == 1)then
   do k=1,nz
   do j=2,ny-1
     if(scheme == 5)then
       prim(1:5,1,j,k)=4.d0*prim(1:5,2,j,k)-6.d0*prim(1:5,3,j,k) &
                     +4.d0*prim(1:5,4,j,k)-prim(1:5,5,j,k)
     else
       prim(1:5,1,j,k)=prim(1:5,2,j,k)
     endif
     prim(6,1,j,k)=gamma*mach**2*prim(5,1,j,k)/prim(1,1,j,k)
   enddo
   enddo
 endif
 j=1
 do k=1,nz
 do i=1,nx
   if(twall < 0.d0)then
     if(scheme == 5)then
       temp=1.92d0*prim(6,i,2,k)-1.44d0*prim(6,i,3,k)+.64d0*prim(6,i,4,k)-.12d0*prim(6,i,5,k)
     else
       temp=prim(6,i,2,k)
     endif
   else
     temp=twall
   endif
   prim(2:4,i,j,k)=0.d0
   prim(6,i,j,k)=temp
   ! Match the live dd59 wall implementation (not its obsolete comment):
   ! extrapolate pressure, prescribe/extrapolate T, recover rho from EOS.
   if(scheme == 5)then
     prim(5,i,j,k)=1.92d0*prim(5,i,2,k)-1.44d0*prim(5,i,3,k) &
                 +.64d0*prim(5,i,4,k)-.12d0*prim(5,i,5,k)
   else
     prim(5,i,j,k)=prim(5,i,2,k)
   endif
   prim(1,i,j,k)=prim(5,i,j,k)*gamma*mach**2/temp
 enddo
 enddo
 do k=1,nz
 do j=1,ny
 do i=1,nx
   q(1,i,j,k)=prim(1,i,j,k)
   q(2:4,i,j,k)=prim(1,i,j,k)*prim(2:4,i,j,k)
   q(5,i,j,k)=prim(5,i,j,k)/(gamma-1.d0)+.5d0*prim(1,i,j,k)*sum(prim(2:4,i,j,k)**2)
 enddo
 enddo
 enddo
end subroutine sf_project_given_normal
