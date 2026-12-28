! LastFit - Module_Krylov.f90
module Krylov_SubSpace
 use SF_Constant, only:ik,rk,NumVar,overlap,InnerGmresTol,MaxKrylovSubSpace,MaxRestartedNumber
 use SF_CFD_Global
 use mpi
 use, intrinsic::ieee_arithmetic,only:ieee_is_finite
 implicit none
 integer::last_linear_status=0,last_linear_iterations=0
 real(rk)::last_linear_residual=0.d0
 ! Explicit input controls; the historical 10-by-2 budget remains the default.
 integer::GMRES_Dimension=MaxKrylovSubSpace,GMRES_Restarts=MaxRestartedNumber
 abstract interface
   subroutine matvec_interface(n,x,y)
     import rk
     integer,intent(in)::n
     real(rk),intent(in)::x(n)
     real(rk),intent(out)::y(n)
   end subroutine
 end interface
 contains
 ! Pack only independent flow corrections in (variable,i,j,k) order.
 ! Projected rows have zero RHS and an uncoupled identity block, so the
 ! zero-start Krylov iteration never needs a basis component there.

 function norm_vec(x) result(value)
 real(rk),intent(in)::x(:)
 real(rk)::value,scale,global_scale,local_sum,global_sum
 integer::ier
 scale=maxval(abs(x))
 if(.not.all(ieee_is_finite(x)))scale=huge(1.d0)
 call MPI_Allreduce(scale,global_scale,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ier)
 value=0.d0
 if(global_scale==0.d0)return
 local_sum=sum((x/global_scale)**2)
 call MPI_Allreduce(local_sum,global_sum,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ier)
 value=global_scale*sqrt(global_sum)
 end function

 subroutine gmres(n,b,x,m,tol,mrn,verbose,action,status)
 integer,intent(in)::n,m,mrn,verbose
 real(rk),intent(in)::b(n),tol
 real(rk),intent(out)::x(n)
 procedure(matvec_interface),optional::action
 procedure(matvec_interface),pointer::apply_operator
 integer,intent(out),optional::status
 real(rk)::q(n,m+1),h(m+1,m),cs(m),sn(m),g(m+1),y(m)
 real(rk)::bn,rn,hn,wn,t0,t1,den,target,local_proj(m+1),proj(m+1)
 real(rk)::wscale,global_scale
 integer::restart,k,j,pass,k_used,ier,rank,ist
 logical::happy
 ! Bind the optional callback here so nested procedures need no external action symbol.
 apply_operator=>LinearOperatorAX
 if(present(action))apply_operator=>action
 x=0.d0;ist=1;last_linear_iterations=0;last_linear_residual=huge(1.d0)
 if(m<1.or.mrn<1.or.tol<=0.d0.or.tol>=1.d0)then
   ist=2
 else
   bn=norm_vec(b)
   if(bn==0.d0)then
     ist=0;last_linear_residual=0.d0
   else if(ieee_is_finite(bn))then
     target=tol*bn
     ! x starts at zero. Reuse the verified residual at subsequent restarts.
     rn=bn;last_linear_residual=1.d0
     do restart=1,mrn
       h=0.d0;g=0.d0;cs=0.d0;sn=0.d0
       ! The old basis is dead after the solution update. Column 1 holds b-Ax on restart.
       if(restart==1)then
         q(:,1)=b/rn
       else
         q(:,1)=q(:,1)/rn
       endif
       g(1)=rn;k_used=0
       do k=1,m
         associate(w=>q(:,k+1))
           call apply_operator(n,q(:,k),w)
           ! Combine the scaled norm sum with the first CGS projection.
           wscale=maxval(abs(w))
           if(.not.all(ieee_is_finite(w)))wscale=huge(1.d0)
           call MPI_Allreduce(wscale,global_scale,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ier)
           local_proj(k+1)=0.d0
           if(global_scale>0.d0)local_proj(k+1)=sum((w/global_scale)**2)
           ! CGS2: one collective per pass, retaining reorthogonalization.
           do pass=1,2
             do j=1,k
               local_proj(j)=sum(q(:,j)*w)
             enddo
             call MPI_Allreduce(local_proj,proj,merge(k+1,k,pass==1),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ier)
             if(pass==1)wn=global_scale*sqrt(proj(k+1))
             do j=1,k
               h(j,k)=h(j,k)+proj(j)
               w=w-proj(j)*q(:,j)
             enddo
           enddo
           hn=norm_vec(w);h(k+1,k)=hn
           happy=hn<=128.d0*spacing(1.d0)*max(wn,tiny(1.d0))
           if(.not.happy)w=w/hn
         end associate
         do j=1,k-1
           t0=cs(j)*h(j,k)+sn(j)*h(j+1,k)
           h(j+1,k)=-sn(j)*h(j,k)+cs(j)*h(j+1,k);h(j,k)=t0
         enddo
         den=hypot(h(k,k),h(k+1,k))
         if(den==0.d0.or..not.ieee_is_finite(den))exit
         cs(k)=h(k,k)/den;sn(k)=h(k+1,k)/den
         h(k,k)=den;h(k+1,k)=0.d0
         t0=cs(k)*g(k);g(k+1)=-sn(k)*g(k);g(k)=t0
         k_used=k;last_linear_iterations=last_linear_iterations+1
         if(abs(g(k+1))<=target.or.happy)exit
       enddo
       if(k_used==0)exit
       y=0.d0
       do j=k_used,1,-1
         t1=g(j)
         if(j<k_used)t1=t1-sum(h(j,j+1:k_used)*y(j+1:k_used))
         y(j)=t1/h(j,j)
       enddo
         x=x+matmul(q(:,1:k_used),y(1:k_used))
       call apply_operator(n,x,q(:,1))
       q(:,1)=b-q(:,1);rn=norm_vec(q(:,1));last_linear_residual=rn/bn
       if(.not.ieee_is_finite(rn))exit
       if(rn<=target)then
         ist=0;exit
       endif
     enddo
   endif
 endif
 last_linear_status=ist
 if(present(status))status=ist
 if(verbose/=0)then
   call MPI_Comm_rank(MPI_COMM_WORLD,rank,ier)
   if(rank==0)write(*,'(a,i0,a,es14.6,a,i0)') &
   'GMRES iterations=',last_linear_iterations,' true relative residual=',last_linear_residual,' status=',ist
 endif
 end subroutine gmres

 subroutine LinearOperatorAX(n,v_in,v_out)
 integer,intent(in)::n
 real(rk),intent(in)::v_in(n)
 real(rk),intent(out)::v_out(n)
 real(rk)::qd(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(rk)::hd(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap),vd(1-overlap:nx_local+overlap, &
   1-overlap:nz_local+overlap),rd(5,1-overlap:nx_local+overlap,ny,1-overlap:nz_local+overlap)
 real(rk)::ad(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
 integer::i,j,k,l,idx,ier
 if(n/=Nsize.or.dt0<=0.d0)call MPI_Abort(MPI_COMM_WORLD,91,ier)
 qd=0.d0;hd=0.d0;vd=0.d0;idx=0
 do k=1,nz_local
 do j=2,ny-1
 do i=krylov_i_first,krylov_i_last
 do l=1,NumVar
   idx=idx+1;qd(l,i,j,k)=v_in(idx)
 enddo
 enddo
 enddo
 enddo
 do k=1,nz_local
 do i=1,nx_local
   idx=idx+1;hd(i,k)=v_in(idx)
   idx=idx+1;vd(i,k)=v_in(idx)
 enddo
 enddo
 ! Exact AD at a frozen base; never perturb state or physical metric caches.
 call sf_implicit_tangent(qd,hd,vd,rd,ad)
 idx=0
 do k=1,nz_local
 do j=2,ny-1
 do i=krylov_i_first,krylov_i_last
 do l=1,NumVar
   idx=idx+1;v_out(idx)=v_in(idx)/dt0-rd(l,i,j,k)
 enddo
 enddo
 enddo
 enddo
 do k=1,nz_local
 do i=1,nx_local
   idx=idx+1;v_out(idx)=v_in(idx)/dt0-vd(i,k)
   idx=idx+1;v_out(idx)=v_in(idx)/dt0-ad(i,k)
 enddo
 enddo
 end subroutine

 subroutine FormRHS(n,b)
 integer,intent(in)::n
 real(rk),intent(out)::b(n)
 integer::i,j,k,l,idx
 idx=0
 do k=1,nz_local
 do j=2,ny-1
 do i=krylov_i_first,krylov_i_last
 do l=1,NumVar
   idx=idx+1;b(idx)=dUcons0(l,i,j,k)
 enddo
 enddo
 enddo
 enddo
 do k=1,nz_local
 do i=1,nx_local
   idx=idx+1;b(idx)=shockv(i,k)
   idx=idx+1;b(idx)=shockac(i,k)
 enddo
 enddo
 end subroutine


 subroutine GMRES_iteration(status,reuse_flux)
 logical,optional,intent(in)::reuse_flux
 logical::ready
 integer,intent(out),optional::status
 integer::i,j,k,l,idx,ist,ier,rank
 integer::log_linear
 ! Reuse only the nonlinear residual at an unchanged accepted state.
 ! Every Arnoldi action and true-residual check still evaluates its own Jv.
 ready=.false.
 if(present(reuse_flux))ready=reuse_flux
 if(.not.ready)call Calculate_Flux
 UconsOld=Ucons0;ShockH_old=ShockH;ShockV_old=ShockV
 call FormRHS(Nsize,RHS_Krylov)
 log_linear=merge(1,0,Iteration<=2.or.mod(Iteration,max(1,StepsOutputScreen))==0)
 lf_linear_ready=.false.
 lf_linearizing=.true.
   call gmres(Nsize,RHS_Krylov,DeltaSolu,GMRES_Dimension,InnerGmresTol,GMRES_Restarts,log_linear,status=ist)
 lf_linearizing=.false.
 lf_linear_ready=.false.
 if(present(status))status=ist
 if(ist/=0)then
   if(present(status))return
   call MPI_Comm_rank(MPI_COMM_WORLD,rank,ier)
   if(rank==0)write(*,*)'GMRES correction rejected: true linear residual did not meet tolerance.',last_linear_residual
   call MPI_Abort(MPI_COMM_WORLD,92,ier)
 endif
 dUcons=0.d0;dShockH=0.d0;dShockV=0.d0;idx=0
 do k=1,nz_local
 do j=2,ny-1
 do i=krylov_i_first,krylov_i_last
 do l=1,NumVar
   idx=idx+1;dUcons(l,i,j,k)=DeltaSolu(idx)
 enddo
 enddo
 enddo
 enddo
 do k=1,nz_local
 do i=1,nx_local
   idx=idx+1;dShockH(i,k)=DeltaSolu(idx)
   idx=idx+1;dShockV(i,k)=DeltaSolu(idx)
 enddo
 enddo
 Ucons0=UconsOld+dUcons;ShockH=ShockH_old+dShockH;ShockV=ShockV_old+dShockV
 call Calculate_Flux
 end subroutine

 subroutine Gmres_SF_Solver
 ! Compatibility alias, not a second finite-difference operator.
 call GMRES_iteration
 end subroutine

 subroutine validate_solver_options(status)
 integer,intent(out),optional::status
 integer::ist,rank,ier
 character(160)::message
 ist=0;message=''
 if(AnalysisType==1)then
   if(Select_Kind_Solver<1.or.Select_Kind_Solver>3)then
     ist=95;message='Select 1 (RK4), 2 (DPLUR) or 3 (GMRES).'
   else if(Select_Kind_Precon_Solver/=0)then
     ist=96;message='This solver requires Select_Kind_Precon_Solver=0 (no preconditioning).'
   else if(Select_Kind_Solver==3.and.(GMRES_Dimension<1.or.GMRES_Dimension>128.or. &
           GMRES_Restarts<1.or.GMRES_Restarts>100))then
     ist=97;message='GMRES_Dimension must be 1..128 and GMRES_Restarts must be 1..100.'
   endif
 endif
 if(present(status))then
   status=ist;return
 endif
 if(ist/=0)then
   call MPI_Comm_rank(MPI_COMM_WORLD,rank,ier)
   if(rank==0)write(*,*)trim(message)
   call MPI_Abort(MPI_COMM_WORLD,ist,ier)
 endif
 end subroutine
end module Krylov_SubSpace
