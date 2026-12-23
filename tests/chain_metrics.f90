! Central directional difference check for chain-rule geometry, including halos.
program chain_metrics
  use sf_chain_metrics, only: sf_chain_geometry, use_gcl
  use MPI_GLOBAL,only: Parallel_Initilize,Parallel_SplitXZ,Parallel_Allocate,Parallel_Finalize, &
       npx0,npz0,NumProcess,MyId,I_offset,K_offset,npx,npz,MPI_COMM_WORLD,MPI_MAX,MPI_DOUBLE_PRECISION
  use SF_Constant, only: rk,o=>overlap
  use SF_CFD_Global, only: Nx,Ny,Nz,n=>nx_local,m=>nz_local,ModelType,Select_Scheme
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer::i,j,k,l,sc,err
  character(16)::arg
  real(rk),parameter::eps=1.e-5_rk
  real(rk)::x,z,local,global
  real(rk),allocatable::s(:,:,:),g(:,:,:,:),a(:,:,:,:,:),ad(:,:,:,:,:),at(:,:,:,:),atd(:,:,:,:), &
    b(:,:,:,:),bd(:,:,:,:),v(:,:,:),vt(:,:,:),vd(:,:,:),vtd(:,:,:),slope(:),plus(:),minus(:)
  call Parallel_Initilize
  if(use_gcl)error stop 'Set LASTFIT_GCL=0'
  call get_command_argument(1,arg)
  read(arg,*)ModelType
  npx0=merge(1,2,NumProcess==1)
  npz0=NumProcess/npx0
  Nx=49;Ny=17;Nz=merge(13,14,ModelType==1)
  Select_Scheme=5
  call Parallel_SplitXZ
  call Parallel_Allocate
  allocate(s(1-o:n+o,1-o:m+o,19),g(1-o:n+o,ny,1-o:m+o,4),a(1-o:n+o,ny,1-o:m+o,3,3), &
           at(1-o:n+o,ny,1-o:m+o,5),b(1-o:n+o,ny,1-o:m+o,3),v(1-o:n+o,ny,1-o:m+o))
  allocate(ad,mold=a);allocate(atd,mold=at);allocate(bd,mold=b);allocate(vt,vd,vtd,mold=v)
  s=0._rk
  do k=1,m
    z=8._rk*atan(1._rk)*(K_offset(npz)+k-2)/Nz
    do i=1,n
      x=0.04_rk*(I_offset(npx)+i-2)
      do l=1,19
        s(i,k,l)=0.1_rk*sin(l*x+mod(l,4)*z)
      enddo
    enddo
  enddo
  s(:,:,1)=s(:,:,1)+1._rk
  s(:,:,5)=s(:,:,5)+1._rk
  s(:,:,10)=s(:,:,10)+1._rk
  s(:,:,12)=s(:,:,12)+1._rk
  do l=1,19
    call sf_halo_surface(s(:,:,l),n,m,o,1)
  enddo
  do j=1,ny
    g(:,j,:,1)=real(j-1,rk)/(ny-1)
  enddo
  g(:,:,:,2)=0.003_rk;g(:,:,:,3)=1._rk/(ny-1);g(:,:,:,4)=-0.004_rk
  do sc=1,5,4
    Select_Scheme=sc
    call sf_chain_geometry(s(:,:,1),s(:,:,2),s(:,:,5),s(:,:,6),s(:,:,7),s(:,:,8),s(:,:,9),s(:,:,10), &
      s(:,:,11),s(:,:,12),s(:,:,13),s(:,:,14),s(:,:,15),s(:,:,16),s(:,:,17),s(:,:,18),s(:,:,19), &
      g(:,:,:,1),g(:,:,:,2),g(:,:,:,3),g(:,:,:,4),modeltype,a,at,v,vt,b, &
      hd=s(:,:,3),vd=s(:,:,4),ad=ad,atd=atd,vold=vd,vtd=vtd,bd=bd)
    slope=[ad,atd,vd,vtd,bd]
    call sample(eps,plus)
    call sample(-eps,minus)
    local=maxval(abs(slope-(plus-minus)/(2*eps)))
    if(.not.all(ieee_is_finite(slope+plus+minus)))error stop 'nonfinite chain metrics'
    call MPI_Allreduce(local,global,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,err)
    if(MyId==0)write(*,*) 'model, scheme, max directional error',ModelType,sc,global
    if(global>1.e-8_rk)error stop 'chain metric tangent mismatch'
  enddo
  call Parallel_Finalize
contains
  subroutine sample(step,out)
    real(rk),intent(in)::step
    real(rk),allocatable,intent(out)::out(:)
    call sf_chain_geometry(s(:,:,1)+step*s(:,:,3),s(:,:,2)+step*s(:,:,4),s(:,:,5),s(:,:,6),s(:,:,7), &
      s(:,:,8),s(:,:,9),s(:,:,10),s(:,:,11),s(:,:,12),s(:,:,13),s(:,:,14),s(:,:,15),s(:,:,16), &
      s(:,:,17),s(:,:,18),s(:,:,19),g(:,:,:,1),g(:,:,:,2),g(:,:,:,3),g(:,:,:,4),modeltype,a,at,v,vt,b)
    out=[a,at,v,vt,b]
  end subroutine
end program
