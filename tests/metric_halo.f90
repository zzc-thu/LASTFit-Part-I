! Compare batched metric transfers with the scalar halo routines.
program metric_halo
  use MPI_GLOBAL, only: Parallel_Initilize, Parallel_SplitXZ, Parallel_Allocate, Parallel_Finalize, &
       choose_regular_layout, exchange_metric_x, exchange_metric_z_inputs, exchange_boundary_x, &
       exchange_metric_outputs, exchange_metric_surface, I_offset, K_offset, npx, npz, &
       exchange_boundary_z_numvar, exchange_boundary_z_surface_numvar, exchange_dplur_rates, &
       exchange_boundary_z, npx0, npz0, NumProcess, MyId, MPI_Abort, MPI_COMM_WORLD
  use SF_Constant, only: rk, overlap, NumVar
  use SF_CFD_Global, only: Nx, Ny, Nz, nx_local, nz_local, ModelType, Select_Scheme
  implicit none
  integer, parameter :: ranks(5)=[1,4,16,32,64], expected_x(5)=[1,4,16,16,16]
  integer :: i,j,k,l,n,err,ii,kk,scheme,pad
  character(16) :: arg
  real(rk), allocatable :: plane(:,:), grad(:,:,:), expected(:,:,:)
  real(rk), allocatable :: vec(:,:,:,:), vplane(:,:,:)
  real(rk), allocatable :: batch(:,:,:,:), ref(:,:,:,:)

  ! Exercise the production-size layout without allocating the grid.
  do i=1,size(ranks)
    NumProcess=ranks(i)
    npx0=0
    npz0=0
    call choose_regular_layout(1201,200)
    if(npx0/=expected_x(i).or.npx0*npz0/=ranks(i)) error stop 'layout mismatch'
  enddo

  call Parallel_Initilize
  Nx=49
  Ny=31
  Nz=13
  if(command_argument_count()>0)then
    call get_command_argument(1,arg)
    read(arg,*)Nz
  endif
  ModelType=1
  Select_Scheme=1
  select case(NumProcess)
  case(1)
    npx0=1
    npz0=1
  case(4,6)
    npx0=2
    npz0=NumProcess/2
  case default
    if(MyId==0) print *, 'Use 1, 4 or 6 ranks'
    call MPI_Abort(MPI_COMM_WORLD,1,err)
  end select
  call Parallel_SplitXZ
  call Parallel_Allocate
  allocate(batch(1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap,3))
  allocate(ref,mold=batch)
  batch=-1.0_rk
  do l=1,3
    do k=1,nz_local
      do j=1,Ny
        do i=1,nx_local
          batch(i,j,k,l)=(((MyId*3+l)*Nz+k)*Ny+j)*Nx+i
        enddo
      enddo
    enddo
  enddo
  ref=batch
  do n=2,3
    if(n==2)then
      call exchange_metric_x(batch(:,:,:,2:3),2)
    else
      call exchange_metric_x(batch,3)
    endif
    do l=4-n,3
      call exchange_boundary_x(ref(:,:,:,l))
    enddo
    if(any(batch/=ref)) call MPI_Abort(MPI_COMM_WORLD,2,err)
    if(n==2)then
      call exchange_metric_z_inputs(batch(:,:,:,1:2))
      do l=1,2
        call exchange_boundary_z(ref(:,:,:,l),faces_only=.true.)
      enddo
      if(any(batch/=ref)) call MPI_Abort(MPI_COMM_WORLD,3,err)
    endif
  enddo
  ! Independent reference for all ghost layers, including forwarded corners.
  ! At Nz=9 the two slabs sent to one peer overlap on both ranks.
  allocate(plane(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
  allocate(grad(1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap))
  allocate(expected,mold=grad)
  batch=-2.0_rk
  do k=1-overlap,nz_local+overlap
    kk=1+modulo(K_offset(npz)+k-2,Nz)
    do i=1-overlap,nx_local+overlap
      ii=min(Nx,max(1,I_offset(npx)+i-1))
      do l=1,3
        do j=1,Ny
          ref(i,j,k,l)=(((l-1)*Nz+kk)*Ny+j)*Nx+ii
        enddo
      enddo
    enddo
  enddo
  batch(1:nx_local,:,1:nz_local,:)=ref(1:nx_local,:,1:nz_local,:)
  plane=batch(:,Ny,:,2)
  grad=batch(:,:,:,1)
  call exchange_metric_outputs(batch)
  call exchange_metric_surface(plane)
  call sf_metric_finish(grad,1,nx_local,Ny,nz_local,overlap)
  if(any(batch/=ref)) call MPI_Abort(MPI_COMM_WORLD,4,err)
  if(any(plane/=ref(:,Ny,:,2))) call MPI_Abort(MPI_COMM_WORLD,5,err)
  if(any(grad/=ref(:,:,:,1))) call MPI_Abort(MPI_COMM_WORLD,6,err)

  ! Periodic faces share a peer when npz0=2. Verify the interleaved
  ! storage and do not overwrite corners in a face-only transfer.
  allocate(vec(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap))
  allocate(vplane(NumVar,1-overlap:nx_local+overlap,1-overlap:nz_local+overlap))
  do pad=0,overlap,overlap
    vec=-1.0_rk
    vplane=-1.0_rk
    do l=1,NumVar
      vec(l,1-pad:nx_local+pad,:,1:nz_local)=ref(1-pad:nx_local+pad,:,1:nz_local,1)+l
      vplane(l,1:nx_local,1:nz_local)=ref(1:nx_local,Ny,1:nz_local,1)+l
    enddo
    call exchange_boundary_z_numvar(vec,faces_only=(pad==0))
    call exchange_boundary_z_surface_numvar(vplane)
    do l=1,NumVar
      expected=-1.0_rk
      expected(1:nx_local,:,:)=ref(1:nx_local,:,:,1)+l
      if(any(vplane(l,:,:)/=expected(:,Ny,:))) call MPI_Abort(MPI_COMM_WORLD,9,err)
      if(pad==overlap)expected=ref(:,:,:,1)+l
      if(any(vec(l,:,:,:)/=expected)) call MPI_Abort(MPI_COMM_WORLD,10,err)
    enddo
  enddo
  grad=-1.0_rk
  grad(1:nx_local,:,1:nz_local)=ref(1:nx_local,:,1:nz_local,1)
  expected=-1.0_rk
  expected(1:nx_local,:,0:nz_local+1)=ref(1:nx_local,:,0:nz_local+1,1)
  call exchange_dplur_rates(batch(:,:,:,1),grad)
  if(any(grad/=expected)) call MPI_Abort(MPI_COMM_WORLD,11,err)

  ! The surface-only derivatives must agree with the original volume
  ! closures on the shock. Start each curl with unpopulated input halos.
  ref=sin(0.013_rk*ref)
  do scheme=1,5,4
    Select_Scheme=scheme
    do n=1,3,2
      call sf_metric_grad(expected,ref(:,:,:,1),n,1,3,nx_local,Ny,nz_local,overlap)
      call sf_metric_shock_grad(grad,ref(:,:,:,1),n,nx_local,Ny,nz_local,overlap)
      if(any(grad(:,Ny,:)/=expected(:,Ny,:))) call MPI_Abort(MPI_COMM_WORLD,7,err)
    enddo
    batch=-2.0_rk
    batch(1:nx_local,:,1:nz_local,:)=ref(1:nx_local,:,1:nz_local,:)
    call sf_metric_shock_eta(batch,nx_local,Ny,nz_local,overlap,grad,.false.)
    call sf_metric_curl_eta(batch,nx_local,Ny,nz_local,overlap,expected)
    if(any(grad(:,Ny,:)/=expected(:,Ny,:))) call MPI_Abort(MPI_COMM_WORLD,8,err)
    call sf_metric_shock_eta(ref,nx_local,Ny,nz_local,overlap,grad,.true.)
    if(any(grad(:,Ny,:)/=expected(:,Ny,:))) call MPI_Abort(MPI_COMM_WORLD,12,err)
    call check_extrusion
  enddo
  if(MyId==0) print *, 'Metric halo checks passed on ranks',NumProcess,' Nz',Nz
  call Parallel_Finalize
contains
  ! Evaluate exactly the same nonuniform fields through the general
  ! and fixed-z paths. Compare only defined outputs, including corners.
  subroutine check_extrusion
    integer :: t,r,iz,lo,hi,hz
    real(rk),allocatable :: z(:,:,:),zero(:,:,:),v(:,:,:,:),vt(:,:,:,:),vd(:,:,:,:),vtd(:,:,:,:)
    real(rk),allocatable :: a(:,:,:,:,:,:),ad(:,:,:,:,:,:),dr(:,:,:,:,:,:)
    real(rk),allocatable :: at(:,:,:,:,:),atd(:,:,:,:,:),b(:,:,:,:,:),bd(:,:,:,:,:)
    lo=1-overlap
    hi=nx_local+overlap
    hz=nz_local+overlap
    allocate(z(lo:hi,Ny,lo:hz),v(lo:hi,Ny,lo:hz,2),a(lo:hi,Ny,lo:hz,3,3,2))
    allocate(at(lo:hi,Ny,lo:hz,5,2),b(lo:hi,Ny,lo:hz,3,2))
    allocate(zero,mold=z)
    allocate(vt,vd,vtd,mold=v)
    allocate(ad,dr,mold=a)
    allocate(atd,mold=at)
    allocate(bd,mold=b)
    zero=0.0_rk
    do iz=lo,hz
      z(:,:,iz)=0.013_rk*(K_offset(npz)+iz-2)
    enddo
    associate(x=>ref(:,:,:,1),y=>ref(:,:,:,2),w=>ref(:,:,:,3))
      do r=0,2
        do t=1,2
          if(r<2)then
            call sf_gcl_geometry(x,y,z,w,x,zero,nx_local,Ny,nz_local,overlap, &
                 a(:,:,:,:,:,t),at(:,:,:,:,t),v(:,:,:,t),vt(:,:,:,t),b(:,:,:,:,t),dr(:,:,:,:,:,t),r==1,t==2)
          else
            call sf_gcl_geometry_d(x,w,y,x,z,zero,w,y,x,w,zero,zero,nx_local,Ny,nz_local,overlap, &
                 a(:,:,:,:,:,t),ad(:,:,:,:,:,t),at(:,:,:,:,t),atd(:,:,:,:,t),v(:,:,:,t),vd(:,:,:,t), &
                 vt(:,:,:,t),vtd(:,:,:,t),b(:,:,:,:,t),bd(:,:,:,:,t),t==2)
          endif
        enddo
        if(any(a(:,:,:,:,:,1)/=a(:,:,:,:,:,2)).or.any(b(:,:,:,:,1)/=b(:,:,:,:,2)).or. &
           any(at(:,:,:,1:3,1)/=at(:,:,:,1:3,2)).or.any(at(:,Ny,:,4:5,1)/=at(:,Ny,:,4:5,2)).or. &
           any(v(:,:,:,1)/=v(:,:,:,2)).or.any(vt(:,:,:,1)/=vt(:,:,:,2))) call MPI_Abort(MPI_COMM_WORLD,13,err)
        if(r==1)then
          if(any(dr(:,:,:,:,:,1)/=dr(:,:,:,:,:,2))) call MPI_Abort(MPI_COMM_WORLD,14,err)
        else if(r==2)then
          if(any(ad(:,:,:,:,:,1)/=ad(:,:,:,:,:,2)).or.any(bd(:,:,:,:,1)/=bd(:,:,:,:,2)).or. &
             any(atd(:,:,:,1:3,1)/=atd(:,:,:,1:3,2)).or.any(atd(:,Ny,:,4:5,1)/=atd(:,Ny,:,4:5,2)).or. &
             any(vd(:,:,:,1)/=vd(:,:,:,2)).or.any(vtd(:,:,:,1)/=vtd(:,:,:,2))) call MPI_Abort(MPI_COMM_WORLD,15,err)
        endif
      enddo
    end associate
  end subroutine check_extrusion
end program metric_halo
