! Compare batched metric transfers with the scalar halo routines.
program metric_halo
  use MPI_GLOBAL, only: Parallel_Initilize, Parallel_SplitXZ, Parallel_Allocate, Parallel_Finalize, &
       choose_regular_layout, exchange_metric_x, exchange_metric_z_inputs, exchange_boundary_x, &
       exchange_boundary_z, npx0, npz0, NumProcess, MyId, MPI_Abort, MPI_COMM_WORLD
  use SF_Constant, only: rk, overlap
  use SF_CFD_Global, only: Nx, Ny, Nz, nx_local, nz_local, ModelType, Select_Scheme
  implicit none
  integer, parameter :: ranks(5)=[1,4,16,32,64], expected_x(5)=[1,4,16,16,16]
  integer :: i,j,k,l,n,err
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
  if(MyId==0) print *, 'Metric halo checks passed on ranks',NumProcess
  call Parallel_Finalize
end program metric_halo
