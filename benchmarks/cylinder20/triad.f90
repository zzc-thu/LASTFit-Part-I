program local_bw
  use mpi
  implicit none
  integer,parameter::n=8388608
  real(8),allocatable::a(:),b(:),c(:)
  real(8)::start,dt,tmax,rate
  integer::err,world,local,rank,lr,ls,trial
  character(32)::fname
  call MPI_Init(err)
  world=MPI_COMM_WORLD
  call MPI_Comm_rank(world,rank,err)
  call MPI_Comm_split_type(world,MPI_COMM_TYPE_SHARED,rank,MPI_INFO_NULL,local,err)
  call MPI_Comm_rank(local,lr,err)
  call MPI_Comm_size(local,ls,err)
  allocate(a(n),b(n),c(n))
  a=0.d0
  b=2.d0+rank
  c=1.d0
  if(lr==0)then
     write(fname,'("bw.",i0)')rank
     open(27,file=trim(fname),status='replace',action='write')
  endif
  do trial=0,5
     call MPI_Barrier(world,err)
     start=MPI_Wtime()
     a=b+0.25d0*c
     b=c+0.25d0*a
     c=a+0.25d0*b
     dt=MPI_Wtime()-start
     call MPI_Reduce(dt,tmax,1,MPI_DOUBLE_PRECISION,MPI_MAX,0,local,err)
     if(lr==0.and.trial>0)then
        rate=9.d0*8.d0*n*ls*1.d-9/tmax
        write(27,'(i0,1x,i0,1x,es22.13)')trial,ls,rate
     endif
  enddo
  if(lr==0)close(27)
  if(.not.(sum(a)+sum(b)+sum(c)>0.d0))call MPI_Abort(world,2,err)
  deallocate(a,b,c)
  call MPI_Comm_free(local,err)
  call MPI_Finalize(err)
end program local_bw
