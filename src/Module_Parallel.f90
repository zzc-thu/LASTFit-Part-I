MODULE MPI_GLOBAL
  USE SF_Constant,  only:ik,rk,overLAP,NumVar
  !use SF_CFD_Global,only: nx_local,Ny,nz_local,Nz
  ! mpi module is provided by the compiler
  USE mpi
  implicit none
  ! Whether Parallel or Series
  logical :: If_parallel
  logical :: use_gcl=.true.
  ! 0: reference, 1: trim RK stage halos, 2: also overlap split fluxes.
  integer :: rk_x_mode=0
  ! Define the MPI Communicator
  INTEGER( kind = ik ):: MyId           ! My process ID           
  INTEGER( kind = ik ):: NumProcess     ! Number of processes
  ! define the process along I directions
  ! ID_XM1 I- direction, ID_XP1 I+ direction
  INTEGER( kind = ik ):: ID_XM1, ID_XP1
  ! npx is the present process number along I directions
  ! npx0 is the total process number along I directions
  INTEGER( kind = ik ):: npx, npx0
  ! ID_ZM1 K- direction, ID_ZP1 K+ direction
  INTEGER( kind = ik ):: ID_ZM1, ID_ZP1
  ! npz is the present process number along K directions
  ! npz0 is the total process number along K directions
  INTEGER( kind = ik ):: npz, npz0
  
  ! MPI error information
  INTEGER( kind = ik ):: ierr
  ! A local interval spans at most q+1 layers; crossing three blocks
  ! would require at least 1+q+1. Store only the actual intersections.
  type pole_side
    integer :: n, peer(2), first(2), layers(2)
  end type
  type(pole_side),save :: pole_send,pole_recv
  ! Three contiguous z slabs, separated by one padded scalar field each.
  integer,private,save :: metric_z3=MPI_DATATYPE_NULL
  ! With two periodic blocks both faces go to the same peer.
  integer,private,parameter :: z_in=1,z_out=2,z_scalar=3,z_plane_in=4,z_plane_out=5
  integer,private,parameter :: z_face=6,z_vec_face=7,z_vec_full=8,z_vec_plane=9,z_rate=10
  integer,private,save :: z_send(z_rate)=MPI_DATATYPE_NULL,z_recv(z_rate)=MPI_DATATYPE_NULL
  private :: make_z_pair

  ! Define some MPI arrays
  ! I_offset is the start grid point of the npx process
  ! I_nn is the number of grid points at the npx process
  INTEGER( kind = ik )::I_offset(0:1024),I_nn(0:1024)
  ! K_offset is the start grid point of the npz process
  ! K_nn is the number of grid points at the npz process
  INTEGER( kind = ik )::K_offset(0:1024),K_nn(0:1024)


  ! allocate some arrays for multi-variables transfer
  REAL( kind = rk ),ALLOCATABLE:: Temp_Send1_2D_xi(:),Temp_Send2_2D_xi(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Recv1_2D_xi(:),Temp_Recv2_2D_xi(:)
  
  REAL( kind = rk ),ALLOCATABLE:: Temp_Send1_2D_zeta(:),Temp_Send2_2D_zeta(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Recv1_2D_zeta(:),Temp_Recv2_2D_zeta(:)

  REAL( kind = rk ),ALLOCATABLE:: Temp_Send1_2D_xi_numvar(:),Temp_Send2_2D_xi_numvar(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Recv1_2D_xi_numvar(:),Temp_Recv2_2D_xi_numvar(:)

  REAL( kind = rk ),ALLOCATABLE:: Temp_Send1_2D_zeta_numvar(:),Temp_Send2_2D_zeta_numvar(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Recv1_2D_zeta_numvar(:),Temp_Recv2_2D_zeta_numvar(:)

  ! allocate some arrays for data transfer in 3D along xi and zeta directions
  REAL( kind = rk ),ALLOCATABLE:: Temp_Send1_3D_xi(:),Temp_Send2_3D_xi(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Recv1_3D_xi(:),Temp_Recv2_3D_xi(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Send1_3D_zeta(:),Temp_Send2_3D_zeta(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Recv1_3D_zeta(:),Temp_Recv2_3D_zeta(:)

  REAL( kind = rk ),ALLOCATABLE:: Temp_Send1_3D_xi_interp(:),Temp_Send2_3D_xi_interp(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Recv1_3D_xi_interp(:),Temp_Recv2_3D_xi_interp(:)
  ! allocate some arrays for data transfer in 3D along xi and zeta directions with NumVar 
  REAL( kind = rk ),ALLOCATABLE,ASYNCHRONOUS:: Temp_Send1_3D_xi_numvar(:),Temp_Send2_3D_xi_numvar(:)
  REAL( kind = rk ),ALLOCATABLE,ASYNCHRONOUS:: Temp_Recv1_3D_xi_numvar(:),Temp_Recv2_3D_xi_numvar(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Send1_3D_zeta_numvar(:),Temp_Send2_3D_zeta_numvar(:)
  REAL( kind = rk ),ALLOCATABLE:: Temp_Recv1_3D_zeta_numvar(:),Temp_Recv2_3D_zeta_numvar(:)

  contains

! This subroutine is used to initialize the MPI environment
SUBROUTINE Parallel_Initilize
  Implicit none

  CALL MPI_INIT(ierr)
  CALL MPI_COMM_RANK(MPI_COMM_WORLD, MyId, ierr)
  CALL MPI_COMM_SIZE(MPI_COMM_WORLD, NumProcess, ierr)
    If_parallel = .TRUE.
  
  if( NumProcess == 1) then
    
    If_parallel = .FALSE.

  endif

  if( MyId == 0 ) then                       
   write(*,"(A)")"|===================================================================================================|"
   write(*,"(A)")"|                                                                                                   |" 
   write(*,"(A)")"|                                                                                                   |"   
   write(*,"(A)")"|                               _        _    ____ _____ _____ _ _                                  |"
   write(*,"(A)")"|                              | |      / \  / ___|_   _|  ___(_) |_                                |"
   write(*,"(A)")"|                              | |     / _ \ \___ \ | | | |_  | | __|                               |"
   write(*,"(A)")"|                              | |___ / ___ \ ___) || | |  _| | | |_                                |"
   write(*,"(A)")"|                              |_____/_/   \_\____/ |_| |_|   |_|\__|                               |"
   write(*,"(A)")"|                                                                             Version 0.1.0         |"
   write(*,"(A)")"|                                                                                                   |"
   write(*,"(A)")"|                     The fitting solver is first developed at LAST Group @Tsinghua University      |"
   write(*,"(A)")"|                                                                                                   |"
   write(*,"(A)")"|                                                           Developed By Zhichao Zhu & Youcheng Xi  |"
   write(*,"(A)")"|                                                                                                   |"
   write(*,"(A)")"|                                                                                                   |"
   write(*,"(A)")"|                                                                                                   |"
   write(*,"(A)")"|                                                                                                   |"  
   write(*,"(A)")"|===================================================================================================|"
  endif

  ! One choice for all ranks, including jobs with different local environments.
  block
    character(16) :: value
    integer :: stat
    if(MyId==0)then
      call get_environment_variable('LASTFIT_GCL',value,status=stat)
      if(stat==1)value='1'
      if((stat/=0.and.stat/=1).or.(value/='0'.and.value/='1'))then
        write(*,*)'Invalid LASTFIT_GCL. Use 1 (discrete GCL) or 0 (chain rule).'
        call MPI_Abort(MPI_COMM_WORLD,89,ierr)
      endif
      use_gcl=value=='1'
      if(use_gcl)then
        write(*,'(a)')'LASTFIT_GCL=1 (discrete GCL metrics)'
      else
        write(*,'(a)')'LASTFIT_GCL=0 (chain-rule metrics)'
      endif
      call get_environment_variable('LASTFIT_RK_X',value,status=stat)
      if(stat==1)value='0'
      if((stat/=0.and.stat/=1).or.(value/='0'.and.value/='1'.and.value/='2'))then
        write(*,*)'Invalid LASTFIT_RK_X. Use 0 (reference), 1 (trim), 2 (trim and overlap).'
        call MPI_Abort(MPI_COMM_WORLD,90,ierr)
      endif
      read(value,*)rk_x_mode
      if(rk_x_mode/=0)write(*,'(a,i1)')'LASTFIT_RK_X=',rk_x_mode
    endif
    call MPI_Bcast(rk_x_mode,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call MPI_Bcast(use_gcl,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
  end block
END SUBROUTINE Parallel_Initilize

! This subroutine is used to finalize the MPI environment
! and deallocate the MPI buffer
SUBROUTINE Parallel_Finalize
   use mpi
   IMPLICIT NONE
   integer :: i
    
    DEALLOCATE(Temp_Send1_2D_xi,Temp_Send2_2D_xi)
    DEALLOCATE(Temp_Recv1_2D_xi,Temp_Recv2_2D_xi)

    DEALLOCATE(Temp_Send1_2D_zeta,Temp_Send2_2D_zeta)
    DEALLOCATE(Temp_Recv1_2D_zeta,Temp_Recv2_2D_zeta)

    DEALLOCATE(Temp_Recv1_2D_xi_numvar,Temp_Recv2_2D_xi_numvar)
    DEALLOCATE(Temp_Send1_2D_xi_numvar,Temp_Send2_2D_xi_numvar)

    DEALLOCATE(Temp_Recv1_2D_zeta_numvar,Temp_Recv2_2D_zeta_numvar)
    DEALLOCATE(Temp_Send1_2D_zeta_numvar,Temp_Send2_2D_zeta_numvar)

    DEALLOCATE(Temp_Send1_3D_xi,Temp_Send2_3D_xi)
    DEALLOCATE(Temp_Recv1_3D_xi,Temp_Recv2_3D_xi)

    DEALLOCATE(Temp_Send1_3D_zeta,Temp_Send2_3D_zeta)
    DEALLOCATE(Temp_Recv1_3D_zeta,Temp_Recv2_3D_zeta)

    DEALLOCATE(Temp_Send1_3D_xi_interp,Temp_Send2_3D_xi_interp)
    DEALLOCATE(Temp_Recv1_3D_xi_interp,Temp_Recv2_3D_xi_interp)

    
    DEALLOCATE(Temp_Send1_3D_xi_numvar)
    DEALLOCATE(Temp_Send2_3D_xi_numvar)
    DEALLOCATE(Temp_Recv1_3D_xi_numvar)
    DEALLOCATE(Temp_Recv2_3D_xi_numvar)

    DEALLOCATE(Temp_Send1_3D_zeta_numvar)
    DEALLOCATE(Temp_Send2_3D_zeta_numvar)
    DEALLOCATE(Temp_Recv1_3D_zeta_numvar)
    DEALLOCATE(Temp_Recv2_3D_zeta_numvar)
    
   if(metric_z3/=MPI_DATATYPE_NULL)call MPI_Type_free(metric_z3,ierr)
   do i=1,size(z_send)
     if(z_send(i)/=MPI_DATATYPE_NULL)call MPI_Type_free(z_send(i),ierr)
     if(z_recv(i)/=MPI_DATATYPE_NULL)call MPI_Type_free(z_recv(i),ierr)
   enddo
   CALL MPI_FINALIZE(ierr)

END SUBROUTINE Parallel_Finalize

! This subroutine is used to allocate the MPI transfer arrays
SUBROUTINE Parallel_Allocate
  USE SF_Constant,  Only: overLAP,NumVar
  USE SF_CFD_Global,Only: Ny,nx_local,nz_local,ModelType
  implicit none

    ALLOCATE(Temp_Send1_2D_xi(overLAP * nz_local),Temp_Send2_2D_xi(overLAP * nz_local))
    ALLOCATE(Temp_Recv1_2D_xi(overLAP * nz_local),Temp_Recv2_2D_xi(overLAP * nz_local))
     Temp_Send1_2D_xi = 0.0_rk
     Temp_Recv1_2D_xi = 0.0_rk
     Temp_Send2_2D_xi = 0.0_rk
     Temp_Recv2_2D_xi = 0.0_rk

    ALLOCATE(Temp_Send1_2D_zeta(overLAP * nx_local),Temp_Send2_2D_zeta(overLAP * nx_local))
    ALLOCATE(Temp_Recv1_2D_zeta(overLAP * nx_local),Temp_Recv2_2D_zeta(overLAP * nx_local))
     Temp_Send1_2D_zeta = 0.0_rk
     Temp_Recv1_2D_zeta = 0.0_rk
     Temp_Send2_2D_zeta = 0.0_rk
     Temp_Recv2_2D_zeta = 0.0_rk

    ALLOCATE(Temp_Recv1_2D_xi_numvar(overLAP * nz_local * NumVar),Temp_Recv2_2D_xi_numvar(overLAP * nz_local * NumVar))
    ALLOCATE(Temp_Send1_2D_xi_numvar(overLAP * nz_local * NumVar),Temp_Send2_2D_xi_numvar(overLAP * nz_local * NumVar))
     Temp_Send1_2D_xi_numvar = 0.0_rk
     Temp_Recv1_2D_xi_numvar = 0.0_rk
     Temp_Send2_2D_xi_numvar = 0.0_rk
     Temp_Recv2_2D_xi_numvar = 0.0_rk

    ALLOCATE(Temp_Recv1_2D_zeta_numvar(overLAP * nx_local * NumVar),Temp_Recv2_2D_zeta_numvar(overLAP * nx_local * NumVar))
    ALLOCATE(Temp_Send1_2D_zeta_numvar(overLAP * nx_local * NumVar),Temp_Send2_2D_zeta_numvar(overLAP * nx_local * NumVar))
     Temp_Send1_2D_zeta_numvar = 0.0_rk
     Temp_Recv1_2D_zeta_numvar = 0.0_rk
     Temp_Send2_2D_zeta_numvar = 0.0_rk
     Temp_Recv2_2D_zeta_numvar = 0.0_rk

    ALLOCATE(Temp_Send1_3D_xi(overLAP * Ny * nz_local),Temp_Send2_3D_xi(overLAP * Ny * nz_local))
    ALLOCATE(Temp_Recv1_3D_xi(overLAP * Ny * nz_local),Temp_Recv2_3D_xi(overLAP * Ny * nz_local))
     Temp_Send1_3D_xi = 0.0_rk
     Temp_Recv1_3D_xi = 0.0_rk
     Temp_Send2_3D_xi = 0.0_rk
     Temp_Recv2_3D_xi = 0.0_rk
    
    ALLOCATE(Temp_Send1_3D_zeta(overLAP * Ny * (nx_local+2_ik*overLAP)),Temp_Send2_3D_zeta(overLAP * Ny * (nx_local+2_ik*overLAP)))
    ALLOCATE(Temp_Recv1_3D_zeta(overLAP * Ny * (nx_local+2_ik*overLAP)),Temp_Recv2_3D_zeta(overLAP * Ny * (nx_local+2_ik*overLAP)))
     Temp_Send1_3D_zeta = 0.0_rk
     Temp_Recv1_3D_zeta = 0.0_rk
     Temp_Send2_3D_zeta = 0.0_rk
     Temp_Recv2_3D_zeta = 0.0_rk

    ALLOCATE(Temp_Send1_3D_xi_interp(overLAP * (2*Ny-1) * nz_local),Temp_Send2_3D_xi_interp(overLAP * (2*Ny-1) * nz_local))
    ALLOCATE(Temp_Recv1_3D_xi_interp(overLAP * (2*Ny-1) * nz_local),Temp_Recv2_3D_xi_interp(overLAP * (2*Ny-1) * nz_local))
    ALLOCATE(Temp_Send1_3D_xi_numvar(overLAP * Ny * nz_local * NumVar))
    ALLOCATE(Temp_Send2_3D_xi_numvar(overLAP * Ny * nz_local * NumVar))
    ALLOCATE(Temp_Recv1_3D_xi_numvar(overLAP * Ny * nz_local * NumVar))
    ALLOCATE(Temp_Recv2_3D_xi_numvar(overLAP * Ny * nz_local * NumVar))

    Temp_Send1_3D_xi_numvar = 0.d0;
    Temp_Send2_3D_xi_numvar = 0.d0;
    Temp_Recv1_3D_xi_numvar = 0.d0;
    Temp_Recv2_3D_xi_numvar = 0.d0;  
    
    ! 考虑了对应的角点处的数据传输
    ALLOCATE(Temp_Send1_3D_zeta_numvar(overLAP * Ny * (nx_local+2_ik*overLAP) * NumVar))
    ALLOCATE(Temp_Send2_3D_zeta_numvar(overLAP * Ny * (nx_local+2_ik*overLAP) * NumVar))
    ALLOCATE(Temp_Recv1_3D_zeta_numvar(overLAP * Ny * (nx_local+2_ik*overLAP) * NumVar))
    ALLOCATE(Temp_Recv2_3D_zeta_numvar(overLAP * Ny * (nx_local+2_ik*overLAP) * NumVar))
    
    Temp_Send1_3D_zeta_numvar = 0.d0;
    Temp_Send2_3D_zeta_numvar = 0.d0;
    Temp_Recv1_3D_zeta_numvar = 0.d0;
    Temp_Recv2_3D_zeta_numvar = 0.d0;

    if(npz0==2.and.ModelType==1)then
      call make_z_pair(z_in,2,Ny,0)
      call make_z_pair(z_out,3,Ny,overlap)
      call make_z_pair(z_scalar,1,Ny,overlap)
      call make_z_pair(z_plane_in,1,1,0)
      call make_z_pair(z_plane_out,1,1,overlap)
      call make_z_pair(z_face,1,Ny,0)
      call make_z_pair(z_vec_face,1,Ny,0,values=NumVar)
      call make_z_pair(z_vec_full,1,Ny,overlap,values=NumVar)
      call make_z_pair(z_vec_plane,1,1,0,values=NumVar)
      call make_z_pair(z_rate,1,Ny,0,depth=1)
    else if(npz0>1)then
      call MPI_Type_vector(3,overlap*Ny*(nx_local+2*overlap), &
           (nz_local+2*overlap)*Ny*(nx_local+2*overlap),MPI_DOUBLE_PRECISION,metric_z3,ierr)
      call MPI_Type_commit(metric_z3,ierr)
    endif
END SUBROUTINE Parallel_Allocate

! Each component sends its low then high slabs. Receive into the opposite
! ghosts in that order. Uneven blocks have different local byte strides.
! A short block can repeat send rows, but the receive slabs are disjoint.
! nfield counts separate scalar arrays. values counts interleaved
! values at a point. The DPLUR rate exchange needs only one layer.
subroutine make_z_pair(slot,nfield,rows,pad,values,depth)
  use SF_CFD_Global,only:nx_local,nz_local
  implicit none
  integer,intent(in)::slot,nfield,rows,pad
  integer,intent(in),optional::values,depth
  integer::face,l,bytes,blocks(2*nfield),width,layers
  integer(MPI_ADDRESS_KIND)::step,base,src(2*nfield),dst(2*nfield)
  call MPI_Type_size(MPI_DOUBLE_PRECISION,bytes,ierr)
  width=1
  if(present(values))width=values
  layers=overlap
  if(present(depth))layers=depth
  step=int(bytes,MPI_ADDRESS_KIND)*(nx_local+2*overlap)*rows*width
  call MPI_Type_vector(layers*rows,(nx_local+2*pad)*width,(nx_local+2*overlap)*width,MPI_DOUBLE_PRECISION,face,ierr)
  blocks=1
  do l=1,nfield
    base=(l-1)*step*(nz_local+2*overlap)
    src(2*l-1:2*l)=[base,base+step*(nz_local-layers)]
    dst(2*l-1:2*l)=[base+step*(nz_local+layers),base]
  enddo
  call MPI_Type_create_hindexed(2*nfield,blocks,src,face,z_send(slot),ierr)
  call MPI_Type_create_hindexed(2*nfield,blocks,dst,face,z_recv(slot),ierr)
  call MPI_Type_free(face,ierr)
  call MPI_Type_commit(z_send(slot),ierr)
  call MPI_Type_commit(z_recv(slot),ierr)
end subroutine make_z_pair

! Auto selection is opt-in. The x ends are physical, z is periodic.
! Rank candidates by total exchanged rows, charging half the additional
! corner width for a mix of face-only stencils and full halo updates.
! Weight by the largest local point count to penalize uneven decompositions.
subroutine choose_regular_layout(nx,nz)
  use iso_fortran_env, only: int64
  implicit none
  integer(ik),intent(in)::nx,nz
  integer(ik)::px,pz
  integer(int64)::rows,points
  real(rk)::score,best

  best=huge(best)
  do px=1,min(NumProcess,size(I_nn))
    if(mod(NumProcess,px)/=0)cycle
    pz=NumProcess/px
    if(pz>size(K_nn))cycle
    if(nx/px<2*overlap .or. nz/pz<overlap)cycle
    rows=int(px-1,int64)*nz
    if(pz>1)rows=rows+int(pz,int64)*(int(nx,int64)+overlap*px)
    points=int(1+(nx-1)/px,int64)*(1+(nz-1)/pz)
    score=real(rows,rk)*real(points,rk)
    if(score>=best)cycle
    best=score
    npx0=px
    npz0=pz
  enddo
end subroutine choose_regular_layout

! This subroutine is used to split the domain along I and K directions
! We obtain the npx and npz id for each process
! We also obtain the I_offset and I_nn for each process as well as K_offset and K_nn
SUBROUTINE Parallel_SplitXZ
    USE SF_Constant, Only: ik
    USE SF_CFD_Global, Only: Nx,Ny,Nz,nx_local,nz_local
    use SF_CFD_Global, only: ModelType,Select_Scheme,krylov_i_first,krylov_i_last
    use iso_fortran_env, only: output_unit, int64
    implicit none
    integer( kind = ik ):: k,ka
    integer( kind = ik ):: npx1,npx2
    integer( kind = ik ):: npz1,npz2
    integer(int64) :: min_points,max_points

  if(ModelType==1 .and. npx0==0 .and. npz0==0)call choose_regular_layout(Nx,Nz)

  ! Validate before using npx0 or npz0 in division or array subscripts.
  if(npx0<1 .or. npz0<1 .or. npx0>size(I_nn) .or. npz0>size(K_nn) .or. &
     int(npx0,int64)*overlap>Nx .or. int(npz0,int64)*overlap>Nz .or. &
     int(npx0,int64)*npz0/=NumProcess)then
    if(MyId==0)then
      write(output_unit,*) 'Invalid MPI layout (npx0,npz0,ranks,Nx,Nz)',npx0,npz0,NumProcess,Nx,Nz
      write(output_unit,'(A,I0)') 'Required ranks = npx0*npz0. Minimum local x,z extent for halos = ',overlap
      flush(output_unit)
    endif
    ! Keep a faster rank from aborting before rank zero flushes the error.
    call MPI_Barrier(MPI_COMM_WORLD,ierr)
    call MPI_Abort(MPI_COMM_WORLD,81,ierr)
    return
  endif

  ! All ranks have the global sizes. No collective or per-step work is needed.
  ! Leave the configured grid and the rank order of existing restarts intact.
  if(MyId==0)then
    min_points=int(Nx/npx0,int64)*Ny*(Nz/npz0)
    max_points=int(1+(Nx-1)/npx0,int64)*Ny*(1+(Nz-1)/npz0)
    write(output_unit,'(A,I0,A,I0,A,I0,A,I0)') 'MPI layout ',npx0,' x ',npz0, &
         ' physical points/rank min=',min_points,' max=',max_points
  endif

  npx = mod(MyId,npx0);
  npz = MyId/npx0;

  nx_local = Nx/npx0;
  nz_local = Nz/npz0;
  if(npx .LT. mod(Nx,npx0)) nx_local = nx_local + 1
  if(npz .LT. mod(Nz,npz0)) nz_local = nz_local + 1

  do k = 0, npx0-1
    ka = min(k,mod(Nx,npx0))
    I_offset(k) = int(Nx/npx0)*k + ka + 1;
    I_nn(k) = Nx / npx0;
    if(k .LT. mod(Nx,npx0)) I_nn(k) = I_nn(k) + 1
  end do

  do k = 0, npz0-1
    ka = min(k,mod(Nz,npz0))
    K_offset(k) = int(Nz/npz0)*k + ka + 1;
    K_nn(k) = Nz / npz0;
    if(k .LT. mod(Nz,npz0)) K_nn(k) = K_nn(k) + 1
  end do
 
 !================= I direction ========================  
  npx1 = my_mod1(npx-1,npx0); 
  npx2 = my_mod1(npx+1,npx0); 

  ID_XM1 = npz*npx0+npx1
  ID_XP1 = npz*npx0+npx2
  
  ! Start and End Points should be treated differently 
  if(npx.eq.0     ) ID_XM1 = MPI_PROC_NULL
  if(npx.eq.npx0-1) ID_XP1 = MPI_PROC_NULL

 !================= z direction ========================
 ! periodic boundary conditions 
  npz1 = my_mod1(npz-1,npz0)
  npz2 = my_mod1(npz+1,npz0)

  ID_ZM1 = npz1*npx0+npx
  ID_ZP1 = npz2*npx0+npx
  
  ! This part is only used for non-periodic boundary conditions
  ! Start and End Points should be treated differently 
  ! if(npz.eq.0     ) ID_ZM1 = MPI_PROC_NULL
  ! if(npz.eq.npz0-1) ID_ZP1 = MPI_PROC_NULL 

 !=======================================================
  
  
  ! On scheme 1 the projected streamwise boundary columns have no flow ODE.
  krylov_i_first=1
  krylov_i_last=nx_local
  if(Select_Scheme==1)then
    if(ModelType==1.and.npx==0)krylov_i_first=2
    if(npx==npx0-1)krylov_i_last=nx_local-1
  endif

  ! Map the half-turn once. The pole lives on x rank zero, so
  ! z rank k corresponds to world rank k*npx0.
  if(npx==0 .and. npz0>1 .and. ModelType/=1)then
    call map_pole_side(pole_send, Nz/2,Nz)
    call map_pole_side(pole_recv,-(Nz/2),Nz)
  endif

  ! Output the Grid Information for each processes
    WRITE(*,1123)MyId+1, NumProcess, nx_local, Ny, nz_local
1123 FORMAT(' Process-',I5,'  /',I5, ' MPI Grid is activated. Allocated mesh size: ', I5, ' X', I5, ' X', I5, '.')
    
END SUBROUTINE Parallel_SplitXZ

subroutine map_pole_side(side,shift,nz_global)
  implicit none
  type(pole_side),intent(out)::side
  integer,intent(in)::shift,nz_global
  integer::lo,hi,k,a,b,offset,wrap
  lo=K_offset(npz)
  hi=lo+K_nn(npz)
  side%n=0
  do k=0,npz0-1
    do wrap=0,nz_global,nz_global
      offset=K_offset(k)+shift-sign(wrap,shift)
      a=max(lo,offset)
      b=min(hi,offset+K_nn(k))
      if(a>=b)cycle
      side%n=side%n+1
      side%peer(side%n)=k*npx0
      side%first(side%n)=a-lo+1
      side%layers(side%n)=b-a
    enddo
  enddo
end subroutine map_pole_side


! These exchanges complete locally. Physical xi ghosts (including the
! separately assembled pole) are left to the boundary routines.
subroutine exchange_faces(lo,hi,n,send_lo,send_hi,recv_lo,recv_hi)
  implicit none
  integer(ik),intent(in)::lo,hi,n
  real(rk),intent(in)::send_lo(:),send_hi(:)
  real(rk),intent(out)::recv_lo(:),recv_hi(:)
  ! An end rank can send to, and receive from, its only real neighbor
  ! in a single call. Match the two direction tags of interior ranks.
  if(lo==MPI_PROC_NULL)then
    if(hi/=MPI_PROC_NULL)call MPI_Sendrecv(send_hi,n,MPI_DOUBLE_PRECISION,hi,8001, &
         recv_hi,n,MPI_DOUBLE_PRECISION,hi,9001,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    return
  elseif(hi==MPI_PROC_NULL)then
    call MPI_Sendrecv(send_lo,n,MPI_DOUBLE_PRECISION,lo,9001, &
         recv_lo,n,MPI_DOUBLE_PRECISION,lo,8001,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    return
  endif
  call MPI_Sendrecv(send_lo,n,MPI_DOUBLE_PRECISION,lo,9001,recv_hi,n,MPI_DOUBLE_PRECISION,hi,9001, &
                    MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
  call MPI_Sendrecv(send_hi,n,MPI_DOUBLE_PRECISION,hi,8001,recv_lo,n,MPI_DOUBLE_PRECISION,lo,8001, &
                    MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
end subroutine exchange_faces

! Regular-grid curl. Group the two x input fields or the three x outputs
! in the existing five-component work buffers. Only physical z planes
! are needed here; a subsequent full z publication forwards the corners.
subroutine exchange_metric_x(f,nfield)
  use SF_CFD_Global,only:nx_local,Ny,nz_local
  implicit none
  integer(ik),intent(in)::nfield
  real(rk),intent(inout)::f(1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap,nfield)
  integer(ik)::j,k,l,m

  if(npx0==1)return
  associate(sl=>Temp_Send1_3D_xi_numvar,sh=>Temp_Send2_3D_xi_numvar, &
            rl=>Temp_Recv1_3D_xi_numvar,rh=>Temp_Recv2_3D_xi_numvar)
    do l=1,nfield
      do k=1,nz_local
        do j=1,Ny
          m=(((l-1)*nz_local+k-1)*Ny+j-1)*overlap
          if(ID_XM1/=MPI_PROC_NULL)sl(m+1:m+overlap)=f(1:overlap,j,k,l)
          if(ID_XP1/=MPI_PROC_NULL)sh(m+1:m+overlap)=f(nx_local-overlap+1:nx_local,j,k,l)
        enddo
      enddo
    enddo
    call exchange_faces(ID_XM1,ID_XP1,nfield*overlap*Ny*nz_local,sl,sh,rl,rh)
    do l=1,nfield
      do k=1,nz_local
        do j=1,Ny
          m=(((l-1)*nz_local+k-1)*Ny+j-1)*overlap
          if(ID_XM1/=MPI_PROC_NULL)f(1-overlap:0,j,k,l)=rl(m+1:m+overlap)
          if(ID_XP1/=MPI_PROC_NULL)f(nx_local+1:nx_local+overlap,j,k,l)=rh(m+1:m+overlap)
        enddo
      enddo
    enddo
  end associate
end subroutine exchange_metric_x

! Only the first two potentials enter a z derivative. Send physical
! columns together, copying contiguous x rows without the corner strips.
subroutine exchange_metric_z_inputs(f)
  use SF_CFD_Global,only:nx_local,Ny,nz_local
  implicit none
  real(rk),intent(inout)::f(1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap,2)
  integer(ik)::j,k,l,m

  if(npz0==1)then
    do l=1,2
      call exchange_boundary_z(f(:,:,:,l),faces_only=.true.)
    enddo
    return
  endif
  if(z_send(z_in)/=MPI_DATATYPE_NULL)then
    call MPI_Sendrecv(f(1,1,1,1),1,z_send(z_in),ID_ZM1,9003, &
         f(1,1,1-overlap,1),1,z_recv(z_in),ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    return
  endif
  associate(sl=>Temp_Send1_3D_zeta_numvar,sh=>Temp_Send2_3D_zeta_numvar, &
            rl=>Temp_Recv1_3D_zeta_numvar,rh=>Temp_Recv2_3D_zeta_numvar)
    do l=1,2
      do k=1,overlap
        do j=1,Ny
          m=(((l-1)*overlap+k-1)*Ny+j-1)*nx_local
          sl(m+1:m+nx_local)=f(1:nx_local,j,k,l)
          sh(m+1:m+nx_local)=f(1:nx_local,j,nz_local-overlap+k,l)
        enddo
      enddo
    enddo
    call exchange_faces(ID_ZM1,ID_ZP1,2*overlap*Ny*nx_local,sl,sh,rl,rh)
    do l=1,2
      do k=1,overlap
        do j=1,Ny
          m=(((l-1)*overlap+k-1)*Ny+j-1)*nx_local
          f(1:nx_local,j,k-overlap,l)=rl(m+1:m+nx_local)
          f(1:nx_local,j,nz_local+k,l)=rh(m+1:m+nx_local)
        enddo
      enddo
    enddo
  end associate
end subroutine exchange_metric_z_inputs

! The curl differentiates p(2:3) in xi and p(1:2) in zeta.
subroutine exchange_metric_inputs(p)
  use SF_CFD_Global,only:nx_local,Ny,nz_local
  implicit none
  real(rk),intent(inout)::p(1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap,3)
  call exchange_metric_x(p(:,:,:,2:3),2)
  call exchange_metric_z_inputs(p(:,:,:,1:2))
end subroutine exchange_metric_inputs

! Regular metrics need corners as well as faces. Finish xi first and
! send all three full z slabs together, including the extended end rows.
subroutine exchange_metric_outputs(f)
  use SF_CFD_Global,only:nx_local,Ny,nz_local
  implicit none
  real(rk),intent(inout)::f(1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap,3)
  integer(ik)::g
  call exchange_metric_x(f,3)
  do g=1,overlap
    if(npx==0)f(1-g,:,1:nz_local,:)=f(1,:,1:nz_local,:)
    if(npx==npx0-1)f(nx_local+g,:,1:nz_local,:)=f(nx_local,:,1:nz_local,:)
  enddo
  if(npz0==1)then
    f(:,:,1-overlap:0,:)=f(:,:,nz_local-overlap+1:nz_local,:)
    f(:,:,nz_local+1:nz_local+overlap,:)=f(:,:,1:overlap,:)
    return
  endif
  if(z_send(z_out)/=MPI_DATATYPE_NULL)then
    call MPI_Sendrecv(f(1-overlap,1,1,1),1,z_send(z_out),ID_ZM1,9003, &
         f(1-overlap,1,1-overlap,1),1,z_recv(z_out),ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    return
  endif
  call MPI_Sendrecv(f(1-overlap,1,1,1),1,metric_z3,ID_ZM1,9003, &
       f(1-overlap,1,nz_local+1,1),1,metric_z3,ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
  call MPI_Sendrecv(f(1-overlap,1,nz_local-overlap+1,1),1,metric_z3,ID_ZP1,8003, &
       f(1-overlap,1,1-overlap,1),1,metric_z3,ID_ZM1,8003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
end subroutine exchange_metric_outputs

! The shock normal rate is read on the entire padded surface. Unlike a
! surface stencil input, its output must forward the xi ghosts in z.
subroutine exchange_metric_surface(f)
  use SF_CFD_Global,only:nx_local,nz_local
  implicit none
  real(rk),intent(inout)::f(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
  integer(ik)::g
  call exchange_boundary_x_surface(f)
  do g=1,overlap
    if(npx==0)f(1-g,1:nz_local)=f(1,1:nz_local)
    if(npx==npx0-1)f(nx_local+g,1:nz_local)=f(nx_local,1:nz_local)
  enddo
  call exchange_surface_z_full(f)
end subroutine exchange_metric_surface

subroutine exchange_surface_z_full(f)
  use SF_CFD_Global,only:nx_local,nz_local
  implicit none
  real(rk),intent(inout)::f(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
  integer(ik)::n
  if(npz0==1)then
    f(:,1-overlap:0)=f(:,nz_local-overlap+1:nz_local)
    f(:,nz_local+1:nz_local+overlap)=f(:,1:overlap)
    return
  endif
  if(z_send(z_plane_out)/=MPI_DATATYPE_NULL)then
    call MPI_Sendrecv(f(1-overlap,1),1,z_send(z_plane_out),ID_ZM1,9003, &
         f(1-overlap,1-overlap),1,z_recv(z_plane_out),ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    return
  endif
  n=overlap*(nx_local+2*overlap)
  call MPI_Sendrecv(f(1-overlap,1),n,MPI_DOUBLE_PRECISION,ID_ZM1,9003, &
       f(1-overlap,nz_local+1),n,MPI_DOUBLE_PRECISION,ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
  call MPI_Sendrecv(f(1-overlap,nz_local-overlap+1),n,MPI_DOUBLE_PRECISION,ID_ZP1,8003, &
       f(1-overlap,1-overlap),n,MPI_DOUBLE_PRECISION,ID_ZM1,8003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
end subroutine exchange_surface_z_full

subroutine exchange_dplur_rates(xrate,zrate)
  use SF_CFD_Global, only:nx_local,ny,nz_local
  implicit none
  real(rk),intent(inout)::xrate(1-overLap:nx_local+overLap,ny,1-overLap:nz_local+overLap)
  real(rk),intent(inout)::zrate(1-overLap:nx_local+overLap,ny,1-overLap:nz_local+overLap)
  integer(ik)::j,k,p

  if(npx0>1)then
    do k=1,nz_local
      p=(k-1)*ny
      if(ID_XM1/=MPI_PROC_NULL)Temp_Send1_3D_xi(p+1:p+ny)=xrate(1,:,k)
      if(ID_XP1/=MPI_PROC_NULL)Temp_Send2_3D_xi(p+1:p+ny)=xrate(nx_local,:,k)
    enddo
    call exchange_faces(ID_XM1,ID_XP1,ny*nz_local,Temp_Send1_3D_xi,Temp_Send2_3D_xi,Temp_Recv1_3D_xi,Temp_Recv2_3D_xi)
    do k=1,nz_local
      p=(k-1)*ny
      if(ID_XM1/=MPI_PROC_NULL)xrate(0,:,k)=Temp_Recv1_3D_xi(p+1:p+ny)
      if(ID_XP1/=MPI_PROC_NULL)xrate(nx_local+1,:,k)=Temp_Recv2_3D_xi(p+1:p+ny)
    enddo
  endif
  if(npz0==1)then
    zrate(1:nx_local,:,0)=zrate(1:nx_local,:,nz_local)
    zrate(1:nx_local,:,nz_local+1)=zrate(1:nx_local,:,1)
    return
  endif
  if(z_send(z_rate)/=MPI_DATATYPE_NULL)then
    call MPI_Sendrecv(zrate(1,1,1),1,z_send(z_rate),ID_ZM1,9003, &
         zrate(1,1,0),1,z_recv(z_rate),ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    return
  endif
  do j=1,ny
    p=(j-1)*nx_local
    Temp_Send1_3D_zeta(p+1:p+nx_local)=zrate(1:nx_local,j,1)
    Temp_Send2_3D_zeta(p+1:p+nx_local)=zrate(1:nx_local,j,nz_local)
  enddo
  call exchange_faces(ID_ZM1,ID_ZP1,ny*nx_local,Temp_Send1_3D_zeta,Temp_Send2_3D_zeta, &
                      Temp_Recv1_3D_zeta,Temp_Recv2_3D_zeta)
  do j=1,ny
    p=(j-1)*nx_local
    zrate(1:nx_local,j,0)=Temp_Recv1_3D_zeta(p+1:p+nx_local)
    zrate(1:nx_local,j,nz_local+1)=Temp_Recv2_3D_zeta(p+1:p+nx_local)
  enddo
end subroutine exchange_dplur_rates

! The nearest-neighbour line correction needs DU in both directions,
! ADU in xi only and CDU in zeta only. Two fields fit in the three-layer
! vector scratch buffers. Neither corner ghosts nor a barrier are needed.
subroutine exchange_dplur_products(du,adu,cdu)
  use SF_CFD_Global, only:nx_local,ny,nz_local
  implicit none
  real(rk),intent(inout),dimension(NumVar,1-overLap:nx_local+overLap,ny,1-overLap:nz_local+overLap)::du,adu,cdu
  integer(ik)::i,j,k,p,q
  if(npx0>1)then
    associate(sl=>Temp_Send1_3D_xi_numvar,sh=>Temp_Send2_3D_xi_numvar, &
              rl=>Temp_Recv1_3D_xi_numvar,rh=>Temp_Recv2_3D_xi_numvar)
      do k=1,nz_local
        do j=1,ny
          p=2*NumVar*((k-1)*ny+j-1)
          q=p+NumVar
          if(ID_XM1/=MPI_PROC_NULL)then
            sl(p+1:q)=du(:,1,j,k)
            sl(q+1:q+NumVar)=adu(:,1,j,k)
          endif
          if(ID_XP1/=MPI_PROC_NULL)then
            sh(p+1:q)=du(:,nx_local,j,k)
            sh(q+1:q+NumVar)=adu(:,nx_local,j,k)
          endif
        enddo
      enddo
      call exchange_faces(ID_XM1,ID_XP1,2*NumVar*ny*nz_local,sl,sh,rl,rh)
      do k=1,nz_local
        do j=1,ny
          p=2*NumVar*((k-1)*ny+j-1)
          q=p+NumVar
          if(ID_XM1/=MPI_PROC_NULL)then
            du(:,0,j,k)=rl(p+1:q)
            adu(:,0,j,k)=rl(q+1:q+NumVar)
          endif
          if(ID_XP1/=MPI_PROC_NULL)then
            du(:,nx_local+1,j,k)=rh(p+1:q)
            adu(:,nx_local+1,j,k)=rh(q+1:q+NumVar)
          endif
        enddo
      enddo
    end associate
  endif
  if(npz0==1)then
    du(:,1:nx_local,:,0)=du(:,1:nx_local,:,nz_local)
    du(:,1:nx_local,:,nz_local+1)=du(:,1:nx_local,:,1)
    cdu(:,1:nx_local,:,0)=cdu(:,1:nx_local,:,nz_local)
    cdu(:,1:nx_local,:,nz_local+1)=cdu(:,1:nx_local,:,1)
    return
  endif
  associate(sl=>Temp_Send1_3D_zeta_numvar,sh=>Temp_Send2_3D_zeta_numvar, &
            rl=>Temp_Recv1_3D_zeta_numvar,rh=>Temp_Recv2_3D_zeta_numvar)
    do j=1,ny
      do i=1,nx_local
        p=2*NumVar*((j-1)*nx_local+i-1)
        q=p+NumVar
        sl(p+1:q)=du(:,i,j,1)
        sh(p+1:q)=du(:,i,j,nz_local)
        sl(q+1:q+NumVar)=cdu(:,i,j,1)
        sh(q+1:q+NumVar)=cdu(:,i,j,nz_local)
      enddo
    enddo
    call exchange_faces(ID_ZM1,ID_ZP1,2*NumVar*ny*nx_local,sl,sh,rl,rh)
    do j=1,ny
      do i=1,nx_local
        p=2*NumVar*((j-1)*nx_local+i-1)
        q=p+NumVar
        du(:,i,j,0)=rl(p+1:q)
        cdu(:,i,j,0)=rl(q+1:q+NumVar)
        du(:,i,j,nz_local+1)=rh(p+1:q)
        cdu(:,i,j,nz_local+1)=rh(q+1:q+NumVar)
      enddo
    enddo
  end associate
end subroutine exchange_dplur_products

SUBROUTINE Parallel_Exchange_NumVar(f)
  USE SF_Constant,   only:NumVar
  USE SF_CFD_Global, only:nx_local,Ny,nz_local
  implicit none
  real( kind = rk )::f(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)


  call exchange_boundary_x_numvar(f)

  call exchange_boundary_z_numvar(f)

END SUBROUTINE Parallel_Exchange_NumVar

SUBROUTINE Parallel_Exchange(f)
  use SF_CFD_Global, only:nx_local,Ny,nz_local
  implicit none
  real( kind = rk )::f(1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)

    call exchange_boundary_x(f)

    call exchange_boundary_z(f)

  !return 
END SUBROUTINE Parallel_Exchange



SUBROUTINE Parallel_Exchange_interp(f)
  use SF_CFD_Global, only:nx_local,Ny,nz_local
  implicit none
  real( kind = rk )::f(1-overLap:nx_local+overLap,1:2*Ny-1,1-overLap:nz_local+overLap)

    call exchange_boundary_x_interp(f)

    call exchange_boundary_z_interp(f)

  !return 
END SUBROUTINE Parallel_Exchange_interp


SUBROUTINE Parallel_Exchange_NumVar_Surface(f)
  USE SF_Constant,   only:NumVar
  use SF_CFD_Global, only:nx_local,nz_local
  implicit none
  real( kind = rk )::f(1:NumVar,1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)

    call exchange_boundary_x_surface_numvar(f)
    call exchange_boundary_z_surface_numvar(f)

END SUBROUTINE Parallel_Exchange_NumVar_Surface

SUBROUTINE exchange_boundary_x_surface_numvar(f)
  use SF_Constant,       only:NumVar
  use SF_CFD_Global,     only:nx_local,nz_local
  implicit none
  real(kind=rk):: f(1:NumVar,1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)
  integer:: ic,kc,iVar,k1
  integer:: NumInt_MPI

  ! Here we perform the data transfer along I direction only
    if(npx0==1)return
  do kc = 1,nz_local
      do ic = 1,overLAP
        do iVar = 1,NumVar
        k1 = (kc-1)*overLAP*NumVar + (ic-1)*NumVar + iVar
        if(ID_XM1/=MPI_PROC_NULL)Temp_Send1_2D_xi_numvar(k1) = f(iVar,ic,kc)
        if(ID_XP1/=MPI_PROC_NULL)Temp_Send2_2D_xi_numvar(k1) = f(iVar,nx_local-overLAP+ic,kc)
        enddo
      enddo
  enddo
   
  ! Here we count the total number of data used in MPI_SendRecv 
  NumInt_MPI = overLAP*nz_local*NumVar

  call exchange_faces(ID_XM1,ID_XP1,NumInt_MPI, &
       Temp_Send1_2D_xi_numvar,Temp_Send2_2D_xi_numvar,Temp_Recv1_2D_xi_numvar,Temp_Recv2_2D_xi_numvar)
  
    if( ID_XM1 .NE. MPI_PROC_NULL) then
      do kc = 1, nz_local
        do ic = 1, overLAP
          do iVar = 1, NumVar
            k1 = (kc-1)*overLAP*NumVar + (ic-1)*NumVar + iVar
            f(iVar,ic-overLAP,kc) = Temp_Recv1_2D_xi_numvar(k1)
          enddo
        enddo
      enddo
    endif

    if( ID_XP1 .NE. MPI_PROC_NULL) then
      do kc = 1, nz_local
        do ic = 1, overLAP
          do iVar = 1, NumVar
            k1 = (kc-1)*overLAP*NumVar + (ic-1)*NumVar + iVar
            f(iVar,nx_local+ic,kc) = Temp_Recv2_2D_xi_numvar(k1)
          enddo
        enddo
      enddo
    endif
END SUBROUTINE exchange_boundary_x_surface_numvar

SUBROUTINE exchange_boundary_z_surface_numvar(f)
  use SF_Constant,       only:NumVar
  use SF_CFD_Global,     only:nx_local,nz_local
  implicit none
  integer Status(MPI_status_Size)
  real(kind=rk):: f(1:NumVar,1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)
  integer:: ic,kc,iVar,k1
  integer:: NumInt_MPI

  if(npz0==1)then
    f(:,1:nx_local,1-overlap:0)=f(:,1:nx_local,nz_local-overlap+1:nz_local)
    f(:,1:nx_local,nz_local+1:nz_local+overlap)=f(:,1:nx_local,1:overlap)
    return
  endif
  if(z_send(z_vec_plane)/=MPI_DATATYPE_NULL)then
    call MPI_Sendrecv(f(1,1,1),1,z_send(z_vec_plane),ID_ZM1,9003, &
         f(1,1,1-overlap),1,z_recv(z_vec_plane),ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    return
  endif
  ! Here we perform the data transfer along K direction only
  do kc = 1,overLAP
      do ic = 1,nx_local
        do iVar = 1,NumVar
        k1 = (kc-1)*nx_local*NumVar + (ic-1)*NumVar + iVar
        Temp_Send1_2D_zeta_numvar(k1) = f(iVar,ic,kc)                  ! left boundary of f
        Temp_Send2_2D_zeta_numvar(k1) = f(iVar,ic,kc+nz_local-overLAP) ! right boundary of f
        enddo
      enddo
  enddo
   
  ! Here we count the total number of data used in MPI_SendRecv 
  NumInt_MPI = overLAP*nx_local*NumVar

  call MPI_Sendrecv(  Temp_Send1_2D_zeta_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION, ID_ZM1, 9001,   &
                      Temp_Recv2_2D_zeta_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION, ID_ZP1, 9001,MPI_COMM_WORLD,Status,ierr)   
  call MPI_Sendrecv(  Temp_Send2_2D_zeta_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION, ID_ZP1, 8001,   &           
                      Temp_Recv1_2D_zeta_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION, ID_ZM1, 8001,MPI_COMM_WORLD,Status,ierr)   
  
    if( ID_ZM1 .NE. MPI_PROC_NULL) then
      do kc = 1, overLAP
        do ic = 1, nx_local
          do iVar = 1, NumVar
            k1 = (kc-1)*nx_local*NumVar + (ic-1)*NumVar + iVar
            f(iVar,ic,kc-overLAP) = Temp_Recv1_2D_zeta_numvar(k1)
          enddo
        enddo
      enddo
    endif

    if( ID_ZP1 .NE. MPI_PROC_NULL) then
      do kc = 1, overLAP
        do ic = 1, nx_local
          do iVar = 1, NumVar
            k1 = (kc-1)*nx_local*NumVar + (ic-1)*NumVar + iVar
            f(iVar,ic,nz_local+kc) = Temp_Recv2_2D_zeta_numvar(k1)
          enddo
        enddo
      enddo
    endif  
END SUBROUTINE exchange_boundary_z_surface_numvar

SUBROUTINE Parallel_Exchange_Surface(f)
  use SF_CFD_Global, only:nx_local,nz_local
  implicit none
  real( kind = rk )::f(1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)
    call exchange_boundary_x_surface(f)
    if(use_gcl)then
      call exchange_boundary_z_surface(f)
    else
      ! Local chain-rule metrics also need the two-dimensional halo corners.
      call exchange_surface_z_full(f)
    endif

END SUBROUTINE Parallel_Exchange_Surface

! Blocking Sendrecv completes each halo transfer locally. No global barrier is needed.
SUBROUTINE exchange_boundary_x_surface(f)
  use SF_CFD_Global, only:nx_local,nz_local
  implicit none
  real( kind = rk )::f(1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)
  integer:: ic,kc,k1

  ! Here we perform the data transfer along I direction only
    if(npx0==1)return
  do kc = 1,nz_local
      do ic = 1,overLAP
        k1 = (kc-1)*overLAP + ic
        if(ID_XM1/=MPI_PROC_NULL)Temp_Send1_2D_xi(k1) = f(ic,kc)
        if(ID_XP1/=MPI_PROC_NULL)Temp_Send2_2D_xi(k1) = f(nx_local-overLAP+ic,kc)
      enddo
  enddo

  call exchange_faces(ID_XM1,ID_XP1,overlap*nz_local, &
       Temp_Send1_2D_xi,Temp_Send2_2D_xi,Temp_Recv1_2D_xi,Temp_Recv2_2D_xi)

   if( ID_XM1 .NE. MPI_PROC_NULL) then
    do kc = 1,nz_local
      do ic = 1,overLAP
       k1 = (kc-1)*overLAP + ic
       f(ic-overLAP,kc) = Temp_Recv1_2D_xi(k1);
      enddo  
    enddo
   endif
  
   if( ID_XP1 .NE. MPI_PROC_NULL) then
    do kc = 1,nz_local  
      do ic = 1,overLAP
       k1 = (kc-1)*overLAP + ic
       f(nx_local+ic,kc) = Temp_Recv2_2D_xi(k1);
      enddo  
    enddo
   endif
  
END SUBROUTINE exchange_boundary_x_surface

SUBROUTINE exchange_boundary_z_surface(f)
  use SF_CFD_Global, only:nx_local,nz_local
  implicit none
  integer Status(MPI_status_Size)
  real( kind = rk )::f(1-overLap:nx_local+overLap,1-overLap:nz_local+overLap)
  integer:: ic,kc,k1

  if(npz0==1)then
    f(1:nx_local,1-overLap:0)=f(1:nx_local,nz_local-overLap+1:nz_local)
    f(1:nx_local,nz_local+1:nz_local+overLap)=f(1:nx_local,1:overLap)
    return
  endif
  if(z_send(z_plane_in)/=MPI_DATATYPE_NULL)then
    call MPI_Sendrecv(f(1,1),1,z_send(z_plane_in),ID_ZM1,9003, &
         f(1,1-overlap),1,z_recv(z_plane_in),ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
    return
  endif
  ! Here we perform the data transfer along K direction only
  do kc = 1,overLAP
      do ic = 1,nx_local
        k1 = (kc-1)*nx_local + ic
        Temp_Send1_2D_zeta(k1) = f(ic,kc)                  ! left boundary of f
        Temp_Send2_2D_zeta(k1) = f(ic,nz_local-overLAP+kc) ! right boundary of f
      enddo
  enddo

  call MPI_Sendrecv(  Temp_Send1_2D_zeta,nx_local*overLAP,MPI_DOUBLE_PRECISION, ID_ZM1, 9001,   &
                      Temp_Recv2_2D_zeta,nx_local*overLAP,MPI_DOUBLE_PRECISION, ID_ZP1, 9001,MPI_COMM_WORLD,Status,ierr)   
  call MPI_Sendrecv(  Temp_Send2_2D_zeta,nx_local*overLAP,MPI_DOUBLE_PRECISION, ID_ZP1, 8001,   &           
                      Temp_Recv1_2D_zeta,nx_local*overLAP,MPI_DOUBLE_PRECISION, ID_ZM1, 8001,MPI_COMM_WORLD,Status,ierr)   

   if( ID_ZM1 .NE. MPI_PROC_NULL) then
    do kc = 1,overLAP
      do ic = 1,nx_local
        k1 = (kc-1)*nx_local + ic
       f(ic,kc-overLAP) = Temp_Recv1_2D_zeta(k1);
      enddo  
    enddo
   endif
  
   if( ID_ZP1 .NE. MPI_PROC_NULL) then
    do kc = 1,overLAP
      do ic = 1,nx_local
        k1 = (kc-1)*nx_local + ic
       f(ic,nz_local+kc) = Temp_Recv2_2D_zeta(k1);
      enddo  
    enddo
   endif
  
END SUBROUTINE exchange_boundary_z_surface

! mpi message send and recv, using user defined data type
! which can greatly simplify the data transfer
SUBROUTINE exchange_boundary_x(f)
  use SF_CFD_Global, only:nx_local,Ny,nz_local
  implicit none
  real(kind=rk):: f(1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
  integer:: ic,jc,kc,k1

  ! Here we perform the data transfer along I direction only
    if(npx0==1)return
  if(ID_XM1/=MPI_PROC_NULL)then
    do kc=1,nz_local
      do jc=1,ny
        k1=((kc-1)*ny+jc-1)*overlap
        Temp_Send1_3D_xi(k1+1:k1+overlap)=f(1:overlap,jc,kc)
      enddo
    enddo
  endif
  if(ID_XP1/=MPI_PROC_NULL)then
    do kc=1,nz_local
      do jc=1,ny
        k1=((kc-1)*ny+jc-1)*overlap
        Temp_Send2_3D_xi(k1+1:k1+overlap)=f(nx_local-overlap+1:nx_local,jc,kc)
      enddo
    enddo
  endif

  call exchange_faces(ID_XM1,ID_XP1,overlap*ny*nz_local, &
       Temp_Send1_3D_xi,Temp_Send2_3D_xi,Temp_Recv1_3D_xi,Temp_Recv2_3D_xi)

   if( ID_XM1 .NE. MPI_PROC_NULL) then
    do kc = 1,nz_local
     do jc = 1,Ny 
      do ic = 1,overLAP
       k1 = (kc-1)*Ny*overLAP + (jc-1)*overLAP + ic
       f(ic-overLAP,jc,kc) = Temp_Recv1_3D_xi(k1);
      enddo  
     enddo
    enddo
   endif
  
   if( ID_XP1 .NE. MPI_PROC_NULL) then
    do kc = 1,nz_local  
     do jc = 1,Ny 
      do ic = 1,overLAP
       k1 = (kc-1)*Ny*overLAP + (jc-1)*overLAP + ic
       f(nx_local+ic,jc,kc) = Temp_Recv2_3D_xi(k1);
      enddo  
     enddo
    enddo
   endif
  
end subroutine exchange_boundary_x

subroutine exchange_boundary_z(f,faces_only)
   use SF_CFD_Global, only:nx_local,Ny,nz_local
   implicit none
   integer Status(MPI_status_Size)
   real(kind=rk):: f(1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
   integer:: ic,jc,kc,k1
   ! this integer is used to represent the total number of grid points in the x direction
   integer:: temp_Int
  
    logical,optional,intent(in)::faces_only
    integer::pad,slot

    ! A pure z derivative never reads radial ghost columns.
    ! Full halo updates still forward corners after the x exchange.
    pad=overlap
    if(present(faces_only))then
        if(faces_only)pad=0
    endif
    if(npz0==1)then
        f(1-pad:nx_local+pad,:,1-overlap:0)=f(1-pad:nx_local+pad,:,nz_local-overlap+1:nz_local)
        f(1-pad:nx_local+pad,:,nz_local+1:nz_local+overlap)=f(1-pad:nx_local+pad,:,1:overlap)
        return
    endif
    if(z_send(z_face)/=MPI_DATATYPE_NULL)then
      slot=merge(z_face,z_scalar,pad==0)
      call MPI_Sendrecv(f(1-pad,1,1),1,z_send(slot),ID_ZM1,9003, &
           f(1-pad,1,1-overlap),1,z_recv(slot),ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      return
    endif
    ! Entire z slabs (with corners) are contiguous in Fortran order.
    ! Keep the packed path below for faces that omit x ghost columns.
    if(pad==overlap)then
      temp_Int=overlap*ny*(nx_local+2*overlap)
      call MPI_Sendrecv(f(1-overlap,1,1),temp_Int,MPI_DOUBLE_PRECISION,ID_ZM1,9003, &
           f(1-overlap,1,nz_local+1),temp_Int,MPI_DOUBLE_PRECISION,ID_ZP1,9003,MPI_COMM_WORLD,Status,ierr)
      call MPI_Sendrecv(f(1-overlap,1,nz_local-overlap+1),temp_Int,MPI_DOUBLE_PRECISION,ID_ZP1,8003, &
           f(1-overlap,1,1-overlap),temp_Int,MPI_DOUBLE_PRECISION,ID_ZM1,8003,MPI_COMM_WORLD,Status,ierr)
      return
    endif
   temp_Int = nx_local+2*pad
  ! Here we perform the data transfer along K direction only
  do kc = 1,overLAP
    do jc = 1,Ny
      do ic = 1-pad,nx_local+pad
        k1 = (kc-1)*Ny*temp_Int + (jc-1)*temp_Int + ic + pad
        Temp_Send1_3D_zeta(k1) = f(ic,jc,kc)                  ! left boundary of f
        Temp_Send2_3D_zeta(k1) = f(ic,jc,nz_local-overLAP+kc) ! right boundary of f
      enddo
    enddo
  enddo

  call MPI_SendRecv(Temp_Send1_3D_zeta,overLAP*Ny*temp_Int,MPI_DOUBLE_PRECISION,ID_ZM1,9003,&
                    Temp_Recv2_3D_zeta,overLAP*Ny*temp_Int,MPI_DOUBLE_PRECISION,ID_ZP1,9003,MPI_COMM_WORLD,Status,ierr);

  call MPI_SendRecv(Temp_Send2_3D_zeta,overLAP*Ny*temp_Int,MPI_DOUBLE_PRECISION,ID_ZP1,8003,&
                    Temp_Recv1_3D_zeta,overLAP*Ny*temp_Int,MPI_DOUBLE_PRECISION,ID_ZM1,8003,MPI_COMM_WORLD,Status,ierr);


  !call MPI_SendRecv(Temp_Send1_3D_zeta,overLAP*Ny*nx_local,MPI_DOUBLE_PRECISION,ID_ZM1,9003,&
  !                  Temp_Recv2_3D_zeta,overLAP*Ny*nx_local,MPI_DOUBLE_PRECISION,ID_ZP1,9003,MPI_COMM_WORLD,Status,ierr);
  !
  !call MPI_SendRecv(Temp_Send2_3D_zeta,overLAP*Ny*nx_local,MPI_DOUBLE_PRECISION,ID_ZP1,8003,&
  !                  Temp_Recv1_3D_zeta,overLAP*Ny*nx_local,MPI_DOUBLE_PRECISION,ID_ZM1,8003,MPI_COMM_WORLD,Status,ierr);
  
  if(ID_ZM1 .NE. MPI_PROC_NULL) then
    do kc = 1,overLAP
     do jc = 1,Ny 
      do ic = 1-pad,nx_local+pad
       k1 = (kc-1)*Ny*temp_Int + (jc-1)*temp_Int + ic + pad
       f(ic,jc,kc - overLAP) = Temp_Recv1_3D_zeta(k1);
      enddo  
     enddo
    enddo
  endif
  
  if(ID_ZP1 .NE. MPI_PROC_NULL) then
    do kc = 1,overLAP  
     do jc = 1,Ny 
      do ic = 1-pad,nx_local+pad
       k1 = (kc-1)*Ny*temp_Int + (jc-1)*temp_Int + ic + pad
       f(ic,jc,kc+nz_local) = Temp_Recv2_3D_zeta(k1);
      enddo  
     enddo
    enddo
  endif

end subroutine exchange_boundary_z

SUBROUTINE exchange_boundary_x_interp(f)
  use SF_CFD_Global, only:nx_local,Ny,nz_local
  implicit none
  real(kind=rk):: f(1-overLAP:nx_local+overLAP,1:2*Ny-1,1-overLAP:nz_local+overLAP)
  integer:: ic,jc,kc,k1

  ! Here we perform the data transfer along I direction only
    if(npx0==1)return
  do kc = 1,nz_local
    do jc = 1,2*Ny-1
      do ic = 1,overLAP
        k1 = (kc-1)*(2*Ny-1)*overLAP + (jc-1)*overLAP + ic
        if(ID_XM1/=MPI_PROC_NULL)Temp_Send1_3D_xi_interp(k1) = f(ic,jc,kc)
        if(ID_XP1/=MPI_PROC_NULL)Temp_Send2_3D_xi_interp(k1) = f(nx_local-overLAP+ic,jc,kc)
      enddo
    enddo
  enddo

  call exchange_faces(ID_XM1,ID_XP1,overlap*(2*ny-1)*nz_local, &
       Temp_Send1_3D_xi_interp,Temp_Send2_3D_xi_interp,Temp_Recv1_3D_xi_interp,Temp_Recv2_3D_xi_interp)

   if( ID_XM1 .NE. MPI_PROC_NULL) then
    do kc = 1,nz_local
     do jc = 1,2*Ny-1 
      do ic = 1,overLAP
       k1 = (kc-1)*(2*Ny-1)*overLAP + (jc-1)*overLAP + ic
       f(ic-overLAP,jc,kc) = Temp_Recv1_3D_xi_interp(k1);
      enddo  
     enddo
    enddo
   endif
  
   if( ID_XP1 .NE. MPI_PROC_NULL) then
    do kc = 1,nz_local  
     do jc = 1,2*Ny-1
      do ic = 1,overLAP
       k1 = (kc-1)*(2*Ny-1)*overLAP + (jc-1)*overLAP + ic
       f(nx_local+ic,jc,kc) = Temp_Recv2_3D_xi_interp(k1);
      enddo  
     enddo
    enddo
   endif
  
end subroutine exchange_boundary_x_interp

subroutine exchange_boundary_z_interp(f)
   use SF_CFD_Global, only:nx_local,Ny,nz_local
   implicit none
   integer Status(MPI_status_Size)
   real(kind=rk):: f(1-overLAP:nx_local+overLAP,1:2*Ny-1,1-overLAP:nz_local+overLAP)
   integer:: temp_Int
  
    if(npz0==1)then
        f(:,:,1-overlap:0)=f(:,:,nz_local-overlap+1:nz_local)
        f(:,:,nz_local+1:nz_local+overlap)=f(:,:,1:overlap)
        return
    endif
    temp_Int=overlap*(2*ny-1)*(nx_local+2*overlap)
    call MPI_Sendrecv(f(1-overlap,1,1),temp_Int,MPI_DOUBLE_PRECISION,ID_ZM1,9003, &
         f(1-overlap,1,nz_local+1),temp_Int,MPI_DOUBLE_PRECISION,ID_ZP1,9003,MPI_COMM_WORLD,Status,ierr)
    call MPI_Sendrecv(f(1-overlap,1,nz_local-overlap+1),temp_Int,MPI_DOUBLE_PRECISION,ID_ZP1,8003, &
         f(1-overlap,1,1-overlap),temp_Int,MPI_DOUBLE_PRECISION,ID_ZM1,8003,MPI_COMM_WORLD,Status,ierr)
end subroutine exchange_boundary_z_interp


subroutine exchange_boundary_x_numvar(f)
  use SF_Constant,       only:NumVar
  use SF_CFD_Global,     only:nx_local,Ny,nz_local
  implicit none
  real(kind=rk):: f(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
  if(npx0==1)return
  call begin_x_numvar(f)
  call finish_x_numvar(f)
end subroutine exchange_boundary_x_numvar

! Shared packed buffers: finish before another xi vector exchange.
subroutine begin_x_numvar(f,req)
  use SF_Constant,       only:NumVar
  use SF_CFD_Global,     only:nx_local,Ny,nz_local
  implicit none
  real(kind=rk):: f(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
  integer,optional,intent(out)::req(4)
  integer:: ic,jc,kc,iVar,k1
  integer:: NumInt_MPI

  ! Here we perform the data transfer along I direction only
  if(present(req))req=MPI_REQUEST_NULL
  if(npx0==1)return
  if(ID_XM1/=MPI_PROC_NULL)then
    do kc=1,nz_local
      do jc=1,ny
        k1=((kc-1)*ny+jc-1)*overlap*NumVar
        do ic=1,overlap
          Temp_Send1_3D_xi_numvar(k1+1:k1+NumVar)=f(:,ic,jc,kc)
          k1=k1+NumVar
        enddo
      enddo
    enddo
  endif
  if(ID_XP1/=MPI_PROC_NULL)then
    do kc=1,nz_local
      do jc=1,ny
        k1=((kc-1)*ny+jc-1)*overlap*NumVar
        do ic=1,overlap
          Temp_Send2_3D_xi_numvar(k1+1:k1+NumVar)=f(:,nx_local-overlap+ic,jc,kc)
          k1=k1+NumVar
        enddo
      enddo
    enddo
  endif
   
  ! Here we count the total number of data used in MPI_SendRecv 
  NumInt_MPI = overLAP*Ny*nz_local*NumVar

  if(present(req))then
    call MPI_Irecv(Temp_Recv1_3D_xi_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION,ID_XM1,8001,MPI_COMM_WORLD,req(1),ierr)
    call MPI_Irecv(Temp_Recv2_3D_xi_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION,ID_XP1,9001,MPI_COMM_WORLD,req(2),ierr)
    call MPI_Isend(Temp_Send1_3D_xi_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION,ID_XM1,9001,MPI_COMM_WORLD,req(3),ierr)
    call MPI_Isend(Temp_Send2_3D_xi_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION,ID_XP1,8001,MPI_COMM_WORLD,req(4),ierr)
    return
  endif
  call exchange_faces(ID_XM1,ID_XP1,NumInt_MPI, &
       Temp_Send1_3D_xi_numvar,Temp_Send2_3D_xi_numvar,Temp_Recv1_3D_xi_numvar,Temp_Recv2_3D_xi_numvar)
  
end subroutine begin_x_numvar

subroutine finish_x_numvar(f,req)
  use SF_Constant,       only:NumVar
  use SF_CFD_Global,     only:nx_local,Ny,nz_local
  implicit none
  real(kind=rk):: f(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
  integer,optional,intent(inout)::req(4)
  integer:: ic,jc,kc,iVar,k1
  if(npx0==1)return
  if(present(req))call MPI_Waitall(4,req,MPI_STATUSES_IGNORE,ierr)
    if( ID_XM1 .NE. MPI_PROC_NULL) then
      do kc = 1, nz_local
        do jc = 1, Ny
          do ic = 1, overLAP
            do iVar = 1, NumVar
              k1 = (kc-1)*Ny*overLAP*NumVar + (jc-1)*overLAP*NumVar + (ic-1)*NumVar + iVar
              f(iVar,ic-overLAP,jc,kc) = Temp_Recv1_3D_xi_numvar(k1)
            enddo
          enddo
        enddo
      enddo
    endif

    if( ID_XP1 .NE. MPI_PROC_NULL) then
      do kc = 1, nz_local
        do jc = 1, Ny
          do ic = 1, overLAP
            do iVar = 1, NumVar
              k1 = (kc-1)*Ny*overLAP*NumVar + (jc-1)*overLAP*NumVar + (ic-1)*NumVar + iVar
              f(iVar,nx_local+ic,jc,kc) = Temp_Recv2_3D_xi_numvar(k1)
            enddo
          enddo
        enddo
      enddo
    endif

end subroutine finish_x_numvar

subroutine exchange_boundary_z_numvar(f,faces_only)
  use SF_Constant,       only:NumVar
  use SF_CFD_Global,     only:nx_local,Ny,nz_local
  implicit none
  integer Status(MPI_status_Size)
  real(kind=rk):: f(1:NumVar,1-overLap:nx_local+overLap,1:Ny,1-overLap:nz_local+overLap)
  integer:: ic,jc,kc,iVar,k1
  integer:: NumInt_MPI

    logical,optional,intent(in)::faces_only
    integer::pad,slot

    ! A pure z derivative never reads radial ghost columns.
    ! Full halo updates still forward corners after the x exchange.
    pad=overlap
    if(present(faces_only))then
        if(faces_only)pad=0
    endif
    if(npz0==1)then
        f(:,1-pad:nx_local+pad,:,1-overlap:0)=f(:,1-pad:nx_local+pad,:,nz_local-overlap+1:nz_local)
        f(:,1-pad:nx_local+pad,:,nz_local+1:nz_local+overlap)=f(:,1-pad:nx_local+pad,:,1:overlap)
        return
    endif
    if(z_send(z_vec_face)/=MPI_DATATYPE_NULL)then
      slot=merge(z_vec_face,z_vec_full,pad==0)
      call MPI_Sendrecv(f(1,1-pad,1,1),1,z_send(slot),ID_ZM1,9003, &
           f(1,1-pad,1,1-overlap),1,z_recv(slot),ID_ZP1,9003,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      return
    endif
    ! Entire z slabs (with corners) are contiguous in Fortran order.
    ! Keep the packed path below for faces that omit x ghost columns.
    if(pad==overlap)then
      NumInt_MPI=overlap*ny*(nx_local+2*overlap)*NumVar
      call MPI_Sendrecv(f(1,1-overlap,1,1),NumInt_MPI,MPI_DOUBLE_PRECISION,ID_ZM1,9003, &
           f(1,1-overlap,1,nz_local+1),NumInt_MPI,MPI_DOUBLE_PRECISION,ID_ZP1,9003,MPI_COMM_WORLD,Status,ierr)
      call MPI_Sendrecv(f(1,1-overlap,1,nz_local-overlap+1),NumInt_MPI,MPI_DOUBLE_PRECISION,ID_ZP1,8003, &
           f(1,1-overlap,1,1-overlap),NumInt_MPI,MPI_DOUBLE_PRECISION,ID_ZM1,8003,MPI_COMM_WORLD,Status,ierr)
      return
    endif
  ! Here we perform the data transfer along K direction only
  do kc = 1,overLAP
    do jc = 1,Ny
      do ic = 1-pad,nx_local+pad
        do iVar = 1,NumVar
          k1 = (kc-1)*Ny*(nx_local+2*pad)*NumVar &
            &+ (jc-1)*(nx_local+2*pad)*NumVar &
            &+ (ic-1+pad)*NumVar &
            &+ iVar
          Temp_Send1_3D_zeta_numvar(k1) = f(iVar,ic,jc,kc)                  ! left boundary of f
          Temp_Send2_3D_zeta_numvar(k1) = f(iVar,ic,jc,nz_local-overLAP+kc) ! right boundary of f
        enddo
      enddo
    enddo
  enddo

  ! Here we count the total number of data used in MPI_SendRecv 
  NumInt_MPI = overLAP*Ny*(nx_local+2*pad)*NumVar

  call MPI_SendRecv(Temp_Send1_3D_zeta_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION,ID_ZM1,9003,&
                    Temp_Recv2_3D_zeta_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION,ID_ZP1,9003,MPI_COMM_WORLD,Status,ierr);

  call MPI_SendRecv(Temp_Send2_3D_zeta_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION,ID_ZP1,8003,&
                    Temp_Recv1_3D_zeta_numvar,NumInt_MPI,MPI_DOUBLE_PRECISION,ID_ZM1,8003,MPI_COMM_WORLD,Status,ierr);

  if(ID_ZM1 .NE. MPI_PROC_NULL) then
    do kc = 1,overLAP
     do jc = 1,Ny 
      do ic = 1-pad,nx_local+pad
       do iVar = 1,NumVar
         k1 = (kc-1)*Ny*(nx_local+2*pad)*NumVar &
              &+ (jc-1)*(nx_local+2*pad)*NumVar &
              &+ (ic-1+pad)*NumVar &
              &+ iVar
         f(iVar,ic,jc,kc - overLAP) = Temp_Recv1_3D_zeta_numvar(k1);
       enddo
      enddo  
     enddo
    enddo
  endif
  
  if(ID_ZP1 .NE. MPI_PROC_NULL) then
    do kc = 1,overLAP  
     do jc = 1,Ny 
      do ic = 1-pad,nx_local+pad
       do iVar = 1,NumVar
        k1 =   (kc-1)*Ny*(nx_local+2*pad)*NumVar &
            &+ (jc-1)*(nx_local+2*pad)*NumVar &
            &+ (ic-1+pad)*NumVar &
            &+ iVar
         f(iVar,ic,jc,kc+nz_local) = Temp_Recv2_3D_zeta_numvar(k1);
       enddo
      enddo  
     enddo
    enddo
  endif

end subroutine exchange_boundary_z_numvar


! Internal function to handle operation
integer function my_mod1(i,n)
  implicit none
  integer,intent(in)::i,n 
  if(i.lt.0) then
   my_mod1 = i + n
  else if(i.gt.n-1) then
   my_mod1 = i - n
  else
   my_mod1 = i
  endif
end function my_mod1


END MODULE MPI_GLOBAL
