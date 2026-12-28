! LastFit - OutputResults.f90
module Transient_Checkpoint
  use iso_c_binding, only: c_int,c_char,c_null_char
  use iso_fortran_env, only: output_unit
  use SF_Constant, only: ik,rk,LNS_Analysis,Unsteady_NS_Analysis
  use, intrinsic::ieee_arithmetic,only:ieee_is_finite
  use SF_CFD_Global, only: AnalysisType,Nx,Ny,Nz,ModelType,Select_Scheme,Pert_Type,OutputFileNo, &
                           TotalTimeSteps,LNS_Steps_Max,IF_FixedDeltaTime,FixedDeltaTime,LNS_dt, &
                           k_infty,epsilon,C_inf,Gamma,Mach_Ref,Time_new,Phase_Reference_Outlet
  use mpi
  use MPI_Global, only: MyId,npx0,npz0,ierr
  implicit none
  private
  public :: restore_transient_checkpoint,write_transient_checkpoint,clear_unsteady_checkpoint
  character(*), parameter :: unsf_path='RESU/restart_meta.dat', lns_path='LNSResults/restart_meta.dat'
  character(*), parameter :: legacy_unsf='RESU/unsteady_restart.dat'
  character(*), parameter :: legacy_lns='LNSResults/integration_contract_v2.dat'
  character(*), parameter :: legacy_lns_step='LNSResults/IterationNumber.dat'
  integer(ik), parameter :: checkpoint_version=1_ik, phase_checkpoint_version=2_ik, timed_version=3_ik
  ! A reference-outlet trajectory must never silently resume with the default operator.
  integer(ik), parameter :: reference_phase_version=4_ik
  interface
#ifdef _WIN32
    integer(c_int) function replace_checkpoint(source,target,flags) bind(C,name='MoveFileExA')
      import c_int,c_char
      character(kind=c_char), intent(in) :: source(*),target(*)
      integer(c_int), value :: flags
    end function replace_checkpoint
#else
    integer(c_int) function rename_checkpoint(source,target) bind(C,name='rename')
      import c_int,c_char
      character(kind=c_char), intent(in) :: source(*),target(*)
    end function rename_checkpoint
#endif
  end interface
contains
  function restart_path() result(path)
    character(40) :: path
    path=unsf_path
    if(AnalysisType==LNS_Analysis)path=lns_path
  end function restart_path

  subroutine restart_signature(settings,parameters,phase_stride)
    integer(ik), intent(out) :: settings(9)
    real(rk), intent(out) :: parameters(6)
    integer(ik), optional, intent(in) :: phase_stride

    settings=[Nx,Ny,Nz,npx0,npz0,ModelType,Select_Scheme,Pert_Type,IF_FixedDeltaTime]
    parameters=[merge(FixedDeltaTime,0.0_rk,IF_FixedDeltaTime==1),k_infty,epsilon,C_inf,Gamma,Mach_Ref]
    if(AnalysisType==LNS_Analysis.or.present(phase_stride))then
      settings(9)=1_ik
      parameters(1)=LNS_dt
    endif
  end subroutine restart_signature

  subroutine restore_transient_checkpoint(next_step,phase_stride)
    integer(ik), intent(out) :: next_step
    integer(ik), optional, intent(in) :: phase_stride
    integer :: unit,io_status
    integer(ik) :: restart(3),version,method,settings(9),expected_settings(9),min_step,last_step
    integer(ik) :: expected_version,saved_stride
    real(rk) :: parameters(6),expected_parameters(6)
    character(40) :: path
    logical :: found,variable_step

    variable_step=AnalysisType==Unsteady_NS_Analysis.and.IF_FixedDeltaTime/=1.and..not.present(phase_stride)
    path=restart_path()
    restart=0_ik
    if(MyId==0)then
      call restart_signature(expected_settings,expected_parameters,phase_stride)
      expected_version=checkpoint_version
      if(variable_step)expected_version=timed_version
      if(present(phase_stride))expected_version=merge(reference_phase_version,phase_checkpoint_version, &
                                                    Phase_Reference_Outlet)
      found=.false.
      inquire(file=path,exist=found,iostat=io_status)
      if(io_status==0)then
        if(found)then
          open(newunit=unit,file=path,status='old',action='read',iostat=io_status)
          if(io_status==0)then
            read(unit,*,iostat=io_status)version,method,restart(2:3),settings,parameters
            if(io_status==0)then
              if(version/=expected_version .or. method/=AnalysisType .or. any(settings/=expected_settings) .or. &
                 any(.not.(abs(parameters-expected_parameters)<=32*spacing(abs(expected_parameters)))) .or. &
                 restart(2)<=0)io_status=1
            endif
            if(io_status==0.and.variable_step)then
              read(unit,*,iostat=io_status)Time_new
              if(io_status==0)then
                if(.not.ieee_is_finite(Time_new).or.Time_new<=0.d0)io_status=1
              endif
            endif
            if(io_status==0.and.present(phase_stride))then
              read(unit,*,iostat=io_status)saved_stride
              if(io_status==0)then
                if(saved_stride/=phase_stride)io_status=1
              endif
            endif
            close(unit)
          endif
        else if(present(phase_stride))then
          io_status=1
        else
          call read_legacy_checkpoint(restart(2),restart(3),expected_settings,expected_parameters,io_status)
          if(variable_step.and.restart(2)>0)io_status=1
        endif
      endif
      min_step=0_ik
      last_step=TotalTimeSteps
      if(AnalysisType==LNS_Analysis.or.present(phase_stride))then
        min_step=3_ik
        ! The nonlinear phase path uses RK4 at every step, with no history startup.
        if(present(phase_stride).and.AnalysisType==Unsteady_NS_Analysis)min_step=1_ik
        last_step=LNS_Steps_Max
      endif
      if(io_status/=0 .or. restart(2)<min_step .or. restart(2)>last_step .or. restart(3)<0)restart(1)=1
      if(restart(1)/=0)then
        write(output_unit,*)'Invalid or incomplete transient checkpoint for ',trim(path)
        flush(output_unit)
      endif
    endif
    call MPI_Bcast(restart,3,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    if(restart(1)/=0)call MPI_Abort(MPI_COMM_WORLD,98,ierr)
    if(variable_step)call MPI_Bcast(Time_new,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    next_step=restart(2)+1_ik
    OutputFileNo=restart(3)
    if(MyId==0)then
      if(restart(2)>0)then
        write(*,*)'Resuming after completed global step ',restart(2)
      else
        write(*,*)'RESU has no transient step metadata. Starting forcing at step 1.'
      endif
    endif
  end subroutine restore_transient_checkpoint

  subroutine read_legacy_checkpoint(step,output_number,expected_settings,expected_parameters,io_status)
    integer(ik), intent(out) :: step,output_number
    integer(ik), intent(in) :: expected_settings(9)
    real(rk), intent(in) :: expected_parameters(6)
    integer, intent(out) :: io_status
    integer :: unit
    integer(ik) :: version,settings(9),dims(6),next_step,confirmed_step
    real(rk) :: parameters(6)
    logical :: found

    step=0_ik
    output_number=0_ik
    if(AnalysisType==LNS_Analysis)then
      open(newunit=unit,file=legacy_lns,status='old',action='read',iostat=io_status)
      if(io_status/=0)return
      read(unit,*,iostat=io_status)version,dims,next_step,parameters
      close(unit)
      if(io_status/=0)return
      if(version/=2 .or. any(dims/=[Nx,Ny,Nz,npx0,npz0,Pert_Type]) .or. next_step<4 .or. &
         any(.not.(abs(parameters-expected_parameters)<=1.d-13*max(1.d0,abs(expected_parameters)))))then
        io_status=1
        return
      endif
      open(newunit=unit,file=legacy_lns_step,status='old',action='read',form='unformatted',iostat=io_status)
      if(io_status/=0)return
      read(unit,iostat=io_status)confirmed_step
      close(unit)
      if(io_status/=0)return
      if(confirmed_step/=next_step)io_status=1
      step=next_step-1_ik
    else
      found=.false.
      inquire(file=legacy_unsf,exist=found,iostat=io_status)
      if(io_status/=0 .or. .not.found)return
      open(newunit=unit,file=legacy_unsf,status='old',action='read',iostat=io_status)
      if(io_status/=0)return
      read(unit,*,iostat=io_status)version,step,output_number,settings,parameters(1:4)
      close(unit)
      if(io_status/=0)return
      if(version/=1 .or. step<1 .or. any(settings/=expected_settings) .or. &
         any(parameters(1:4)/=expected_parameters(1:4)))io_status=1
    endif
  end subroutine read_legacy_checkpoint

  ! Conventional rank files are replaced in place, with step zero marking an incomplete write.
  ! Phase-locked files carry the step in their name. Publish their pointer only after the pair is complete.
  subroutine write_transient_checkpoint(step,phase_stride)
    integer(ik), intent(in) :: step
    integer(ik), optional, intent(in) :: phase_stride
    integer :: unit,io_status,close_status
    integer(ik) :: error_flag(1),settings(9),version
    real(rk) :: parameters(6)
    character(48) :: path,write_path

    if(step>0)call MPI_Barrier(MPI_COMM_WORLD,ierr)
    path=restart_path()
    io_status=0
    if(MyId==0)then
      call restart_signature(settings,parameters,phase_stride)
      version=checkpoint_version
      if(AnalysisType==Unsteady_NS_Analysis.and.IF_FixedDeltaTime/=1)version=timed_version
      write_path=path
      if(present(phase_stride))then
        version=merge(reference_phase_version,phase_checkpoint_version,Phase_Reference_Outlet)
        write_path=trim(path)//'.tmp'
      endif
      open(newunit=unit,file=write_path,status='replace',action='write',iostat=io_status)
      if(io_status==0)then
        write(unit,'(13(i0,1x),6(es26.17e3,1x))',iostat=io_status)version,AnalysisType,step,OutputFileNo,settings,parameters
        if(io_status==0.and.version==timed_version)write(unit,'(es26.17e3)',iostat=io_status)Time_new
        if(io_status==0.and.present(phase_stride))write(unit,*,iostat=io_status)phase_stride
        close(unit,iostat=close_status)
        if(io_status==0)io_status=close_status
      endif
      if(io_status==0.and.present(phase_stride))then
#ifdef _WIN32
        ! The Windows C runtime rename() cannot replace an existing destination.
        io_status=merge(0,1,replace_checkpoint(trim(write_path)//c_null_char,trim(path)//c_null_char,1_c_int)/=0)
#else
        io_status=rename_checkpoint(trim(write_path)//c_null_char,trim(path)//c_null_char)
#endif
      endif
      if(io_status==0 .and. step==0)then
        if(AnalysisType==LNS_Analysis)then
          call remove_metadata(legacy_lns,io_status)
          if(io_status==0)call remove_metadata(legacy_lns_step,io_status)
        else
          call remove_metadata(legacy_unsf,io_status)
        endif
      endif
      if(io_status/=0)write(*,*)'Could not update transient checkpoint metadata in ',trim(path)
    endif
    error_flag(1)=io_status
    call MPI_Bcast(error_flag,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    if(error_flag(1)/=0)call MPI_Abort(MPI_COMM_WORLD,98,ierr)
  end subroutine write_transient_checkpoint

  subroutine remove_metadata(path,io_status)
    character(*), intent(in) :: path
    integer, intent(out) :: io_status
    integer :: unit
    logical :: found

    found=.false.
    inquire(file=path,exist=found,iostat=io_status)
    if(io_status==0 .and. found)then
      open(newunit=unit,file=path,status='old',iostat=io_status)
      if(io_status==0)close(unit,status='delete',iostat=io_status)
    endif
  end subroutine remove_metadata

  subroutine clear_unsteady_checkpoint
    integer :: io_status

    if(MyId/=0)return
    call remove_metadata(unsf_path,io_status)
    if(io_status==0)call remove_metadata(legacy_unsf,io_status)
    if(io_status/=0)call MPI_Abort(MPI_COMM_WORLD,98,ierr)
  end subroutine clear_unsteady_checkpoint
end module Transient_Checkpoint

subroutine OutputResults(Iter)
  use SF_Constant, only: ik
  use SF_CFD_Global, only: StepsWriteData
  implicit none
  integer(ik), intent(in) :: Iter
  call OutputResultsAtSample(Iter,mod(Iter,StepsWriteData)==0)
end subroutine OutputResults


subroutine OutputResultsAtSample(Iter,sample)
  use SF_Constant,       only:ik,FilesForContinue,Unsteady_NS_Analysis
  use SF_CFD_Global,     only:Ny,nx_local,nz_local,StepsWriteData,OutputFileNo,&
                              Nx,Nz,ModelType,AnalysisType,TotalTimeSteps,IfConverge,flow_results_directory
  use MPI_GLOBAL,        only:MyId
  use Transient_Checkpoint, only: write_transient_checkpoint
  ! matrix and array
  use SF_CFD_Global,     only:x_grid,y_grid,z_grid,Rho,U,V,W,P,T,&
                              ShockH,ShockV,Ucons0
  ! subs and functions
  use OutputParaView,    only:output_results,output_results_singularity

  implicit none 
  integer( kind = ik ),intent(in):: Iter
  logical, intent(in) :: sample
  character(len=100)filename
  character(len=100)filename_shk,filename_flow
  character(len=10) :: timestep_str
  logical :: unsteady
  character(12) :: result_dir
  
  unsteady=AnalysisType==Unsteady_NS_Analysis
  if(sample .or. (unsteady .and. (mod(Iter,StepsWriteData)==0 .or. Iter==TotalTimeSteps .or. IfConverge)))then
    result_dir=flow_results_directory()
    if(unsteady)call write_transient_checkpoint(0_ik)
    ! 这里输出分割符号来区别输出和计算输出残差
    if(MyId == 0) then
      write(*,"(A)")"========================================================================================="
    endif
  ! Output Continue files
   ! Output the shock info
     write(filename_shk,'(A,"/",A,I5.5,A)')trim(result_dir),trim(FilesForContinue),MyId,'.shksfg'
     if(MyId == 0 ) write(*,*)"Saving ShockH and ShockV"
     open(111,file=filename_shk,form='unformatted',status='replace')
     write(111)ShockH
     write(111)ShockV
     close(111)
     if(MyId == 0 ) write(*,*)"Saving finished"    

   ! Output the flow info
     write(filename_flow,'(A,"/",A,I5.5,A)')trim(result_dir),trim(FilesForContinue),MyId,'.flowsfg'
     if(MyId == 0 ) write(*,*)"Saving flow DATA Ucons0"
     open(112,file=filename_flow,form='unformatted',status='replace')
     write(112)Ucons0
     write(112)x_grid
     write(112)y_grid
     write(112)z_grid
     close(112)
     if(MyId == 0 ) write(*,*)"Saving finished"
    
     
    !Output the Total Results
    !if(MyId == 0) then
    !write(filename_flow,'(A,A,"_",I5.5,A)')'RESU/',trim(FilesForContinue),OutputFileNo,'.dat'
    !open(55,file=filename_flow,form='unformatted',access = 'stream')
    !endif
    !call Parallel_OutputFunction(55,x_grid(:,:,1),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,y_grid(:,:,1),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,Rho(:,:,1),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,U(:,:,1),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,V(:,:,1),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,W(:,:,1),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,P(:,:,1),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,T(:,:,1),Nx,Ny,nx_local,Ny)    
    !call Parallel_OutputFunction(55,x_grid(:,:,21),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,y_grid(:,:,21),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,Rho(:,:,21),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,U(:,:,21),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,V(:,:,21),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,W(:,:,21),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,P(:,:,21),Nx,Ny,nx_local,Ny)
    !call Parallel_OutputFunction(55,T(:,:,21),Nx,Ny,nx_local,Ny)       
    !if(MyId == 0) then
    !close(55)
    !endif
    ! 
   ! Output the .pvts and .vts files
   ! Update the OutputFileNo in consequence
     if(sample)then
       OutputFileNo = OutputFileNo + 1
       if (ModelType == 1)then
         call output_results
       else
         call output_results_singularity
       endif
     endif
     if(unsteady)then
       call write_transient_checkpoint(Iter)
     endif
     
  endif
  
  end subroutine OutputResultsAtSample
  
    
    
subroutine Parallel_OutputPlane(unit,field)
  use SF_Constant, only: ik,rk,overlap
  use SF_CFD_Global, only: Nx,Ny,Nz,nx_local,nz_local
  use MPI_Global, only: MyId,npx0,npz,K_offset,K_nn,I_offset,I_nn,ierr, &
                        MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,MPI_STATUS_IGNORE
  implicit none
  integer(ik),intent(in) :: unit
  real(rk),intent(in) :: field(1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
  integer(ik) :: plane,owner,k,ix,source,first,last,n
  real(rk),allocatable :: assembled(:,:),chunk(:)
  integer,parameter :: plane_tag=9505

  ! The legacy stream contains global plane 4, periodic in z. Only one
  ! z row owns its physical data. Preserve Fortran (x,y) order on disk.
  plane=1+mod(3,Nz)
  owner=0
  do while(plane>=K_offset(owner)+K_nn(owner))
    owner=owner+1
  enddo
  k=plane-K_offset(owner)+1
  if(MyId/=0)then
    if(npz==owner)then
      call MPI_Send(field(1:nx_local,:,k),nx_local*Ny,MPI_DOUBLE_PRECISION,0,plane_tag,MPI_COMM_WORLD,ierr)
    endif
    return
  endif

  allocate(assembled(Nx,Ny))
  if(npx0>1 .or. owner/=0)allocate(chunk(maxval(I_nn(:npx0-1))*Ny))
  do ix=0,npx0-1
    source=owner*npx0+ix
    first=I_offset(ix)
    last=first+I_nn(ix)-1
    if(source==0)then
      assembled(first:last,:)=field(1:nx_local,:,k)
    else
      n=I_nn(ix)*Ny
      call MPI_Recv(chunk,n,MPI_DOUBLE_PRECISION,source,plane_tag,MPI_COMM_WORLD,MPI_STATUS_IGNORE,ierr)
      assembled(first:last,:)=reshape(chunk(1:n),[I_nn(ix),Ny])
    endif
  enddo
  write(unit) assembled
end subroutine Parallel_OutputPlane
