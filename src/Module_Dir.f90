! LastFit - Module_Dir.f90
module directory_utils
  use, intrinsic :: iso_fortran_env, only: error_unit
  implicit none
  private
  public :: ensure_directory_exists

contains

  subroutine ensure_directory_exists(dir_name,status)
    character(*), intent(in) :: dir_name
    integer, intent(out) :: status
    character(32) :: operating_system
    character(512) :: message
    character(:), allocatable :: command, path
    integer :: command_status

    ! The solver passes a fixed case-relative result directory name.
    path=trim(dir_name)
    call get_environment_variable('OS',operating_system)
    if(operating_system=='Windows_NT')then
      command='if not exist "'//path//achar(92)//'" mkdir "'//path//'"'
    else
      command='mkdir -p -- "'//path//'"'
    endif
    status=1
    call execute_command_line(command,wait=.true.,exitstat=status,cmdstat=command_status,cmdmsg=message)
    if(command_status/=0)then
      status=command_status
      write(error_unit,'(a,a,a,a)') 'Cannot run mkdir for ',path,' - ',trim(message)
    else if(status/=0)then
      write(error_unit,'(a,a,a,i0)') 'Cannot create result directory ',path,', mkdir exit status ',status
    endif
    if(status/=0)flush(error_unit)
  end subroutine ensure_directory_exists

end module directory_utils
