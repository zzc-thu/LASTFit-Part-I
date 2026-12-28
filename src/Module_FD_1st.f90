! LastFit - Module_FD_1st.f90
Module FD1st_order
  use SF_Constant,  only: ik, rk, NumVar,overLAP
  use SF_CFD_Global,only: nx_local,Ny,nz_local,ModelType
  use MPI_Global,   only: npx,npx0,npz,npz0

  implicit none
  
  ! Each derivative assigns every physical point once, including the
  ! one-sided boundary closures. Only the unused halos start at zero.
  interface zero_derivative_halo
    module procedure zero_surface_halo,zero_scalar_halo,zero_vector_halo
  end interface
  private :: zero_surface_halo,zero_scalar_halo,zero_vector_halo

  contains

  subroutine zero_surface_halo(f)
    real(rk),intent(out)::f(1-overlap:nx_local+overlap,1-overlap:nz_local+overlap)
    f(:,:0)=0.0_rk
    f(:,nz_local+1:)=0.0_rk
    f(:0,1:nz_local)=0.0_rk
    f(nx_local+1:,1:nz_local)=0.0_rk
  end subroutine

  subroutine zero_scalar_halo(f)
    ! The same centered stencils also operate on a single shock plane.
    integer :: j,k,g
    real(rk),contiguous,intent(out)::f(1-overlap:,:,1-overlap:)
    f(:,:,:0)=0.0_rk
    f(:,:,nz_local+1:)=0.0_rk
    do k=1,nz_local
      do j=1,size(f,2)
        do g=1,overlap
          f(1-g,j,k)=0.0_rk
          f(nx_local+g,j,k)=0.0_rk
        enddo
      enddo
    enddo
  end subroutine

  subroutine zero_vector_halo(f)
    integer :: j,k,g
    real(rk),intent(out)::f(NumVar,1-overlap:nx_local+overlap,Ny,1-overlap:nz_local+overlap)
    f(:,:,:,:0)=0.0_rk
    f(:,:,:,nz_local+1:)=0.0_rk
    do k=1,nz_local
      do j=1,Ny
        do g=1,overlap
          f(:,1-g,j,k)=0.0_rk
          f(:,nx_local+g,j,k)=0.0_rk
        enddo
      enddo
    enddo
  end subroutine

  ! This subroutine calculate the 1st order derivative xi of the variables  
  subroutine Cal_Deri_Dxi_1st_up_numvar(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc,iVar
    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 1, Ny
        DO ic = merge(2,1,ModelType==1 .and. npx==0), nx_local-merge(1,0,npx==npx0-1)
          DO iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc) - f(iVar,ic-1,jc,kc)
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    if(ModelType == 1)then
    ! BC Schemes
    if( npx == 0 ) then
      ic = 1
      do kc = 1, nz_local
        do jc = 1, Ny
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic+1,jc,kc) - f(iVar,ic,jc,kc)
          ENDDO
        ENDDO
      ENDDO
    endif
    endif
    
    
    if( npx == npx0 - 1 ) then
      ic = nx_local
      do kc = 1, nz_local
        do jc = 1, Ny
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc) - f(iVar,ic-1,jc,kc)
          ENDDO
        ENDDO
      ENDDO      
    endif

  end subroutine Cal_Deri_Dxi_1st_up_numvar

  subroutine Cal_Deri_Dxi_2nd_ce_numvar(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc,iVar
    
    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 1, Ny
        DO ic = merge(2,1,ModelType==1 .and. npx==0), nx_local-merge(1,0,npx==npx0-1)
          DO iVar = 1, NumVar
            df(iVar,ic,jc,kc) = 0.5_rk*(f(iVar,ic+1,jc,kc) - f(iVar,ic-1,jc,kc))
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    if( ModelType == 1)then 
    ! BC Schemes
    if( npx == 0 ) then
      ic = 1
      do kc = 1, nz_local
        do jc = 1, Ny
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic+1,jc,kc) - f(iVar,ic,jc,kc)
          ENDDO
        ENDDO
      ENDDO
    endif
    endif
    
    if( npx == npx0 - 1 ) then
      ic = nx_local
      do kc = 1, nz_local
        do jc = 1, Ny
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc) - f(iVar,ic-1,jc,kc)
          ENDDO
        ENDDO
      ENDDO      
    endif

  end subroutine Cal_Deri_Dxi_2nd_ce_numvar
  
  subroutine Cal_Deri_Dxi_1st_do_numvar(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc,iVar
    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 1, Ny
        DO ic = merge(2,1,ModelType==1 .and. npx==0), nx_local-merge(1,0,npx==npx0-1)
          DO iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic+1,jc,kc) - f(iVar,ic,jc,kc)
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    if( ModelType == 1)then 
    ! BC Schemes
    if( npx == 0 ) then
      ic = 1
      do kc = 1, nz_local
        do jc = 1, Ny
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic+1,jc,kc) - f(iVar,ic,jc,kc)
          ENDDO
        ENDDO
      ENDDO
    endif
    endif
    
    
    if( npx == npx0 - 1 ) then
      ic = nx_local
      do kc = 1, nz_local
        do jc = 1, Ny
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc) - f(iVar,ic-1,jc,kc)
          ENDDO
        ENDDO
      ENDDO      
    endif

  end subroutine Cal_Deri_Dxi_1st_do_numvar
  
  subroutine Cal_Deri_Dxi_2nd_ce(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
     call Cal_Deri_Dxi_2nd_ce_rows(df,f,Ny)
  end subroutine Cal_Deri_Dxi_2nd_ce

  subroutine Cal_Deri_Dxi_2nd_ce_rows(df,f,nrows)
    implicit none
     integer(ik), intent(in)::nrows
    real( kind = rk ), intent(in):: f(1-overLAP:nx_local+overLAP,1:nrows,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1-overLAP:nx_local+overLAP,1:nrows,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc

    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 1, nrows
        DO ic = merge(2,1,ModelType==1 .and. npx==0), nx_local-merge(1,0,npx==npx0-1)
            df(ic,jc,kc) = 0.5_rk*(f(ic+1,jc,kc) - f(ic-1,jc,kc))
        ENDDO
      ENDDO
    ENDDO

    if( ModelType == 1)then 
    ! BC Schemes
    if( npx == 0 ) then
      ic = 1
      do kc = 1, nz_local
        do jc = 1, nrows
            df(ic,jc,kc) = f(ic+1,jc,kc) - f(ic,jc,kc)
        ENDDO
      ENDDO
    endif
    endif
    
    
    if( npx == npx0 - 1 ) then
      ic = nx_local
      do kc = 1, nz_local
        do jc = 1, nrows
            df(ic,jc,kc) = f(ic,jc,kc) - f(ic-1,jc,kc)
        ENDDO
      ENDDO      
    endif

  end subroutine Cal_Deri_Dxi_2nd_ce_rows

  ! This subroutine calculate the 1st order derivative eta of the variables
  subroutine Cal_Deri_Deta_1st_up_numvar(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc,iVar

    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 2, Ny-1
        DO ic = 1, nx_local
          DO iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc) - f(iVar,ic,jc-1,kc)
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    ! BC Schemes
      jc = 1
      do kc = 1, nz_local
        do ic = 1, nx_local
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc+1,kc) - f(iVar,ic,jc,kc)
          ENDDO
        ENDDO
      ENDDO

      jc = Ny
      do kc = 1, nz_local
        do ic = 1, nx_local
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc) - f(iVar,ic,jc-1,kc)
          ENDDO
        ENDDO
      ENDDO      

  end subroutine Cal_Deri_Deta_1st_up_numvar

  subroutine Cal_Deri_Deta_2nd_ce_numvar(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc,iVar
    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 2, Ny-1
        DO ic = 1, nx_local
          DO iVar = 1, NumVar
            df(iVar,ic,jc,kc) = 0.5_rk * (f(iVar,ic,jc+1,kc) - f(iVar,ic,jc-1,kc))
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    ! BC Schemes
      jc = 1
      do kc = 1, nz_local
        do ic = 1, nx_local
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc+1,kc) - f(iVar,ic,jc,kc)
          ENDDO
        ENDDO
      ENDDO

      jc = Ny
      do kc = 1, nz_local
        do ic = 1, nx_local
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc) - f(iVar,ic,jc-1,kc)
          ENDDO
        ENDDO
      ENDDO      

  end subroutine Cal_Deri_Deta_2nd_ce_numvar
  
  subroutine Cal_Deri_Deta_1st_do_numvar(df,f)
      implicit none
    real( kind = rk ), intent(in):: f(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc,iVar
      call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 2, Ny-1
        DO ic = 1, nx_local
          DO iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc+1,kc) - f(iVar,ic,jc,kc)
          ENDDO
        ENDDO
      ENDDO
    ENDDO

    ! BC Schemes
      jc = 1
      do kc = 1, nz_local
        do ic = 1, nx_local
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc+1,kc) - f(iVar,ic,jc,kc)
          ENDDO
        ENDDO
      ENDDO

      jc = Ny
      do kc = 1, nz_local
        do ic = 1, nx_local
          do iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc) - f(iVar,ic,jc-1,kc)
          ENDDO
        ENDDO
      ENDDO      

  end subroutine Cal_Deri_Deta_1st_do_numvar
  
  subroutine Cal_Deri_Deta_2nd_ce(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc
    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 2, Ny-1
        DO ic = 1, nx_local
            df(ic,jc,kc) = 0.5_rk * (f(ic,jc+1,kc) - f(ic,jc-1,kc))
        ENDDO
      ENDDO
    ENDDO

    ! BC Schemes
      jc = 1
      do kc = 1, nz_local
        do ic = 1, nx_local
            df(ic,jc,kc) = f(ic,jc+1,kc) - f(ic,jc,kc)
        ENDDO
      ENDDO

      jc = Ny
      do kc = 1, nz_local
        do ic = 1, nx_local
            df(ic,jc,kc) = f(ic,jc,kc) - f(ic,jc-1,kc)
        ENDDO
      ENDDO      

  end subroutine Cal_Deri_Deta_2nd_ce

  ! This subroutine calculate the 1st order derivative zeta of the variables
  subroutine Cal_Deri_Dzeta_1st_up_per_numvar(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc,iVar
    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 1, Ny
        DO ic = 1, nx_local
          DO iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc) - f(iVar,ic,jc,kc-1)
          ENDDO
        ENDDO
      ENDDO
    ENDDO    

  end subroutine Cal_Deri_Dzeta_1st_up_per_numvar

  subroutine Cal_Deri_Dzeta_2nd_ce_per_numvar(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc,iVar
    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 1, Ny
        DO ic = 1, nx_local
          DO iVar = 1, NumVar
            df(iVar,ic,jc,kc) = 0.5_rk*(f(iVar,ic,jc,kc+1) - f(iVar,ic,jc,kc-1))
          ENDDO
        ENDDO
      ENDDO
    ENDDO    

  end subroutine Cal_Deri_Dzeta_2nd_ce_per_numvar
  
  subroutine Cal_Deri_Dzeta_1st_do_per_numvar(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1:NumVar,1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc,iVar
    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 1, Ny
        DO ic = 1, nx_local
          DO iVar = 1, NumVar
            df(iVar,ic,jc,kc) = f(iVar,ic,jc,kc+1) - f(iVar,ic,jc,kc)
          ENDDO
        ENDDO
      ENDDO
    ENDDO    

  end subroutine Cal_Deri_Dzeta_1st_do_per_numvar

  subroutine Cal_Deri_Dzeta_2nd_ce_per(df,f)
    implicit none
    real( kind = rk ), intent(in):: f(1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1-overLAP:nx_local+overLAP,1:Ny,1-overLAP:nz_local+overLAP)
     call Cal_Deri_Dzeta_2nd_ce_per_rows(df,f,Ny)
  end subroutine Cal_Deri_Dzeta_2nd_ce_per

  subroutine Cal_Deri_Dzeta_2nd_ce_per_rows(df,f,nrows)
    implicit none
     integer(ik), intent(in)::nrows
    real( kind = rk ), intent(in):: f(1-overLAP:nx_local+overLAP,1:nrows,1-overLAP:nz_local+overLAP)
    real( kind = rk ), intent(out)::df(1-overLAP:nx_local+overLAP,1:nrows,1-overLAP:nz_local+overLAP)

    integer( kind = ik ):: ic,jc,kc

    call zero_derivative_halo(df)
    ! Here, we direct calculate the 1st order derivative of the variables
    DO kc = 1, nz_local
      DO jc = 1, nrows
        DO ic = 1, nx_local
            df(ic,jc,kc) = 0.5_rk*(f(ic,jc,kc+1) - f(ic,jc,kc-1))
        ENDDO
      ENDDO
    ENDDO    

  end subroutine Cal_Deri_Dzeta_2nd_ce_per_rows

END Module FD1st_order