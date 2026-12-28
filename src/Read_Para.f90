! LastFit - Read_Para.f90
subroutine Read_Para(Phase_Locked,Phase_Reference_Length)
  use SF_Constant,  only: ik,rk,NumVar,Csutherland, pi
  use SF_CFD_Global,only: ModelType,Nx,Ny,Nz,AoA_Deg,AoS_Deg,Re_Ref,Te_Ref,Pr_Ref,TWall,Gamma,Mach_Ref,&
                          xim,sigma_y,yim,Lz_start,Lz_end,R_head,LModel,Nx_head,theta_p_deg,theta_p_rad,&
                          Mach_Normal,Nx_head_hf,Nx_flate,T0_INF,StepChangeCFL,&
                          TotalTimeSteps,StepsOutputScreen,StepsWriteData,StepChangeCFLStart,&
                          CFL_Start, CFL_End,Output_Residual_Mode,Select_Scheme,AnalysisType,&
                          IF_FixedDeltaTime,FixedDeltaTime,Phase_Sample_Periods,Phase_Stable_Matches, &
         Phase_Start_Period,Phase_Reference_Outlet

  use SF_CFD_Global,only: IF_Continue_Calculate,Select_Kind_Solver,Select_Kind_Precon_Solver,OutputFileNo
  use MPI_Global,   only: MyId,npx0,npz0,IERR
  ! Arrays and matrix
  use SF_CFD_Global,only: Csthlnd_Ref,U_inf,V_inf,W_inf,P_inf,Rho_inf,T_inf,&
                          AoA,AoS,CV_INF,FINV_INF,GINV_INF,HINV_INF,C_inf
  use SF_CFD_Global,only: k_infty,epsilon,LNS_dt,LNS_STEPS_MAX,IF_Continue_LNS,Pert_Type,Geometry_Type
  ! funs and subs
  use mpi
  use Krylov_SubSpace,only:GMRES_Dimension,GMRES_Restarts
  implicit none
  logical, intent(out) :: Phase_Locked
  real(rk), intent(out) :: Phase_Reference_Length
  integer(ik) :: Int_parameters(30)
  real(    kind = rk ):: Real_parameters(1:50)
  integer :: config_unit,io_status
  character(256) :: io_message

  namelist /InitialSettings/ ModelType,Nx,Ny,Nz,npx0,npz0,AoA_Deg,AoS_Deg,Re_Ref,Te_Ref,Pr_Ref,TWall,Gamma,Mach_Ref,&
                             IF_Continue_Calculate,Select_Kind_Solver,Select_Kind_Precon_Solver,&
                             xim,sigma_y,yim,Lz_start,Lz_end,R_head,LModel,Nx_head,theta_p_deg,CFL_Start,CFL_End,&
                             TotalTimeSteps,StepsOutputScreen,StepsWriteData,StepChangeCFLStart,&
                             StepChangeCFL,Output_Residual_Mode,Select_Scheme,AnalysisType,&
                             k_infty,epsilon,LNS_dt,LNS_STEPS_MAX,IF_Continue_LNS,Pert_Type,Geometry_Type,&
                             IF_FixedDeltaTime,FixedDeltaTime,GMRES_Dimension,GMRES_Restarts,Phase_Locked, &
                             Phase_Reference_Length,Phase_Sample_Periods,Phase_Stable_Matches, &
         Phase_Start_Period,Phase_Reference_Outlet
  

  ! Read Parameters Using Namelist, only the main process MyId = 0 read the information
  ! and then transfer it to all processes

  AoS_Deg=0.0_rk
  Phase_Locked=.false.
  Phase_Reference_Length=1.0_rk
  Phase_Sample_Periods=3_ik
  Phase_Stable_Matches=1_ik
  Phase_Start_Period=-1_ik
  Phase_Reference_Outlet=.false.
  Int_parameters=0_ik
  Real_parameters=0.0_rk

  if( MyId == 0 ) then
    write(*,*)" Reading the input parameters "
    open(newunit=config_unit,file='Config.cfg',status='old',action='read',iostat=io_status,iomsg=io_message)
    if(io_status==0)then
      read(config_unit,nml=InitialSettings,iostat=io_status,iomsg=io_message)
      close(config_unit)
    endif
    if(io_status/=0)then
      write(*,*)'Cannot read Config.cfg: ',trim(io_message)
      call MPI_Abort(MPI_COMM_WORLD,10,IERR)
    endif
    if(StepsWriteData<1 .or. StepsOutputScreen<1)then
      write(*,*)'StepsWriteData and StepsOutputScreen must both be positive.'
      call MPI_Abort(MPI_COMM_WORLD,10,IERR)
    endif
    if(Phase_Sample_Periods<1 .or. Phase_Sample_Periods>huge(Phase_Sample_Periods)/32)then
      write(*,*)'Phase_Sample_Periods must be positive and fit the phase counter.'
      call MPI_Abort(MPI_COMM_WORLD,10,IERR)
    endif
    if(Phase_Start_Period/=-1)then
      if(.not.Phase_Locked.or.(AnalysisType/=2.and.AnalysisType/=3).or. &
         Phase_Start_Period<1.or.StepsWriteData<1)then
        write(*,*)'Phase_Start_Period requires phase locking, transient analysis and positive period and stride.'
        call MPI_Abort(MPI_COMM_WORLD,10,IERR)
      endif
      ! Bound the absolute window independently of a shorter run segment.
      if(int(Phase_Start_Period,8)+Phase_Sample_Periods>huge(1_ik)/32/StepsWriteData)then
        write(*,*)'The prescribed phase window exceeds the step counter.'
        call MPI_Abort(MPI_COMM_WORLD,10,IERR)
      endif
    endif
    if(Phase_Stable_Matches<1)then
      write(*,*)'Phase_Stable_Matches must be positive.'
      call MPI_Abort(MPI_COMM_WORLD,10,IERR)
    endif
    if(Phase_Reference_Outlet.and.(.not.Phase_Locked.or.AnalysisType/=2.or.ModelType/=4.or.LNS_STEPS_MAX<=0))then
       write(*,*)'Phase_Reference_Outlet requires a phase-locked nonlinear ModelType=4 run.'
       call MPI_Abort(MPI_COMM_WORLD,10,IERR)
    endif
    write(*,*)" Reading finished "
  endif
  
    Int_parameters(1)           = Nx
    Int_parameters(2)           = Nx_head
    Int_parameters(3)           = Ny
    Int_parameters(4)           = Nz
    Int_parameters(5)           = npx0
    Int_parameters(6)           = npz0
    Int_parameters(7)           = IF_Continue_Calculate
    Int_parameters(8)           = Select_Kind_Solver
    Int_parameters(9)           = Select_Kind_Precon_Solver
    Int_parameters(10)          = TotalTimeSteps
    Int_parameters(11)          = StepsOutputScreen
    Int_parameters(12)          = StepsWriteData
    Int_parameters(13)          = StepChangeCFLStart
    Int_parameters(14)          = StepChangeCFL
    Int_parameters(15)          = Output_Residual_Mode
    Int_parameters(16)          = Select_Scheme
    Int_parameters(17)          = ModelType
    Int_parameters(18)          = AnalysisType
    Int_parameters(19)          = IF_FixedDeltaTime
    Int_parameters(20)          = Pert_Type
    Int_parameters(21)          = LNS_STEPS_MAX
    Int_parameters(22)          = IF_Continue_LNS
    Int_parameters(23)          = Geometry_Type
    Int_parameters(24)          = GMRES_Dimension
    Int_parameters(25)          = GMRES_Restarts
    Int_parameters(26)          = merge(1_ik,0_ik,Phase_Locked)
    Int_parameters(27)          = Phase_Sample_Periods
    Int_parameters(28)          = Phase_Stable_Matches
 Int_parameters(29)          = merge(1_ik,0_ik,Phase_Reference_Outlet)
 Int_parameters(30)          = Phase_Start_Period
    
  call MPI_Bcast(Int_parameters,size(Int_parameters),MPI_INTEGER,0,MPI_COMM_WORLD,IERR)
    
    Nx                          = Int_parameters(1)
    Nx_head                     = Int_parameters(2)
    Ny                          = Int_parameters(3)
    Nz                          = Int_parameters(4)
    npx0                        = Int_parameters(5)
    npz0                        = Int_parameters(6)
    IF_Continue_Calculate       = Int_parameters(7)
    Select_Kind_Solver          = Int_parameters(8)
    Select_Kind_Precon_Solver   = Int_parameters(9)
    TotalTimeSteps              = Int_parameters(10)
    StepsOutputScreen           = Int_parameters(11)
    StepsWriteData              = Int_parameters(12)
    StepChangeCFLStart          = Int_parameters(13)
    StepChangeCFL               = Int_parameters(14)
    Output_Residual_Mode        = Int_parameters(15)
    Select_Scheme               = Int_parameters(16)
    ModelType                   = Int_parameters(17)
    AnalysisType                = Int_parameters(18)
    IF_FixedDeltaTime           = Int_parameters(19)
    Pert_Type                   = Int_parameters(20)
    LNS_STEPS_MAX               = Int_parameters(21)
    IF_Continue_LNS             = Int_parameters(22)
    Geometry_Type               = Int_parameters(23)
    GMRES_Dimension             = Int_parameters(24)
    GMRES_Restarts              = Int_parameters(25)
    Phase_Locked            = Int_parameters(26)/=0_ik
    Phase_Sample_Periods    = Int_parameters(27)
    Phase_Stable_Matches    = Int_parameters(28)
 Phase_Reference_Outlet  = Int_parameters(29)/=0_ik
 Phase_Start_Period      = Int_parameters(30)
 
  Real_parameters(1) =AoA_Deg                      
  Real_parameters(2) =AoS_Deg                      
  Real_parameters(3) =Re_Ref                       
  Real_parameters(4) =Te_Ref                       
  Real_parameters(5) =Pr_Ref                       
  Real_parameters(6) =TWall                        
  Real_parameters(7) =Gamma                        
  Real_parameters(8) =Mach_Ref                     
  Real_parameters(9) =theta_p_deg                  
  Real_parameters(10)=xim                          
  Real_parameters(11)=sigma_y                      
  Real_parameters(12)=yim                          
  Real_parameters(13)=Lz_start                     
  Real_parameters(14)=Lz_end                       
  Real_parameters(15)=R_head                      
  Real_parameters(16)=LModel                     
  Real_parameters(17)=CFL_Start                  
  Real_parameters(18)=CFL_End 
  Real_parameters(19)=FixedDeltaTime
  Real_parameters(20)=k_infty
  Real_parameters(21)=epsilon
  Real_parameters(22)=LNS_dt
  Real_parameters(23)=Phase_Reference_Length
  

  CALL MPI_Bcast( Real_parameters,50_ik,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,IERR)

  AoA_Deg       = Real_parameters(1) 
  AoS_Deg       = Real_parameters(2) 
  Re_Ref        = Real_parameters(3) 
  Te_Ref        = Real_parameters(4) 
  Pr_Ref        = Real_parameters(5) 
  TWall         = Real_parameters(6) 
  Gamma         = Real_parameters(7) 
  Mach_Ref      = Real_parameters(8) 
  theta_p_deg   = Real_parameters(9) 
  xim           = Real_parameters(10)
  sigma_y       = Real_parameters(11)
  yim           = Real_parameters(12)
  Lz_start      = Real_parameters(13)
  Lz_end        = Real_parameters(14)
  R_head        = Real_parameters(15)
  LModel        = Real_parameters(16)
  CFL_Start     = Real_parameters(17)
  CFL_End       = Real_parameters(18)
  FixedDeltaTime = Real_parameters(19)
  k_infty       = Real_parameters(20)
  epsilon       = Real_parameters(21)
  LNS_dt        = Real_parameters(22)
  Phase_Reference_Length=Real_parameters(23)
                      
  ! Define the Geometrical Information

  Nx_head_hf = Nx_head /2_ik;
 
  Nx_flate   = (Nx + 1_ik) - Nx_head;

  ! Transformation of Degree to Rad
  AoA = AoA_Deg * pi / 180.d0;
  AoS = AoS_Deg * pi / 180.d0;
  theta_p_rad = theta_p_deg * pi / 180.d0;

  ! The free stream variabels are used for nodimensionalization
  ! The primitive variables
  Rho_inf = 1.d0;
    U_inf = 1.d0 * COS( AoA ) * COS( AoS );
    V_inf = 1.d0 * SIN( AoA )
    W_inf = 1.d0 * SIN( AoS )
    T_inf = 1.d0;
    P_inf = 1.d0 / (Gamma * Mach_Ref * Mach_Ref)
    if (Pert_Type == 1) then
    C_inf = U_inf + sqrt( Gamma * P_inf / Rho_inf );
    else if (Pert_Type == 2) then
    C_inf = U_inf - sqrt( Gamma * P_inf / Rho_inf );
    else 
    C_inf = U_inf;
    endif
   T0_INF = T_inf * (1.d0 + 0.5d0 * (Gamma - 1.d0) * Mach_Ref * Mach_Ref);

  Mach_Normal = Mach_Ref * U_inf;
  
  
  ! The conservative variables
  call     UtoCV_CPG(Rho_inf,U_inf,V_inf,W_inf,P_inf,CV_INF(1:NumVar))
  ! The flux
  ! Here we already initialize the flux at the infinity
  call UtoFlux_CPG3D(Rho_inf,U_inf,V_inf,W_inf,P_inf,FINV_INF(1:NumVar),GINV_INF(1:NumVar),HINV_INF(1:NumVar))
  
  ! Surtherland Coefficient  
  Csthlnd_Ref = Csutherland / Te_Ref;

  ! Initialize the Output File Number;
  OutputFileNo = 0_ik;

end subroutine Read_Para
