!TODO@shuyang: could move this part to extends dir
!----------------------------------------------------------------------------
! MODULE NAME:
!       SnowAlgae_Growth
!
!----------------------------------------------------------------------------
! PURPOSE:
!       Integrated Snow Algae model by Onuma et al. (2016, 2018, 2022)
!       Coupling-friendly version for Land Surface Models
!
!----------------------------------------------------------------------------
! CATEGORY:
!       SnowAlgae
!
!----------------------------------------------------------------------------
! LANGUAGE:
!       fortran 90
!
!----------------------------------------------------------------------------
! CONTAINS:
!       ---------------------------------------------------------------------
!       [PUBLIC]
!       - SnowAlgae_Initialize: Initialize model parameters and states
!       - Algae_Growth_Model: Main growth model interface
!       - SnowAlgae_Get_Results: Retrieve model results
!
!       - SnowAlgae_Growth__MAL: Malthusian model
!       - SnowAlgae_Growth__XM: Logistic model
!       - SnowAlgae_Growth__XMD: Logistic + radiation model
!       - SnowAlgae_Growth__XMDF: Logistic + radiation + snowfall model
!       ---------------------------------------------------------------------
!       [PRIVATE]
!
!----------------------------------------------------------------------------
! CREATION HISTORY:
!
!       Written by:     Yukihiko Onuma (IIS, UTokyo), 24-Jan-2022
!                                       onuma@iis.u-tokyo.ac.jp
!       Integrated by:  Assistant, 2024
!
!----------------------------------------------------------------------------
! Copyright (C) 2022 Yukihiko Onuma
!
!----------------------------------------------------------------------------
module MOD_SnowAlgae
  USE MOD_Precision
  USE MOD_Vars_Global, only: maxsnl


  implicit none
  public :: Algae_Growth_Model
  private :: SnowAlgae_Growth__XMDF, IceAlgae_Growth__XMDF

  !--------------------------------------------------------------------------
  ! Model Parameters
  !--------------------------------------------------------------------------
  real(r8), parameter :: inalg_s = 6.33_r8       ! initial cell conc. for snow ice algal [cells m-2]
  real(r8), parameter :: gralg_s = 0.018_r8      ! growth rate for snow ice algal [hour-1]
  real(r8), parameter :: capalg_s = 3.5e7_r8     ! carrying capacity for snow ice algal [cells m-2]
  real(r8), parameter :: volalg_s = 5.06e-9_r8   ! cell volume [mL cell-1]

  real(r8), parameter :: inalg_i = 3.95e4_r8       ! initial cell conc. for glacier ice algal [cells m-2]
  real(r8), parameter :: gralg_i = 0.010_r8      ! growth rate for glacier ice algal [hour-1]
  real(r8), parameter :: capalg_i = 2.9e8_r8     ! carrying capacity for glacier ice algal [cells m-2]

  real(r8), parameter :: abstmp = 273.14999_r8   ! absolute temperature [K]


contains

!===============================================================================
! Main public interface: run the snow algae growth model
!===============================================================================
subroutine Algae_Growth_Model(ipatch, patchtype, snowdp, t_soisno, snow_layers, &
                                 pg_snow, solvd, solvi, solnd, solni, deltim, &
                                 cellA_snow, bioA, cellV, bioV, ocV, growth_period, t_snowtop, growth_period_ice, cellA_ice)
  implicit none
  !-------------------- 输入变量 --------------------
  integer , intent(in) :: ipatch                   ! patch index
  integer , intent(in) :: patchtype                ! patch type
  integer , intent(in) :: snow_layers              ! number of snow layers
  real(r8), intent(in) :: snowdp                   ! snow depth
  real(r8), intent(in) :: t_soisno(maxsnl+1:1)     ! snow/soil layer temperature (K)
  real(r8), intent(in) :: pg_snow                  ! snowfall rate (kg m-2 s-1)
  real(r8), intent(in) :: solvd, solvi, solnd, solni ! downward shortwave radiation for each band
  real(r8), intent(in) :: deltim                   ! time step (s)

  !-------------------- Output variables --------------------
  real(r8), intent(out) :: cellA_snow              ! algal cell concentration for snow algae (m^-2)
  real(r8), intent(out) :: bioA, cellV, bioV, ocV  ! biomass, cell volume concentration, biological volume, organic carbon volume for snow algae (m^-3)
  real(r8), intent(inout) :: growth_period         ! current cumulative growth period for snow algae (hour)
  real(r8), intent(out) :: t_snowtop               ! snow upper-layer temperature

  real(r8), intent(inout) :: growth_period_ice     ! current cumulative growth period for glacier ice algae (hour)
  real(r8), intent(out) :: cellA_ice               ! algal cell concentration for glacier ice algae (m^-2)

  !-------------------- Local variables --------------------
  real(r8) :: swdown
  integer  :: i                         ! layer index [idx]


  ! Compute snow upper-layer temperature

  t_snowtop = 0.0_r8
  do i = maxsnl+1, 1           ! from the top to the bottom of the array
      if (t_soisno(i) > 0.0_r8) then
          t_snowtop = t_soisno(i)
          exit
      end if
  end do


  ! Compute total downward shortwave radiation
  swdown = solvd + solvi + solnd + solni

  ! write(*,*) "debug line152: t_soisno ---> ", t_soisno


  call SnowAlgae_Growth__XMDF(snowdp, t_snowtop, swdown, pg_snow, deltim, patchtype, &
    growth_period, cellA_snow, bioA, cellV, bioV, ocV)

  call IceAlgae_Growth__XMDF(snowdp, t_soisno(1), swdown, pg_snow, deltim, patchtype, &
     growth_period_ice, cellA_ice)



end subroutine Algae_Growth_Model
!===============================================================================

!----------------------------------------------------------------------------
! PRIVATE: Original growth model subroutines (slightly modified)
!----------------------------------------------------------------------------

!----------------------------------------------------------------------------
  subroutine SnowAlgae_Growth__XMDF(snowdp, t_snowtop, swdown, pg_snow, deltim, patchtype, &     ! in
       gp_xmdf, cellA_xmdf, bioA_xmdf, cellV_xmdf, bioV_xmdf, ocV_xmdf)               ! out

    implicit none

    ! in
    real(r8), intent(in) :: snowdp, t_snowtop, swdown, pg_snow, deltim
    integer,  intent(in) ::  patchtype

    ! out
    real(r8), intent(inout) :: gp_xmdf       ! growth period of snow algal cell [hour]
    real(r8), intent(inout) :: cellA_xmdf    ! snow algal cell concentration per area [cells m-2]
    real(r8), intent(inout) :: bioA_xmdf     ! snow algal bio-volume per area [uL m-2]
    real(r8), intent(inout) :: cellV_xmdf    ! snow algal cell concentration per volume [cells L-1]
    real(r8), intent(inout) :: bioV_xmdf     ! snow algal bio-volume per volume [uL L-1]
    real(r8), intent(inout) :: ocV_xmdf      ! organic carbon of snow algae per volume [mg L-1]
    ! internal value
    real(r8) :: dpfct         ! snow depth factor [-]
    real(r8), parameter  :: snden = 300.0_r8  ! snow density [kg m-3]

    if (snowdp < 0.01_r8 ) then
        gp_xmdf = 0.0_r8
    else if (t_snowtop >= abstmp .and. swdown > 0.0_r8 ) then
        gp_xmdf = gp_xmdf + deltim/3600.0_r8
    else
        gp_xmdf = gp_xmdf
    end if

    ! logistic model
    if (snowdp < 0.01_r8 ) then
        cellA_xmdf = 0.0_r8
    else
        cellA_xmdf = capalg_s / ( 1.0_r8 + ((capalg_s - inalg_s) / inalg_s) * exp(gralg_s * (- gp_xmdf)))
    end if

    ! cal depth factor to reduce cell concentration by new snow cover
    if (pg_snow > 0.0_r8) then
        dpfct = min( ( pg_snow * 3600.0_r8 * 1000.0_r8 ) / (snden * 20.0_r8), 1.0_r8 )
        ! re-cal growth time from calculated algal cell concentration and dpfct
        cellA_xmdf  = max( cellA_xmdf * (1.0_r8 - dpfct), inalg_s )

        gp_xmdf = log( (capalg_s / cellA_xmdf - 1.0_r8) / ((capalg_s - inalg_s) / inalg_s) ) / gralg_s * (-1.0_r8)

        gp_xmdf = max( gp_xmdf, 0.0_r8 )
    end if

    ! cells m-2 -> uL m-2
    bioA_xmdf = cellA_xmdf * volalg_s * 1.0e3_r8
    ! cells m-2 -> cells L-1
    cellV_xmdf = cellA_xmdf / ( 500.0_r8 * 0.02_r8 ) ! snow density * snow depth (top2cm)
    ! cells L-1 -> uL L-1
    bioV_xmdf = cellV_xmdf * volalg_s * 1.0e3_r8
    ! cells L-1 -> mg L-1 (Onuma et al. 2020, TC, eq.3)
    ocV_xmdf = 5.3e-6_r8 * cellV_xmdf + 0.0826

  end subroutine SnowAlgae_Growth__XMDF


  !----------------------------------------------------------------------------
  subroutine IceAlgae_Growth__XMDF(snowdp, t_icetop, swdown, pg_snow, deltim, patchtype, &     ! in
       gp_xmdf, cellA_xmdf)               ! out

    implicit none

    ! in
    real(r8), intent(in) :: snowdp, t_icetop, swdown, pg_snow, deltim
    integer,  intent(in) ::  patchtype

    ! out
    real(r8), intent(inout) :: gp_xmdf       ! growth period of snow algal cell [hour]
    real(r8), intent(inout) :: cellA_xmdf    ! snow algal cell concentration per area [cells m-2]

    ! internal value

    real(r8) :: dpfct         ! snow depth factor [-]
    real(r8), parameter  :: snden = 300.0_r8  ! snow density [kg m-3]


    if ( patchtype /= 3 ) then
        gp_xmdf = 0.0_r8
    else if (snowdp <= 0.02 .and. t_icetop >= abstmp .and. swdown > 0.0_r8 ) then
        gp_xmdf = gp_xmdf + deltim/3600.0_r8
    else
        gp_xmdf = gp_xmdf
    end if

    ! logistic model
    if ( patchtype /= 3 ) then
        cellA_xmdf = 0.0_r8
    else
        cellA_xmdf = capalg_i / ( 1.0_r8 + ((capalg_i - inalg_i) / inalg_i) * exp(gralg_i * (- gp_xmdf)))
    end if

    ! cal depth factor to reduce cell concentration by new snow cover
    if (pg_snow > 0.0_r8) then
        dpfct = min( ( pg_snow * 3600.0_r8 * 1000.0_r8 ) / (snden * 20.0_r8), 1.0_r8 )

        ! re-cal growth time from calculated algal cell concentration and dpfct
        cellA_xmdf  = max( cellA_xmdf * (1.0_r8 - dpfct), inalg_i )

        gp_xmdf = log( (capalg_i / cellA_xmdf - 1.0_r8) / ((capalg_i - inalg_i) / inalg_i) ) / gralg_i * (-1.0_r8)

        gp_xmdf = max( gp_xmdf, 0.0_r8 )
    end if


  end subroutine IceAlgae_Growth__XMDF


end module MOD_SnowAlgae
