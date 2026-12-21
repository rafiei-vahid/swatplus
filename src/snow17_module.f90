      module snow17_module

!!    SWATPLUS-SNOW-FIX, snow method 2: SNOW-17 after Anderson (2006), one HRU and one day per call.
!!    THIS FILE IS THE SCAFFOLD. Lane K replaces the two types' contents and the body of snow17_step; the names, the
!!    argument list and snow17_built are the interface the rest of the engine uses (sq_snom, snowdb_read, the bench driver).
!!    The module uses no SWAT+ module, so the bench driver links it alone.
!!
!!    snow17_built = .false. keeps snow_mth 2 refused at the codes.bsn read (basin_read_cc) until the method is written.

      implicit none

      logical, parameter :: snow17_built = .false.

      !! snow.sno's trailing columns, in this order, read only when snow_mth = 2.
      !! mfmax, mfmin, nmf and uadj are per 6 h, as Anderson writes them; the step is 24 h.
      type snow17_parameters
        real :: scf = 1.        !none          |snowfall correction factor
        real :: mfmax = 1.      !mm/C/6h       |maximum melt factor (June 21)
        real :: mfmin = 0.2     !mm/C/6h       |minimum melt factor (December 21)
        real :: uadj = 0.04     !mm/mb/6h      |average wind function during rain on snow
        real :: si = 500.       !mm            |mean areal water equivalent above which cover is always 100 %
        real :: nmf = 0.15      !mm/C/6h       |maximum negative melt factor
        real :: tipm = 0.1      !none          |antecedent temperature index parameter (0-1)
        real :: mbase = 0.      !deg C         |base temperature for non-rain melt
        real :: pxtemp = 1.     !deg C         |temperature dividing rain from snow
        real :: plwhc = 0.04    !none          |liquid water holding capacity (fraction of ice)
        real :: daygm = 0.      !mm/day        |melt at the snow-soil interface
        real, dimension(11) :: adc = (/0.05, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.95, 1.0/)
                                !none          |areal depletion curve, cover at W/Ai = 0, 0.1, ..., 1.0
      end type snow17_parameters

      !! Everything carried from one day to the next. Every component is a 4-byte real defaulting to 0, so a new HRU starts
      !! from the all-zero state.
      type snow17_state
        real :: we = 0.         !mm            |ice portion of the pack
        real :: liqw = 0.       !mm            |liquid water held in the pack
      end type snow17_state

      contains

      subroutine snow17_step (par, st, pcp, ta, iyr, idoy, lat, elev, rm, snowfall, twe, cover)
        type (snow17_parameters), intent (in) :: par
        type (snow17_state), intent (inout) :: st
        real, intent (in) :: pcp        !mm            |precipitation for the day, after canopy interception
        real, intent (in) :: ta         !deg C         |mean air temperature for the day (w%tave)
        integer, intent (in) :: iyr     !none          |calendar year
        integer, intent (in) :: idoy    !none          |day of the year, 1 to 366
        real, intent (in) :: lat        !deg           |latitude
        real, intent (in) :: elev       !m             |elevation
        real, intent (out) :: rm        !mm            |water reaching the ground: pack outflow plus rain on bare ground
        real, intent (out) :: snowfall  !mm            |snowfall after scf
        real, intent (out) :: twe       !mm            |total water in the pack: ice, liquid, lagged and in storage
        real, intent (out) :: cover     !none          |areal extent of the snow cover, 0 to 1

        !! scaffold only: never reached, because basin_read_cc refuses snow_mth 2 while snow17_built is false
        rm = pcp
        snowfall = 0.
        twe = st%we + st%liqw
        cover = 0.
        if (.not. snow17_built) then
          write (*,'(a)') "snow17_step: snow method 2 is not in this build; stopping"
          stop 1
        end if
        if (par%scf < 0. .or. ta < -999. .or. iyr < 0 .or. idoy < 0 .or. lat < -999. .or. elev < -9999.) return
      end subroutine snow17_step

      end module snow17_module
