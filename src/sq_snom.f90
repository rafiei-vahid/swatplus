      subroutine sq_snom
      
!!    ~ ~ ~ PURPOSE ~ ~ ~
!!    this subroutine predicts daily snom melt when the average air
!!    temperature exceeds 0 degrees Celsius

!!    ~ ~ ~ INCOMING VARIABLES ~ ~ ~
!!    name         |units         |definition
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
!!    ihru         |none          |HRU number
!!    snocov1      |none          |1st shape parameter for snow cover equation
!!                                |This parameter is determined by solving the
!!                                |equation for 50% snow cover
!!    snocov2      |none          |2nd shape parameter for snow cover equation
!!                                |This parameter is determined by solving the
!!                                |equation for 95% snow cover
!!    snotmp       |deg C         |temperature of snow pack in HRU
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

!!    ~ ~ ~ OUTGOING VARIABLES ~ ~ ~
!!    name         |units         |definition
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
!!    wst(:)%weat%ts(:)  |mm H2O        |precipitation for the time step during day
!!    snofall      |mm H2O        |amount of precipitation falling as freezing rain/snow on day
!!    snomlt       |mm H2O        |amount of water in snow melt for the day
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
!!    ~ ~ ~ SUBROUTINES/FUNCTIONS CALLED ~ ~ ~
!!    Intrinsic: Real, Sin, Exp

!!    ~ ~ ~ ~ ~ ~ END SPECIFICATIONS ~ ~ ~ ~ ~ ~

      use time_module
      use hydrograph_module
      use hru_module, only : hru, ihru, precip_eff, snofall, snomlt 
      use climate_module, only:  w
      use output_landscape_module
      use basin_module, only : bsn_snow_mth
      use snow17_module, only : snow17_step, snow17_state

      implicit none

      integer :: j !none       |HRU number
      real :: smfac !           |
      real :: rto_sno !none       |ratio of current day's snow water to minimum amount needed to
                            !           |cover ground completely 
      real :: snocov !none       |fraction of HRU area covered with snow
      real :: snotmp !deg C      |temperature of snow pack
      real :: twe17 !mm H2O     |SNOW-17 total water in the pack (snow_mth 2)
      real :: dwe !mm H2O       |difference between sno_mm and the SNOW-17 pack, settled before the day's call
      real :: rain17 !mm H2O    |the day's rain, for snomlt (snow_mth 2)
      real :: rm17 !mm H2O      |water reaching the ground (snow_mth 2)
      real :: sfall17 !mm H2O   |snowfall after scf (snow_mth 2)
      real :: cov17 !none       |areal snow cover (snow_mth 2)
      real :: pcp17 !mm H2O     |precip_eff before the call (snow_mth 2)
      real :: rel17 !mm H2O     |water a pack left when sublimation took all its ice, released to the ground (snow_mth 2)

      snotmp = 0.

      j = ihru

        !! SWATPLUS-SNOW-FIX: snow_mth 2 is SNOW-17 after Anderson (2006), in snow17_module, one HRU-day per call.
        if (bsn_snow_mth == 2) then
          !! sno_mm is changed outside this routine (snow_init at the start, sublimation in et_act): settle the pack to it.
          !! A loss comes from the ice first, then the liquid; a gain goes to the ice. If the loss takes all the ice, what water
          !! is left (liquid, lagged, stored) reaches the ground today with the precipitation, and the state starts again from 0.
          !! s17_twe is the pack the last call returned (0 at the start), so lagged and stored water are not mistaken for a gain.
          dwe = hru(j)%sno_mm - hru(j)%s17_twe
          if (abs(dwe) > 1.e-6) then
            if (dwe > 0.) then
              hru(j)%s17%we = hru(j)%s17%we + dwe
            else
              dwe = -dwe
              if (dwe <= hru(j)%s17%we) then
                hru(j)%s17%we = hru(j)%s17%we - dwe
              else
                dwe = dwe - hru(j)%s17%we
                hru(j)%s17%we = 0.
                hru(j)%s17%liqw = max(0., hru(j)%s17%liqw - dwe)
              end if
            end if
          end if
          pcp17 = precip_eff
          rel17 = 0.
          if (hru(j)%s17%we <= 0. .and. hru(j)%s17_twe > 0.) then
            rel17 = max(0., hru(j)%sno_mm)
            hru(j)%s17 = snow17_state()
            hru(j)%sno_mm = 0.
          end if
          call snow17_step (hru(j)%sno17, hru(j)%s17, pcp17, w%tave, time%yrc, time%day,     &
                       ob(hru(j)%obj_no)%lat, hru(j)%topo%elev, rm17, sfall17, twe17, cov17)
          !! the day's rain: none on a snow day (the split is all or nothing), else the precipitation; water a sublimated pack
          !! released above counts as melt
          if (sfall17 > 0.) then
            rain17 = 0.
          else
            rain17 = precip_eff
          end if
          rm17 = rm17 + rel17
          snofall = sfall17
          snomlt = max(0., rm17 - rain17)
          hru(j)%sno_mm = twe17
          hru(j)%s17_twe = twe17
          precip_eff = rm17
          !! sub-daily steps: a day the pack touches (snowfall, or rm unlike the precipitation) gets rm spread evenly, as the
          !! stock routine spreads melt; a day without snow keeps its rain pattern.
          if (time%step > 1) then
            if (sfall17 > 0. .or. abs(rm17 - pcp17) > 1.e-6) w%ts(:) = rm17 / time%step
          end if
          return
        end if

        !! SWATPLUS-SNOW-FIX: as coded (snow_mth 0) the lag below starts from 0 on every call, so no pack temperature is carried
        !! from one day to the next. snow_mth 1 starts it from yesterday's value, held per HRU (0 at the start of the run).
        if (bsn_snow_mth == 1) snotmp = hru(j)%snotmp

        !! estimate snow pack temperature
        snotmp = snotmp * (1. - hru(j)%sno%timp) + w%tave * hru(j)%sno%timp
        if (bsn_snow_mth == 1) hru(j)%snotmp = snotmp

        if (w%tave <= hru(j)%sno%falltmp) then
          !! calculate snow fall
          hru(j)%sno_mm = hru(j)%sno_mm + precip_eff
          snofall = precip_eff
          precip_eff = 0.
          !! set subdaily effective precip to zero
          if (time%step > 1) w%ts = 0.
        endif
 
        if (w%tmax > hru(j)%sno%melttmp .and. hru(j)%sno_mm > 0.) then
          !! adjust melt factor for time of year
          smfac = (hru(j)%sno%meltmx + hru(j)%sno%meltmn) / 2. + Sin((time%day - 81) / 58.09) *     &
                        (hru(j)%sno%meltmx - hru(j)%sno%meltmn) / 2.        !! 365/2pi = 58.09
          snomlt = smfac * (((snotmp + w%tmax)/2.) - hru(j)%sno%melttmp)

          !! adjust for areal extent of snow cover
          if (hru(j)%sno_mm < hru(j)%sno%covmx) then
            rto_sno = hru(j)%sno_mm / hru(j)%sno%covmx
            snocov = rto_sno / (rto_sno + Exp(hru(j)%snocov1 - hru(j)%snocov2 * rto_sno))
          else
            snocov = 1.
          endif
          snomlt = snomlt * snocov
          if (snomlt < 0.) snomlt = 0.
          if (snomlt > hru(j)%sno_mm) snomlt = hru(j)%sno_mm
          hru(j)%sno_mm = hru(j)%sno_mm - snomlt
          precip_eff = precip_eff + snomlt
          if (time%step > 1) then
            w%ts(:) = w%ts(:) + snomlt / time%step
          end if
          if (precip_eff < 0.) precip_eff = 0.
        else
          snomlt = 0.
        end if
 
      return
      end subroutine sq_snom