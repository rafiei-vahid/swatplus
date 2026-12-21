      module snow17_module

!!    ~ ~ ~ PURPOSE ~ ~ ~
!!    SNOW-17, the temperature-index snow accumulation and ablation model of the US National Weather Service (Anderson, 1973,
!!    NOAA Technical Memorandum NWS HYDRO-17; Anderson, 2006, Snow Accumulation and Ablation Model - SNOW-17), as the snow
!!    method 2 of SWAT+ (codes.bsn snow_mth = 2). One HRU, one day (24 h step). The module uses no SWAT+ global: the caller
!!    passes the parameters, the HRU's state and the day's weather, so the routine can be linked and tested alone.
!!
!!    Written by SWATGenX from its port of the NWS snow19 routines, the port checked day by day against the NWS code
!!    (EXSNOW19, PACK19, MELT19, AESC19, ROUT19, ZERO19 at a 24 h step). The test is the oracle kit in
!!    documents/ops/snow17-oracle-2026-12-21 of the SWATGenX repository: every case equal to the oracle inside a band
!!    derived from 4-byte arithmetic.
!!
!!    The daily path, as in the NWS daily model:
!!      - all-or-nothing rain/snow split at pxtemp: a day whose mean air temperature equals pxtemp falls as snow;
!!      - snowfall is the precipitation times scf;
!!      - non-rain melt from a seasonally varying melt factor (mfmin on 21 December, mfmax on 21 June) above mbase;
!!      - rain-on-snow melt from an energy balance (saturated air, uadj as the wind function) when rain exceeds 0.25 mm/h;
!!      - a heat deficit built by an antecedent temperature index (tipm, nmf), satisfied before the pack releases water;
!!      - liquid water held up to plwhc of the ice; excess water lagged and attenuated through the pack;
!!      - daygm of melt at the ground-snow interface every day;
!!      - an areal depletion curve (adc) below si, with its memory of new snow on a depleting pack.
!!
!!    Choices of ours, where the NWS daily model leaves nothing to follow (each is outside the oracle kit's cases):
!!      - the melt factor's seasonal curve is the curve below 54 N at every latitude (SWATGenX models are in the
!!        conterminous United States);
!!      - an elevation below sea level is taken as 0 m for the air pressure in the rain-on-snow energy balance;
!!      - mfmax of 0 or less gives no negative melt factor (the NWS code divides by mfmax);
!!      - the depletion curve's index is held to 1..11 against a 4-byte rounding of W/Ai to 1.0.
!!
!!    ~ ~ ~ PARAMETERS ~ ~ ~ (snow.sno trailing columns, read by snowdb_read at snow_mth = 2)
!!    name    |units      |definition
!!    scf     |none       |snowfall correction factor (gauge catch deficiency)
!!    mfmax   |mm/C/6h    |maximum non-rain melt factor (21 June)
!!    mfmin   |mm/C/6h    |minimum non-rain melt factor (21 December)
!!    uadj    |mm/mb/6h   |average wind function during rain-on-snow
!!    si      |mm         |water equivalent above which the area is always fully covered
!!    nmf     |mm/C/6h    |maximum negative melt factor
!!    tipm    |none       |antecedent temperature index weight (per 6 h)
!!    mbase   |deg C      |base temperature for non-rain melt
!!    pxtemp  |deg C      |temperature dividing rain from snow (at or below it: snow)
!!    plwhc   |none       |liquid water holding capacity, as a fraction of the ice
!!    daygm   |mm/day     |melt at the ground-snow interface
!!    adc(11) |none       |areal depletion curve: cover at W/Ai = 0, 0.1, ..., 1.0
!!    The defaults are the parameter set P1 of the oracle kit, except scf = 1.0, so that a snow.sno row without
!!    these columns neither makes nor loses water (P1 has scf 1.15).

      implicit none

      private
      public :: snow17_parameters, snow17_state, snow17_step, snow17_built

      !! basin_read_cc accepts snow_mth = 2 only when the module is the full routine (the scaffold's stub sets .false.)
      logical, parameter :: snow17_built = .true.

      type snow17_parameters
        real :: scf = 1.0
        real :: mfmax = 1.35
        real :: mfmin = 0.35
        real :: uadj = 0.125
        real :: si = 5000.
        real :: nmf = 0.175
        real :: tipm = 0.125
        real :: mbase = 0.
        real :: pxtemp = 1.25
        real :: plwhc = 0.16
        real :: daygm = 0.15
        real, dimension(11) :: adc = (/0.05, 0.205, 0.36, 0.55, 0.635, 0.685, 0.735, 0.77, 0.81, 0.88, 1.0/)
      end type snow17_parameters

      !! everything carried from one day to the next; a fresh HRU (all zero) is the start state
      type snow17_state
        real :: we = 0.         !! mm      |water equivalent of the ice in the pack
        real :: liqw = 0.       !! mm      |liquid water held in the pack
        real :: neghs = 0.      !! mm      |heat deficit, as the water equivalent that must freeze to warm the pack to 0 C
        real :: tindex = 0.     !! deg C   |antecedent temperature index of the pack surface
        real :: accmax = 0.     !! mm      |largest water equivalent of the season (Ai below si)
        real :: sb = 0.         !! mm      |depletion curve: water equivalent where new snow fell on a depleting pack
        real :: sbaesc = 0.     !! none    |depletion curve: cover at sb
        real :: sbws = 0.       !! mm      |depletion curve: water equivalent at which the pack is fully covered again
        real :: storge = 0.     !! mm      |liquid water in attenuation storage
        real :: aeadj = 0.      !! mm      |adjusted Ai (0 in the daily model: no update of the areal cover)
        real, dimension(7) :: exlag = 0.    !! mm |excess water lagged through the pack (2 slots used at a 24 h step)
      end type snow17_state

      integer, parameter :: idt = 24                       !! h   |time step
      integer, parameter :: nexlag = 5 / idt + 2           !! none|lag slots in use
      integer, parameter, dimension(12) :: julday = (/0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334/)
      real, parameter :: snof = 0.                         !! mm  |new snowfall that resets the depletion memory (0: any)
      real, parameter :: tiny = 0.

      contains

      subroutine snow17_step (par, st, pcp, ta, iyr, idoy, lat, elev, rm, snowfall, twe, cover)
!!    one HRU-day: pcp (mm, after canopy interception), ta (the day's mean air temperature, deg C), iyr (calendar year),
!!    idoy (1 to 366), lat (deg), elev (m). Out: rm, the water reaching the ground (pack outflow plus rain on bare ground;
!!    pcp on a snow-free day); snowfall (mm, after scf); twe (ice, liquid, lagged and stored water, mm); cover (0 to 1).
      type (snow17_parameters), intent (in) :: par
      type (snow17_state), intent (inout) :: st
      real, intent (in) :: pcp, ta, lat, elev
      integer, intent (in) :: iyr, idoy
      real, intent (out) :: rm, snowfall, twe, cover

      integer :: imn, ida, kda, nda, i0, i1, idn, mon
      logical :: leap
      real :: mfmax, mfmin, nmf, uadj, pgm, tipm, packro, robg

      !! lat is taken for the interface only: the melt factor's curve below 54 N is used at every latitude (see the header)

      !! month and day of month from the day of year, leap years by the four-year rule
      leap = mod(iyr, 4) == 0
      imn = 1
      do mon = 2, 12
        kda = julday(mon)
        if (leap .and. mon >= 3) kda = kda + 1
        if (idoy > kda) imn = mon
      end do
      ida = idoy - julday(imn)
      if (leap .and. imn >= 3) ida = ida - 1

      !! days since 21 March (the melt factor's season)
      kda = julday(imn) + ida
      nda = 365
      if (leap .and. imn >= 3) then
        kda = kda + 1
        nda = nda + 1
      end if
      i0 = julday(3) + 21
      i1 = julday(imn) + ida
      if (kda >= i0) then
        idn = i1 - i0
      else
        idn = nda - (i0 - i1)
      end if

      !! the 6 h parameters at the daily step
      mfmax = (par%mfmax * real(idt)) / 6.
      mfmin = (par%mfmin * real(idt)) / 6.
      nmf = (par%nmf * real(idt)) / 6.
      uadj = (par%uadj * real(idt)) / 6.
      pgm = (par%daygm * real(idt)) / 24.
      tipm = 1. - ((1. - par%tipm) ** (real(idt) / 6.))

      call snow17_pack (par, st, pcp, ta, elev, pgm, idn, mfmax, mfmin, nmf, uadj, tipm, snowfall, packro, robg)

      rm = packro + robg
      twe = st%we + st%liqw + sum(st%exlag(1:nexlag)) + st%storge
      if (twe == 0.) then
        cover = 0.
      else
        call snow17_aesc (par, st, cover)
      end if
      return
      end subroutine snow17_step

      subroutine snow17_pack (par, st, pxi, ta, elev, gm, idn, mfmax, mfmin, nmf, uadj, tipm, sfall, packro, robg)
!!    accumulation, melt, heat deficit, liquid water and outflow of the pack for one day
      type (snow17_parameters), intent (in) :: par
      type (snow17_state), intent (inout) :: st
      real, intent (in) :: pxi, ta, elev, gm, mfmax, mfmin, nmf, uadj, tipm
      integer, intent (in) :: idn
      real, intent (out) :: sfall, packro, robg

      real, parameter :: snew = 1.5        !! mm/h   |snowfall rate that resets the antecedent temperature index
      real, parameter :: rmin = 0.25       !! mm/h   |rain rate above which rain-on-snow melt is computed
      real, parameter :: sbc = 0.0612      !! none   |Stefan-Boltzmann constant in the step's units
      real :: fitpx, sfnew, rfmin, sbci, cnhspx, rain, rainm, tpx, fracs, fracr, ts, tr
      real :: gmwlos, gmslos, pmelt, cnhs, ea, tak, tak4, qn, qe, qh, pa, e100, melt, aesc
      real :: water, heat, liqwmx, excess, gmro

      fitpx = real(idt)
      sfnew = snew * fitpx
      rfmin = rmin * fitpx
      sbci = sbc * fitpx
      sfall = 0.
      packro = 0.
      robg = 0.

      !! no precipitation and no pack
      if (pxi == 0. .and. st%we == 0.) then
        robg = pxi
        return
      end if

      cnhspx = 0.
      rain = 0.
      rainm = 0.
      if (pxi /= 0.) then
        !! rain or snow
        tpx = ta
        if (tpx > par%pxtemp) then
          fracs = 0.
          fracr = 1.
        else
          fracs = 1.
          fracr = 0.
        end if
        if (fracs /= 0.) then
          !! snowfall: the depletion memory, the pack, and the heat the new snow brings
          ts = min(tpx, 0.)
          sfall = pxi * fracs * par%scf
          if ((st%we + st%liqw) >= st%sbws) then
            st%sbws = st%sbws + 0.75 * sfall
            if (sfall >= snof .and. st%sb > st%we + st%liqw) st%sb = st%we + st%liqw
          else
            if (sfall >= snof) st%sbws = st%we + st%liqw + 0.75 * sfall
          end if
          st%we = st%we + sfall
          if (st%we + st%liqw >= 3. * st%sb) then
            st%accmax = st%we + st%liqw
            st%aeadj = 0.
          end if
          cnhspx = -ts * sfall / 160.
          if (sfall > sfnew) st%tindex = ts
        end if
        rain = pxi * fracr
        if (st%we == 0.) then
          !! rain on bare ground
          robg = pxi
          return
        end if
        tr = max(tpx, 0.)
        rainm = 0.0125 * rain * tr
      end if

      !! melt at the ground-snow interface
      if (.not. (st%we > gm)) then
        gmro = st%we + st%liqw
        melt = 0.
        robg = rain
        rain = 0.
        call snow17_gone (st, gmro, melt, rain, packro)
        return
      end if
      gmwlos = (gm / st%we) * st%liqw
      gmslos = gm

      !! non-rain melt and the change in heat deficit
      call snow17_melt (par, st, idn, ta, mfmax, mfmin, tipm, nmf, pmelt, cnhs)

      if (rain > rfmin) then
        !! rain-on-snow: saturated air at 90 percent, net longwave, condensation and sensible heat
        ea = 2.7489e8 * exp(-4278.63 / (ta + 242.792))
        ea = 0.90 * ea
        tak = (ta + 273.) * 0.01
        tak4 = tak * tak * tak * tak
        qn = sbci * (tak4 - 55.55)
        qe = 8.5 * (ea - 6.11) * uadj
        e100 = max(elev, 0.) / 100.
        pa = 33.86 * (29.9 - (0.335 * e100) + (0.00022 * (e100 ** 2.4)))
        qh = 7.5 * 0.000646 * pa * uadj * ta
        melt = qn + qe + qh + rainm
        if (melt < 0.) melt = 0.
      else
        melt = pmelt + rainm
      end if

      !! areal extent of the pack
      call snow17_aesc (par, st, aesc)
      if (aesc /= 1.) then
        melt = melt * aesc
        cnhs = cnhs * aesc
        gmwlos = gmwlos * aesc
        gmslos = gmslos * aesc
        robg = (1. - aesc) * rain
        rain = rain - robg
      else
        robg = 0.
      end if

      if ((cnhs + st%neghs) < 0.) cnhs = -1. * st%neghs

      !! ground melt
      st%we = st%we - gmslos
      st%liqw = st%liqw - gmwlos
      gmro = gmslos + gmwlos

      !! surface melt
      if (melt > 0.) then
        if (.not. (melt < st%we)) then
          melt = st%we + st%liqw
          call snow17_gone (st, gmro, melt, rain, packro)
          return
        end if
        st%we = st%we - melt
      end if

      !! heat deficit and liquid water
      water = melt + rain
      heat = cnhs + cnhspx
      liqwmx = par%plwhc * st%we
      st%neghs = st%neghs + heat
      if (st%neghs < 0.) st%neghs = 0.
      if (st%neghs > 0.33 * st%we) st%neghs = 0.33 * st%we
      if ((water + st%liqw) >= (liqwmx + st%neghs + par%plwhc * st%neghs)) then
        !! the deficit is satisfied and the liquid capacity exceeded
        excess = water + st%liqw - liqwmx - st%neghs - par%plwhc * st%neghs
        st%liqw = liqwmx + par%plwhc * st%neghs
        st%we = st%we + st%neghs
        st%neghs = 0.
      else if (water >= st%neghs) then
        !! the deficit is satisfied; the water is held
        st%liqw = st%liqw + water - st%neghs
        st%we = st%we + st%neghs
        st%neghs = 0.
        excess = 0.
      else
        !! the water refreezes and lowers the deficit
        st%we = st%we + water
        st%neghs = st%neghs - water
        excess = 0.
      end if
      if (st%neghs == 0.) st%tindex = 0.

      !! lag and attenuation of the excess water
      call snow17_rout (st, excess, aesc, packro)
      packro = packro + gmro
      return
      end subroutine snow17_pack

      subroutine snow17_gone (st, gmro, melt, rain, packro)
!!    the pack is gone: everything it held leaves, and the state returns to zero
      type (snow17_state), intent (inout) :: st
      real, intent (in) :: gmro, melt, rain
      real, intent (out) :: packro
      real :: tex

      tex = sum(st%exlag(1:nexlag))
      packro = gmro + melt + tex + st%storge + rain
      st%we = 0.
      st%liqw = 0.
      st%neghs = 0.
      st%tindex = 0.
      st%accmax = 0.
      st%sb = 0.
      st%sbaesc = 0.
      st%sbws = 0.
      st%storge = 0.
      st%aeadj = 0.
      st%exlag = 0.
      return
      end subroutine snow17_gone

      subroutine snow17_melt (par, st, idn, ta, mfmax, mfmin, tipm, nmf, pmelt, cnhs)
!!    non-rain melt from the seasonal melt factor, and the heat exchange from the antecedent temperature index
      type (snow17_parameters), intent (in) :: par
      type (snow17_state), intent (inout) :: st
      integer, intent (in) :: idn
      real, intent (in) :: ta, mfmax, mfmin, tipm, nmf
      real, intent (out) :: pmelt, cnhs
      real :: diff, dayn, mf, ratio, tmx, tsur, tnmx, nmrate

      diff = mfmax - mfmin
      dayn = real(idn)
      mf = (sin(dayn * 2. * 3.1416 / 366.) * diff * 0.5) + (mfmax + mfmin) * 0.5
      if (mfmax > 0.) then
        ratio = mf / mfmax
      else
        ratio = 0.
      end if
      tmx = ta - par%mbase
      if (tmx < 0.) tmx = 0.
      tsur = ta
      if (tsur > 0.) tsur = 0.
      tnmx = st%tindex - tsur
      nmrate = ratio * nmf
      cnhs = nmrate * tnmx
      st%tindex = st%tindex + tipm * (ta - st%tindex)
      if (st%tindex > 0.) st%tindex = 0.
      if (tmx <= 0.) then
        pmelt = 0.
      else
        pmelt = mf * tmx
      end if
      return
      end subroutine snow17_melt

      subroutine snow17_aesc (par, st, aesc)
!!    the areal extent of the pack from the depletion curve, with the memory of new snow on a depleting pack
      type (snow17_parameters), intent (in) :: par
      type (snow17_state), intent (inout) :: st
      real, intent (out) :: aesc
      integer :: n
      real :: twe, ai, r

      twe = st%we + st%liqw
      if (twe > st%accmax) st%accmax = twe
      if (twe >= st%aeadj) st%aeadj = 0.
      ai = st%accmax
      if (st%accmax > par%si) ai = par%si
      if (st%aeadj > 0.) ai = st%aeadj
      if (twe >= ai) then
        st%sb = twe
        st%sbws = twe
        aesc = 1.
      else if (twe <= st%sb + tiny) then
        r = (twe / ai) * 10. + 1.
        n = int(r)
        r = r - real(n)
        if (n < 1) then
          aesc = par%adc(1)
        else if (n > 10) then
          aesc = par%adc(11)
        else
          aesc = par%adc(n) + (par%adc(n+1) - par%adc(n)) * r
        end if
        if (aesc > 1.) aesc = 1.
        st%sb = twe + snof
        st%sbws = twe
        st%sbaesc = aesc
      else if (twe >= st%sbws) then
        aesc = 1.
      else
        aesc = st%sbaesc + ((1. - st%sbaesc) * ((twe - st%sb) / (st%sbws - st%sb)))
      end if
      if (aesc < 0.05) aesc = 0.05
      if (aesc > 1.) aesc = 1.
      return
      end subroutine snow17_aesc

      subroutine snow17_rout (st, excess, aesc, packro)
!!    lag and attenuation of the excess liquid water through the pack
      type (snow17_state), intent (inout) :: st
      real, intent (in) :: excess, aesc
      real, intent (out) :: packro
      integer :: n, i, l1, l2
      real :: fit, cl, fn, fi, term, flag, endl1, por1, por2, el, els, wes, r1, os

      fit = real(idt)
      packro = 0.
      cl = 0.03 * fit / 6.
      if (excess /= 0.) then
        if (excess < 0.1 .or. st%we < 1.) then
          st%exlag(1) = st%exlag(1) + excess
        else
          n = int(((excess * 4.) ** 0.3) + 0.5)
          if (n == 0) n = 1
          fn = real(n)
          do i = 1, n
            fi = real(i)
            term = cl * st%we * fn / (excess * (fi - 0.5))
            if (term > 150.) term = 150.
            flag = 5.33 * (1. - exp(-term))
            l2 = int((flag + fit) / fit + 1.)
            l1 = l2 - 1
            endl1 = real(l1 * idt)
            por2 = (flag + fit - endl1) / fit
            por1 = 1. - por2
            st%exlag(l2) = st%exlag(l2) + por2 * excess / fn
            st%exlag(l1) = st%exlag(l1) + por1 * excess / fn
          end do
        end if
      end if

      !! attenuation
      if ((st%storge + st%exlag(1)) /= 0.) then
        if ((st%storge + st%exlag(1)) < 0.1) then
          packro = st%storge + st%exlag(1)
          st%storge = 0.
        else
          el = st%exlag(1) / fit
          els = el / (25.4 * aesc)
          wes = st%we / (25.4 * aesc)
          term = 500. * els / (wes ** 1.3)
          if (term > 150.) term = 150.
          r1 = 1. / (5. * exp(-term) + 1.)
          do i = 1, idt
            os = (st%storge + el) * r1
            packro = packro + os
            st%storge = st%storge + el - os
          end do
          if (.not. (st%storge > 0.001)) then
            packro = packro + st%storge
            st%storge = 0.
          end if
        end if
      end if

      !! the lag slots move one step
      do i = 1, nexlag - 1
        st%exlag(i) = st%exlag(i+1)
      end do
      st%exlag(nexlag) = 0.
      return
      end subroutine snow17_rout

      end module snow17_module
