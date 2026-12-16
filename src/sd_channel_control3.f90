      subroutine sd_channel_control3

      use sd_channel_module
      use channel_velocity_module
      use basin_module
      use hydrograph_module
      use constituent_mass_module
      use conditional_module
      use channel_data_module
      use channel_module
      use ch_pesticide_module
      use climate_module
      use water_body_module
      use time_module
      use ch_salt_module !rtb salt
      use ch_cs_module !rtb cs
      use gwflow_module, only: flood_freq !rtb gwflow
      use ch_pesticide_module               !!!  nbs added 7-20-23
      use channel_velocity_module
      use water_allocation_module
      use maximum_data_module
      use pfas_module, only : npfas
      use pfas_cha_module, only : pfas_src_load, pfdiag_src, pfled_hin, pfled_src, pfled_gw
      use mf6_coupler, only : mf6_baseflow_active, mf6_channel_exchange, mf6_sameday_exchange, &
                              mf6_pfas_disch_active, mf6_channel_pfas, mf6_pfas_compound, &
                              mf6_note_unmet, mf6_drain_active, mf6_drain_channel, mf6_note_pfas_entered

      implicit none

      external :: actions, ch_rtmusk, ch_rtpath, ch_rtpest, ch_temp, ch_watqual4, conditions, gwflow_canal, &
                  gwflow_channel_exch, gwflow_floodplain, gwflow_satexcess, gwflow_tile, rcurv_interp_flo, &
                  sd_channel_sediment3, wallo_control, pfas_cha
    
      integer :: isd_db !              |
      integer :: ipest !              |
      integer :: isalt !              |salt ion counter (rtb salt)
      real :: tw_reported                 !degC |Q380: ch_temp's outflow temperature, preserved across the two struct copies
      real :: ebtm_m !m             |erosion of bottom of channel
      real :: ebank_m !m             |meander cut on one side
      real :: hc_sed !tons          |headcut erosion
      real :: a !m^2           |cross-sectional area of channel
      real :: frac !0-1           |fraction of hydrograph 
      integer :: ics !none          |counter
      real :: rto !none          |cloud cover factor 
      integer :: iaq
      integer :: iaq_ch
      real :: scoef !none          |Storage coefficient
      real :: gw_salt_in !kg            |salt loading to channel from aquifer
      real :: gw_cs_in !kg            |constituent loading to channel from aquifer
      real :: seep_mass !kg            |salt mass in seepage water
      integer :: ipf                 !none          |PFAS compound counter
      real :: drn_inflo              !m3            |MF6 drain water given to this channel today
      real :: mf6_gw_pf              !kg            |MF6's groundwater PFAS for this channel today (Q1158g-L ledger)
      integer :: mf6_gw_ipf          !none          |its compound (0 = none)
      real :: salt_conc(8) = 0.       !kg            |salt concentration in channel water
      real :: cs_conc(8) = 0.         !kg            |constituent concentration in channel water
!! initialized locals => implicit SAVE => shared across threads (see res_hydro.f90)
!$omp threadprivate(salt_conc, cs_conc)
      real :: conc_chng !              |change in concentration (and mass) in channel sol and org N and P
      real :: inflo_rate
      real :: aqu_inflo !m3            |aquifer inflow if using geomorphic baseflow
      integer :: iw !              |counter for water allocation object
      integer :: iwallo !              |variable to pass to wallo_control
      
      ich = isdch
      isd_db = sd_dat(ich)%hyd
      iwst = ob(icmd)%wst
      
      !rtb floodplain
      if(bsn_cc%gwflow.eq.1) flood_freq(ich) = 0
      
      !! set ht1 to incoming daily hydrograph
      ht1 = ob(icmd)%hin
      
      !! zero outgoing flow and sediment - ht2
      ht2 = hz

      if (cs_db%num_tot > 0.) then
        obcs(icmd)%hd(:) = hin_csz
      end if
    
      !! zero daily in/out morphology and sediment budget output
      ch_sed_bud(ich) = ch_sed_budz
      !ch_in_d = chaz
      !ch_out_d = chaz
      
      !! add water transfer
      if (ob(icmd)%trans%flo > 1.e-6) then
        ht1 = ht1 + ob(icmd)%trans
        ob(icmd)%trans = hz
      end if
      
      !set constituents to incoming loads (rtb salt; rtb cs)
      if (cs_db%num_tot > 0) then
        hcs1 = obcs(icmd)%hin(1)
      end if
      
      !! swatplus_perf: the inflow om hydrograph (ch_in_d) and chsd_d%flo_in are set
      !! unconditionally below (after lapse + aquifer add) at the "set inflow hyds for
      !! printing" block, and nothing reads them in between - so this early copy was a
      !! redundant full hyd_output struct assignment per channel per day. Removed; the
      !! VTune profile showed derived-type memcpy dominates the channel phase.

      !rtb hydrograph separation
      hdsep1%flo_surq = ob(icmd)%hdsep_in%flo_surq
      hdsep1%flo_latq = ob(icmd)%hdsep_in%flo_latq
      hdsep1%flo_gwsw = ob(icmd)%hdsep_in%flo_gwsw
      hdsep1%flo_swgw = ob(icmd)%hdsep_in%flo_swgw
      hdsep1%flo_satex = ob(icmd)%hdsep_in%flo_satex
      hdsep1%flo_satexsw = ob(icmd)%hdsep_in%flo_satexsw
      hdsep1%flo_tile = ob(icmd)%hdsep_in%flo_tile
      !rtb hydrograph separation
      
      !! adjust precip and temperature for elevation using lapse rates
      w = wst(iwst)%weat
      !! swatplus_perf: the write-back of the shared weather record was REMOVED,
      !! and so was the per-object "call cli_lapse". w is threadprivate and cli_lapse
      !! does not modify it (it only writes ob(:)%plaps/tlaps), so the write-back
      !! stored a value it had just read. It was not harmless in parallel:
      !! weather_daily has ALLOCATABLE components, so intrinsic assignment
      !! deallocates/reallocates, and up to 185 objects share one weather station --
      !! concurrent writers raced in the ALLOCATOR, not over values.
      !!
      !! cli_lapse itself writes ob(1:sp_ob%objs)%plaps/%tlaps -- EVERY object, from
      !! inside the parallel region, while hru_control reads them. It is a pure
      !! function of static elevations (ob%elev, wgn/pcp/tmp%elev, bsn_prm%plaps and
      !! %tlaps), none of which change during simulation, so the single call at
      !! init (main.f90) already fixes the values and every later call recomputed
      !! them identically. Deleting it is value-identical and removes a
      !! basin-wide write-write race.
      ht1%temp = 5.0 + 0.75 * wst(iwst)%weat%tave
      wtemp = 5.0 + 0.75 * wst(iwst)%weat%tave

      if (sd_ch(ich)%msk%nsteps == 1) then
        ob(icmd)%tsin(1) = ht1%flo
      end if
      mf6_gw_ipf = 0
      mf6_gw_pf = 0.
            
      !! MF6 coupling: groundwater<->stream exchange supplied by MODFLOW 6
      !! (from the previous day's MF6 solve).  MF6 REPLACES the native SWAT+
      !! aquifer return at channels by two skips: command_object adds no
      !! aquifer hydrograph to a channel's hin while this is active (Q1130;
      !! before that fix the aquifer.con return was still in ht1 and this
      !! block ADDED MF6 baseflow on top), and the aqu_cha.lin branch below
      !! is not taken. A loss larger than the channel's water is floored at 0
      !! and the unmet part is carried back to MF6 (mf6_coupler carry_back_unmet).
      if (mf6_baseflow_active()) then
        !! Q1167: mf6_channel_exchange is mf6_channel_baseflow outside a same-day trial under the share rule
        aqu_inflo = real(mf6_channel_exchange(int(ob(icmd)%gis_id), ht1%flo))   !m3/day, +ve=gain
        chsd_d(ich)%aqu_in = aqu_inflo / 86400.
        chsd_d(ich)%aqu_in_mm = aqu_inflo / (10. * ob(icmd)%area_ha)
        if (ht1%flo > 1.e-6 .and. aqu_inflo > 0.) then
          rto = aqu_inflo / ht1%flo
          ob(icmd)%tsin(:) = (1. + rto) * ob(icmd)%tsin(:)
        else if (aqu_inflo > 0. .and. mf6_sameday_exchange()) then
          !! Q1167, exchange sameday only: a channel with no inflow of its own takes MF6's gain too, spread evenly over
          !! the day's steps. Without this the routing adds none of it (ch_rtmusk adds the share tsin / ht1%flo of ht1),
          !! so the channel's water jumps as its inflow crosses 1.e-6 m3; the same-day loop cannot close across a jump.
          ob(icmd)%tsin(:) = ob(icmd)%tsin(:) + aqu_inflo / real(size(ob(icmd)%tsin))
        end if
        ht1%flo = ht1%flo + aqu_inflo          !! +ve adds baseflow, -ve seepage
        !! the channel cannot carry negative flow; the part of MF6's loss it could not supply
        !! is recorded and taken back from MF6 at its next step (Q1130), so it is not created
        if (ht1%flo < 0.) then
          call mf6_note_unmet (int(ob(icmd)%gis_id), -ht1%flo)
          ht1%flo = 0.
        end if
        !! groundwater PFAS discharge (kg/day) from MF6 GWT into the channel. Q1158g: read here, ADDED below with the point
        !! sources: hcs1 is set to the inflow again before routing ("set constituents (rtb salt)"), which erased an add made
        !! here in every coupled run from 2026-06-25 (FINDING-UPLEG-PFAS-NEVER-ENTERS-THE-CHANNEL.md).
        if (mf6_pfas_disch_active() .and. npfas > 0 .and. cs_db%num_tot > 0) then
          ipf = mf6_pfas_compound()
          if (ipf >= 1 .and. ipf <= npfas) then
            mf6_gw_ipf = ipf
            mf6_gw_pf = real(mf6_channel_pfas(int(ob(icmd)%gis_id)))
          end if
        end if
      !! if connected to aquifer - add flow (native; skipped when MF6 active)
      else if (sd_ch(ich)%aqu_link > 0) then
        iaq = sd_ch(ich)%aqu_link
        iaq_ch = sd_ch(ich)%aqu_link_ch
        if (aq_ch(iaq)%ch(iaq_ch)%flo_fr > 0.) then
          chsd_d(ich)%aqu_in = (aq_ch(iaq)%ch(iaq_ch)%flo_fr * aq_ch(iaq)%hd%flo) / 86400.
          chsd_d(ich)%aqu_in_mm = (aq_ch(iaq)%ch(iaq_ch)%flo_fr * aq_ch(iaq)%hd%flo) / (10. * ob(icmd)%area_ha)
          !! add aquifer flow to inflow
          aqu_inflo = aq_ch(iaq)%ch(iaq_ch)%flo_fr * aq_ch(iaq)%hd%flo
          rto = aqu_inflo / ht1%flo
          ob(icmd)%tsin(:) = (1. + rto) * ob(icmd)%tsin(:)
          ht1 = ht1 + aq_ch(iaq)%ch(iaq_ch)%flo_fr * aq_ch(iaq)%hd
          !rtb salt
          do isalt=1,cs_db%num_salts
            gw_salt_in = aq_ch(iaq)%ch(iaq_ch)%flo_fr * aq_chcs(iaq)%hd(1)%salt(isalt) !kg
            chsalt_d(ich)%salt(isalt)%gw_in = gw_salt_in !kg
            hcs1%salt(isalt) = hcs1%salt(isalt) + gw_salt_in !kg
          end do
          !rtb cs
          do ics=1,cs_db%num_cs
            gw_cs_in = aq_ch(iaq)%ch(iaq_ch)%flo_fr * aq_chcs(iaq)%hd(1)%cs(ics) !kg
            chcs_d(ich)%cs(ics)%gw_in = gw_cs_in !kg
            hcs1%cs(ics) = hcs1%cs(ics) + gw_cs_in !kg
          end do
          aq_ch(iaq)%ch(iaq_ch)%flo_fr = 0.
        end if
      end if

      !! MF6 drain return route: the water MODFLOW 6's surface drains took from the aquifer on the coupled day before,
      !! over the cells mf6_drain.map gives to this channel. It is added AFTER the stream exchange and its floor, so both
      !! act on the numbers they act on without the route, and aqu_in stays the stream exchange alone. Flow only. The
      !! call counts the water as given (mf6_coupler: mf6_drain_channel). Spread evenly over the day's steps, as a
      !! same-day gain into an empty channel is above.
      if (mf6_drain_active()) then
        drn_inflo = real(mf6_drain_channel(int(ob(icmd)%gis_id)))   !m3 of the day
        if (drn_inflo > 0.) then
          ob(icmd)%tsin(:) = ob(icmd)%tsin(:) + drn_inflo / real(size(ob(icmd)%tsin))
          ht1%flo = ht1%flo + drn_inflo
        end if
      end if
      
      !if gwflow is active, calculate aquifer interactions (ht1 is updated)
      if(bsn_cc%gwflow.eq.1) then
        call gwflow_channel_exch(ich) !channel <--> groundwater
        call gwflow_canal(ich) !channel --> canal seepage
        call gwflow_tile(ich) !groundwater --> channel
        call gwflow_satexcess(ich) !groundwater --> channel
      end if
      
      !! set inflow hyds for printing
      chsd_d(ich)%flo_in = ht1%flo / 86400.     !flow for morphology output - m3/s
      chsd_d(ich)%flo_in_mm = ht1%flo / (10. * ob(icmd)%area_ha)   !flow in mm
      ch_in_d(ich) = ht1                        !set inflow om hydrograph
      ch_in_d(ich)%flo = ht1%flo / 86400.       !flow for om output - m3/s
      
      !! set constituents (rtb salt) to incoming loads
      if (cs_db%num_tot > 0) then
        hcs1 = obcs(icmd)%hin(1)
      end if
      
      !! zero outgoing flow and sediment - ht2
      ht2 = hz
  
      !! compute flood plain deposition and channel erosion   
      call sd_channel_sediment3
        
      !! call Muskingum and variable storage coefficient flood routing method
      call ch_rtmusk
            
      !! route pesticides
      if (cs_db%num_pests > 0) then
        call ch_rtpest
        !call ch_rtpest2 -  mike winchell's new routine for pesticide routing
        obcs(icmd)%hd(1)%pest = hcs2%pest
      end if

      !! route PFAS (dedicated linear-Koc in-stream: settle/resus/diffuse/bury).
      !! Numerically validated == ch_rtpest (minus pesticide decay/volat/metab)
      !! to FP tolerance -- see pfas_xval_selftest. No-op unless PFAS active.
      if (npfas > 0 .and. cs_db%num_tot > 0) then
        !! inject channel PFAS point sources (kg/day) into the inflow before
        !! routing (WWTP effluent, contaminated-site leachate, AFFF)
        !! Q1158g-L: the input split as routing will see it (ledger; written by cha_pfas_output while the up leg is on)
        if (allocated(pfled_hin)) then
          do ipf = 1, npfas
            pfled_hin(jrch, ipf) = hcs1%pfas(ipf)
            pfled_src(jrch, ipf) = 0.
            if (allocated(pfas_src_load)) pfled_src(jrch, ipf) = pfas_src_load(jrch, ipf)
            pfled_gw(jrch, ipf) = 0.
          end do
          if (mf6_gw_ipf >= 1) pfled_gw(jrch, mf6_gw_ipf) = mf6_gw_pf
        end if
        if (allocated(pfas_src_load)) then
          do ipf = 1, npfas
            hcs1%pfas(ipf) = hcs1%pfas(ipf) + pfas_src_load(jrch, ipf)
            pfdiag_src = pfdiag_src + pfas_src_load(jrch, ipf)
          end do
        end if
        !! Q1158g: MF6's groundwater PFAS of this channel, read above, enters with the channel's other inflow
        if (mf6_gw_ipf >= 1) then
          hcs1%pfas(mf6_gw_ipf) = hcs1%pfas(mf6_gw_ipf) + mf6_gw_pf
          call mf6_note_pfas_entered (mf6_gw_pf)
        end if
        call pfas_cha
        obcs(icmd)%hd(1)%pfas = hcs2%pfas
      end if
      
      !! route pathogens
      if (cs_db%num_paths > 0) then
        call ch_rtpath
      end if
      
      !! salt and constituent concentrations (g/m3) for inflow water
      if(cs_db%num_salts > 0 .or. cs_db%num_cs > 0) then
        hcs2 = hcs1 !set outflow to inflow
        do isalt=1,cs_db%num_salts
          if(ht2%flo > 0) then
            salt_conc(isalt) = (hcs2%salt(isalt) * 1000.) / ht2%flo !g/m3 = mg/L 
          else
            salt_conc(isalt) = 0.
          end if
        end do
        do ics=1,cs_db%num_cs
          if(ht2%flo > 0) then
            cs_conc(ics) = (hcs2%cs(ics) * 1000.) / ht2%flo !g/m3 = mg/L 
          else
            cs_conc(ics) = 0.
          end if
        end do
      end if
      
      !! don't route constituents if flow is zero
      if (ht1%flo > 1.e-6) then
          
        jnut = sd_dat(ich)%nut
        ben_area = sd_ch(ich)%chw * sd_ch(ich)%chl
      
        !! compute max flow depth and corresponding travel time during day
        inflo_rate = ht3%flo / 86400.
        call rcurv_interp_flo (jrch, inflo_rate)
      
        !! compute channel water quality
        call ch_watqual4
      
        if (bsn_cc%qual2e == 1) then
          !! new nutrient channel transformations - overrides qual2e
          conc_chng = 1. - exp(-sd_ch(ich)%n_sol_part * rcurv%ttime)
          ch_trans%orgn = conc_chng * ht1%orgn
          ch_trans%orgn = Min (ht1%no3, ch_trans%orgn)
          ch_trans%no3 = ch_trans%orgn
          ht2%orgn = ht1%orgn + ch_trans%orgn
          ht2%no3 = ht1%no3 - ch_trans%no3
          
          conc_chng = 1. - exp(-sd_ch(ich)%p_sol_part * rcurv%ttime)
          ch_trans%sedp = conc_chng * ht1%sedp
          ch_trans%sedp = Min (ht1%solp, ch_trans%sedp)
          ch_trans%solp = ch_trans%sedp
          ht2%sedp = ht1%sedp + ch_trans%sedp
          ht2%solp = ht1%solp - ch_trans%solp
        end if
      
        !salt mass in seepage
        do isalt=1,cs_db%num_salts
          seep_mass = salt_conc(isalt) * ch_wat_d(ich)%seep !g/m3 * m3 = g
          seep_mass = seep_mass / 1000. !kg
          if(seep_mass > hcs2%salt(isalt)) then
            seep_mass = hcs2%salt(isalt)
          end if
          hcs2%salt(isalt) = hcs2%salt(isalt) - seep_mass !kg
            chsalt_d(ich)%salt(isalt)%seep = seep_mass !kg (channel salt output)
        end do
      
        !constituent mass in seepage
        do ics=1,cs_db%num_cs
          seep_mass = cs_conc(ics) * ch_wat_d(ich)%seep !g/m3 * m3 = g
          seep_mass = seep_mass / 1000. !kg
          if(seep_mass > hcs2%cs(ics)) then
            seep_mass = hcs2%cs(ics)
          end if
          hcs2%cs(ics) = hcs2%cs(ics) - seep_mass !kg
          chcs_d(ich)%cs(ics)%seep = seep_mass !kg (channel constituent output)
        end do
        
        !! total outgoing to output to SWIFT
        ob(icmd)%hout_tot = ob(icmd)%hout_tot + ht2
        
        !compute stream temperature
        ! Call Subroutune for Ficklin Model, Linear Equation Model, Energy Balance Model
        !ht2%temp = "output from subroutine"
      
        !salt, constituent mass
        if(cs_db%num_salts > 0 .or. cs_db%num_cs > 0) then
          call hydcs_sum (hcs3, hcs2, ch_water(ich)) !incoming + storage
        end if
      
      end if        ! ht1%flo > 0.
      
      !! swatplus_perf: ebtm_m, ebank_m and hc_sed are declared bare and NEVER assigned
      !! anywhere in this routine, yet all three are stored into the channel-morphology
      !! output at :514-516 (deg_btm_m, deg_bank_m, hc_sed). Upstream declares them "= 0.",
      !! which makes them implicitly SAVEd, so the store silently carried whatever the last
      !! channel that DID compute them left behind -- and when no channel computes them, the
      !! value at allocation. Dropping the initializer for OpenMP reentrancy turns that into a
      !! read of thread-local stack garbage: -init=snan traps at chsd_add (sd_channel_module
      !! :638) accumulating hc_sed, at 4 threads AND serial. Zero is correct: these are
      !! per-timestep erosion depths/masses, and "not computed this step" means none occurred.
      ebtm_m = 0.
      ebank_m = 0.
      hc_sed = 0.

      !rtb hydrograph separation
      !! swatplus_perf: scoef and frac MUST be defined before the branch below.
      !!
      !! Both are declared bare (no initializer) and the ELSE branch reads BOTH while
      !! assigning NEITHER -- scoef at :342-348, frac at :356-362. So on any channel-day
      !! with travel time <= the routing step, this routine used whatever the stack held.
      !!
      !! Upstream (cb442f7) declares them "= 0." which makes them implicitly SAVEd
      !! (F2018 8.5.16), so the else branch silently reused the LAST channel that took the
      !! if-branch -- order-dependent, but deterministic in serial. Our OpenMP sweep
      !! (df07e3f "init all") stripped those initializers to remove the implicit SAVE, which
      !! is correct for reentrancy but turned a stale-value read into an UNINITIALIZED read:
      !! under threading each thread has its own stack, so the garbage differs per thread AND
      !! per run. That is the nondeterminism -- two identical 2-thread runs of Myakka
      !! nps_baseline differed from each other by 12,257 cells (2026-07-31). Confirmed by
      !! -init=snan, which traps at :342 in BOTH serial and parallel.
      !!
      !! Same defect class as gra (ch_watqual4) and enratio (varinit): a value read on a path
      !! nothing wrote. The order-independent choice is to compute the storage coefficient
      !! unconditionally -- the Variable Storage Coefficient formula is valid for any travel
      !! time, and as ttime -> 0 it tends to 1 (route essentially all inflow), which is exactly
      !! what the else branch's "route all stored and frac of incoming" intends. frac is then
      !! the complement (the share held back in channel storage), so mass is conserved on both
      !! paths instead of depending on leftover memory.
      scoef = 24. / (ch_rcurv(jrch)%in2%ttime + ch_rcurv(jrch)%out1%ttime + 24.)
      scoef = max(0., min(1., scoef))
      frac = 1. - scoef
      if (rttime > time%dtm / 60.) then      ! travel time > routing time step (hours)
        !! Variable Storage Coefficient method - sc=2*dt/(2*ttime+dt) - ttime=(in2+out1)/2
        !! travel time > timestep -- then all incoming is stored and frac of stored is routed
        hdsep2%flo_surq = scoef * ch_stor_hdsep(ich)%flo_surq
        hdsep2%flo_latq = scoef * ch_stor_hdsep(ich)%flo_latq
        hdsep2%flo_gwsw = scoef * ch_stor_hdsep(ich)%flo_gwsw
        hdsep2%flo_swgw = scoef * ch_stor_hdsep(ich)%flo_swgw
        hdsep2%flo_satex = scoef * ch_stor_hdsep(ich)%flo_satex
        hdsep2%flo_satexsw = scoef * ch_stor_hdsep(ich)%flo_satexsw
        hdsep2%flo_tile = scoef * ch_stor_hdsep(ich)%flo_tile
        ch_stor_hdsep(ich)%flo_surq = (frac*ch_stor_hdsep(ich)%flo_surq) + hdsep1%flo_surq
        ch_stor_hdsep(ich)%flo_latq = (frac*ch_stor_hdsep(ich)%flo_latq) + hdsep1%flo_latq
        ch_stor_hdsep(ich)%flo_gwsw = (frac*ch_stor_hdsep(ich)%flo_gwsw) + hdsep1%flo_gwsw
        ch_stor_hdsep(ich)%flo_swgw = (frac*ch_stor_hdsep(ich)%flo_swgw) + hdsep1%flo_swgw
        ch_stor_hdsep(ich)%flo_satex = (frac*ch_stor_hdsep(ich)%flo_satex) + hdsep1%flo_satex
        ch_stor_hdsep(ich)%flo_satexsw = (frac*ch_stor_hdsep(ich)%flo_satexsw) + hdsep1%flo_satexsw
        ch_stor_hdsep(ich)%flo_tile = (frac*ch_stor_hdsep(ich)%flo_tile) + hdsep1%flo_tile
      else
        !! travel time < timestep -- route all stored and frac of incoming
        hdsep2%flo_surq = scoef * hdsep1%flo_surq
        hdsep2%flo_latq = scoef * hdsep1%flo_latq
        hdsep2%flo_gwsw = scoef * hdsep1%flo_gwsw
        hdsep2%flo_swgw = scoef * hdsep1%flo_swgw
        hdsep2%flo_satex = scoef * hdsep1%flo_satex
        hdsep2%flo_satexsw = scoef * hdsep1%flo_satexsw
        hdsep2%flo_tile = scoef * hdsep1%flo_tile
        hdsep2%flo_surq = hdsep2%flo_surq + ch_stor_hdsep(ich)%flo_surq
        hdsep2%flo_latq = hdsep2%flo_latq + ch_stor_hdsep(ich)%flo_latq
        hdsep2%flo_gwsw = hdsep2%flo_gwsw + ch_stor_hdsep(ich)%flo_gwsw
        hdsep2%flo_swgw = hdsep2%flo_swgw + ch_stor_hdsep(ich)%flo_swgw
        hdsep2%flo_satex = hdsep2%flo_satex + ch_stor_hdsep(ich)%flo_satex
        hdsep2%flo_satexsw = hdsep2%flo_satexsw + ch_stor_hdsep(ich)%flo_satexsw
        hdsep2%flo_tile = hdsep2%flo_tile + ch_stor_hdsep(ich)%flo_tile
        ch_stor_hdsep(ich)%flo_surq = frac * hdsep1%flo_surq
        ch_stor_hdsep(ich)%flo_latq = frac * hdsep1%flo_latq
        ch_stor_hdsep(ich)%flo_gwsw = frac * hdsep1%flo_gwsw
        ch_stor_hdsep(ich)%flo_swgw = frac * hdsep1%flo_swgw
        ch_stor_hdsep(ich)%flo_satex = frac * hdsep1%flo_satex
        ch_stor_hdsep(ich)%flo_satexsw = frac * hdsep1%flo_satexsw
        ch_stor_hdsep(ich)%flo_tile = frac * hdsep1%flo_tile
      end if
      ob(icmd)%hdsep%flo_surq = hdsep2%flo_surq
      ob(icmd)%hdsep%flo_latq = hdsep2%flo_latq
      ob(icmd)%hdsep%flo_gwsw = hdsep2%flo_gwsw
      ob(icmd)%hdsep%flo_swgw = hdsep2%flo_swgw
      ob(icmd)%hdsep%flo_satex = hdsep2%flo_satex
      ob(icmd)%hdsep%flo_satexsw = hdsep2%flo_satexsw
      ob(icmd)%hdsep%flo_tile = hdsep2%flo_tile
      !store outflow components for writing (and convert from m3 --> m3/sec)
      hyd_sep_array(ich,1) = hdsep2%flo_surq / 86400.
      hyd_sep_array(ich,2) = hdsep2%flo_latq / 86400.
      hyd_sep_array(ich,3) = hdsep2%flo_gwsw / 86400.
      hyd_sep_array(ich,4) = hdsep2%flo_swgw / 86400.
      hyd_sep_array(ich,5) = hdsep2%flo_satex / 86400.
      hyd_sep_array(ich,6) = hdsep2%flo_satexsw / 86400.
      hyd_sep_array(ich,7) = hdsep2%flo_tile / 86400.

      ich = isdch
            
      !! allocate water for transfers that don't include a channel as a source
      if (db_mx%wallo_db > 0) then
        do iwallo = 1, db_mx%wallo_db
          do while (wallo(iwallo)%trn(wallo(iwallo)%trn_cur)%ch_src == ich)
            iw = iwallo
            trn_m3 = ht2%flo
            if (wallo(iwallo)%trn_cur <= wallo(iwallo)%trn_obs) call wallo_control (iw)
          end do
        end do
      end if

    ! if (ob(icmd)%hyd_flo(1,1) > 1.e-6) then
    !    if (ht2%flo / ob(icmd)%hyd_flo(1,1) > 1.5) then
    !      a = 1.
    !    end if
    !  end if
      
      !! set outflow hyd to ht2 after diverting water
      ob(icmd)%hd(1) = ht2
      
      !channel salt updates
      if(cs_db%num_salts > 0) then
        do isalt=1,cs_db%num_salts
          hcs2%salt(isalt) = scoef * hcs3%salt(isalt)
          ch_water(ich)%salt(isalt) = hcs3%salt(isalt) - hcs2%salt(isalt)
        end do
      end if
      
      !channel constituent updates
      if(cs_db%num_cs > 0) then
        do ics=1,cs_db%num_cs
          hcs2%cs(ics) = scoef * hcs3%cs(ics)
          ch_water(ich)%cs(ics) = hcs3%cs(ics) - hcs2%cs(ics)
        end do
      end if
      
      !! calculate stream temperature (component mixing model)
      call ch_temp
      !! Q380. ch_temp has just written its answer to ch_out_d(ich)%temp. TWO whole-struct
      !! copies below (:472 and :540, ich = isdch) overwrite ch_out_d from ob(icmd)%hd(1),
      !! captured at :438 BEFORE ch_temp ran and carrying the air regression ch_watqual4 set
      !! at :130-132. Without this the energy balance never reaches the reported outflow
      !! column nor any downstream consumer: measured on the White River build, v58 was
      !! byte-identical whether or not the balance ran, and the across-reach July spread was
      !! 0.264 degF against 11.166 degF once restored.
      !! Deliberately NOT sourced from ch_stor%temp: ch_temp is the last writer of ch_stor in
      !! this routine (ch_rtmusk :206, ch_watqual4 :266, ch_temp :457) so it would work today,
      !! but it would couple this fix to that ordering. Capturing the value directly does not.
      tw_reported = ch_out_d(ich)%temp
      
      !! set constituents for routing
      if (cs_db%num_pests > 0) then
        obcs(icmd)%hd(1)%pest = hcs2%pest
      end if
      if (cs_db%num_salts > 0) then !rtb salt
        obcs(icmd)%hd(1)%salt = hcs2%salt
      end if
      if (cs_db%num_cs > 0) then !rtb cs
        obcs(icmd)%hd(1)%cs = hcs2%cs
      end if
      
      !! output channel organic-mineral
      ch_out_d(isdch) = ob(icmd)%hd(1)                       !set outflow om hydrograph
      ch_out_d(isdch)%temp = tw_reported                     !Q380: the copy must not discard the energy balance (1 of 2)
      ch_out_d(isdch)%flo = ob(icmd)%hd(1)%flo / 86400.      !m3 -> m3/s
      
      !! channel sediment budget for output
      ch_sed_bud(ich)%in_sed = ch_in_d(ich)%sed
      ch_sed_bud(ich)%out_sed = ht2%sed
      ch_sed_bud(ich)%fp_dep = fp_dep%sed
      ch_sed_bud(ich)%ch_dep = ch_dep%sed
      ch_sed_bud(ich)%bank_ero = bank_ero%sed
      ch_sed_bud(isdch)%fp_dep = fp_dep%sed
      ch_sed_bud(isdch)%ch_dep = ch_dep%sed
      ch_sed_bud(isdch)%bank_ero = bank_ero%sed

      !! channel nutrient budget for output
      ch_sed_bud(ich)%in_no3 = ch_in_d(ich)%no3
      ch_sed_bud(ich)%in_orgn = ch_in_d(ich)%orgn
      ch_sed_bud(ich)%out_no3 = ht2%no3
      ch_sed_bud(ich)%out_orgn = ht2%orgn
      ch_sed_bud(ich)%fp_no3 = fp_dep%no3
      ch_sed_bud(ich)%bank_no3 = bank_ero%no3
      ch_sed_bud(ich)%bed_no3 = bed_ero%no3
      ch_sed_bud(ich)%fp_orgn = fp_dep%orgn
      ch_sed_bud(ich)%ch_orgn = ch_dep%orgn
      ch_sed_bud(ich)%bank_orgn = bank_ero%orgn
      ch_sed_bud(ich)%bed_orgn = bed_ero%orgn
      ch_sed_bud(ich)%in_solp = ch_in_d(ich)%solp
      ch_sed_bud(ich)%in_orgp = ch_in_d(ich)%sedp
      ch_sed_bud(ich)%out_solp = ht2%solp
      ch_sed_bud(ich)%out_orgp = ht2%sedp
      ch_sed_bud(ich)%fp_solp = fp_dep%solp
      ch_sed_bud(ich)%bank_solp = bank_ero%solp
      ch_sed_bud(ich)%bed_solp = bed_ero%solp
      ch_sed_bud(ich)%fp_orgp = fp_dep%sedp
      ch_sed_bud(ich)%ch_orgp = ch_dep%sedp
      ch_sed_bud(ich)%bank_orgp = bank_ero%sedp
      ch_sed_bud(ich)%bed_orgp = bed_ero%sedp
      ch_sed_bud(ich)%no3_orgn = ch_trans%no3
      ch_sed_bud(ich)%solp_orgp = ch_trans%solp

      !! output channel morphology
      chsd_d(isdch)%flo = ob(icmd)%hd(1)%flo / 86400.        !adjust if overbank flooding is moved to landscape
      chsd_d(isdch)%flo_mm = ob(icmd)%hd(1)%flo / (10. * ob(icmd)%area_ha)   !flow out in mm
      chsd_d(isdch)%peakr = peakrate 
      chsd_d(isdch)%sed_in = ob(icmd)%hin%sed
      chsd_d(isdch)%sed_out = ob(icmd)%hd(1)%sed
      chsd_d(isdch)%sed_stor = ch_stor(isdch)%sed
      ch_sed_bud(isdch)%bed_ero = bed_ero%sed
      chsd_d(isdch)%washld = ob(icmd)%hd(1)%sed
      chsd_d(isdch)%bedld = ch_dep%sed
      chsd_d(isdch)%dep = fp_dep%sed
      chsd_d(isdch)%deg_btm = bed_ero%sed
      chsd_d(isdch)%deg_bank = bank_ero%sed
      chsd_d(isdch)%hc_sed = hc_sed
      chsd_d(isdch)%width = sd_ch(isdch)%chw
      chsd_d(isdch)%depth = sd_ch(isdch)%chd
      chsd_d(isdch)%slope = sd_ch(isdch)%chs
      chsd_d(isdch)%deg_btm_m = ebtm_m
      chsd_d(isdch)%deg_bank_m = ebank_m
      chsd_d(isdch)%n_tot = ob(icmd)%hd(1)%orgn + ob(icmd)%hd(1)%no3 + ob(icmd)%hd(1)%nh3 + ob(icmd)%hd(1)%no2
      chsd_d(isdch)%p_tot = ob(icmd)%hd(1)%sedp + ob(icmd)%hd(1)%solp
      chsd_d(ich)%dep_bf = sd_ch_vel(ich)%dep_bf
      chsd_d(ich)%velav_bf = sd_ch_vel(ich)%vel_bf
      ch_out_d(ich) = ob(icmd)%hd(1)                       !set outflow om hydrograph
      ch_out_d(ich)%temp = tw_reported                     !Q380: the copy must not discard the energy balance (2 of 2)
      ch_out_d(ich)%flo = ob(icmd)%hd(1)%flo / 86400.      !m3 -> m3/s
   
      !! output flow to channel morphology
      chsd_d(ich)%flo = ob(icmd)%hd(1)%flo / 86400.        !adjust if overbank flooding is moved to landscape
      chsd_d(ich)%flo_mm = ob(icmd)%hd(1)%flo / (10. * ob(icmd)%area_ha)   !flow out in mm
      chsd_d(ich)%peakr = peakrate
      
      !! set pesticide output variables
      do ipest = 1, cs_db%num_pests
        chpst_d(isdch)%pest(ipest)%tot_in = obcs(icmd)%hin(1)%pest(ipest)
        chpst_d(isdch)%pest(ipest)%sol_out = frsol * obcs(icmd)%hd(1)%pest(ipest)
        chpst_d(isdch)%pest(ipest)%sor_out = frsrb * obcs(icmd)%hd(1)%pest(ipest)
        chpst_d(isdch)%pest(ipest)%react = chpst%pest(ipest)%react
        chpst_d(isdch)%pest(ipest)%volat = chpst%pest(ipest)%volat
        chpst_d(isdch)%pest(ipest)%settle = chpst%pest(ipest)%settle
        chpst_d(isdch)%pest(ipest)%resus = chpst%pest(ipest)%resus
        chpst_d(isdch)%pest(ipest)%difus = chpst%pest(ipest)%difus
        chpst_d(isdch)%pest(ipest)%react_bot = chpst%pest(ipest)%react_bot
        chpst_d(isdch)%pest(ipest)%bury = chpst%pest(ipest)%bury 
        chpst_d(isdch)%pest(ipest)%water = ch_water(ich)%pest(ipest)
        chpst_d(isdch)%pest(ipest)%benthic = ch_benthic(ich)%pest(ipest)
      end do
      
      !rtb salt - set salt output variables
      do isalt = 1, cs_db%num_salts
        chsalt_d(ich)%salt(isalt)%tot_in = hcs1%salt(isalt) + chsalt_d(ich)%salt(isalt)%gw_in !mass entering the channel (upstream + groundwater)
        chsalt_d(ich)%salt(isalt)%tot_out = hcs2%salt(isalt) !mass leaving the channel (for current day)
        chsalt_d(ich)%salt(isalt)%water = ch_water(ich)%salt(isalt) !mass stored in channel (for current day)
        !concentration of channel water (= concentration of outflow water)
        if(ht2%flo > 0) then 
          chsalt_d(ich)%salt(isalt)%conc = (hcs2%salt(isalt) * 1000.) / ht2%flo !g/m3 = mg/L 
        else
          chsalt_d(ich)%salt(isalt)%conc = 0.
        end if
      end do
      
      !rtb cs - set constituent output variables
      do ics = 1, cs_db%num_cs
        chcs_d(ich)%cs(ics)%tot_in = hcs1%cs(ics) + chcs_d(ich)%cs(ics)%gw_in !mass entering the channel (upstream + groundwater)
        chcs_d(ich)%cs(ics)%tot_out = hcs2%cs(ics) !kg mass leaving the channel (for current day)
        chcs_d(ich)%cs(ics)%water = ch_water(ich)%cs(ics) !kg mass stored in channel (for current day)
        if(ht2%flo > 0) then !concentration of outflow water
          chcs_d(ich)%cs(ics)%conc = (hcs2%cs(ics) * 1000.) / ht2%flo !g/m3 = mg/L 
        else
          chcs_d(ich)%cs(ics)%conc = 0.
        end if
      end do
      
        
      !! set values for recharge hydrograph - should be trans losses
      !ob(icmd)%hd(2)%flo = perc  

      return
      
      end subroutine sd_channel_control3