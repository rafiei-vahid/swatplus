      subroutine command
      
!!    ~ ~ ~ PURPOSE ~ ~ ~
!!    for every day of simulation, this subroutine steps through the command
!!    lines in the watershed configuration (.fig) file. Depending on the 
!!    command code on the .fig file line, a command loop is accessed
!!    ~ ~ ~ SUBROUTINES/FUNCTIONS CALLED ~ ~ ~
!!    SWAT: subbasin, route, routres, transfer, recmon
!!    SWAT: recepic, save, recday, recyear

!!    ~ ~ ~ ~ ~ ~ END SPECIFICATIONS ~ ~ ~ ~ ~ ~

      use time_module
      use hydrograph_module
      use ru_module
      use channel_module
      use hru_lte_module
      use aquifer_module
      use sd_channel_module
      use reservoir_module
      use organic_mineral_mass_module
      use constituent_mass_module
      use pfas_module, only : npfas
      use hru_module, only : ihru, hru
      use basin_module
      use netcdf_output_module
      use maximum_data_module
      use gwflow_module
      use soil_module
      use recall_module
      use water_allocation_module
      use command_wave_module
      use mf6_coupler, only : mf6_drive_capture, mf6_sameday_two_phase, mf6_sameday_between
!$    use omp_lib
      implicit none
      
      external :: aqu_1d_control, aqu_cs_output, aqu_pesticide_output, aqu_salt_output, aquifer_output, &
                  ch_cs_output, ch_salt_output, cha_pesticide_output, cha_pfas_output, channel_output, constit_hyd_mult, &
                  cs_str_output, flow_dur_curve, gwflow_simulate, hru_carbon_output, hru_control, &
                  hru_cs_output, hru_lte_control, hru_lte_output, hru_output, hru_pathogen_output, &
                  hru_pesticide_output, hru_salt_output, hydin_output, hydout_output, manure_demand_output, &
                  manure_source_output, obj_output, recall_nut, recall_output, res_control, res_cs_output, &
                  res_pesticide_output, res_salt_output, reservoir_output, ru_control, ru_cs_output, &
                  ru_output, ru_salt_output, sd_chanbud_output, sd_chanmorph_output, sd_channel_control3, &
                  sd_channel_output, wallo_allo_output, wallo_treat_output, wallo_trn_output, &
                  wallo_use_output, wet_cs_output, wet_salt_output, wetland_output, basin_aqu_pest_output, &
                  basin_aquifer_output, basin_ch_pest_output, basin_chanbud_output, basin_chanmorph_output, &
                  basin_channel_output, basin_ls_pest_output, basin_output, basin_recall_output, &
                  basin_res_pest_output, basin_reservoir_output, basin_sdchannel_output, cs_balance, &
                  lsu_output, lsu_carbon_output, salt_balance, hyddep_output, recall_salt, recall_cs, soil_nutcarb_write, &
                  soil_carbvar_write, soil_nutcarb_write_legacy, soil_carbvar_write_legacy

      real, dimension(time%step) :: hyd_flo     !flow hydrograph
      integer :: in !              | 
      integer :: iob !              |
      integer :: iday !              |
      integer :: isd !none          |counter
      integer :: ires !none          |reservoir number
      integer :: irec !              |
      integer :: iout !none          |counter
      integer :: ihtyp !              |
      integer :: iaq !none          |counter
      integer :: j !none          |counter
      integer :: ihyd !              |
      integer :: idr !              |
      integer :: iwro !              |
      real :: conv !              |
      real :: frac_in !              |
      integer :: ts1
      integer :: ts2
      integer :: iw !              |counter for water allocation object
      integer :: iwallo !              |variable to pass to wallo_control
      integer :: i_count !rtb gwflow
      integer :: i_mfl !rtb gwflow    |counter
      integer :: i_chan !rtb gwflow    |counter
      integer :: iob_chan !rtb gwflow    |ob index for channel
      real :: sumflo
      integer :: ic_walk !swatplus_perf: serial-walk index (module icmd is set inside command_object)
      integer :: lev !swatplus_perf: wavefront level
      integer :: k !swatplus_perf: index within a wave
      logical :: use_wave !swatplus_perf: drive HRU land phase wave-by-wave
      logical :: use_objwave !swatplus_perf Phase C: full-DAG wave over ALL objects
      logical, save :: routing_serial = .false.       !swatplus_perf: SWATPLUS_ROUTING_SERIAL=1 -> byte-identical mode
      logical, save :: routing_serial_init = .false.  !swatplus_perf: env checked once
      character(len=8) :: routing_serial_env  !swatplus_perf: env value
      integer :: n_threads !swatplus_perf: OpenMP team size (1 if built/run serial)
      integer :: lev_end !swatplus_perf: end (exclusive) of a fused narrow-level run
      integer :: lv2 !swatplus_perf: inner level index within a fused narrow run
      integer, parameter :: narrow_thr = 1 !swatplus_perf: fuse levels with <= this many objects (width-1 main stem: no parallelism to lose)
      external :: command_object
      interface
        subroutine command_phase (iphase)
          integer, intent(in) :: iphase
        end subroutine command_phase
      end interface

      icmd = sp_ob1%objs
      wallo(:)%trn_cur = 1
      if (allocated(res_ob)) res_ob(:)%wallo_call = 0

      !! swatplus_perf: per-object body moved to reentrant command_object(ic).
      !! Walk drives it serially here; the parallel HRU wavefront (added next)
      !! calls the same routine. ob(icmd)%cmd_next uses the module icmd, which
      !! command_object may advance for gwflow sub-objects (preserves old behavior).
      !! swatplus_perf: build the wavefront index once (topological levels).
      if (.not. hru_wave_ready) call command_wave_build

      !! swatplus_perf Phase C FULL-DAG wavefront: process ALL command objects level by
      !! level. Same-level objects (HRUs, channels, reservoirs, routing units) are mutually
      !! independent -> run concurrently; level L+1 waits for level L (downstream needs
      !! upstream). Requires every control routine reentrant. Used only when no water/
      !! manure allocation and no gwflow (those carry interleaved/advancing global state).
      !! swatplus_perf: at ONE thread (or a non-OpenMP build) use the ORIGINAL cmd_next
      !! serial walk, NOT the wavefront. The wavefront reorders inflow summation (level
      !! order vs cmd_next), which is byte-equivalent only up to floating-point round-off;
      !! gating it on n_threads>=2 makes single-thread output bit-identical to the stock
      !! production engine, while >=2 threads get the parallel wave. The `!$` sentinel
      !! leaves n_threads=1 when OpenMP is disabled.
      n_threads = 1
!$    n_threads = omp_get_max_threads()

      use_objwave = (n_threads > 1 .and. hru_wave_ready .and. obj_nwave > 0 .and.          &
                     db_mx%wallo_db == 0 .and. db_mx%mallo_db == 0 .and. bsn_cc%gwflow == 0)

      !! swatplus_perf: SWATPLUS_ROUTING_SERIAL=1 forces the byte-identical configuration --
      !! HRU land phase parallel, channel routing serial (command order). Use this when in-stream
      !! water quality must be thread-count invariant; ifx places the hydrograph derived-type
      !! temporaries in shared static storage, which races only in the parallel routing phase.
      !! Checked once on the first command() call (cheap; routing_serial_init defaults .false.).
      if (.not. routing_serial_init) then
        call get_environment_variable ("SWATPLUS_ROUTING_SERIAL", routing_serial_env)
        routing_serial = (trim(routing_serial_env) == "1")
        routing_serial_init = .true.
      end if
      if (routing_serial) use_objwave = .false.

      if (mf6_sameday_two_phase()) then
        !! Q1167 (same-day SWAT+ and MODFLOW 6): the day's objects in two phases, each in command order. Phase 1 runs every
        !! object that no coupled channel feeds; between the phases the coupler solves MODFLOW 6 for THIS day (or, with the
        !! lagged exchange of the identity arms, does nothing or runs discarded trials); phase 2 runs the coupled channels
        !! and everything downstream of one. The mode is refused at start with more than one thread, water or manure
        !! allocation, or gwflow, so the walk below is the serial walk of the last branch, split in two.
        call command_phase (1)
        call mf6_sameday_between (command_phase)
        call command_phase (2)
      else if (use_objwave) then
        !! swatplus_perf: ONE parallel region for the whole day, not one per level.
        !! The team is forked once; each WIDE level is an !$omp do whose implicit barrier
        !! enforces level-ordering (downstream waits for upstream). This removes the
        !! 265-levels x 365-days fork/join overhead that made the deep, width-1
        !! main-stem levels dominate at 8 threads.
        !!
        !! Narrow-level fusion: with the channel compute now cheap (ch_temp fix), the cost
        !! left is barrier spin — the deep main stem is a chain of width-1 levels, one
        !! barrier each. A run of consecutive narrow (<= narrow_thr objects) levels carries
        !! no parallelism to exploit, so we run it serially on the master thread in level
        !! order (dependencies preserved) under a SINGLE barrier, instead of one barrier per
        !! level. All threads compute the same lev/lev_end from the shared counts, so they
        !! encounter the same worksharing/barrier sequence. Output is identical (same objects,
        !! same level order; per-object work is independent of which thread runs it).
        !$omp parallel default(shared) private(k, lev, lev_end, lv2)
        lev = 1
        do while (lev <= obj_nwave)
          if (obj_wave_cnt(lev) > narrow_thr .and. .not. lev_is_hru(lev)) then
            !$omp do schedule(static)
            do k = 1, obj_wave_cnt(lev)
              call command_object (obj_wave_obj(lev, k))
            end do
            !$omp end do
            lev = lev + 1
          else if (obj_wave_cnt(lev) > narrow_thr) then
            !! ISOLATION EXPERIMENT (SWATPLUS_HRU_SERIAL=1): run levels that contain any
            !! HRU on the master thread only, while non-HRU levels stay parallel. This
            !! fills the one untested cell of the 2x2 -- HRU serial + routing parallel.
            !! Motivation: the shipped mode (HRU parallel + routing SERIAL) reproduces
            !! serial exactly, the full wavefront does not, and on the failing basin
            !! level 1 co-schedules all 11282 HRUs with 1418 non-HRU objects. If routing
            !! parallelism alone is clean, the fault is the HRU/routing OVERLAP, not the
            !! wavefront; if it is dirty, the fault is inside routing.
            !$omp master
            do k = 1, obj_wave_cnt(lev)
              call command_object (obj_wave_obj(lev, k))
            end do
            !$omp end master
            !$omp barrier
            lev = lev + 1
          else
            !! extent of the consecutive narrow run (identical on every thread)
            lev_end = lev
            do while (lev_end <= obj_nwave)
              if (obj_wave_cnt(lev_end) > narrow_thr) exit
              lev_end = lev_end + 1
            end do
            !$omp master
            do lv2 = lev, lev_end - 1
              do k = 1, obj_wave_cnt(lv2)
                call command_object (obj_wave_obj(lv2, k))
              end do
            end do
            !$omp end master
            !$omp barrier
            lev = lev_end
          end if
        end do
        !$omp end parallel
      else
        !! Fallback: HRU land phase wave (parallel) + serial routing walk. Handles
        !! wallo/mallo/gwflow models, which the full-DAG wave cannot reorder safely.
        use_wave = (n_threads > 1 .and. hru_wave_ready .and. hru_nwave > 0 .and.  &
                    db_mx%wallo_db == 0 .and. db_mx%mallo_db == 0)
        if (use_wave) then
          !$omp parallel default(shared) private(k, lev)
          do lev = 1, hru_nwave
            !$omp do schedule(static)
            do k = 1, hru_wave_cnt(lev)
              call command_object (hru_wave_obj(lev, k))
            end do
            !$omp end do
          end do
          !$omp end parallel
        end if
        ic_walk = sp_ob1%objs
        do while (ic_walk /= 0)
          if (use_wave .and. ob(ic_walk)%typ == "hru") then
            ic_walk = ob(ic_walk)%cmd_next          ! HRU already done in the wave pre-pass
          else
            call command_object (ic_walk)
            ic_walk = ob(icmd)%cmd_next             ! module icmd may be gwflow-advanced
          end if
        end do
      end if

      !! write object output for entire simulation (fort-leak-fix: no NetCDF backend)
      if (pco%cdfout /= "y") call obj_output

      !! Q1137: keep each driven channel's inflows of the day for the SFR drive (no-op unless mf6_drive.map is present). MF6 is
      !! stepped only after command returns, and hydin_output (in the print block below) adds ob%hin_d to the month and ZEROES
      !! it. The capture stands ABOVE the print gate: inside it, a year that print.prt skips (nyskip) made no capture, so the
      !! lagged drive stopped on its first day ("no inflow capture for this coupled day") and the same-day mode's count of
      !! differing inflow values compared the last trial with the inflows of the pass before it. ob%hin_d is set by
      !! command_object for every object on every day, printed or not.
      call mf6_drive_capture

      !! print all output files
      if (time%yrs > pco%nyskip) then
      
        !! print water allocation output
        do iwro =1, db_mx%wallo_db
          call wallo_allo_output (iwro)
          call wallo_trn_output (iwro)
          call wallo_treat_output (iwro)
          call wallo_use_output (iwro)
          !call wallo_osrc_output (iwro)
          !call wallo_odmd_output (iwro)
        end do
        
        !! print manure allocation output
        do iwro =1, db_mx%mallo_db
          call manure_source_output (iwro)
          call manure_demand_output (iwro)
        end do
        
        do isd = 1, sp_ob%hru_lte
          call hru_lte_output (isd)
        end do
        
        do ihru = 1, sp_ob%hru
          call hru_output (ihru)
          call hru_carbon_output (ihru)
          if (hru(ihru)%dbs%surf_stor > 0) then
            call wetland_output(ihru)
            if (cs_db%num_salts > 0) then !rtb salt
              call wet_salt_output(ihru)
            endif
            if (cs_db%num_cs > 0) then !rtb cs
              call wet_cs_output(ihru)
            endif
          end if
          if (cs_db%num_tot > 0) then 
            call hru_pesticide_output (ihru)
            call hru_pathogen_output (ihru)
          end if
          if (cs_db%num_salts > 0) then !rtb salt
            call hru_salt_output(ihru)
          endif
          if (cs_db%num_cs > 0) then !rtb cs
            call hru_cs_output(ihru)
          endif
          !sum annual for SWIFT input
          if (bsn_cc%swift_out == 1) then
            icmd = hru(ihru)%obj_no
            do ihyd = 1, 5
              ob(icmd)%hd_aa(ihyd) = ob(icmd)%hd_aa(ihyd) + ob(icmd)%hd(ihyd)
            end do
          end if
                         
          !! dispatch soil_nutcarb_write whenever any of the 6 nutcarb-controlled families is on for this timestep.
          !! Per-family gating happens inside each cb_*_emit subroutine in soil_nutcarb_write.
          if (pco%cb_lyr_hru%d == "y" .or. pco%cb_cpool_hru%d == "y" .or. pco%cb_npool_hru%d == "y" .or. &
              pco%cb_plt_hru%d == "y" .or. pco%cb_flux_hru%d == "y" .or. pco%cb_snap_hru%d == "y") &
            call soil_nutcarb_write(" d")
          if (time%end_mo == 1 .and. (pco%cb_lyr_hru%m == "y" .or. pco%cb_cpool_hru%m == "y" .or. pco%cb_npool_hru%m == "y" .or. &
              pco%cb_plt_hru%m == "y" .or. pco%cb_flux_hru%m == "y" .or. pco%cb_snap_hru%m == "y")) &
            call soil_nutcarb_write(" m")
          if (time%end_yr == 1 .and. (pco%cb_lyr_hru%y == "y" .or. pco%cb_cpool_hru%y == "y" .or. pco%cb_npool_hru%y == "y" .or. &
              pco%cb_plt_hru%y == "y" .or. pco%cb_flux_hru%y == "y" .or. pco%cb_snap_hru%y == "y")) &
            call soil_nutcarb_write(" y")
          if (time%end_sim == 1 .and. (pco%cb_lyr_hru%a == "y" .or. pco%cb_cpool_hru%a == "y" .or. pco%cb_npool_hru%a == "y" .or. &
              pco%cb_plt_hru%a == "y" .or. pco%cb_flux_hru%a == "y" .or. pco%cb_snap_hru%a == "y")) &
            call soil_nutcarb_write(" a")

          if (bsn_cc%cswat == 2) then
            if (pco%cb_drv_hru%d == "y" .or. pco%cb_dyn_hru%d == "y") call soil_carbvar_write(" d")
            if (time%end_mo == 1 .and. (pco%cb_drv_hru%m == "y" .or. pco%cb_dyn_hru%m == "y")) call soil_carbvar_write(" m")
            if (time%end_yr == 1 .and. (pco%cb_drv_hru%y == "y" .or. pco%cb_dyn_hru%y == "y")) call soil_carbvar_write(" y")
            if (time%end_sim == 1 .and. (pco%cb_drv_hru%a == "y" .or. pco%cb_dyn_hru%a == "y")) call soil_carbvar_write(" a")
          endif

        end do      ! hru loop

        !! legacy CSU carbon outputs, gated by the hru_cb row in print.prt
        !! will be removed in revision 63.
        !! soil_nutcarb_write_legacy iterates all HRUs internally, so it must be
        !! called once per output event here, not once per hru inside the loop above
        !! (that duplicated every row sp_ob%hru times).
        if (pco%cb_hru%d == "y") call soil_nutcarb_write_legacy(" d")
        if (pco%cb_hru%d == "l") call soil_nutcarb_write_legacy("dl")
        if (pco%cb_hru%m == "y" .and. time%end_mo == 1) call soil_nutcarb_write_legacy(" m")
        if (pco%cb_hru%m == "l" .and. time%end_mo == 1) call soil_nutcarb_write_legacy("ml")
        if (pco%cb_hru%y == "y" .and. time%end_yr == 1) call soil_nutcarb_write_legacy(" y")
        if (pco%cb_hru%y == "l" .and. time%end_yr == 1) call soil_nutcarb_write_legacy("yl")

        !! legacy CSU carbon variable outputs, gated by the hru_cb_vars row in print.prt
        !! same iterates-all-hrus-internally reasoning as above.
        if (bsn_cc%cswat == 2) then
          if (pco%cb_vars_hru%d == "y") call soil_carbvar_write_legacy(" d")
          if (pco%cb_vars_hru%d == "l") call soil_carbvar_write_legacy("dl")
          if (pco%cb_vars_hru%m == "y" .and. time%end_mo == 1) call soil_carbvar_write_legacy(" m")
          if (pco%cb_vars_hru%m == "l" .and. time%end_mo == 1) call soil_carbvar_write_legacy("ml")
          if (pco%cb_vars_hru%y == "y" .and. time%end_yr == 1) call soil_carbvar_write_legacy(" y")
          if (pco%cb_vars_hru%y == "l" .and. time%end_yr == 1) call soil_carbvar_write_legacy("yl")
        endif


        !! swatplus_perf: netcdf (hru flush)
        if (pco%cdfout == "y") then
          call nc_flush_daily_hru()
          if (time%end_mo == 1) call nc_flush_monthly_hru()
          if (time%end_yr == 1) call nc_flush_yearly_hru()
          if (time%end_sim == 1) call nc_flush_aa_hru()
        end if
        do iaq = 1, sp_ob%aqu
          call aquifer_output (iaq)
          if (cs_db%num_salts > 0) then !rtb salt
            call aqu_salt_output (iaq)
          endif
          if (cs_db%num_cs > 0) then !rtb cs
            call aqu_cs_output(iaq)
          endif  
          if (cs_db%num_tot > 0) then 
            call aqu_pesticide_output (iaq)
          end if       
        end do
        
        do jrch = 1, sp_ob%chan
          call channel_output (jrch)
        end do
                
        do jrch = 1, sp_ob%chandeg
          call sd_chanmorph_output (jrch)
          call sd_chanbud_output (jrch)
          call sd_channel_output (jrch)
          if (cs_db%num_tot > 0) then
            call cha_pesticide_output (jrch)
            !call ch_pathogen_output (jrch)
          end if
          if (npfas > 0) call cha_pfas_output (jrch)
          if (cs_db%num_salts > 0) then !rtb salt
            call ch_salt_output (jrch)
          endif
          if (cs_db%num_cs > 0) then
            call ch_cs_output (jrch) !rtb cs
          endif
        end do
        if(cs_db%num_cs > 0) then
          call cs_str_output !rtb cs
        endif
        

        do j = 1, sp_ob%res
          call reservoir_output(j)
         if (cs_db%num_tot > 0) then 
            call res_pesticide_output (j)
            if (cs_db%num_salts > 0) then !rtb salt
              call res_salt_output (j)
            endif
            if (cs_db%num_cs > 0) then !rtb cs
              call res_cs_output (j)
            endif
            !call res_pathogen_output (j)
          end if       
        end do 
        
        do j = 1, sp_ob%ru
          call ru_output(j)
          if(cs_db%num_salts > 0) then !rtb salt
            call ru_salt_output(j)
          endif
          if(cs_db%num_cs > 0) then !rtb cs
            call ru_cs_output(j)
          endif
        end do
        
        do j = 1, sp_ob%recall
          call recall_output (j)
        end do

        call hydin_output   !if all output is no, then don"t call
        !call hcsin_output  gives allocate error
        if (sp_ob%chandeg > 0 .and. cs_db%num_pests > 0) call basin_ch_pest_output  
        if (sp_ob%res > 0 .and. cs_db%num_pests > 0) call basin_res_pest_output     
        if (sp_ob%hru > 0 .and. cs_db%num_pests > 0) call basin_ls_pest_output
        if (sp_ob%aqu > 0 .and. cs_db%num_pests > 0) call basin_aqu_pest_output
        if (db_mx%lsu_elem > 0) call basin_output
        if (db_mx%lsu_out > 0) call lsu_output
        if (db_mx%lsu_out > 0) call lsu_carbon_output  !! LSU-level carbon output
        if (db_mx%aqu_elem > 0) call basin_aquifer_output
        !if (sp_ob%aqu > 0) call basin_aquifer_output !rtb - otherwise, aquifer output is not called
        if (sp_ob%res > 0) call basin_reservoir_output
        if (sp_ob%chan > 0) call basin_channel_output
        if (sp_ob%chandeg > 0) call basin_chanmorph_output
        if (sp_ob%chandeg > 0) call basin_chanbud_output
        if (sp_ob%chandeg > 0) call basin_sdchannel_output
        if (sp_ob%recall > 0) call basin_recall_output
        !call soil_nutcarb_output
        !call lsreg_output
        !call region_aquifer_output
        !call region_reservoir_output
        !call region_channel_output
        !call region_recall_output
        
        if(cs_db%num_salts > 0) call salt_balance !rtb salt
        if(cs_db%num_cs > 0) call cs_balance !rtb cs
        
        !! swatplus_perf: netcdf (non-hru flush)
        if (pco%cdfout == "y") then
          call nc_flush_daily_basin()
          call nc_flush_daily_lsu()
          call nc_flush_daily_aqu()
          call nc_flush_daily_sd()
          call nc_flush_daily_channel()
          if (time%end_mo == 1) then
            call nc_flush_monthly_basin()
            call nc_flush_monthly_lsu()
            call nc_flush_monthly_aqu()
            call nc_flush_monthly_sd()
            call nc_flush_monthly_channel()
          end if
          if (time%end_yr == 1) then
            call nc_flush_yearly_basin()
            call nc_flush_yearly_lsu()
            call nc_flush_yearly_aqu()
            call nc_flush_yearly_sd()
            call nc_flush_yearly_channel()
          end if
          if (time%end_sim == 1) then
            call nc_flush_aa_basin()
            call nc_flush_aa_lsu()
            call nc_flush_aa_aqu()
            call nc_flush_aa_sd()
            call nc_flush_aa_channel()
          end if
        end if
      end if

      gw_daycount = gw_daycount + 1
      
      !rtb hydrograph separation
      !write out hydrograph components for all channels
      if (bsn_cc%gwflow == 1) then
      do i_chan=1,sp_ob%chandeg
        if(hydsep_flag(i_chan) == 1) then
          iob_chan = sp_ob1%chandeg + i_chan - 1
          write(out_hyd_sep,8102) time%day,time%mo,time%day_mo,time%yrc, &
            i_chan,ob(iob_chan)%gis_id,ob(iob_chan)%name, &
            (hyd_sep_array(i_chan,i_count),i_count=1,7)
        endif
      enddo
      endif
      !zero out arrays for next day
      icmd = sp_ob1%objs
      do while (icmd /= 0)
        ob(icmd)%hdsep%flo_surq = 0.
        ob(icmd)%hdsep%flo_latq = 0.
        ob(icmd)%hdsep%flo_gwsw = 0.
        ob(icmd)%hdsep%flo_swgw = 0.
        ob(icmd)%hdsep%flo_satex = 0.
        ob(icmd)%hdsep%flo_satexsw = 0.
        ob(icmd)%hdsep%flo_tile = 0.
        ob(icmd)%hdsep_in%flo_surq = 0.
        ob(icmd)%hdsep_in%flo_latq = 0.
        ob(icmd)%hdsep_in%flo_gwsw = 0.
        ob(icmd)%hdsep_in%flo_swgw = 0.
        ob(icmd)%hdsep_in%flo_satex = 0.
        ob(icmd)%hdsep_in%flo_satexsw = 0.
        ob(icmd)%hdsep_in%flo_tile = 0.  
        icmd = ob(icmd)%cmd_next
      enddo
      
102   format(i6,11x,i3,8x,i5,5x,1000(f16.4))
103   format(4i6,2i8,2x,a,35f12.3)
8102  format(4i6,2i8,a18,7e13.4)      

      return
      end subroutine command
