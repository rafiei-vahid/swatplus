      module mf6_coupler
      !! ------------------------------------------------------------------
      !!  SWAT+ <-> MODFLOW 6 daily two-way coupler (BMI / libmf6.so).
      !!
      !!  Design (see vadose-zone-coupling-gap memory + paper plan):
      !!    - GWF (flow) is stepped DAILY in lockstep with the SWAT+ day loop
      !!      (water table / recharge / baseflow are fast and matter daily).
      !!    - GWT (PFAS transport), when the simulation holds a GWT model, is
      !!      solved in the SAME daily MF6 step as flow (do_time_step solves
      !!      every model of mfsim.nam). There is no coarser transport cadence:
      !!      gwt_cadence below is read and printed and steps nothing.
      !!
      !!  Activation: presence of "mf6.con" in the SWAT+ TxtInOut.  This keeps
      !!  the engine backward compatible (bsn_cc is read as one record, so a
      !!  new flag there would break every existing codes.bsn).
      !!
      !!  mf6.con format (free, '!' comments ignored):
      !!    line 1: workspace        relative dir holding mfsim.nam (e.g. ./mf6)
      !!    line 2: gwf_cadence      flow step interval, days     (default 1)
      !!    line 3: gwt_cadence      read and printed only; steps nothing
      !!    line 4: lib path         libmf6.so (default below)    (optional)
      !!
      !!  IMPORTANT -- why dlopen() and not link-time -lmf6:
      !!    libmf6.so statically embeds the Intel Fortran runtime, exporting
      !!    for__* symbols (for__file_info_hash_table, for__aio_global_mutex,
      !!    ...).  Link-time loading puts those in the GLOBAL symbol scope where
      !!    they INTERPOSE the engine's own Fortran I/O runtime -> SWAT+ file
      !!    buffers get freed by the wrong runtime copy -> munmap_chunk crash
      !!    during climate-file reading.  We therefore dlopen libmf6.so with
      !!    RTLD_LOCAL so its runtime stays private and never interposes.
      !! ------------------------------------------------------------------
      use iso_c_binding
      implicit none

      private
      public :: mf6_coupler_init, mf6_coupler_step, mf6_coupler_finalize
      public :: mf6_active, mf6_baseflow_active, mf6_channel_baseflow
      public :: mf6_pfas_disch_active, mf6_channel_pfas, mf6_pfas_compound, mf6_note_pfas_entered
      public :: mf6_withhold_aquifer, mf6_note_unmet
      public :: mf6_channel_mapped
      public :: mf6_drive_capture
      public :: mf6_sameday_two_phase, mf6_sameday_phase2, mf6_sameday_between
      public :: mf6_channel_exchange, mf6_sameday_exchange
      public :: mf6_drain_active, mf6_drain_channel, mf6_drain_waterbody

      logical :: mf6_active = .false.    !! set .true. once MF6 is initialized
      character(len=256) :: mf6_ws = "." !! MF6 workspace (relative to TxtInOut)
      character(len=512) :: mf6_lib = "/data/SWATGenXApp/codes/bin/libmf6.so"
      integer :: gwf_cadence = 1         !! flow step interval (days)
      integer :: gwt_cadence = 30        !! read and printed only: transport steps with flow
      integer :: mf6_daycount = 0        !! engine days since coupling start
      real(c_double) :: mf6_tend = 0.0_c_double  !! MF6 end time (days)

      !! ---- dlopen/dlsym (resolve libmf6.so BMI entry points privately) ----
      integer(c_int), parameter :: RTLD_NOW_LOCAL = 2   !! RTLD_NOW(2)|RTLD_LOCAL(0)
      type(c_ptr) :: mf6_handle = c_null_ptr

      interface
        function c_dlopen(filename, mode) bind(c, name="dlopen") result(h)
          import :: c_char, c_int, c_ptr
          character(kind=c_char), intent(in) :: filename(*)
          integer(c_int), value :: mode
          type(c_ptr) :: h
        end function
        function c_dlsym(handle, symbol) bind(c, name="dlsym") result(p)
          import :: c_char, c_ptr, c_funptr
          type(c_ptr), value :: handle
          character(kind=c_char), intent(in) :: symbol(*)
          type(c_funptr) :: p
        end function
        function c_dlclose(handle) bind(c, name="dlclose") result(s)
          import :: c_ptr, c_int
          type(c_ptr), value :: handle
          integer(c_int) :: s
        end function
      end interface

      !! ---- BMI function signatures (C, return int) ------------------------
      abstract interface
        integer(c_int) function bmi_noarg() bind(c)
          import :: c_int
        end function
        integer(c_int) function bmi_dbl(t) bind(c)
          import :: c_int, c_double
          real(c_double), intent(inout) :: t
        end function
        integer(c_int) function bmi_dt(dt) bind(c)   !! prepare_time_step(dt)
          import :: c_int, c_double
          real(c_double), intent(in) :: dt
        end function
        integer(c_int) function bmi_getptr(addr, ptr) bind(c)
          import :: c_int, c_char, c_ptr
          character(kind=c_char), intent(in) :: addr(*)
          type(c_ptr), intent(inout) :: ptr
        end function
        !! Q1167: XMI's solve-level entry points. MF6 declares every one of these arguments by reference.
        integer(c_int) function bmi_cnt(n) bind(c)   !! get_subcomponent_count(count)
          import :: c_int
          integer(c_int), intent(out) :: n
        end function
        integer(c_int) function bmi_sol(i) bind(c)   !! prepare_solve(idx), finalize_solve(idx)
          import :: c_int
          integer(c_int), intent(in) :: i
        end function
        integer(c_int) function bmi_slv(i, conv) bind(c)   !! solve(idx, has_converged)
          import :: c_int
          integer(c_int), intent(in) :: i
          integer(c_int), intent(out) :: conv
        end function
        integer(c_int) function bmi_str(s) bind(c)   !! get_version(text)
          import :: c_int, c_char
          character(kind=c_char), intent(inout) :: s(*)
        end function
        !! Q1167: the object walk of one phase, passed in by command (the coupler cannot call command's own code)
        subroutine sd_walk_if (iphase)
          integer, intent(in) :: iphase
        end subroutine
      end interface

      procedure(bmi_noarg), pointer :: p_initialize => null()
      procedure(bmi_noarg), pointer :: p_update => null()
      procedure(bmi_noarg), pointer :: p_finalize => null()
      procedure(bmi_dbl),   pointer :: p_get_current_time => null()
      procedure(bmi_dbl),   pointer :: p_get_end_time => null()
      !! XMI granular stepping (lets us inject recharge between prepare & solve)
      procedure(bmi_dt),    pointer :: p_prepare_time_step => null()
      procedure(bmi_noarg), pointer :: p_do_time_step => null()
      procedure(bmi_noarg), pointer :: p_finalize_time_step => null()
      procedure(bmi_getptr),pointer :: p_get_value_ptr_double => null()
      procedure(bmi_getptr),pointer :: p_get_value_ptr_int => null()
      !! Q1167: bound only when mf6_sameday.con is present
      procedure(bmi_cnt),   pointer :: p_get_subcomponent_count => null()
      procedure(bmi_sol),   pointer :: p_prepare_solve => null()
      procedure(bmi_slv),   pointer :: p_solve => null()
      procedure(bmi_sol),   pointer :: p_finalize_solve => null()

      !! ---- recharge down-coupling (M2): area-weighted HRU -> MF6 cell map --
      integer :: n_map = 0          !! number of (cell,hru) overlap entries
      integer :: n_rch = 0          !! size of MF6 RECHARGE array (NROW*NCOL)
      integer, allocatable :: map_idx(:)   !! 0-based RECHARGE index per entry
      integer, allocatable :: map_hru(:)   !! SWAT+ HRU id per entry
      real,    allocatable :: map_w(:)     !! overlap_area / cell_area weight
      real(c_double), pointer :: rch_arr(:) => null()  !! BMI ptr to RECHARGE
      logical :: rch_ready = .false.
      character(len=256) :: rch_addr = "MODFLOW_SFR/RCHA_0/RECHARGE"
      real(c_double) :: rch_depth_cum = 0.0_c_double   !! diagnostic (sum m/day)
      real :: rch_mult = 1.0        !! recharge multiplier (mf6.con line 4; OAT knob)

      !! ---- baseflow up-coupling (M3): MF6 SFR GWFLOW -> SWAT+ channels ----
      integer :: n_bf = 0           !! number of reach->channel links
      integer :: n_sfr = 0          !! number of SFR reaches (GWFLOW size)
      integer :: max_gis = 0        !! largest SWAT+ channel gis id in the map
      integer, allocatable :: bf_reach(:)  !! 0-based SFR reach index per link
      integer, allocatable :: bf_gis(:)    !! SWAT+ channel gis id per link
      real(c_double), pointer :: gwf_arr(:) => null()   !! BMI ptr to SFR GWFLOW
      real(c_double), allocatable :: bf_chan(:)  !! baseflow per gis id (m3/day)
      logical :: bf_ready = .false.
      logical, allocatable :: bf_mapped(:) !! (0:max_gis) Q1165: the channel gis has at least one SFR reach in the map
      character(len=256) :: gwf_addr = "MODFLOW_SFR/SFR_0/GWFLOW"
      real(c_double) :: bf_cum_gain = 0.0_c_double, bf_cum_loss = 0.0_c_double
      !! Q1130 M1: SWAT+ aquifer return NOT added to channels while coupled (MF6
      !! carries that groundwater), accumulated per receiving object (m3) so each
      !! channel writes only its own element when channels run in parallel.
      real(c_double), allocatable :: aq_withheld_ob(:)
      !! MF6-COUPLING step 4, PRINT ONLY: each channel's own part of the SFR exchange since the start (m3, by gis), kept
      !! beside aq_withheld_ob and written once by mf6_withheld_print (mf6_withheld_chan.out). Nothing reads them back.
      real(c_double), allocatable :: wp_gain(:), wp_loss(:)   !! (0:max_gis)
      !! Q1130 M2: the channel floor (sd_channel_control3) discards the part of an MF6
      !! loss that the SWAT+ channel could not supply; MF6 had already moved that water
      !! into the aquifer, so without a return it is created. It is recorded per channel
      !! gis and taken back from MF6 RECHARGE at the next MF6 step, in the columns of that
      !! channel's losing reaches, in proportion to their loss.
      real(c_double), allocatable :: unmet_chan(:)      !! (0:max_gis) unmet m3 since last step
      real(c_double), allocatable :: gwf_prev(:)        !! GWFLOW of the last pulled step
      real(c_double) :: cb_carried = 0.0_c_double, cb_unplaced = 0.0_c_double
      integer :: cb_negrch = 0                          !! column-steps with RECHARGE < 0
      integer(c_int), pointer :: cb_igwf(:) => null(), cb_nodeuser(:) => null()
      real(c_double), pointer :: cb_delr(:) => null(), cb_delc(:) => null()
      integer :: cb_nrow = 0, cb_ncol = 0
      logical :: cb_reduced = .false., cb_ready = .false.
      integer :: cb_iu = 0                              !! mf6_floor.out (day, gis, m3); NEWUNIT gives a NEGATIVE unit, 0 = not open
      !! Q1144: one coupled day may take several MF6 time steps (an ATS cut, NSTP > 1). The day's RECHARGE and SRC rates
      !! are kept from its first sub-step and re-applied to every later one; mf6_clock.out records each coupled day.
      real(c_double), allocatable :: rch_day(:), src_day(:)
      integer :: clk_iu = 0                             !! mf6_clock.out (day, t_before, t_after, nsub); NEWUNIT is NEGATIVE, 0 = not open
      integer :: clk_days = 0, clk_subdays = 0, clk_maxsub = 0

      !! ---- Q1137: SWAT+ drives SFR's inflows, so SFR and SWAT+ route the same water ----
      !! On exactly when mf6_drive.map is present. The deck is then cut at SWAT+ channel boundaries (Q1157), and the map names, for
      !! every connection the cut removed into a mapped reach: the entry reach, its source channel, a static length weight and the
      !! source channel's exit reach. Each coupled day every mapped reach takes its water from SWAT+ only: INFLOW at a channel's entry
      !! reaches = SWAT+'s inflow from each upstream channel; RUNOFF on all of its reaches = its other (lateral) inflow, split by reach
      !! LENGTH. SFR adds the day's groundwater gains itself (ob%hin_d excludes the channel's own MF6 exchange). Stock MF6 books each
      !! cut channel outlet as EXT-OUTFLOW, so SFR's budget and SFT stay closed. Design: q1137/DESIGN.txt Addenda 1-3.
      logical :: drv_ready = .false.
      real(c_double), pointer :: drv_inflow(:) => null(), drv_runoff(:) => null()
      real(c_double), pointer :: drv_length(:) => null(), drv_rain(:) => null()
      integer(c_int), pointer :: drv_ia(:) => null(), drv_ja(:) => null(), drv_idir(:) => null()
      integer, allocatable :: drv_key(:)                 !! (1:n_sfr) the reach's channel gis; -1 = unmapped (its own network)
      integer, allocatable :: drv_exit(:)                !! (1:n_sfr) the reach by which its water leaves its network (1-based)
      integer, allocatable :: drv_ptr(:), drv_reach(:)   !! each gis's reaches (1-based), CSR over gis 0..max_gis
      real(c_double), allocatable :: drv_wlen(:)         !! those reaches' LENGTH shares of their channel
      integer, allocatable :: gis_ob(:)                  !! (0:max_gis) SWAT+ object of the channel with this gis, 0 = none
      integer, allocatable :: drv_order(:)               !! driven channels, each two-exit source before its receiver where possible
      integer :: n_order = 0, n_ent = 0
      integer, allocatable :: ent_ptr(:)                 !! map entries grouped by receiving gis, CSR over gis 0..max_gis
      integer, allocatable :: ent_reach(:), ent_src(:), ent_exit(:)  !! entry reach (1-based), source gis, source exit reach (1-based)
      real(c_double), allocatable :: ent_w(:)            !! the map's static length weight within its (source, receiver) pair
      logical, allocatable :: ent_dyn(:)                 !! a two-exit entry whose source is ordered first: split by the day's water
      real(c_double), allocatable :: drv_s(:)            !! (1:n_sfr) the day's injection that drains to each exit reach
      real(c_double), allocatable :: inflow_day(:), runoff_day(:)
      integer, allocatable :: drv_inptr(:)               !! (0:max_gis+1) each driven channel's slot in drv_hin, CSR over gis
      real(c_double), allocatable :: drv_hin(:)          !! the day's inflow per source (m3), captured before hydin_output zeroes it
      integer :: drv_capday = -1                         !! the coupled day the capture belongs to
      integer :: drv_iu = 0                              !! mf6_drive.out (day, gis, volumes); NEWUNIT is NEGATIVE, 0 = not open
      real(c_double) :: drv_cum_swat = 0.0_c_double, drv_cum_in = 0.0_c_double, drv_cum_ro = 0.0_c_double
      real(c_double) :: drv_cum_tolat = 0.0_c_double, drv_cum_aqu = 0.0_c_double, drv_cum_moved = 0.0_c_double
      integer :: drv_raindays = 0, drv_fallback = 0
      logical :: drv_have_map = .false.
      character(len=200) :: drv_mode = ""               !! the run's mode line: printed once, and first in mf6_drive.out
      logical :: drv_record = .true.                     !! Q1167: .false. while the same-day loop pushes a trial's inflows
      logical :: cb_record = .true.                      !! Q1167: .false. in same-day mode, where the day's floor rows are written at day end

      !! ---- Q1158: the driven water carries SWAT+'s own PFAS into SFT ----
      !! Without this, SFT's CONCIFLW and CONCROFF stay 0 (pfas.sft has no PERIOD block; gwt-sft.f90:614-615), so every cubic
      !! metre the drive injects enters stream transport clean. Each day the capture keeps, beside each inflow's volume, its PFAS
      !! mass (compound pfas_k, kg, obcs%hcsin_d); push_drive splits that mass exactly as it splits the water, and sets each reach's
      !! concentration = mass / volume in GWT's unit (ng/L = ug/m3, so kg * 1e9 / m3; push_pfas_src uses the same unit). Mass that
      !! arrives with no water cannot be carried by a concentration: it is counted as DRY, never dropped silently.
      logical :: dpf_ready = .false.                     !! SFT bound beside the drive
      character(len=256) :: sft_path = "PFAS/SFT_0"
      real(c_double), pointer :: sft_ciflw(:) => null(), sft_croff(:) => null()   !! SFT CONCIFLW, CONCROFF (ng/L), per SFR reach
      real(c_double), allocatable :: drv_pm(:)           !! the day's PFAS per inflow source (kg), the slots of drv_hin
      real(c_double), allocatable :: drv_pq(:)           !! the volume (m3) captured with that mass, the slots of drv_hin
      real(c_double), allocatable :: dpf_min(:), dpf_mro(:)        !! (1:n_sfr) PFAS mass set as INFLOW / RUNOFF (kg)
      real(c_double), allocatable :: ciflw_day(:), croff_day(:)    !! (1:n_sfr) the day's concentrations, re-applied at sub-steps
      integer :: dpf_iu = 0                              !! mf6_drive_pfas.out (day, kg); NEWUNIT is NEGATIVE, 0 = not open
      real(c_double) :: dpf_cum_swat = 0.0_c_double, dpf_cum_set = 0.0_c_double, dpf_cum_dry = 0.0_c_double
      real(c_double) :: dpf_cum_aqu = 0.0_c_double, dpf_cum_scale = 0.0_c_double

      !! ---- Q1167 (TWO-WAY-SAME-DAY): SFR's exchange of day d is applied to the SWAT+ channels on day d ----
      !! On exactly when mf6_sameday.con is present (beside mf6_drive.map and mf6_baseflow.map); without it every line below is
      !! skipped and MF6 is stepped by do_time_step as before. With it MF6 is stepped by prepare_solve / solve / finalize_solve.
      !! exchange = sameday: command runs the objects outside D (every coupled channel and all that lies downstream), then the
      !! coupled solve (mf6_sameday_between), then the objects in D with the exchange of this day. Inside the flow solve, each
      !! outer iteration is fed the channel inflows of a TRIAL routing pass run under the exchange of the iteration before, in a
      !! forked copy of the process (module mf6_trial); the loop ends when MF6 has converged and no channel's inflow moved by more
      !! than the tolerance. exchange = lagged keeps yesterday's exchange and exists for the identity rows (I1 to I3).
      !! trial_rule = share (the default): a trial applies the share of a channel's water that SFR passed on, not SFR's
      !! exchange as a volume (mf6_channel_exchange says why); the day's last trial and the committed pass apply the volume.
      !! Design: documents/ops/two-way-same-day-2026-11-30/DESIGN.md (SWATGenX repo), sections 4 to 7 and 11.
      logical :: sd_on = .false.         !! mf6_sameday.con is present
      logical :: sd_same = .false.       !! exchange = sameday
      logical :: sd_two = .false.        !! phases = 2
      integer :: sd_trials = 0           !! exchange = lagged: discarded trials a day (row I3)
      real(c_double) :: sd_tol_rel = 1.0e-6_c_double     !! loop tolerance: this share of the channel's inflow ...
      real(c_double) :: sd_tol_abs = 1.0e-3_c_double     !! ... plus this many m3 per channel-day
      integer :: sd_cap = 400            !! most sweeps a day (also capped by the flow solution's MXITER)
      integer :: sd_mean_from = -1       !! a day's pushes after this many sweeps are means (-1 = longest chain of D + 2; 0 = never)
      logical :: sd_prop = .true.        !! trial_rule = share
      integer :: sd_trace_from = 0       !! mf6_sameday_trace.out holds rows from this sweep of a day on (0 = no such file)
      integer :: sd_trace_day = 1        !! ... and from this coupled day on
      integer :: sd_wait = 600           !! seconds the parent waits for one trial child
      character(len=16) :: sd_plant = "none"             !! a planted fault for an acceptance row's control; named in the mode line
      character(len=600) :: sd_mode = ""                 !! the mode line: printed once, and first in mf6_sameday.out
      integer :: sd_nsol = 0                             !! MF6's number of solutions
      integer, allocatable :: sd_mxiter(:)               !! each solution's cap on outer iterations (MXITER)
      logical, allocatable :: sd_in_d(:)                 !! (1:objects) the object is in D: it runs in phase 2
      integer :: sd_drop_gis = -1                        !! plant drop_channel: the coupled channel left out of D
      procedure(sd_walk_if), pointer :: sd_walk => null()
      logical :: sd_trial = .false.      !! a trial pass is running (in a child; in this process only under plant inproc_trial)
      logical :: sd_in_solve = .false.   !! the coupled solve is open: cwd is the MF6 workspace and FP halting is off
      logical :: sd_halt(5) = .false.
      character(len=256) :: sd_cwd0 = ""
      logical :: sd_day_open = .false.   !! this day's coupled solve ran (MF6 had not reached its end time)
      real(c_double), allocatable :: sd_hin_new(:)       !! inflows returned by the newest trial (the slots of drv_hin)
      real(c_double), allocatable :: sd_hin_push(:)      !! inflows last pushed to SFR
      real(c_double), allocatable :: sd_bf_old(:)        !! (0:max_gis) the exchange the next-to-last trial ran under
      !! the share rule: what the newest flow iteration says of each driven channel (m3/day)
      real(c_double), allocatable :: sd_gain(:), sd_loss(:)   !! (0:max_gis) SFR's gains and its losses in the channel's reaches
      real(c_double), allocatable :: sd_supply(:)        !! (0:max_gis) the inflow that iteration was given for the channel
      real(c_double), allocatable :: sd_share(:)         !! (0:max_gis) (supply + gains - losses) / (supply + gains), in 0..1
      logical, allocatable :: sd_shared(:)               !! (0:max_gis) sd_share is set for this channel
      logical :: sd_share_now = .false.  !! the trial being run applies the share rule (set by the parent before the fork)
      logical :: sd_d_plain = .false.    !! this day's trials apply the volume (the key, or sd_conf_max failed confirmations)
      real(c_double), allocatable :: sd_hin_keep(:)      !! a share trial's inflows, kept across its confirming trial
      !! Q1158c: the PFAS (kg) each trial's inflows carried, slot by slot, kept and pushed by the same rule as the volumes.
      !! Before Q1158c a trial child returned only its volumes, so the parent priced them at the PFAS of ITS OWN last
      !! capture, the committed pass of the day before (FINDING-SAMEDAY-PFAS-MASS.md: 5,010 kg set where SWAT+ gave 13.2).
      real(c_double), allocatable :: sd_pm_new(:), sd_pm_push(:), sd_pm_keep(:)
      real(c_double) :: sd_cum_commit_pm = 0.0_c_double  !! Q1158c: PFAS of the committed phase 2's captures, summed
      real(c_double) :: sd_cum_gap_pm = 0.0_c_double     !! Q1158f: newest trial's PFAS less the last in-loop push, summed
      real(c_double), allocatable :: sd_pchan_new(:)      !! Q1158e: the up leg's pull at the commit, held to the day's close
      logical :: sd_pchan_due = .false.                   !! Q1158e: sd_pchan_new waits to become pfas_chan
      integer :: sd_d_nconf = 0          !! confirming trials that did not pass this day
      integer, parameter :: sd_conf_max = 5
      integer :: sd_tr_iu = 0, sd_tr_rows = 0            !! mf6_sameday_trace.out and its rows so far
      integer, parameter :: sd_tr_max = 200000
      integer :: sd_iu = 0                               !! mf6_sameday.out; NEWUNIT is NEGATIVE, 0 = not open
      integer :: sd_sw_iu = 0                            !! mf6_sameday_sweeps.out (exchange sameday only), as sd_iu
      !! the day's record
      integer :: sd_d_sweeps = 0, sd_d_trials = 0, sd_d_mean = 0, sd_d_gmax = -1, sd_d_nval = 0, sd_d_ndiff = 0
      integer :: sd_d_it(2) = 0, sd_d_cv(2) = -1
      integer :: sd_d_nout = 0           !! driven channels outside the loop's tolerance at the newest test
      real(c_double) :: sd_d_dmax = 0.0_c_double
      !! the run's totals
      integer :: sd_days = 0, sd_tot_sweeps = 0, sd_max_sweeps = 0, sd_tot_trials = 0, sd_tot_ndiff = 0, sd_meandays = 0
      integer :: sd_nd = 0, sd_levels = 0
      integer(c_long_long) :: sd_tot_nval = 0
      real(c_double) :: sd_tnow = 0.0_c_double
      !! TWO-WAY-SD-NONCONV: the hold rule of the exchange loop (key hold of mf6_sameday.con). An outer iteration of the
      !! flow solution is BROKEN when its largest head change is not finite or larger in size than the model's whole
      !! vertical span (largest cell top minus smallest cell bottom over the active cells). hold healthy: after a broken
      !! iteration no exchange is pulled and no trial is run; SFR keeps the inflows it was last given and MF6 solves on
      !! alone until an iteration is not broken. hold converged: the same after every iteration that is broken or that
      !! MF6 does not flag converged. hold watch: the test and its record only. Without the key nothing here is computed
      !! or printed. Registration: documents/ops/two-way-sd-nonconv-2026-12-02/REGISTRATION.md (SWATGenX repo).
      integer :: sd_hold = 0             !! 0 off, 1 watch, 2 healthy, 3 converged
      real(c_double) :: sd_span = 0.0_c_double, sd_ztop = 0.0_c_double, sd_zbot = 0.0_c_double
      integer :: sd_h_nodes = 0, sd_h_nodesuser = 0      !! the flow model's active cells, and its cells
      integer :: sd_h_iu = 0             !! mf6_sameday_hold.out, as sd_iu
      integer :: sd_d_fed = 0            !! this day's sweeps that were fed by a trial (the mean rule counts these)
      integer :: sd_d_held = 0           !! this day's held sweeps
      !! the run's totals: broken iterations and their days; of the broken, those the loop went on from (watch) and
      !! those held; held because not converged (hold converged); days with a held sweep
      integer :: sd_h_broken = 0, sd_h_bdays = 0, sd_h_seen = 0, sd_h_held = 0, sd_h_wait = 0, sd_h_hdays = 0
      integer :: sd_h_lastb = 0, sd_h_lasth = 0
      !! MF6 coupling step 5: the cycle rule of the exchange loop (key cycle of mf6_sameday.con). On some days MODFLOW 6's
      !! own outer iteration goes back and forth between two states inside its closure, each one flagged converged; SFR's
      !! exchange then takes two values, the trial takes two values a fixed distance apart, and the loop's test can never
      !! pass. With the key, after a test that did not close the day the loop compares the newest trial T(n) with the
      !! first trials of the two tests before: BACK = T(n) is within the loop's own tolerance of T(n-2) at every driven
      !! channel; FORTH = T(n) is outside that tolerance of T(n-1) at one channel at least. A test under the mean rule,
      !! after an iteration MODFLOW 6 flagged converged, with the three trials of one kind, that is BACK and FORTH adds one
      !! to the day's run; any other test sets the run to 0. When the run reaches sd_cyc_need and the cycle's size G (the
      !! largest per-channel distance between T(n) and T(n-1)) is at or under the key's value, the day closes by cycle:
      !! the trial that applies the volume under the exchange in hand is the day's last, and the day has a row in
      !! mf6_sameday_cycle.out. Over the value the loop goes on to its cap and the stop names the cycle. Without the key
      !! nothing here is computed or printed. Registration: documents/ops/mf6-coupling-step5-2026-12-09/README.md
      !! (SWATGenX repo).
      real(c_double) :: sd_cycle = 0.0_c_double          !! the key's value, m3 per channel-day; 0 = no key
      integer, parameter :: sd_cyc_need = 8              !! tests in a row
      real(c_double), allocatable :: sd_cyc_t1(:), sd_cyc_t2(:)   !! the first trials of the test before and of the one before it
      integer :: sd_cyc_n = 0            !! this day's trials held in sd_cyc_t1 and sd_cyc_t2 (0, 1 or 2)
      integer :: sd_cyc_k1 = -1, sd_cyc_k2 = -1          !! their kinds
      integer :: sd_cyc_run = 0          !! this day's tests in a row that were BACK and FORTH
      real(c_double) :: sd_cyc_g = 0.0_c_double          !! G of the newest such test
      integer :: sd_cyc_gg = -1          !! and its channel
      integer :: sd_cyc_iu = 0           !! mf6_sameday_cycle.out, as sd_iu
      integer :: sd_cyc_days = 0         !! the run's days closed by cycle
      real(c_double) :: sd_cyc_gmax = 0.0_c_double       !! and the largest G among them
      !! MF6 coupling step 5b: a cycle of more than two states (key cycle_period of mf6_sameday.con; without the key
      !! nothing below is used and the rule above runs as it stands). The loop keeps the first trials of the 8 tests
      !! before the newest and a run for each period p from 2 to the key's value. BACK at p = T(n) is within the loop's
      !! tolerance of T(n-p) at every driven channel; FORTH at p = T(n) is outside it, at one channel at least, of one
      !! at least of the p - 1 trials before. A test under the mean rule, after an iteration MODFLOW 6 flagged converged,
      !! with the p trials before of T(n)'s kind, that is BACK and FORTH at p adds one to p's run; any other test sets
      !! p's run to 0. The period named is the smallest whose run is at sd_cyc_need or more; G is the largest
      !! per-channel distance between any two of that period's trials (the newest and the p - 1 before); at or under
      !! the cycle key's value the day closes as above. At p = 2 the test and G are the rule's above. Registration:
      !! documents/ops/mf6-coupling-step5-2026-12-09/STEP5B_REGISTRATION.md (SWATGenX repo).
      logical :: sd_cyc_per = .false.                    !! the key cycle_period was given
      integer, parameter :: sd_cyc_hmax = 8              !! the longest period, and the trials kept
      integer :: sd_cyc_pmax = 2                         !! the key's value, 2 to sd_cyc_hmax
      real(c_double), allocatable :: sd_cyc_th(:,:)      !! (value, k): the first trial of the test k tests before the newest
      integer :: sd_cyc_kh(sd_cyc_hmax) = -1             !! their kinds
      integer :: sd_cyc_nh = 0                           !! this day's trials held in sd_cyc_th
      integer :: sd_cyc_runp(2:sd_cyc_hmax) = 0          !! this day's run at each period
      integer :: sd_cyc_p = 0                            !! the period named at the newest test (0 = no run at sd_cyc_need)
      integer :: sd_cyc_days_p = 0                       !! the run's days closed at a period above 2
      !! MF6 coupling step 5c: a cycle day keeps the state of its round with the least unmet volume. U of a test is the
      !! sum over channels of what the channel floor notes (mf6_note_unmet) in the trial that applies the volume under
      !! the test's exchange; a trial's child returns it beside its inflows (the last slot of sd_tvec). From the cycle
      !! test's hit on, every test gets its U (a share test is followed by the volume trial), and the day closes at the
      !! first such test where U is at or under the loop's absolute tolerance (close 0), or where the newest p values
      !! of U are in hand and U is the least of them (close 1), p being the period named at that test. The wait cannot
      !! stop a day: at 2p tests of a wait (close 2), or with the sweep cap reached (close 3), the day closes at the
      !! test in hand, as step 5b closed it. If the cycle test stops holding, the wait ends and its values are dropped.
      !! Without the cycle key, or on a day with no hit, none of this runs. Registration:
      !! documents/ops/mf6-coupling-step5-2026-12-09/STEP5C_REGISTRATION.md (SWATGenX repo).
      real(c_double), allocatable :: sd_tvec(:)          !! a trial's return: volumes (1:n), PFAS kg (n+1:2n, Q1158c), its U (2n+1)
      real(c_double) :: sd_un_new = 0.0_c_double         !! U of the newest trial
      real(c_double) :: sd_un_trial = 0.0_c_double       !! inside a trial pass: what its channel floor has noted so far
      real(c_double) :: sd_un_h(sd_cyc_hmax) = 0.0_c_double   !! the wait's newest values of U (1 = the test in hand)
      integer :: sd_un_n = 0                             !! tests of this day's wait so far (0 = no wait)
      integer :: sd_un_iu = 0                            !! mf6_sameday_unmet.out, as sd_iu
      integer :: sd_un_lastday = 0                       !! the newest day with a test of a wait
      integer :: sd_un_days = 0                          !! the run's days with a test of a wait
      integer :: sd_un_tests = 0                         !! the run's tests of a wait
      integer :: sd_un_close(0:3) = 0                    !! the run's closes of each kind

      !! ---- PFAS down-coupling (M4b): SWAT+ leaching -> GWT SRC mass source --
      integer :: n_leach = 0        !! number of HRU->SRC-cell leaching links
      integer :: n_src = 0          !! number of SRC cells (BOUND size)
      integer :: pfas_k = 1         !! which simulated PFAS compound (PFOS) feeds GWT
      logical :: swat_pfas_on = .true.   !! Q1158b: mf6.con line 6 = 0 turns SWAT+'s PFAS into MF6 OFF (drive and leaching)
      logical :: allow_no_swat_pfas = .false.   !! Q1158d: mf6.con line 6 = 2, a named diagnostic: the drive with no SWAT+ PFAS
      integer, allocatable :: leach_src(:)  !! 0-based SRC cell index per link
      integer, allocatable :: leach_hru(:)  !! SWAT+ HRU id per link
      real,    allocatable :: leach_ov(:)   !! overlap area (ha) per link
      real(c_double), pointer :: src_arr(:) => null()   !! BMI ptr to SRC BOUND
      logical :: src_ready = .false.
      character(len=256) :: src_addr = "PFAS/SRC_PFAS/BOUND"
      real(c_double) :: pfas_src_cum = 0.0_c_double   !! cumulative ug loaded

      !! ---- PFAS up-coupling (M4c): GW-discharged PFAS -> SWAT+ channels ----
      real(c_double), pointer :: gwt_conc(:) => null()  !! BMI ptr GWT concentration (ng/L)
      integer(c_int), pointer :: igwf(:) => null()      !! BMI ptr SFR reach -> GWF node
      real(c_double), allocatable :: pfas_chan(:)       !! GW PFAS to channel (kg/day) by gis
      logical :: pdis_ready = .false.
      character(len=256) :: gwtx_addr = "PFAS/X"
      character(len=256) :: igwf_addr = "MODFLOW_SFR/SFR_0/IGWFNODE"
      real(c_double) :: pfas_disch_cum = 0.0_c_double   !! cumulative kg discharged
      real(c_double) :: pdis_last = 0.0_c_double        !! Q1158g: the last day's pull (kg); read by a SWAT+ day only when
                                                       !! SWAT+ runs a day past MF6's last (q6's fixture: 91 against 90)
      real(c_double) :: pfas_entered_cum = 0.0_c_double !! Q1158g: groundwater PFAS added to SWAT+ channels (kg)

      !! ---- drain return route (MF6-DRAIN-WATER-RETURNS-TO-SWAT) ----------------------------------------------------
      !! The water MF6's DRN package drn_0 takes from the aquifer is given to the SWAT+ channel or water body that
      !! mf6_drain.map names for each drain row, one day later. The switch is the map file's presence. Registration:
      !! SWATGenX repo documents/ops/mf6-drain-return-route-2026-12-09/README.md (sections 2 and 3, Amendments 1, 3, 4).
      !! Every counter is double precision; a year's and the run's sums are accumulated in quad, so each printed sum is
      !! the sum of the printed parts to the last digit of a double. SWAT+'s own inflow record is single precision: the
      !! receiving routine is handed the double and counted for the double, and adds it rounded to its own kind.
      integer, parameter :: drn_qp = selected_real_kind(30)
      logical :: drn_ready = .false.
      logical :: drn_nogive = .false.     !! planted fault (row PLANT, SWATGENX_MF6_DRAIN_PLANT=drain_nogive): nothing is given
      logical :: drn_rday = .false.       !! SWATGENX_MF6_DRAIN_RECV_DAY=1: mf6_drain_recv_day.out is written
      integer :: drn_n = 0                !! map rows = rows of the DRN package
      integer :: drn_ncell = 0, drn_ncol = 0, drn_nrc = 0, drn_nrw = 0   !! the header's other four numbers
      integer :: drn_nrecv = 0, drn_nch = 0, drn_nwb = 0                 !! receivers; of them channels, water bodies
      integer, allocatable :: drn_cell(:), drn_kind(:), drn_gis(:), drn_recv(:)   !! per map row (drn_recv: its receiver)
      integer, allocatable :: drn_rkind(:), drn_rgis(:)                  !! per receiver, in the order the map first names it
      integer, allocatable :: drn_ch_recv(:), drn_wb_recv(:)             !! gis -> receiver, 0 = none (0:largest gis of the kind)
      real(c_double), pointer :: drn_sim(:) => null()                    !! BMI ptr DRN_0 SIMVALS (m3/day; negative = leaves)
      integer(c_int), pointer :: drn_nodelist(:) => null()               !! BMI ptr DRN_0 NODELIST (reduced node, from 1)
      integer(c_int), pointer :: drn_nodeuser(:) => null()               !! BMI ptr DIS NODEUSER (bound only on a reduced grid)
      integer(c_int), pointer :: drn_nbound => null()                    !! BMI ptr DRN_0 NBOUND
      real(c_double), allocatable :: drn_row_day(:)                      !! a row's pull of the coupled day (m3)
      real(drn_qp), allocatable :: drn_row_yr(:)                         !! ... of the calendar year
      integer, allocatable :: drn_row_flow(:)                            !! days of the year the row flowed
      real(c_double), allocatable :: drn_r_pull(:)                       !! a receiver's pull of the coupled day
      real(c_double), allocatable :: drn_r_give(:)                       !! its pull of the day before: what it is given today
      real(c_double), allocatable :: drn_r_given(:)                      !! what its own routine took today (its own element)
      real(drn_qp), allocatable :: drn_r_pull_yr(:), drn_r_given_yr(:)
      real(drn_qp) :: drn_cum_pull = 0.0_drn_qp, drn_cum_gch = 0.0_drn_qp, drn_cum_gwb = 0.0_drn_qp
      integer :: drn_year = -1                                           !! the calendar year the yearly sums are of
      integer :: drn_iu_day = 0, drn_iu_cells = 0, drn_iu_recv = 0, drn_iu_rday = 0

      contains

      !! ================================================================
      subroutine mf6_coupler_init
      !! Detect mf6.con, dlopen libmf6.so (RTLD_LOCAL), resolve BMI entry
      !! points, initialize MF6 inside its workspace.
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
      use ifport, only : chdir          !! gfortran provides CHDIR as a GNU intrinsic
#endif
      implicit none
      integer :: iu, istat, ios, k_on
      logical :: have_con
      logical :: halt_save(5)
      character(len=256) :: cwd0
      character(len=600) :: tmp

      inquire (file="mf6.con", exist=have_con)
      if (.not. have_con) return        !! coupling not requested -> no-op
      call trace("init: mf6.con found")

      !! --- read control file ---
      open (newunit=iu, file="mf6.con", status="old", action="read")
      call read_setting(iu, mf6_ws)
      call read_int_setting(iu, gwf_cadence)
      call read_int_setting(iu, gwt_cadence)
      !! line 4 (optional): recharge multiplier (calibration / OAT sensitivity knob)
      tmp = ""
      call read_setting(iu, tmp)
      if (len_trim(tmp) > 0) then
        read (tmp,*,iostat=ios) rch_mult
        if (ios /= 0) rch_mult = 1.0
      end if
      !! line 5 (optional): libmf6.so path
      tmp = ""
      call read_setting(iu, tmp)
      if (len_trim(tmp) > 0) mf6_lib = tmp
      !! line 6 (optional, Q1158b): 1 = SWAT+'s PFAS enters MF6 (the default), 0 = OFF on both down legs: the SFT drive sets
      !! every CONCIFLW/CONCROFF to 0 and the M4b leaching source loads nothing. The water, the compound index and the
      !! groundwater-to-channel leg (pull_pfas_discharge, mf6_pfas_compound) are unchanged.
      tmp = ""
      call read_setting(iu, tmp)
      if (len_trim(tmp) > 0) then
        read (tmp,*,iostat=ios) k_on
        if (ios /= 0 .or. k_on < 0 .or. k_on > 2) &
          call coupler_fatal("mf6.con line 6 (SWAT+ PFAS into MF6) must be 0, 1 or 2: "//trim(tmp))
        swat_pfas_on = (k_on >= 1)
        allow_no_swat_pfas = (k_on == 2)     !! Q1158d: on, and a deck with no SWAT+ PFAS is run as a named diagnostic
      end if
      close (iu)
      if (gwf_cadence < 1) gwf_cadence = 1
      if (gwt_cadence < 1) gwt_cadence = gwf_cadence
      call trace("init: read mf6.con ws="//trim(mf6_ws)//" lib="//trim(mf6_lib))

      !! --- dlopen libmf6.so privately + resolve symbols ---
      mf6_handle = c_dlopen(trim(mf6_lib)//c_null_char, RTLD_NOW_LOCAL)
      if (.not. c_associated(mf6_handle)) then
        call coupler_fatal("dlopen failed for "//trim(mf6_lib))
      end if
      call trace("init: dlopen OK")
      if (.not. bind_bmi()) then
        call coupler_fatal("could not resolve BMI symbols in "//trim(mf6_lib))
      end if
      call trace("init: BMI symbols resolved")

      !! --- initialize MF6 from inside its workspace (reads mfsim.nam in CWD) ---
      istat = getcwd_safe(cwd0)
      call trace("init: cwd0="//trim(cwd0))
      istat = chdir(trim(mf6_ws))
      call trace("init: chdir to workspace done")
      if (istat /= 0) then
        call coupler_fatal("cannot chdir to workspace "//trim(mf6_ws))
      end if
      call trace("init: calling MF6 BMI initialize()...")
      call fpe_off(halt_save)        !! engine runs -fpe0; MF6 handles Inf/NaN itself
      ios = p_initialize()
      if (ios == 0) ios = ios + p_get_end_time(mf6_tend)
      call fpe_restore(halt_save)
      call trace("init: MF6 initialize returned")
      istat = chdir(trim(cwd0))

      if (ios /= 0) then
        mf6_active = .false.
        call coupler_fatal("BMI initialize failed (see the MF6 listing in the workspace)")
      end if
      mf6_active = .true.
      mf6_daycount = 0
      write (*,'(a)')      " MF6 COUPLER: active (daily SWAT+ <-> MODFLOW 6)"
      !! Q1137: the run states its SFR drive mode itself, as the coupler's first line (the switch is a file's presence)
      call drive_mode_line
      !! Q1167: and its same-day mode (the switch is the presence of mf6_sameday.con)
      call sameday_mode_line
      write (*,'(a,a)')    "   workspace   : ", trim(mf6_ws)
      write (*,'(a,i0,a,i0,a)') "   cadence     : flow=", gwf_cadence, &
                                " d, transport=", gwt_cadence, " d"
      write (*,'(a,f10.1,a)')   "   MF6 end time: ", mf6_tend, " days"

      !! --- M2: set up the HRU -> MF6 recharge down-coupling (optional) ---
      call mf6_recharge_setup
      !! --- M3: set up the MF6 SFR baseflow -> SWAT+ channel up-coupling ---
      call mf6_baseflow_setup
      !! --- M4b: set up the SWAT+ PFAS leaching -> GWT SRC mass source ---
      call mf6_pfas_src_setup
      !! --- M4c: set up the GW PFAS discharge -> SWAT+ channel up-coupling ---
      call mf6_pfas_disch_setup
      !! --- Q1137: SWAT+ drives SFR's inflows (mf6_drive.map), or check that the deck was not cut without its map ---
      call mf6_drive_setup
      !! --- Q1167: same-day mode: its named refusals, the solve-level entry points, the set D, mf6_sameday.out ---
      call sameday_setup
      !! --- drain return route: DRN_0's water -> a SWAT+ channel or water body (mf6_drain.map), or its OFF line ---
      call mf6_drain_setup
      !! --- Q1144: the per-day MF6 clock record ---
      open (newunit=clk_iu, file="mf6_clock.out", status="replace", action="write")
      write (clk_iu,'(a)') "day t_before t_after nsub   (Q1144: MF6 time at the start and end of each coupled day; MF6 time steps it took)"
      flush (clk_iu)
      end subroutine mf6_coupler_init

      !! ================================================================
      subroutine mf6_pfas_disch_setup
      !! Bind pointers to the GWT concentration (PFAS/X) and the SFR reach->GWF
      !! node map (IGWFNODE).  Reuses the M3 baseflow reach->channel map, so it
      !! needs bf_ready.  Each gaining reach discharges PFAS to its channel at
      !! rate baseflow * GW concentration.  No-op if any pointer is unavailable.
      implicit none
      integer :: ios
      type(c_ptr) :: cx, ci
      if (.not. bf_ready) then
        call trace("pfas-disch: baseflow map not ready -> PFAS up off"); return
      end if
      cx = c_null_ptr; ci = c_null_ptr
      ios = p_get_value_ptr_double(trim(gwtx_addr)//c_null_char, cx)
      if (ios /= 0 .or. .not. c_associated(cx)) then
        call trace("pfas-disch: no GWT concentration ("//trim(gwtx_addr)//")"); return
      end if
      ios = p_get_value_ptr_int(trim(igwf_addr)//c_null_char, ci)
      if (ios /= 0 .or. .not. c_associated(ci)) then
        call trace("pfas-disch: no IGWFNODE ("//trim(igwf_addr)//")"); return
      end if
      call c_f_pointer(ci, igwf, [n_sfr])
      !! GWT concentration array length is unknown a priori; use the largest
      !! node referenced by the reaches as a safe lower bound and bind generously.
      call c_f_pointer(cx, gwt_conc, [maxval(igwf)])
      allocate (pfas_chan(0:max_gis)); pfas_chan = 0.0_c_double
      pdis_ready = .true.
      write (*,'(a)') "   pfas discharge: GW concentration -> channels (PFAS up-coupling on)"
      end subroutine mf6_pfas_disch_setup

      !! ================================================================
      subroutine mf6_pfas_src_setup
      !! Read pfas_leach.map (HRU -> SRC cell, overlap ha) and bind a pointer to
      !! the GWT SRC mass-loading array (PFAS/SRC_PFAS/BOUND).  No-op if absent.
      implicit none
      integer :: iu, ios, e, sidx, hru, nleach, nsrc
      real :: ov
      logical :: have_map
      type(c_ptr) :: cptr

      inquire (file="pfas_leach.map", exist=have_map)
      if (.not. have_map) then
        call trace("pfas-src: no pfas_leach.map -> PFAS down-coupling off")
        return
      end if
      open (newunit=iu, file="pfas_leach.map", status="old", action="read")
      read (iu,*,iostat=ios) nleach, nsrc
      if (ios /= 0 .or. nleach <= 0) call coupler_fatal("pfas_leach.map header unreadable or count <= 0")
      n_leach = nleach; n_src = nsrc
      allocate (leach_src(n_leach), leach_hru(n_leach), leach_ov(n_leach))
      do e = 1, n_leach
        read (iu,*,iostat=ios) sidx, hru, ov
        if (ios /= 0) then
          call coupler_fatal("pfas_leach.map truncated (fewer rows than its header count)")
        end if
        leach_src(e) = sidx; leach_hru(e) = hru; leach_ov(e) = ov
      end do
      close (iu)

      cptr = c_null_ptr
      ios = p_get_value_ptr_double(trim(src_addr)//c_null_char, cptr)
      if (ios /= 0 .or. .not. c_associated(cptr)) then
        call coupler_fatal("cannot bind MF6 variable "//trim(src_addr))
      end if
      call c_f_pointer(cptr, src_arr, [n_src])
      src_ready = .true.
      write (*,'(a,i0,a,i0,a)') "   pfas leach map: ", n_leach, &
        " HRU-cell links onto ", n_src, " GWT source cells (SWAT+ drives PFAS)"
      end subroutine mf6_pfas_src_setup

      !! ================================================================
      subroutine mf6_recharge_setup
      !! Read mf6_recharge.map (area-weighted HRU->cell) and bind a pointer to
      !! the MF6 RECHARGE array, so each day we can overwrite recharge with the
      !! SWAT+ soil-profile percolation.  No-op (rch_ready stays .false.) if the
      !! map file is absent or the RECHARGE pointer can't be obtained -- in that
      !! case the coupler still steps MF6 on the model's own recharge.
      implicit none
      integer :: iu, ios, e, idx, hru
      integer :: nmap, nrch, ncolx, nhrux
      real :: w
      logical :: have_map
      type(c_ptr) :: cptr

      inquire (file="mf6_recharge.map", exist=have_map)
      if (.not. have_map) then
        call trace("recharge: no mf6_recharge.map -> MF6 uses its own recharge")
        return
      end if
      open (newunit=iu, file="mf6_recharge.map", status="old", action="read")
      read (iu,*,iostat=ios) nmap, nrch, ncolx, nhrux
      if (ios /= 0 .or. nmap <= 0) call coupler_fatal("mf6_recharge.map header unreadable or count <= 0")
      n_map = nmap; n_rch = nrch
      allocate (map_idx(n_map), map_hru(n_map), map_w(n_map))
      do e = 1, n_map
        read (iu,*,iostat=ios) idx, hru, w
        if (ios /= 0) then
          call coupler_fatal("mf6_recharge.map truncated (fewer rows than its header count)")
        end if
        map_idx(e) = idx; map_hru(e) = hru; map_w(e) = w
      end do
      close (iu)

      !! bind a Fortran pointer to MF6's RECHARGE array (rate, m/day)
      cptr = c_null_ptr
      ios = p_get_value_ptr_double(trim(rch_addr)//c_null_char, cptr)
      if (ios /= 0 .or. .not. c_associated(cptr)) then
        call coupler_fatal("cannot bind MF6 variable "//trim(rch_addr))
      end if
      call c_f_pointer(cptr, rch_arr, [n_rch])
      rch_ready = .true.
      write (*,'(a,i0,a,i0,a)') "   recharge map: ", n_map, &
        " HRU-cell links onto ", n_rch, " MF6 cells (SWAT+ drives recharge)"
      end subroutine mf6_recharge_setup

      !! ================================================================
      subroutine mf6_coupler_step
      !! Advance MF6 through one coupled SWAT+ day, in as many MF6 time steps as MF6's own clock takes to reach
      !! the day end (Q1144): push recharge (M2) + PFAS sources before the first step, hold them for the day,
      !! and pull baseflow + PFAS (M3) after each step, weighted by its share of the day.
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
      use ifport, only : chdir          !! gfortran provides CHDIR as a GNU intrinsic
#endif
      implicit none
      integer :: istat, ios, nsub, e
      logical :: halt_save(5)
      real(c_double) :: tnow, dt0, tprev, tday, tsub, w
      character(len=256) :: cwd0

      if (.not. mf6_active) return
      if (sd_same) then
        !! Q1167: the coupled solve of this day ran inside command, between the object phases (mf6_sameday_between)
        call sameday_close_day
        return
      end if
      mf6_daycount = mf6_daycount + 1
      if (mod(mf6_daycount, gwf_cadence) /= 0) return

      istat = getcwd_safe(cwd0)
      istat = chdir(trim(mf6_ws))
      call fpe_off(halt_save)
      ios = p_get_current_time(tnow)
      if (tnow < mf6_tend) then
        tprev = tnow                          !! MF6 time at the start of this coupled day
        !! Q1144: the coupled day ends here (or where MF6 ends, if sooner). MF6 is stepped until its OWN clock reaches it:
        !! an ATS cut or NSTP > 1 gives the day several MF6 time steps. One step per day left MF6 up to 26 periods behind
        !! SWAT+ with rc 0 (Q1040(b) OAT, Q1130 R7b-1); Q1040(c) stopped such a run at its first cut instead.
        tday = min(tprev + real(gwf_cadence, c_double), mf6_tend)
        nsub = 0
        do
          nsub = nsub + 1
          tsub = tnow
          !! granular step so we can inject recharge between prepare and solve
          dt0 = 0.0_c_double
          ios = p_prepare_time_step(dt0)        !! rp: MF6 (re)loads recharge + sources
          if (nsub == 1) then
            if (rch_ready) call push_recharge     !! overwrite recharge with SWAT+ percolation
            if (bf_ready) call carry_back_unmet   !! Q1130 M2: take back what the channel floor discarded
            if (src_ready) call push_pfas_src     !! overwrite GWT source with SWAT+ PFAS leaching
            if (drv_ready) call push_drive(.true.)  !! Q1137: SWAT+'s inflows of this day become SFR's INFLOW and RUNOFF
            !! Q1144: keep the day's rates, so each later sub-step of this day carries the same ones
            if (rch_ready) then
              if (.not. allocated(rch_day)) allocate (rch_day(n_rch))
              rch_day(:) = rch_arr(1:n_rch)
            end if
            if (src_ready) then
              if (.not. allocated(src_day)) allocate (src_day(n_src))
              src_day(:) = src_arr(1:n_src)
            end if
          else
            !! Q1144: MF6 may have reloaded its own recharge/sources at a period start; the day's rates go back in
            if (rch_ready) rch_arr(1:n_rch) = rch_day(:)
            if (src_ready) src_arr(1:n_src) = src_day(:)
            if (drv_ready) call push_drive(.false.)
          end if
          if (sd_on) then
            !! Q1167: the same step by prepare_solve / solve / finalize_solve; a solution that does not converge is a named stop
            call xmi_step_solutions
          else
            ios = p_do_time_step()
            if (ios /= 0) then
              write (*,*) "MF6 COUPLER: do_time_step failed day ", mf6_daycount, " status ", ios
              call coupler_fatal("MF6 do_time_step failed on a coupled day")
            end if
          end if
          ios = p_finalize_time_step()
          if (ios /= 0) then
            !! Q1040(c): MF6 reports non-convergence here, not at do_time_step. Discarding it let a diverged
            !! run print a full summary with rc 0 (Q1040(b) OAT: 6 of 13 gfortran cases).
            write (*,*) "MF6 COUPLER: finalize_time_step failed day ", mf6_daycount, " status ", ios
            call coupler_fatal("MF6 finalize_time_step failed on a coupled day (MF6 did not converge; see mfsim.lst)")
          end if
          ios = p_get_current_time(tnow)
          if (.not. (tnow > tsub)) call clock_stop(tprev, tnow, tday, nsub, &
            "MF6 clock did not advance within a coupled day")
          if (tnow > tday + 1.0e-6_c_double) call clock_stop(tprev, tnow, tday, nsub, &
            "MF6 clock overshot the SWAT+ day end (an MF6 time step is longer than the coupling step)")
          if (sd_on .and. tnow < tday - 1.0e-6_c_double) call clock_stop(tprev, tnow, tday, nsub, &
            "same-day stepping: MF6 took a time step shorter than the coupled day (NSTP above 1 and ATS are refused)")
          if (drn_ready) call pull_drain(tnow - tsub)   !! drain return: this step's drain flow, by the step's length in days
          if (nsub == 1 .and. tnow >= tday - 1.0e-6_c_double) then
            !! the whole day in ONE MF6 step: the pulls are today's, unchanged
            if (bf_ready) call pull_baseflow      !! aggregate MF6 SFR baseflow -> channels
            if (pdis_ready) call pull_pfas_discharge  !! GW PFAS discharge -> channels
            exit
          end if
          !! Q1144: a sub-step; its pulls count with its share of the day
          w = (tnow - tsub) / (tday - tprev)
          if (bf_ready) call pull_baseflow_part(w, nsub == 1)
          if (pdis_ready) call pull_pfas_discharge_part(w, nsub == 1)
          if (tnow >= tday - 1.0e-6_c_double) then
            if (pdis_ready) then
              do e = 0, max_gis
                pfas_disch_cum = pfas_disch_cum + pfas_chan(e)
              end do
              pdis_last = sum(pfas_chan)
            end if
            exit
          end if
          if (nsub >= 10000) call clock_stop(tprev, tnow, tday, nsub, &
            "MF6 clock cannot reach the SWAT+ day end (more than 10000 sub-steps)")
        end do
        clk_days = clk_days + 1
        if (nsub > 1) clk_subdays = clk_subdays + 1
        clk_maxsub = max(clk_maxsub, nsub)
        if (clk_iu /= 0) then
          write (clk_iu,'(i0,1x,f18.8,1x,f18.8,1x,i0)') mf6_daycount, tprev, tnow, nsub
          flush (clk_iu)
        end if
        if (sd_on) call sd_write_row          !! Q1167: the day's record (lagged exchange: no sweeps)
      end if
      call fpe_restore(halt_save)
      istat = chdir(trim(cwd0))

      if (drn_ready) call drain_close_day     !! drain return: the day's row; today's pull is given tomorrow
      call year_line(tnow)
      end subroutine mf6_coupler_step

      !! ================================================================
      subroutine year_line(tnow)
      !! the coupler's progress lines, once every 365 coupled days
      implicit none
      real(c_double), intent(in) :: tnow
      if (mod(mf6_daycount, 365) == 0) then
        write (*,'(a,i0,a,f9.1)') " MF6 COUPLER: engine day ", mf6_daycount, &
          "  MF6 t(d)=", tnow
        if (rch_ready) write (*,'(a,es11.3)') &
          "   cum recharge depth (m) = ", rch_depth_cum
        if (bf_ready) write (*,'(a,es11.3,a,es11.3,a)') &
          "   cum SFR exchange: gaining ", bf_cum_gain, "  losing ", bf_cum_loss, " (m3)"
        if (src_ready) write (*,'(a,es11.3,a)') &
          "   cum PFAS loaded to aquifer = ", pfas_src_cum, " (ug)"
        if (pdis_ready) write (*,'(a,es11.3,a)') &
          "   cum PFAS discharged to streams = ", pfas_disch_cum, " (kg)"
        if (drn_ready) write (*,'(a,es16.8,a,es16.8,a,es16.8,a,es16.8,a)') &
          "   cum drain return: pulled ", real(drn_cum_pull, c_double), "  given to channels ", real(drn_cum_gch, c_double), &
          "  to water bodies ", real(drn_cum_gwb, c_double), "  pending ", sum(drn_r_give), " (m3)"
      end if
      end subroutine year_line

      !! ================================================================
      subroutine push_recharge
      !! Overwrite MF6 RECHARGE (rate, m/day) with area-weighted SWAT+ soil-
      !! profile percolation sepbtm (mm/day):
      !!   RECHARGE[idx] = sum_HRU( sepbtm(hru)/1000 * weight )
      !! Called after prepare_time_step (which reloaded the model's own
      !! recharge) and before do_time_step, so SWAT+ fully drives recharge.
      use hru_module, only : sepbtm
      use hydrograph_module, only : sp_ob
      implicit none
      integer :: e, h, nhru
      real(c_double) :: dsum
      nhru = sp_ob%hru
      rch_arr(:) = 0.0_c_double
      do e = 1, n_map
        h = map_hru(e)
        if (h >= 1 .and. h <= nhru) &
          rch_arr(map_idx(e)+1) = rch_arr(map_idx(e)+1) &
            + real(sepbtm(h), c_double) / 1000.0_c_double * real(map_w(e), c_double) &
              * real(rch_mult, c_double)
      end do
      dsum = 0.0_c_double
      do e = 1, n_rch
        dsum = dsum + rch_arr(e)
      end do
      rch_depth_cum = rch_depth_cum + dsum
      end subroutine push_recharge

      !! ================================================================
      subroutine push_pfas_src
      !! Overwrite the GWT SRC mass-loading (ug/day) with SWAT+ soil-profile
      !! PFAS leaching: SRC[cell] = sum_HRU( hpfasb_d(hru)%perc(pfas_k)[kg/ha]
      !! * overlap_ha ) * 1e9.  (GWT conc = ng/L, length = m => GWT mass unit =
      !! ng/L*m^3 = ug; 1 kg = 1e9 ug.)  Called between prepare & do_time_step.
      use pfas_output_module, only : hpfasb_d
      use pfas_module, only : npfas
      use hydrograph_module, only : sp_ob
      implicit none
      integer :: e, h, nhru
      real(c_double) :: dsum, mass
      nhru = sp_ob%hru
      src_arr(:) = 0.0_c_double
      if (.not. swat_pfas_on) return                     !! Q1158b: SWAT+ PFAS off: the leaching source loads nothing
      if (pfas_k < 1 .or. pfas_k > npfas) return
      do e = 1, n_leach
        h = leach_hru(e)
        if (h >= 1 .and. h <= nhru) then
          if (allocated(hpfasb_d(h)%perc)) then
            mass = real(hpfasb_d(h)%perc(pfas_k), c_double) &   ! kg/ha
                 * real(leach_ov(e), c_double) * 1.0e9_c_double  ! * ha * 1e9 = ug/day
            src_arr(leach_src(e)+1) = src_arr(leach_src(e)+1) + mass
          end if
        end if
      end do
      dsum = 0.0_c_double
      do e = 1, n_src
        dsum = dsum + src_arr(e)
      end do
      pfas_src_cum = pfas_src_cum + dsum
      end subroutine push_pfas_src

      !! ================================================================
      subroutine pull_pfas_discharge
      !! GW PFAS mass discharged to each SWAT+ channel (kg/day):
      !!   pfas_chan(gis) = sum_reach( baseflow[m3/d] * GWconc[ng/L] ) * 1e-9
      !! over gaining reaches (baseflow = -GWFLOW > 0).  ng/L * m3 * 1000 L/m3 *
      !! 1e-12 kg/ng = 1e-9.  GW concentration read at the reach's GWF node.
      implicit none
      integer :: e, r, node
      real(c_double) :: bf, conc
      pfas_chan = 0.0_c_double
      do e = 1, n_bf
        r = bf_reach(e)
        if (r >= 0 .and. r < n_sfr) then
          bf = -gwf_arr(r+1)                       ! baseflow, +ve = aquifer->stream
          if (bf > 0.0_c_double) then
            node = igwf(r+1)                        ! reach's GWF/GWT node (reduced)
            if (node >= 1 .and. node <= size(gwt_conc)) then
              conc = gwt_conc(node)                 ! ng/L
              if (conc > 0.0_c_double) then
                pfas_chan(bf_gis(e)) = pfas_chan(bf_gis(e)) &
                  + bf * conc * 1.0e-9_c_double      ! kg/day
              end if
            end if
          end if
        end if
      end do
      do e = 0, max_gis
        pfas_disch_cum = pfas_disch_cum + pfas_chan(e)
      end do
      pdis_last = sum(pfas_chan)
      end subroutine pull_pfas_discharge

      !! ================================================================
      subroutine mf6_note_pfas_entered (kg)
      !! Q1158g: the channel adds MF6's groundwater PFAS to its inflow before routing; the run's sum is printed against the
      !! pulls (sd_channel_control3).
      real, intent(in) :: kg
      if (sd_trial) return                     !! a trial pass records nothing (as mf6_note_unmet)
      !$omp atomic
      pfas_entered_cum = pfas_entered_cum + real(kg, c_double)
      end subroutine mf6_note_pfas_entered

      !! ================================================================
      subroutine pull_pfas_discharge_part(w, first)
      !! Q1144: pull_pfas_discharge for ONE MF6 sub-step of a coupled day that took several. Each sub-step adds its
      !! discharge with its share w of the day, so pfas_chan is the day's average (kg/day). The day's total goes into
      !! pfas_disch_cum once, when the day completes (mf6_coupler_step). A one-step day uses pull_pfas_discharge.
      implicit none
      real(c_double), intent(in) :: w
      logical, intent(in) :: first
      integer :: e, r, node
      real(c_double) :: bf, conc
      if (first) pfas_chan = 0.0_c_double
      do e = 1, n_bf
        r = bf_reach(e)
        if (r >= 0 .and. r < n_sfr) then
          bf = -gwf_arr(r+1)                       ! baseflow, +ve = aquifer->stream
          if (bf > 0.0_c_double) then
            node = igwf(r+1)                        ! reach's GWF/GWT node (reduced)
            if (node >= 1 .and. node <= size(gwt_conc)) then
              conc = gwt_conc(node)                 ! ng/L
              if (conc > 0.0_c_double) then
                pfas_chan(bf_gis(e)) = pfas_chan(bf_gis(e)) &
                  + bf * conc * 1.0e-9_c_double * w  ! kg/day, this sub-step's share
              end if
            end if
          end if
        end if
      end do
      end subroutine pull_pfas_discharge_part

      !! ================================================================
      subroutine mf6_drain_setup
      !! Drain return route: read mf6_drain.map, bind DRN_0's flow, cells and counts, find each receiver's SWAT+ object,
      !! open the prints. Every refusal (S1 to S10 of the registration) is a named stop here, before the first coupled day.
      !! The ON line is printed only after all of them passed, so a run that says ON has a bound route.
      use hydrograph_module, only : ob, sp_ob
      use reservoir_data_module, only : res_hyd
      use sd_channel_module, only : sd_ch
      use time_module, only : time
      use iso_fortran_env, only : int64
      implicit none
      integer :: iu, ios, e, n, cell, kind, gis, i, r, nc, nw, maxbound, imover, nodes, nodesuser, mg1, mg2, est, more
      integer :: jres
      integer, allocatable :: nob(:)
      logical :: have_map, have_pkg, found, eof
      character(len=320) :: onl, pll
      character(len=64) :: hx
      character(len=32) :: env
      character(len=400) :: msg
      character(len=200) :: line
      integer(int64) :: nb
      type(c_ptr) :: cp

      inquire (file="mf6_drain.map", exist=have_map)
      if (.not. have_map) then
        write (*,'(a)') " MF6 COUPLER: drain return OFF (no mf6_drain.map)"
        return
      end if
      call file_sha256("mf6_drain.map", hx, nb)
      if (len_trim(hx) == 0) call coupler_fatal("mf6_drain.map is present but cannot be read")

      !! --- S1: the header against the rows ---
      !! each line is read whole and then parsed, so a short line cannot borrow numbers from the next; blank lines are skipped
      open (newunit=iu, file="mf6_drain.map", status="old", action="read")
      call drain_map_line(iu, line, eof)
      ios = 1
      if (.not. eof) read (line,*,iostat=ios) drn_n, drn_ncell, drn_ncol, drn_nrc, drn_nrw
      if (ios == 0) then
        read (line,*,iostat=ios) drn_n, drn_ncell, drn_ncol, drn_nrc, drn_nrw, more
        ios = merge(1, 0, ios == 0)             !! a sixth number on the header line
      end if
      if (ios /= 0) call coupler_fatal("mf6_drain.map: the header is not five whole numbers " // &
        "(rows, cells of a layer, columns, rows to channels, rows to water bodies)")
      if (drn_n < 0 .or. drn_nrc < 0 .or. drn_nrw < 0 .or. drn_ncell <= 0 .or. drn_ncol <= 0) call coupler_fatal( &
        "mf6_drain.map: a count of the header is below 0, or its cells or columns are not above 0")
      if (mod(drn_ncell, drn_ncol) /= 0) then
        write (msg,'(a,i0,a,i0)') "mf6_drain.map: the header's cells of a layer, ", drn_ncell, &
          ", are not a multiple of its columns, ", drn_ncol
        call coupler_fatal(trim(msg))
      end if
      if (drn_nrc + drn_nrw /= drn_n) then
        write (msg,'(a,i0,a,i0,a,i0)') "mf6_drain.map: the header's rows to channels, ", drn_nrc, &
          ", and to water bodies, ", drn_nrw, ", do not add to its rows, ", drn_n
        call coupler_fatal(trim(msg))
      end if
      allocate (drn_cell(drn_n), drn_kind(drn_n), drn_gis(drn_n), drn_recv(drn_n))
      nc = 0; nw = 0; mg1 = 0; mg2 = 0
      do e = 1, drn_n
        call drain_map_line(iu, line, eof)
        if (eof) then
          write (msg,'(a,i0,a,i0,a)') "mf6_drain.map: the header says ", drn_n, " rows and the file holds ", e - 1, " rows"
          call coupler_fatal(trim(msg))
        end if
        read (line,*,iostat=ios) n, cell, kind, gis
        if (ios == 0) then
          read (line,*,iostat=ios) n, cell, kind, gis, more
          ios = merge(1, 0, ios == 0)           !! a fifth number on the row's line
        end if
        if (ios /= 0) then
          write (msg,'(a,i0,a)') "mf6_drain.map: row ", e - 1, " is not four whole numbers (n, cell, kind, gis)"
          call coupler_fatal(trim(msg))
        end if
        if (n /= e - 1) then
          write (msg,'(a,i0,a,i0,a)') "mf6_drain.map: row ", e - 1, " carries the number ", n, &
            " (the rows are numbered from 0 in the order of the drain package)"
          call coupler_fatal(trim(msg))
        end if
        if (kind /= 1 .and. kind /= 2) then
          write (msg,'(a,i0,a,i0,a)') "mf6_drain.map: row ", e - 1, " has the kind ", kind, " (1 = channel, 2 = water body)"
          call coupler_fatal(trim(msg))
        end if
        if (cell < 0 .or. cell >= drn_ncell) then
          write (msg,'(a,i0,a,i0,a,i0)') "mf6_drain.map: row ", e - 1, " has the cell ", cell, &
            ", outside 0 to the header's cells of a layer less one, ", drn_ncell - 1
          call coupler_fatal(trim(msg))
        end if
        if (gis < 1) then
          write (msg,'(a,i0,a,i0)') "mf6_drain.map: row ", e - 1, " has a receiver gis below 1: ", gis
          call coupler_fatal(trim(msg))
        end if
        drn_cell(e) = cell; drn_kind(e) = kind; drn_gis(e) = gis
        if (kind == 1) then
          nc = nc + 1; mg1 = max(mg1, gis)
        else
          nw = nw + 1; mg2 = max(mg2, gis)
        end if
      end do
      call drain_map_line(iu, line, eof)
      close (iu)
      if (.not. eof) then
        write (msg,'(a,i0,a)') "mf6_drain.map: the header says ", drn_n, " rows and the file holds more"
        call coupler_fatal(trim(msg))
      end if
      if (nc /= drn_nrc .or. nw /= drn_nrw) then
        write (msg,'(a,i0,a,i0,a,i0,a,i0)') "mf6_drain.map: its rows go ", nc, " to channels and ", nw, &
          " to water bodies; the header says ", drn_nrc, " and ", drn_nrw
        call coupler_fatal(trim(msg))
      end if

      !! --- S2, S3: the map against the deck's drain package ---
      cp = c_null_ptr
      ios = p_get_value_ptr_double("MODFLOW_SFR/DRN_0/SIMVALS"//c_null_char, cp)
      have_pkg = (ios == 0 .and. c_associated(cp))
      if (drn_n == 0) then
        if (have_pkg) call coupler_fatal("mf6_drain.map has 0 rows and the deck has the drain package drn_0: " // &
          "the deck drains and the map returns nothing")
        write (*,'(a)') " MF6 COUPLER: drain return OFF (map of 0 rows; the deck has no drn_0)"
        return
      end if
      if (.not. have_pkg) then
        write (msg,'(a,i0,a)') "mf6_drain.map has ", drn_n, &
          " rows and MODFLOW 6 gives no MODFLOW_SFR/DRN_0/SIMVALS (the deck has no DRN6 package named drn_0)"
        call coupler_fatal(trim(msg))
      end if
      !! --- S4 (setup half), S7 ---
      maxbound = mf6_int_scalar("MODFLOW_SFR/DRN_0/MAXBOUND", found)
      if (.not. found) call coupler_fatal("drain return: MODFLOW 6 gives no MODFLOW_SFR/DRN_0/MAXBOUND")
      if (maxbound /= drn_n) then
        write (msg,'(a,i0,a,i0)') "mf6_drain.map has ", drn_n, " rows and the drain package's MAXBOUND is ", maxbound
        call coupler_fatal(trim(msg))
      end if
      imover = mf6_int_scalar("MODFLOW_SFR/DRN_0/IMOVER", found)
      if (.not. found) call coupler_fatal("drain return: MODFLOW 6 gives no MODFLOW_SFR/DRN_0/IMOVER")
      if (imover /= 0) then
        write (msg,'(a,i0,a)') "drain return: the drain package drn_0 has the mover on (IMOVER ", imover, &
          "): its water already has a receiver inside MODFLOW 6"
        call coupler_fatal(trim(msg))
      end if
      call c_f_pointer(cp, drn_sim, [drn_n])
      cp = c_null_ptr
      ios = p_get_value_ptr_int("MODFLOW_SFR/DRN_0/NODELIST"//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("drain return: MODFLOW 6 gives no MODFLOW_SFR/DRN_0/NODELIST")
      call c_f_pointer(cp, drn_nodelist, [drn_n])
      cp = c_null_ptr
      ios = p_get_value_ptr_int("MODFLOW_SFR/DRN_0/NBOUND"//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("drain return: MODFLOW 6 gives no MODFLOW_SFR/DRN_0/NBOUND")
      call c_f_pointer(cp, drn_nbound)
      nodes = mf6_int_scalar("MODFLOW_SFR/DIS/NODES", found)
      if (.not. found) call coupler_fatal("drain return: MODFLOW 6 gives no MODFLOW_SFR/DIS/NODES")
      nodesuser = mf6_int_scalar("MODFLOW_SFR/DIS/NODESUSER", found)
      if (.not. found) call coupler_fatal("drain return: MODFLOW 6 gives no MODFLOW_SFR/DIS/NODESUSER")
      if (nodes < nodesuser) then
        cp = c_null_ptr
        ios = p_get_value_ptr_int("MODFLOW_SFR/DIS/NODEUSER"//c_null_char, cp)
        if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal( &
          "drain return: the grid is reduced and MODFLOW 6 gives no MODFLOW_SFR/DIS/NODEUSER")
        call c_f_pointer(cp, drn_nodeuser, [nodes])
      end if
      !! --- S8: one MODFLOW 6 step a SWAT+ day (a longer flow cadence would give several days' water on one day) ---
      if (gwf_cadence /= 1) then
        write (msg,'(a,i0,a)') "drain return: the flow cadence of mf6.con is ", gwf_cadence, &
          " days; the route gives each day's pull on the next day and is written for a cadence of 1"
        call coupler_fatal(trim(msg))
      end if

      !! --- the receivers, in the order the map first names them; S6: each is exactly one object of this run ---
      allocate (drn_ch_recv(0:mg1), drn_wb_recv(0:mg2)); drn_ch_recv = 0; drn_wb_recv = 0
      drn_nrecv = 0; drn_nch = 0; drn_nwb = 0
      do e = 1, drn_n
        if (drn_kind(e) == 1) then
          if (drn_ch_recv(drn_gis(e)) == 0) then
            drn_nrecv = drn_nrecv + 1; drn_nch = drn_nch + 1; drn_ch_recv(drn_gis(e)) = drn_nrecv
          end if
          drn_recv(e) = drn_ch_recv(drn_gis(e))
        else
          if (drn_wb_recv(drn_gis(e)) == 0) then
            drn_nrecv = drn_nrecv + 1; drn_nwb = drn_nwb + 1; drn_wb_recv(drn_gis(e)) = drn_nrecv
          end if
          drn_recv(e) = drn_wb_recv(drn_gis(e))
        end if
      end do
      allocate (drn_rkind(drn_nrecv), drn_rgis(drn_nrecv))
      do e = 1, drn_n
        drn_rkind(drn_recv(e)) = drn_kind(e); drn_rgis(drn_recv(e)) = drn_gis(e)
      end do
      allocate (nob(drn_nrecv)); nob = 0
      do i = 1, sp_ob%objs
        r = 0
        if (ob(i)%gis_id < 0) cycle
        if (ob(i)%typ == "chandeg") then      !! a "cha" object is never run by command_object, so it cannot receive
          if (ob(i)%gis_id <= mg1) r = drn_ch_recv(int(ob(i)%gis_id))
        else if (ob(i)%typ == "res") then
          if (ob(i)%gis_id <= mg2) r = drn_wb_recv(int(ob(i)%gis_id))
        end if
        if (r > 0) nob(r) = nob(r) + 1
      end do
      do r = 1, drn_nrecv
        if (nob(r) == 1) cycle
        if (drn_rkind(r) == 1) then
          write (msg,'(a,i0,a,i0,a)') "mf6_drain.map: ", nob(r), " channel objects of this run carry the gis ", drn_rgis(r), &
            " of a kind 1 receiver (exactly one must)"
        else
          write (msg,'(a,i0,a,i0,a)') "mf6_drain.map: ", nob(r), " reservoir objects of this run carry the gis ", drn_rgis(r), &
            " of a kind 2 receiver (exactly one must)"
        end if
        call coupler_fatal(trim(msg))
      end do
      deallocate (nob)

      !! S9 and S10: a receiver that SWAT+ would not serve. The call of its routine is what gives the water, so each
      !! case below would hold the water back for good, or lose it after counting it. Refused by name.
      !!   S10 a channel of no length: command_object runs sd_channel_control3 only where chl > 1.e-3
      !!   S10 a reservoir no object routes to: command_object runs res_control only where rcv_tot > 0
      !!   S9  a reservoir not built on the run's first day: res_control's not-yet-built branch passes hin on, not ht1.
      !!       The condition is res_control's own; the clock holds the run's first day here (time_control).
      do i = 1, sp_ob%objs
        if (ob(i)%gis_id < 1) cycle
        if (ob(i)%typ == "chandeg") then
          if (ob(i)%gis_id > mg1) cycle
          if (drn_ch_recv(int(ob(i)%gis_id)) == 0) cycle
          if (sd_ch(ob(i)%num)%chl > 1.e-3) cycle
          write (msg,'(a,i0,a)') "mf6_drain.map: the channel with gis ", ob(i)%gis_id, &
            " is a receiver and has no length: SWAT+ does not route it, so it would never be given its water"
          call coupler_fatal(trim(msg))
        else if (ob(i)%typ == "res") then
          if (ob(i)%gis_id > mg2) cycle
          if (drn_wb_recv(int(ob(i)%gis_id)) == 0) cycle
          if (ob(i)%rcv_tot == 0) then
            write (msg,'(a,i0,a)') "mf6_drain.map: the water body with gis ", ob(i)%gis_id, &
              " is a receiver and no object routes to it: SWAT+ does not run it, so it would never be given its water"
            call coupler_fatal(trim(msg))
          end if
          jres = ob(i)%num
          if (time%yrc > res_hyd(jres)%iyres .or. (time%mo >= res_hyd(jres)%mores .and. time%yrc == res_hyd(jres)%iyres)) cycle
          write (msg,'(a,i0,a,i0,a,i0,a)') "mf6_drain.map: the water body with gis ", ob(i)%gis_id, &
            " is a receiver and is not built on the run's first day (yr_op ", res_hyd(jres)%iyres, ", mon_op ", &
            res_hyd(jres)%mores, ")"
          call coupler_fatal(trim(msg))
        end if
      end do

      !! --- the two switches of the test, each named in a line of its own below ---
      call get_environment_variable("SWATGENX_MF6_DRAIN_RECV_DAY", env, status=est)
      if (est /= 1) then
        if (est /= 0 .or. trim(env) /= "1") call coupler_fatal("SWATGENX_MF6_DRAIN_RECV_DAY is set and is not 1")
        drn_rday = .true.
      end if
      call get_environment_variable("SWATGENX_MF6_DRAIN_PLANT", env, status=est)
      if (est /= 1) then
        if (est /= 0 .or. trim(env) /= "drain_nogive") call coupler_fatal( &
          "SWATGENX_MF6_DRAIN_PLANT is set and names no plant of this build (drain_nogive)")
        drn_nogive = .true.
      end if

      allocate (drn_row_day(drn_n), drn_row_yr(drn_n), drn_row_flow(drn_n))
      drn_row_day = 0.0_c_double; drn_row_yr = 0.0_drn_qp; drn_row_flow = 0
      allocate (drn_r_pull(drn_nrecv), drn_r_give(drn_nrecv), drn_r_given(drn_nrecv))
      drn_r_pull = 0.0_c_double; drn_r_give = 0.0_c_double; drn_r_given = 0.0_c_double
      allocate (drn_r_pull_yr(drn_nrecv), drn_r_given_yr(drn_nrecv))
      drn_r_pull_yr = 0.0_drn_qp; drn_r_given_yr = 0.0_drn_qp
      !! The ON line and the plant's line head every print file of the route, so a file read alone names its run
      !! (Lane S's read of the draft, 2026-12-09): line 1 the ON line of stdout, line 2 the plant, line 3 the columns.
      write (onl,'(a,a,a,i0,a,i0,a,i0,a,i0,a,i0,a)') "MF6 COUPLER: drain return ON (mf6_drain.map sha256 ", hx, ", ", drn_n, &
        " rows: ", drn_nrc, " to ", drn_nch, " channels, ", drn_nrw, " to ", drn_nwb, " water bodies)"
      pll = "MF6 COUPLER: drain return PLANT none"
      if (drn_nogive) pll = "MF6 COUPLER: drain return PLANT drain_nogive (the receivers are given nothing)"
      open (newunit=drn_iu_day, file="mf6_drain_day.out", status="replace", action="write")
      write (drn_iu_day,'(a)') trim(onl)
      write (drn_iu_day,'(a)') trim(pll)
      write (drn_iu_day,'(a)') "day pulled_m3 to_channels_m3 to_water_bodies_m3 rows_flowing given_channels_m3 " // &
        "given_water_bodies_m3"
      open (newunit=drn_iu_cells, file="mf6_drain_cells.out", status="replace", action="write")
      write (drn_iu_cells,'(a)') trim(onl)
      write (drn_iu_cells,'(a)') trim(pll)
      write (drn_iu_cells,'(a)') "year n cell kind gis m3 days_flowing"
      open (newunit=drn_iu_recv, file="mf6_drain_recv.out", status="replace", action="write")
      write (drn_iu_recv,'(a)') trim(onl)
      write (drn_iu_recv,'(a)') trim(pll)
      write (drn_iu_recv,'(a)') "year kind gis pulled_m3 given_m3 pending_m3"
      if (drn_rday) then
        open (newunit=drn_iu_rday, file="mf6_drain_recv_day.out", status="replace", action="write")
        write (drn_iu_rday,'(a)') trim(onl)
        write (drn_iu_rday,'(a)') trim(pll)
        write (drn_iu_rday,'(a)') "day kind gis pulled_m3 given_m3"
      end if
      drn_ready = .true.
      write (*,'(1x,a)') trim(onl)
      if (drn_rday) write (*,'(a)') " MF6 COUPLER: drain return prints every receiver every day (mf6_drain_recv_day.out)"
      if (drn_nogive) write (*,'(1x,a)') trim(pll)
      end subroutine mf6_drain_setup

      !! ================================================================
      subroutine drain_map_line(iu, line, eof)
      !! Drain return route: the next line of the map that is not blank; eof when there is none (or the file cannot be read)
      implicit none
      integer, intent(in) :: iu
      character(len=*), intent(out) :: line
      logical, intent(out) :: eof
      integer :: ios
      eof = .false.
      do
        read (iu,'(a)',iostat=ios) line
        if (ios /= 0) then
          eof = .true.; line = ""
          return
        end if
        if (len_trim(line) > 0) return
      end do
      end subroutine drain_map_line

      !! ================================================================
      subroutine pull_drain(dt)
      !! Drain return route: after one MODFLOW 6 time step of length dt (days), each map row's volume, -SIMVALS * dt, is
      !! added to the row's pull of this coupled day. Checked on every row of every step, never assumed: the package still
      !! has the map's rows (S4), each row's cell is the map's (S5), and no row gives water to the aquifer (the sign).
      implicit none
      real(c_double), intent(in) :: dt
      integer :: e, node, user
      character(len=300) :: msg
      if (int(drn_nbound) /= drn_n) then
        write (msg,'(a,i0,a,i0,a,i0,a)') "drain return: coupled day ", mf6_daycount, ": the drain package has ", &
          int(drn_nbound), " rows (NBOUND) and mf6_drain.map has ", drn_n, " rows"
        call coupler_fatal(trim(msg))
      end if
      do e = 1, drn_n
        node = int(drn_nodelist(e))
        user = node
        if (associated(drn_nodeuser)) then
          user = -1
          if (node >= 1 .and. node <= size(drn_nodeuser)) user = int(drn_nodeuser(node))
        end if
        if (user /= drn_cell(e) + 1) then
          write (msg,'(a,i0,a,i0,a,i0,a,i0)') "drain return: coupled day ", mf6_daycount, ": row ", e - 1, &
            " of mf6_drain.map names the cell ", drn_cell(e), " and the drain package's row is at the user node ", user
          call coupler_fatal(trim(msg))
        end if
        if (drn_sim(e) > 0.0_c_double) then
          write (msg,'(a,i0,a,i0,a,es24.16e3,a)') "drain return: coupled day ", mf6_daycount, ": the drain of row ", e - 1, &
            " GIVES water to the aquifer (SIMVALS ", drn_sim(e), " m3 a day): a drain cannot"
          call coupler_fatal(trim(msg))
        end if
        drn_row_day(e) = drn_row_day(e) - drn_sim(e) * dt
      end do
      end subroutine pull_drain

      !! ================================================================
      subroutine drain_close_day
      !! Drain return route: after command and MODFLOW 6's step of this coupled day. The rows' pull becomes each receiver's
      !! pull; the day's row is written beside what the receivers' own routines took today (the pull of the day before);
      !! then the pull is rotated into what is given tomorrow. A year's rows are written when the calendar year changes.
      use time_module, only : time
      implicit none
      integer :: e, r, nflow
      real(c_double) :: toc, tow, gic, giw
      if (drn_year < 0) drn_year = time%yrc
      if (time%yrc /= drn_year) then
        call drain_year_print(.false.)
        drn_year = time%yrc
      end if
      drn_r_pull(:) = 0.0_c_double
      nflow = 0
      do e = 1, drn_n
        if (drn_row_day(e) > 0.0_c_double) then
          nflow = nflow + 1
          drn_row_flow(e) = drn_row_flow(e) + 1
          drn_r_pull(drn_recv(e)) = drn_r_pull(drn_recv(e)) + drn_row_day(e)
          drn_row_yr(e) = drn_row_yr(e) + real(drn_row_day(e), drn_qp)
        end if
      end do
      toc = 0.0_c_double; tow = 0.0_c_double; gic = 0.0_c_double; giw = 0.0_c_double
      do r = 1, drn_nrecv
        if (drn_rkind(r) == 1) then
          toc = toc + drn_r_pull(r); gic = gic + drn_r_given(r)
        else
          tow = tow + drn_r_pull(r); giw = giw + drn_r_given(r)
        end if
        drn_r_pull_yr(r) = drn_r_pull_yr(r) + real(drn_r_pull(r), drn_qp)
        drn_r_given_yr(r) = drn_r_given_yr(r) + real(drn_r_given(r), drn_qp)
        if (drn_rday) write (drn_iu_rday,'(i0,1x,i0,1x,i0,2(1x,es24.16e3))') mf6_daycount, drn_rkind(r), drn_rgis(r), &
          drn_r_pull(r), drn_r_given(r)
      end do
      write (drn_iu_day,'(i0,3(1x,es24.16e3),1x,i0,2(1x,es24.16e3))') mf6_daycount, toc + tow, toc, tow, nflow, gic, giw
      flush (drn_iu_day)
      if (drn_rday) flush (drn_iu_rday)
      drn_cum_pull = drn_cum_pull + real(toc, drn_qp) + real(tow, drn_qp)
      drn_cum_gch = drn_cum_gch + real(gic, drn_qp)
      drn_cum_gwb = drn_cum_gwb + real(giw, drn_qp)
      drn_r_give(:) = drn_r_pull(:)        !! given on the next SWAT+ day
      drn_r_given(:) = 0.0_c_double
      drn_row_day(:) = 0.0_c_double
      end subroutine drain_close_day

      !! ================================================================
      subroutine drain_year_print(last)
      !! Drain return route: the per-cell print (every map row, zero included) and the receivers' print of the year
      !! drn_year. last: the run ends here, and each receiver's pending column is its pull of the last coupled day.
      implicit none
      logical, intent(in) :: last
      integer :: e, r
      real(c_double) :: pend
      do e = 1, drn_n
        write (drn_iu_cells,'(i0,4(1x,i0),1x,es24.16e3,1x,i0)') drn_year, e - 1, drn_cell(e), drn_kind(e), drn_gis(e), &
          real(drn_row_yr(e), c_double), drn_row_flow(e)
      end do
      do r = 1, drn_nrecv
        pend = 0.0_c_double
        if (last) pend = drn_r_give(r)
        write (drn_iu_recv,'(i0,1x,i0,1x,i0,3(1x,es24.16e3))') drn_year, drn_rkind(r), drn_rgis(r), &
          real(drn_r_pull_yr(r), c_double), real(drn_r_given_yr(r), c_double), pend
      end do
      flush (drn_iu_cells); flush (drn_iu_recv)
      drn_row_yr(:) = 0.0_drn_qp; drn_row_flow(:) = 0
      drn_r_pull_yr(:) = 0.0_drn_qp; drn_r_given_yr(:) = 0.0_drn_qp
      end subroutine drain_year_print

      !! ================================================================
      logical function mf6_drain_active()
      !! Drain return route: the receiving routines ask this before they ask for water
      mf6_drain_active = drn_ready
      end function mf6_drain_active

      real(c_double) function mf6_drain_channel(gis)
      !! Drain return route: what the channel with this gis id is given TODAY, m3: the pull of the coupled day before by
      !! the drain rows mapped to it. The channel's control routine calls this at the line where it adds the water, after
      !! the stream exchange and the floor, and that call is what counts the water as given: a receiver the run never
      !! commands shows as pulled and not given. The count is an assignment, so a routine that runs twice in a day (a
      !! same-day trial, then the committed pass) counts once; a trial pass counts nothing.
      implicit none
      integer, intent(in) :: gis
      integer :: r
      mf6_drain_channel = 0.0_c_double
      if (.not. drn_ready .or. drn_nogive) return
      if (gis < 0 .or. gis > ubound(drn_ch_recv, 1)) return
      r = drn_ch_recv(gis)
      if (r == 0) return
      mf6_drain_channel = drn_r_give(r)
      if (.not. sd_trial) drn_r_given(r) = drn_r_give(r)
      end function mf6_drain_channel

      real(c_double) function mf6_drain_waterbody(gis)
      !! Drain return route: as mf6_drain_channel, for the reservoir object with this gis id; res_control calls it at the
      !! line where it sets the reservoir's incoming water.
      implicit none
      integer, intent(in) :: gis
      integer :: r
      mf6_drain_waterbody = 0.0_c_double
      if (.not. drn_ready .or. drn_nogive) return
      if (gis < 0 .or. gis > ubound(drn_wb_recv, 1)) return
      r = drn_wb_recv(gis)
      if (r == 0) return
      mf6_drain_waterbody = drn_r_give(r)
      if (.not. sd_trial) drn_r_given(r) = drn_r_give(r)
      end function mf6_drain_waterbody

      !! ================================================================
      subroutine mf6_baseflow_setup
      !! Read mf6_baseflow.map (SFR reach -> SWAT+ channel gis id) and bind a
      !! pointer to the SFR GWFLOW array (per-reach groundwater<->stream
      !! exchange, m3/day).  No-op if the map is absent or the pointer fails.
      use hydrograph_module, only : sp_ob
      implicit none
      integer :: iu, ios, e, rea, gis, nbf, nsfr, nhru_cov
      logical :: have_map
      logical, allocatable :: hru_seen(:)
      type(c_ptr) :: cptr

      inquire (file="mf6_baseflow.map", exist=have_map)
      if (.not. have_map) then
        call trace("baseflow: no mf6_baseflow.map -> up-coupling off")
        return
      end if
      open (newunit=iu, file="mf6_baseflow.map", status="old", action="read")
      read (iu,*,iostat=ios) nbf, nsfr
      if (ios /= 0 .or. nbf <= 0) call coupler_fatal("mf6_baseflow.map header unreadable or count <= 0")
      n_bf = nbf; n_sfr = nsfr
      allocate (bf_reach(n_bf), bf_gis(n_bf))
      max_gis = 0
      do e = 1, n_bf
        read (iu,*,iostat=ios) rea, gis
        if (ios /= 0) then
          call coupler_fatal("mf6_baseflow.map truncated (fewer rows than its header count)")
        end if
        bf_reach(e) = rea; bf_gis(e) = gis
        if (gis > max_gis) max_gis = gis
      end do
      close (iu)

      cptr = c_null_ptr
      ios = p_get_value_ptr_double(trim(gwf_addr)//c_null_char, cptr)
      if (ios /= 0 .or. .not. c_associated(cptr)) then
        call coupler_fatal("cannot bind MF6 variable "//trim(gwf_addr))
      end if
      call c_f_pointer(cptr, gwf_arr, [n_sfr])
      allocate (bf_chan(0:max_gis)); bf_chan = 0.0_c_double
      allocate (aq_withheld_ob(sp_ob%objs)); aq_withheld_ob = 0.0_c_double
      allocate (wp_gain(0:max_gis), wp_loss(0:max_gis)); wp_gain = 0.0_c_double; wp_loss = 0.0_c_double
      allocate (unmet_chan(0:max_gis)); unmet_chan = 0.0_c_double
      allocate (gwf_prev(n_sfr)); gwf_prev = 0.0_c_double
      bf_ready = .true.
      !! Q1165: the channels whose exchange with the aquifer MF6's SFR computes. On these SWAT+ takes no transmission
      !! loss (ch_rtmusk) and withholds its own aquifer return (command_object, Q1130 M1); every other channel keeps both.
      allocate (bf_mapped(0:max_gis)); bf_mapped = .false.
      do e = 1, n_bf
        if (bf_reach(e) >= 0 .and. bf_reach(e) < n_sfr .and. bf_gis(e) >= 0) bf_mapped(bf_gis(e)) = .true.
      end do
      write (*,'(a,i0,a)') "   Q1165: ", count(bf_mapped), &
        " SWAT+ channels have an SFR reach: no SWAT+ transmission loss there, aquifer return withheld only there"
      call mf6_carryback_setup
      write (*,'(a,i0,a,i0,a)') "   baseflow map: ", n_bf, &
        " SFR reaches -> SWAT+ channels (gis 1..", max_gis, ")"
      !! Q1130 M1 replaces the SWAT+ aquifer return for the WHOLE model, which is right
      !! only when MF6 receives the recharge of every HRU; print the coverage so a
      !! partial MF6 domain is visible.
      if (rch_ready) then
        nhru_cov = 0
        allocate (hru_seen(sp_ob%hru)); hru_seen = .false.
        do e = 1, n_map
          if (map_hru(e) >= 1 .and. map_hru(e) <= sp_ob%hru) hru_seen(map_hru(e)) = .true.
        end do
        nhru_cov = count(hru_seen)
        deallocate (hru_seen)
        write (*,'(a,i0,a,i0,a)') "   aquifer return: replaced by MF6 at channels (recharge map covers ", &
          nhru_cov, " of ", sp_ob%hru, " HRUs)"
        if (nhru_cov < sp_ob%hru) then
          !! Q1130: an uncovered HRU recharges only the SWAT+ aquifer, whose return is no longer
          !! added to channels, so coupling a partial domain would silently drop that baseflow.
          write (*,'(a,i0,a,i0,a)') " MF6 COUPLER: ERROR recharge map covers ", nhru_cov, " of ", &
            sp_ob%hru, " HRUs; the aquifer return of the rest would be dropped. Refusing to couple."
          error stop 3
        end if
      else
        write (*,'(a)') "   aquifer return: replaced by MF6 at channels (WARNING: no recharge map, MF6 recharge is its own)"
      end if
      end subroutine mf6_baseflow_setup

      !! ================================================================
      subroutine pull_baseflow
      !! Aggregate per-reach SFR<->aquifer exchange (GWFLOW, m3/day) onto
      !! SWAT+ channels by gis id.  bf_chan(gis) holds the day's groundwater
      !! discharge INTO that channel (m3/day, +ve = baseflow gain), ready for
      !! injection (M3b).  SIGN (verified vs the GWF budget): MF6 SFR GWFLOW>0 =
      !! reach LOSES to aquifer; GWFLOW<0 = aquifer feeds reach (baseflow).  So
      !! baseflow-into-channel = -GWFLOW.
      implicit none
      integer :: e, r
      real(c_double) :: bf
      bf_chan = 0.0_c_double
      gwf_prev(:) = gwf_arr(1:n_sfr)          !! Q1130 M2: the losses the next carry-back is weighted by
      do e = 1, n_bf
        r = bf_reach(e)
        if (r >= 0 .and. r < n_sfr) then
          bf = -gwf_arr(r+1)                  !! aquifer -> stream, +ve = gain
          bf_chan(bf_gis(e)) = bf_chan(bf_gis(e)) + bf
          if (bf > 0.0_c_double) then
            bf_cum_gain = bf_cum_gain + bf    !! baseflow (aquifer -> stream)
          else
            bf_cum_loss = bf_cum_loss + bf    !! seepage (stream -> aquifer)
          end if
        end if
      end do
      call wp_accumulate (1.0_c_double)
      end subroutine pull_baseflow

      !! ================================================================
      subroutine pull_baseflow_part(w, first)
      !! Q1144: pull_baseflow for ONE MF6 sub-step of a coupled day that took several. Each sub-step adds its exchange
      !! with its share w of the day, so bf_chan is the day's time average (m3/day), the cumulative gain/loss counts
      !! each sub-step's volume once, and gwf_prev (Q1130 M2's carry-back weights) is the day's average GWFLOW.
      !! A one-step day uses pull_baseflow, unchanged.
      implicit none
      real(c_double), intent(in) :: w
      logical, intent(in) :: first
      integer :: e, r
      real(c_double) :: bf
      if (first) then
        bf_chan = 0.0_c_double
        gwf_prev(:) = 0.0_c_double
      end if
      gwf_prev(:) = gwf_prev(:) + w * gwf_arr(1:n_sfr)
      do e = 1, n_bf
        r = bf_reach(e)
        if (r >= 0 .and. r < n_sfr) then
          bf = -gwf_arr(r+1) * w              !! aquifer -> stream, +ve = gain; this sub-step's share
          bf_chan(bf_gis(e)) = bf_chan(bf_gis(e)) + bf
          if (bf > 0.0_c_double) then
            bf_cum_gain = bf_cum_gain + bf
          else
            bf_cum_loss = bf_cum_loss + bf
          end if
        end if
      end do
      call wp_accumulate (w)
      end subroutine pull_baseflow_part

      !! ================================================================
      subroutine wp_accumulate(w)
      !! MF6-COUPLING step 4, PRINT ONLY: the volumes pull_baseflow and pull_baseflow_part have just added to
      !! bf_cum_gain and bf_cum_loss, added again by channel gis. A loop of its own, after theirs, so the statements
      !! that feed the channels (bf_chan, gwf_prev) and the two totals are the ones that were there.
      implicit none
      real(c_double), intent(in) :: w
      integer :: e, r
      real(c_double) :: bf
      if (.not. allocated(wp_gain)) return
      do e = 1, n_bf
        r = bf_reach(e)
        if (r >= 0 .and. r < n_sfr) then
          bf = -gwf_arr(r+1) * w
          if (bf > 0.0_c_double) then
            wp_gain(bf_gis(e)) = wp_gain(bf_gis(e)) + bf
          else
            wp_loss(bf_gis(e)) = wp_loss(bf_gis(e)) + bf
          end if
        end if
      end do
      end subroutine wp_accumulate

      !! ================================================================
      subroutine mf6_withheld_print
      !! MF6-COUPLING step 4, PRINT ONLY: mf6_withheld_chan.out, one row per SWAT+ channel object, so the SWAT+ aquifer
      !! return that MF6 replaced at a channel (Q1130 M1, aq_withheld_ob) reads beside what MF6's SFR gave and took in
      !! that channel's own reaches over the same days. status: ok | no_reach (no SFR reach of the baseflow map carries
      !! this gis, or the gis is outside the map: gained and lost print '-', never 0) | shared_gis (another channel
      !! object carries the same gis, so the two rows repeat one exchange). Volumes m3 since the coupling began.
      use hydrograph_module, only : ob, sp_ob
      implicit none
      integer :: iu, i, g, e, r, nch, nnone, nshared
      integer, allocatable :: nre(:), nob(:)
      real(c_double) :: tw, tg, tl, wnone
      character(len=10) :: st
      allocate (nre(0:max_gis), nob(0:max_gis)); nre = 0; nob = 0
      do e = 1, n_bf
        r = bf_reach(e)
        if (r >= 0 .and. r < n_sfr) nre(bf_gis(e)) = nre(bf_gis(e)) + 1
      end do
      do i = 1, sp_ob%objs
        if (ob(i)%typ /= "chandeg" .and. ob(i)%typ /= "cha") cycle
        if (ob(i)%gis_id >= 0 .and. ob(i)%gis_id <= max_gis) nob(int(ob(i)%gis_id)) = nob(int(ob(i)%gis_id)) + 1
      end do
      nch = 0; nnone = 0; nshared = 0
      tw = 0.0_c_double; tg = 0.0_c_double; tl = 0.0_c_double; wnone = 0.0_c_double
      open (newunit=iu, file="mf6_withheld_chan.out", status="replace", action="write")
      write (iu,'(a,i0,a)') "# SWAT+ aquifer return withheld at each channel and MF6's SFR exchange in its reaches, m3 over ", &
        mf6_daycount, " coupled days"
      write (iu,'(a)') "# sfr_lost is negative (stream to aquifer); '-' = no SFR reach to read, not zero"
      write (iu,'(a)') "  object       gis  reaches  status           withheld_m3     sfr_gained_m3       sfr_lost_m3"
      do i = 1, sp_ob%objs
        if (ob(i)%typ /= "chandeg" .and. ob(i)%typ /= "cha") cycle
        nch = nch + 1
        tw = tw + aq_withheld_ob(i)
        g = -1
        if (ob(i)%gis_id >= 0 .and. ob(i)%gis_id <= max_gis) g = int(ob(i)%gis_id)
        if (g >= 0) then
          if (nre(g) == 0) g = -1
        end if
        if (g < 0) then
          nnone = nnone + 1
          wnone = wnone + aq_withheld_ob(i)
          write (iu,'(i8,1x,i9,1x,i8,2x,a10,1x,es18.8,2(1x,a17))') i, ob(i)%gis_id, 0, "no_reach  ", aq_withheld_ob(i), &
            "                -", "                -"
          cycle
        end if
        st = "ok"
        if (nob(g) > 1) then
          st = "shared_gis"
          nshared = nshared + 1
        else
          tg = tg + wp_gain(g)
          tl = tl + wp_loss(g)
        end if
        write (iu,'(i8,1x,i9,1x,i8,2x,a10,1x,es18.8,2(1x,es17.8))') i, ob(i)%gis_id, nre(g), st, aq_withheld_ob(i), &
          wp_gain(g), wp_loss(g)
      end do
      close (iu)
      !! each total checks against the summary's own lines: withheld = sum(aq_withheld_ob); gained and lost = the SFR
      !! exchange line, less any reach whose gis no channel object carries and less shared_gis rows (counted once, here not at all)
      write (*,'(a,i0,a,i0,a,i0,a)') "   per-channel print (mf6_withheld_chan.out): ", nch, " channel rows, ", nnone, &
        " with no SFR reach, ", nshared, " on a shared gis"
      write (*,'(a,es16.8,a,es16.8,a)') "   per-channel print: withheld in the rows ", tw, " m3, of it at channels with no SFR reach ", &
        wnone, " m3"
      write (*,'(a,es16.8,a,es16.8,a,es16.8,a,es16.8,a)') "   per-channel print: SFR gained in the ok rows ", tg, " m3, lost ", tl, &
        " m3; over every mapped reach gained ", sum(wp_gain), " m3, lost ", sum(wp_loss), " m3"
      end subroutine mf6_withheld_print

      !! ================================================================
      subroutine mf6_coupler_finalize
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
      use ifport, only : chdir          !! gfortran provides CHDIR as a GNU intrinsic
#endif
      implicit none
      integer :: istat, ios
      logical :: halt_save(5)
      character(len=256) :: cwd0
      if (.not. mf6_active) return
      istat = getcwd_safe(cwd0)
      istat = chdir(trim(mf6_ws))
      call fpe_off(halt_save)
      ios = p_finalize()
      call fpe_restore(halt_save)
      istat = chdir(trim(cwd0))
      if (c_associated(mf6_handle)) istat = c_dlclose(mf6_handle)
      write (*,'(a,i0)') " MF6 COUPLER: finalized, status=", ios
      write (*,'(a,i0,a)') " MF6 COUPLER summary over ", mf6_daycount, " coupled days:"
      if (rch_ready) write (*,'(a,es12.4,a)') &
        "   recharge (sum of daily basin depths) = ", rch_depth_cum, " m"
      if (bf_ready) write (*,'(a,es12.4,a,es12.4,a)') &
        "   SFR exchange: gaining ", bf_cum_gain, "  losing ", bf_cum_loss, " m3"
      !! Q1130: es16.8 (9 significant digits) so each summary number checks against the per-day file and MF6's listing
      if (bf_ready) write (*,'(a,es16.8,a)') &
        "   SWAT+ aquifer return withheld from channels (replaced by MF6) = ", sum(aq_withheld_ob), " m3"
      if (bf_ready) call mf6_withheld_print
      if (bf_ready) then
        write (*,'(a,es16.8,a,es16.8,a,es16.8,a)') "   channel floor: unmet MF6 loss carried back to MF6 ", &
          cb_carried, " m3, unplaced ", cb_unplaced, " m3, left at end ", sum(unmet_chan), " m3"
        write (*,'(a,i0)') "   channel floor: column-steps with negative RECHARGE after carry-back = ", cb_negrch
        if (cb_iu /= 0) close (cb_iu)
      end if
      if (clk_iu /= 0) then
        write (*,'(a,i0,a,i0,a,i0)') "   MF6 clock: ", clk_days, " coupled days, ", clk_subdays, &
          " with sub-steps, max ", clk_maxsub
        close (clk_iu)
      end if
      if (drv_ready) then
        !! Q1137: es16.8, so each total checks against the per-day file
        write (*,'(a,es16.8,a,es16.8,a,es16.8,a)') "   SFR drive: SWAT+ channel inflow ", drv_cum_swat, &
          " m3; injected INFLOW ", drv_cum_in, " m3, RUNOFF ", drv_cum_ro, " m3"
        write (*,'(a,es16.8,a,es16.8,a)') "   SFR drive: channel inflow with no SFR entry (sent as RUNOFF) ", drv_cum_tolat, &
          " m3; aquifer inflow seen (withheld by M1, so 0) ", drv_cum_aqu, " m3"
        write (*,'(a,es16.8,a,i0,a,i0)') "   SFR drive: two-exit splits moved ", drv_cum_moved, &
          " m3 away from the length split; length fallback pair-days ", drv_fallback, "; days with SFR RAIN /= 0 ", drv_raindays
        if (drv_iu /= 0) close (drv_iu)
        if (dpf_ready) then
          !! Q1158: each total checks against mf6_drive_pfas.out
          write (*,'(a,es16.8,a,es16.8,a,es16.8,a)') "   SFR drive PFAS: SWAT+ channel inflow ", dpf_cum_swat, &
            " kg; set in SFT ", dpf_cum_set, " kg; dry (mass with no water) ", dpf_cum_dry, " kg"
          write (*,'(a,es16.8,a,es16.8,a,es16.8,a)') "   SFR drive PFAS: aquifer inflow (withheld) ", dpf_cum_aqu, &
            " kg; same-day volume scale ", dpf_cum_scale, " kg; residual ", &
            dpf_cum_swat - dpf_cum_set - dpf_cum_dry - dpf_cum_aqu - dpf_cum_scale, " kg"
          if (sd_on) write (*,'(a,es16.8,a)') "   SFR drive PFAS: same-day committed phase 2 carried ", sd_cum_commit_pm, &
            " kg (Q1158c: against SWAT+ channel inflow above, the mass of the pushed trials)"
          if (sd_on) write (*,'(a,es16.8,a)') "   SFR drive PFAS: same-day newest trial less the last in-loop push ", &
            sd_cum_gap_pm, " kg (Q1158f: given to SFT at the commit; before Q1158f SFT did not get it)"
          if (dpf_iu /= 0) close (dpf_iu)
        end if
      end if
      if (sd_on) then
        !! Q1167: each total checks against mf6_sameday.out
        write (*,'(a,i0,a,i0,a,i0,a,i0,a,i0)') "   same-day: days recorded ", sd_days, "; sweeps ", sd_tot_sweeps, &
          ", most in one day ", sd_max_sweeps, "; trials ", sd_tot_trials, "; days under the mean rule ", sd_meandays
        write (*,'(a,i0,a,i0)') "   same-day: inflow values compared between the committed pass and the last trial ", &
          sd_tot_nval, ", differing ", sd_tot_ndiff
        if (sd_hold /= 0) then
          !! TWO-WAY-SD-NONCONV: each total checks against mf6_sameday_hold.out (rows by kind; days by the day column)
          write (*,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)') "   same-day hold: broken flow iterations ", sd_h_broken, " on ", &
            sd_h_bdays, " days; the loop went on from ", sd_h_seen, " of them and held ", sd_h_held, &
            "; held because not converged ", sd_h_wait, "; days with a held sweep ", sd_h_hdays, &
            " (rows: mf6_sameday_hold.out)"
          if (sd_h_iu /= 0) close (sd_h_iu)
        end if
        if (sd_cycle > 0.0_c_double) then
          !! MF6 coupling step 5: the count checks against the rows of mf6_sameday_cycle.out
          if (sd_cyc_per) then
            write (*,'(a,i0,a,es12.5,a,i0,a)') "   same-day cycle: days closed by cycle ", sd_cyc_days, &
              "; largest cycle ", sd_cyc_gmax, " m3; days closed at a period above 2: ", sd_cyc_days_p, &
              " (rows: mf6_sameday_cycle.out)"
          else
            write (*,'(a,i0,a,es12.5,a)') "   same-day cycle: days closed by cycle ", sd_cyc_days, "; largest cycle ", &
              sd_cyc_gmax, " m3 (rows: mf6_sameday_cycle.out)"
          end if
          if (sd_cyc_iu /= 0) close (sd_cyc_iu)
          !! MF6 coupling step 5c: the counts check against the rows of mf6_sameday_unmet.out
          write (*,'(a,i0,a,i0,a,4(1x,i0),a)') "   same-day unmet: days with a wait ", sd_un_days, "; tests of a wait ", &
            sd_un_tests, "; closes at or under the tolerance, at the least, at twice the period, at the cap:", &
            sd_un_close(0:3), " (rows: mf6_sameday_unmet.out)"
          if (sd_un_iu /= 0) close (sd_un_iu)
        end if
        if (sd_iu /= 0) close (sd_iu)
        if (sd_sw_iu /= 0) close (sd_sw_iu)
        if (sd_tr_iu /= 0) close (sd_tr_iu)
      end if
      if (src_ready) write (*,'(a,es12.4,a)') &
        "   PFAS loaded to aquifer    = ", pfas_src_cum, " ug"
      if (pdis_ready) write (*,'(a,es12.4,a)') &
        "   PFAS discharged to stream = ", pfas_disch_cum, " kg"
      if (pdis_ready) write (*,'(a,es16.8,a,es16.8,a,es16.8,a)') &
        "   PFAS groundwater into SWAT+ channels ", pfas_entered_cum, " kg; pulled ", pfas_disch_cum, &
        " kg, of which the last day's pull ", pdis_last, " kg (Q1158g)"
      if (drn_ready) then
        !! drain return: the last year's rows (each receiver's pending is its pull of the last coupled day), then the run's sums
        if (drn_year >= 0) call drain_year_print(.true.)
        write (*,'(a,es24.16e3,a,es24.16e3,a,es24.16e3,a,es24.16e3,a)') "   drain return: pulled ", &
          real(drn_cum_pull, c_double), " m3, given to channels ", real(drn_cum_gch, c_double), " m3, to water bodies ", &
          real(drn_cum_gwb, c_double), " m3, pending at the end ", sum(drn_r_give), " m3"
        close (drn_iu_day); close (drn_iu_cells); close (drn_iu_recv)
        if (drn_iu_rday /= 0) close (drn_iu_rday)
        drn_ready = .false.
      end if
      mf6_active = .false.
      end subroutine mf6_coupler_finalize

      !! ================================================================
      subroutine mf6_carryback_setup
      !! Q1130 M2: bind what the carry-back needs to place a reach's volume in its RECHARGE
      !! column: SFR reach -> GWF node (IGWFNODE), reduced -> user node (NODEUSER), grid
      !! size and cell widths. If any is missing the carry-back is off and every unmet
      !! volume is reported as UNPLACED (created water), never silently dropped.
      implicit none
      integer :: ios, nodes, nodesuser
      type(c_ptr) :: cp
      integer(c_int), pointer :: sc(:)
      open (newunit=cb_iu, file="mf6_floor.out", status="replace", action="write")
      write (cb_iu,'(a)') "day gis unmet_m3   (Q1130: MF6 loss the SWAT+ channel could not supply)"
      if (.not. rch_ready) then
        write (*,'(a)') "   channel floor: WARNING no RECHARGE binding, unmet loss is reported, not returned"
        return
      end if
      nodes = int_scalar("MODFLOW_SFR/DIS/NODES", ios);         if (ios /= 0) return
      nodesuser = int_scalar("MODFLOW_SFR/DIS/NODESUSER", ios); if (ios /= 0) return
      cb_nrow = int_scalar("MODFLOW_SFR/DIS/NROW", ios);        if (ios /= 0) return
      cb_ncol = int_scalar("MODFLOW_SFR/DIS/NCOL", ios);        if (ios /= 0) return
      if (cb_nrow * cb_ncol /= n_rch) then
        write (*,'(a)') "   channel floor: WARNING NROW*NCOL /= RECHARGE size, carry-back off"
        return
      end if
      cp = c_null_ptr; ios = p_get_value_ptr_int("MODFLOW_SFR/SFR_0/IGWFNODE"//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) return
      call c_f_pointer(cp, cb_igwf, [n_sfr])
      cb_reduced = (nodes < nodesuser)
      if (cb_reduced) then
        cp = c_null_ptr; ios = p_get_value_ptr_int("MODFLOW_SFR/DIS/NODEUSER"//c_null_char, cp)
        if (ios /= 0 .or. .not. c_associated(cp)) return
        call c_f_pointer(cp, cb_nodeuser, [nodes])
      end if
      cp = c_null_ptr; ios = p_get_value_ptr_double("MODFLOW_SFR/DIS/DELR"//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) return
      call c_f_pointer(cp, cb_delr, [cb_ncol])
      cp = c_null_ptr; ios = p_get_value_ptr_double("MODFLOW_SFR/DIS/DELC"//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) return
      call c_f_pointer(cp, cb_delc, [cb_nrow])
      cb_ready = .true.
      write (*,'(a)') "   channel floor: unmet MF6 loss is carried back to MF6 RECHARGE at the next step"
      contains
        integer function int_scalar(addr, ist)
          character(len=*), intent(in) :: addr
          integer, intent(out) :: ist
          type(c_ptr) :: p
          p = c_null_ptr
          ist = p_get_value_ptr_int(trim(addr)//c_null_char, p)
          int_scalar = 0
          if (ist /= 0 .or. .not. c_associated(p)) then
            ist = 1; call trace("carry-back: no "//trim(addr)); return
          end if
          call c_f_pointer(p, sc, [1])
          int_scalar = int(sc(1))
        end function int_scalar
      end subroutine mf6_carryback_setup

      !! ================================================================
      subroutine carry_back_unmet
      !! Q1130 M2: before MF6 solves this step, subtract each channel's unmet volume from
      !! the RECHARGE of the columns under that channel's LOSING reaches of the previous
      !! step (GWFLOW > 0), weighted by their loss. Writes mf6_floor.out.
      implicit none
      integer :: g, e, r, node, un, rc, i, j
      real(c_double) :: tot, v
      do g = 0, max_gis
        if (unmet_chan(g) <= 0.0_c_double) cycle
        if (cb_iu /= 0 .and. cb_record) write (cb_iu,'(i0,1x,i0,1x,es16.8)') mf6_daycount, g, unmet_chan(g)
        tot = 0.0_c_double
        do e = 1, n_bf
          r = bf_reach(e)
          if (bf_gis(e) == g .and. r >= 0 .and. r < n_sfr) then
            if (gwf_prev(r+1) > 0.0_c_double) tot = tot + gwf_prev(r+1)
          end if
        end do
        if (.not. cb_ready .or. tot <= 0.0_c_double) then
          cb_unplaced = cb_unplaced + unmet_chan(g)
        else
          do e = 1, n_bf
            r = bf_reach(e)
            if (bf_gis(e) /= g .or. r < 0 .or. r >= n_sfr) cycle
            if (gwf_prev(r+1) <= 0.0_c_double) cycle
            v = unmet_chan(g) * gwf_prev(r+1) / tot
            node = cb_igwf(r+1)
            if (node < 1) then
              cb_unplaced = cb_unplaced + v; cycle
            end if
            un = node
            if (cb_reduced) un = cb_nodeuser(node)
            rc = mod(un - 1, cb_nrow * cb_ncol)            !! 0-based cell within its layer
            i = rc / cb_ncol + 1; j = mod(rc, cb_ncol) + 1
            rch_arr(rc+1) = rch_arr(rc+1) - v / (cb_delr(j) * cb_delc(i))
            cb_carried = cb_carried + v
          end do
        end if
        unmet_chan(g) = 0.0_c_double
      end do
      cb_negrch = cb_negrch + count(rch_arr(1:n_rch) < 0.0_c_double)
      end subroutine carry_back_unmet

      !! ================================================================
      subroutine mf6_note_unmet(gis, vol)
      !! Q1130 M2: the channel with this gis floored its flow, discarding vol m3 of MF6
      !! loss. One element per channel gis, so parallel channel routing never shares one.
      implicit none
      integer, intent(in) :: gis
      real, intent(in) :: vol
      if (sd_trial) then
        !! Q1167: a trial pass records nothing in unmet_chan. Step 5c: it sums what the floor would have noted, under
        !! the committed pass's own bounds on gis, for the trial to return (sd_trial_body)
        if (allocated(unmet_chan)) then
          if (gis >= 0 .and. gis <= max_gis) then
            !$omp atomic
            sd_un_trial = sd_un_trial + real(vol, c_double)
          end if
        end if
        return
      end if
      if (allocated(unmet_chan)) then
        if (gis >= 0 .and. gis <= max_gis) unmet_chan(gis) = unmet_chan(gis) + real(vol, c_double)
      end if
      end subroutine mf6_note_unmet

      !! ================================================================
      subroutine mf6_withhold_aquifer(iobj, vol)
      !! Q1130 M1: record an aquifer hydrograph (m3) that command_object did NOT add to
      !! channel object iobj because MF6 supplies that channel's groundwater exchange.
      !! One element per receiving object, so parallel channel routing never shares one.
      implicit none
      integer, intent(in) :: iobj
      real, intent(in) :: vol
      if (sd_trial) return                     !! Q1167: a trial pass records nothing
      if (allocated(aq_withheld_ob)) then
        if (iobj >= 1 .and. iobj <= size(aq_withheld_ob)) &
          aq_withheld_ob(iobj) = aq_withheld_ob(iobj) + real(vol, c_double)
      end if
      end subroutine mf6_withhold_aquifer

      !! ================================================================
      logical function mf6_channel_mapped(gis)
      !! Q1165: true when MF6 supplies the channel baseflow AND channel gis has an SFR reach in mf6_baseflow.map.
      implicit none
      integer, intent(in) :: gis
      mf6_channel_mapped = .false.
      if (.not. (mf6_active .and. bf_ready)) return
      if (.not. allocated(bf_mapped)) return
      if (gis < 0 .or. gis > max_gis) return
      mf6_channel_mapped = bf_mapped(gis)
      end function mf6_channel_mapped

      !! ================================================================
      logical function mf6_baseflow_active()
      !! true when MF6 supplies the channel baseflow (so SWAT+ should skip its
      !! own aquifer->channel return flow to avoid double counting)
      mf6_baseflow_active = mf6_active .and. bf_ready
      end function mf6_baseflow_active

      real(c_double) function mf6_channel_baseflow(gis)
      !! groundwater discharge into the SWAT+ channel with this gis id
      !! (m3/day; +ve = aquifer feeds stream, -ve = stream seeps to aquifer).
      !! From the previous day's MF6 solve (one-day explicit lag).
      integer, intent(in) :: gis
      mf6_channel_baseflow = 0.0_c_double
      if (bf_ready .and. gis >= 0 .and. gis <= max_gis) &
        mf6_channel_baseflow = bf_chan(gis)
      end function mf6_channel_baseflow

      real(c_double) function mf6_channel_exchange(gis, inflow)
      !! Q1167: the exchange a channel applies (m3/day; +ve = gain). It is mf6_channel_baseflow, bit for bit, except in a
      !! same-day trial under the share rule. SFR computed its exchange for the inflow it was last given, and a trial's
      !! inflow differs from that one until the loop closes. Applied as a volume, a loss that took all of yesterday's push
      !! lets every later change of the inflow pass downstream whole, and the loop does not settle (smoke s2). So the
      !! trial applies the share of the channel's water that SFR passed on:
      !!     water out = share x (inflow + SFR's gains),   share = (supply + gains - losses) / (supply + gains)
      !! With inflow = supply this is SFR's exchange exactly, so the loop's answer is the same one; a channel SFR dried
      !! stays dry in the trial whatever its inflow. The day's last trial and the committed pass apply the volume.
      integer, intent(in) :: gis
      real, intent(in) :: inflow              !! the channel's inflow of the day before the exchange (m3)
      mf6_channel_exchange = mf6_channel_baseflow(gis)
      if (.not. (sd_trial .and. sd_share_now)) return
      if (.not. bf_ready .or. gis < 0 .or. gis > max_gis) return
      if (.not. sd_shared(gis)) return
      mf6_channel_exchange = sd_share(gis) * (real(inflow, c_double) + sd_gain(gis)) - real(inflow, c_double)
      end function mf6_channel_exchange

      logical function mf6_sameday_exchange()
      !! Q1167: the channels apply SFR's exchange of this day (mf6_sameday.con with exchange sameday)
      mf6_sameday_exchange = sd_same
      end function mf6_sameday_exchange

      logical function mf6_pfas_disch_active()
      !! true when MF6 supplies the channel groundwater-PFAS discharge
      mf6_pfas_disch_active = mf6_active .and. pdis_ready
      end function mf6_pfas_disch_active

      integer function mf6_pfas_compound()
      !! which simulated PFAS compound (index into hcs1%pfas) the GWT carries
      mf6_pfas_compound = pfas_k
      end function mf6_pfas_compound

      real(c_double) function mf6_channel_pfas(gis)
      !! groundwater PFAS mass discharged into the channel (kg/day) for the
      !! coupled compound, from the previous day's MF6 solve.
      integer, intent(in) :: gis
      mf6_channel_pfas = 0.0_c_double
      if (pdis_ready .and. gis >= 0 .and. gis <= max_gis) &
        mf6_channel_pfas = pfas_chan(gis)
      end function mf6_channel_pfas

      !! ================================================================
      subroutine mf6_drive_capture
      !! Q1137: keep each driven channel's inflow hydrographs of the day (m3), called from command before hydin_output, which
      !! adds ob%hin_d to the monthly total and ZEROES it. The coupler steps MF6 after command returns, so reading ob%hin_d there
      !! reads 0 for every channel (found by the smoke: day 1 injected nothing, DESIGN.txt Addendum 5). No-op without the drive.
      implicit none
      if (.not. drv_ready) return
      call drive_capture_into (drv_hin)
      if (sd_same) then
        drv_capday = mf6_daycount                      !! Q1167: the coupled solve counted this day before phase 2 ran
      else
        drv_capday = mf6_daycount + 1                  !! mf6_coupler_step counts this day when it runs, after command
      end if
      end subroutine mf6_drive_capture

      !! ================================================================
      subroutine drive_capture_into (v)
      !! the capture itself, into v (the slots of drv_hin). The same-day trial uses it too, so a trial and the committed pass
      !! measure the same object (Q1167).
      use hydrograph_module, only : ob
      implicit none
      real(c_double), intent(inout) :: v(:)
      integer :: k, g, iob, in, s
      do k = 1, n_order
        g = drv_order(k); iob = gis_ob(g)
        if (iob == 0) cycle
        do in = 1, ob(iob)%rcv_tot
          s = drv_inptr(g) + in - 1
          v(s) = real(ob(iob)%hin_d(in)%flo, c_double)
          if (dpf_ready) then                          !! Q1158: the PFAS of the same inflow, kept with the volume it came in
            drv_pm(s) = inflow_pfas_kg(iob, in)
            drv_pq(s) = v(s)
          end if
        end do
      end do
      end subroutine drive_capture_into

      !! ================================================================
      real(c_double) function inflow_pfas_kg (iob, in)
      !! Q1158: compound pfas_k's mass (kg) in inflow hydrograph in of object iob, as command_object stored it for the day
      !! (obcs%hcsin_d, which hydin_output does not zero). 0 where SWAT+ carries no constituents for that object.
      use constituent_mass_module, only : obcs
      implicit none
      integer, intent(in) :: iob, in
      inflow_pfas_kg = 0.0_c_double
      if (.not. swat_pfas_on) return                     !! Q1158b: SWAT+ PFAS off: every inflow carries 0 kg into SFT
      if (.not. allocated(obcs)) return
      if (iob > size(obcs)) return
      if (.not. allocated(obcs(iob)%hcsin_d)) return
      if (in > size(obcs(iob)%hcsin_d)) return
      if (.not. allocated(obcs(iob)%hcsin_d(in)%pfas)) return
      if (pfas_k > size(obcs(iob)%hcsin_d(in)%pfas)) return
      inflow_pfas_kg = real(obcs(iob)%hcsin_d(in)%pfas(pfas_k), c_double)
      end function inflow_pfas_kg

      !! ================================================================
      subroutine drive_mode_line
      !! Q1137: print the run's SFR drive mode once, as the coupler's first line. The switch is the presence of mf6_drive.map,
      !! which a run's record does not show unless the run says which side it ran on (Lane S): ON names the map's sha256, computed
      !! from the bytes read here, and its header's entry count. A run without this line is INDETERMINATE for every Q1137 row.
      use iso_fortran_env, only : int64
      implicit none
      character(len=64) :: hx
      integer(int64) :: nb
      integer :: iu, ios, nent
      inquire (file="mf6_drive.map", exist=drv_have_map)
      if (.not. drv_have_map) then
        drv_mode = " MF6 COUPLER: SFR drive OFF (no mf6_drive.map)"
      else
        call file_sha256("mf6_drive.map", hx, nb)
        if (len_trim(hx) == 0) call coupler_fatal("mf6_drive.map is present but cannot be read")
        nent = -1
        open (newunit=iu, file="mf6_drive.map", status="old", action="read")
        read (iu,*,iostat=ios) nent
        close (iu)
        if (ios /= 0 .or. nent < 0) call coupler_fatal("mf6_drive.map header unreadable")
        write (drv_mode,'(a,a,a,i0,a)') " MF6 COUPLER: SFR drive ON, mf6_drive.map sha256 ", hx, ", ", nent, " entries"
      end if
      write (*,'(a)') trim(drv_mode)
      end subroutine drive_mode_line

      !! ================================================================
      subroutine mf6_drive_setup
      !! Q1137. With mf6_drive.map: bind SFR's INFLOW, RUNOFF, LENGTH, RAIN and connectivity, check that the deck is cut at channel
      !! boundaries, read the map, and order the channels upstream first. Without it: check that the deck was not cut and its map
      !! lost (Lane S). Every failure is a named stop, because a half-applied drive routes water twice or not at all.
      use hydrograph_module, only : ob
      implicit none
      integer :: iu, ios, e, g, h, n, m, i, k, it, nja, nhdr, nsfr_hdr, r0, u0, ncross, nmulti, nnoob, nrain, nlinks
      integer :: npair, ntwo, nmiss_swat, nmiss_map, ne, in, nforced, ndyn, nstat
      integer, allocatable :: pos(:)
      logical, allocatable :: two(:)
      integer, allocatable :: cnt(:), t_reach(:), t_src(:), t_exit(:), t_g(:)
      real(c_double), allocatable :: t_w(:)
      logical, allocatable :: done(:)
      logical :: progress, ready, found
      real(c_double) :: lsum, w, wsum
      character(len=240) :: msg

      if (.not. bf_ready) then
        if (drv_have_map) call coupler_fatal( &
          "mf6_drive.map is present but mf6_baseflow.map is not: the SFR drive needs the reach -> channel map")
        return
      end if
      !! connectivity, and each reach's key: its channel's gis if mapped, -1 if not (an unmapped reach is its own network)
      call bind_sfr_int("IA", drv_ia, n_sfr + 1)
      nja = drv_ia(n_sfr + 1) - 1
      call bind_sfr_int("JA", drv_ja, nja)
      call bind_sfr_int("IDIR", drv_idir, nja)
      allocate (drv_key(n_sfr)); drv_key = -1
      do e = 1, n_bf
        n = bf_reach(e) + 1
        if (n < 1 .or. n > n_sfr) call coupler_fatal("mf6_baseflow.map names a reach outside SFR")
        if (drv_key(n) /= -1) call coupler_fatal("mf6_baseflow.map maps one SFR reach to two channels")
        drv_key(n) = bf_gis(e)
      end do
      allocate (cnt(0:max_gis)); cnt = 0
      do n = 1, n_sfr
        if (drv_key(n) >= 0) cnt(drv_key(n)) = cnt(drv_key(n)) + 1
      end do
      !! connections between reaches of different keys (each is listed by both of its reaches), and reaches with > 1 downstream
      ncross = 0; nmulti = 0
      do n = 1, n_sfr
        k = 0
        do i = drv_ia(n) + 1, drv_ia(n + 1) - 1
          m = drv_ja(i)
          if (m < 1 .or. m > n_sfr) call coupler_fatal("MF6's SFR JA names a reach outside SFR")
          if (drv_key(m) /= drv_key(n)) ncross = ncross + 1
          if (drv_idir(i) < 0) k = k + 1
        end do
        if (k > 1) nmulti = nmulti + 1
      end do
      ncross = ncross / 2

      if (.not. drv_have_map) then
        !! Lane S: a cut deck whose map was lost. SWAT+ routes water between channels that both have SFR reaches, yet SFR connects
        !! no reach across channels: its inter-channel routing is gone and nothing would replace it.
        nlinks = 0
        do i = 1, size(ob)
          if (ob(i)%typ /= "chandeg" .and. ob(i)%typ /= "cha") cycle
          g = int(ob(i)%gis_id)
          if (g < 0 .or. g > max_gis) cycle
          if (cnt(g) == 0) cycle
          do in = 1, ob(i)%rcv_tot
            if (ob(i)%obtyp_in(in) /= "chandeg" .and. ob(i)%obtyp_in(in) /= "cha") cycle
            h = int(ob(ob(i)%obj_in(in))%gis_id)
            if (h < 0 .or. h > max_gis .or. h == g) cycle
            if (cnt(h) > 0) nlinks = nlinks + 1
          end do
        end do
        if (nlinks > 0 .and. ncross == 0) then
          write (msg,'(a,i0,a)') "SFR connects no reach across channels while SWAT+ routes ", nlinks, &
            " links between channels with SFR reaches: a cut deck without its mf6_drive.map (Q1157 writes both)"
          call coupler_fatal(trim(msg))
        end if
        deallocate (drv_key, cnt)
        return
      end if

      if (gwf_cadence /= 1) call coupler_fatal( &
        "the SFR drive sets one SWAT+ day's inflow per MF6 day; mf6.con gwf_cadence must be 1")
      if (ncross > 0) then
        write (msg,'(a,i0,a)') "mf6_drive.map is present but the deck still connects ", ncross, &
          " SFR reach pairs across channels; a driven deck must be cut at channel boundaries (Q1157)"
        call coupler_fatal(trim(msg))
      end if
      if (nmulti > 0) then
        write (msg,'(a,i0,a)') "the SFR drive needs at most one downstream reach per reach; ", nmulti, " reaches have more"
        call coupler_fatal(trim(msg))
      end if
      call bind_sfr_dbl("INFLOW", drv_inflow)
      call bind_sfr_dbl("RUNOFF", drv_runoff)
      call bind_sfr_dbl("LENGTH", drv_length)
      call bind_sfr_dbl("RAIN", drv_rain)

      !! each reach's exit: follow its single downstream link to the reach that has none
      allocate (drv_exit(n_sfr))
      do n = 1, n_sfr
        m = n; k = 0
        do it = 1, n_sfr
          k = 0
          do i = drv_ia(m) + 1, drv_ia(m + 1) - 1
            if (drv_idir(i) < 0) k = drv_ja(i)
          end do
          if (k == 0) exit
          m = k
        end do
        if (k /= 0) call coupler_fatal("SFR downstream links form a loop; the SFR drive cannot find a reach's exit")
        drv_exit(n) = m
      end do

      !! each channel's reaches and their LENGTH shares (RUNOFF is split by length, DESIGN.txt 3.4)
      allocate (drv_ptr(0:max_gis + 1)); drv_ptr(0) = 1
      do g = 0, max_gis
        drv_ptr(g + 1) = drv_ptr(g) + cnt(g)
      end do
      allocate (drv_reach(drv_ptr(max_gis + 1) - 1), drv_wlen(drv_ptr(max_gis + 1) - 1)); cnt = 0
      do n = 1, n_sfr
        g = drv_key(n)
        if (g < 0) cycle
        drv_reach(drv_ptr(g) + cnt(g)) = n; cnt(g) = cnt(g) + 1
      end do
      do g = 0, max_gis
        if (drv_ptr(g + 1) == drv_ptr(g)) cycle
        lsum = 0.0_c_double
        do k = drv_ptr(g), drv_ptr(g + 1) - 1
          lsum = lsum + drv_length(drv_reach(k))
        end do
        if (.not. (lsum > 0.0_c_double)) call coupler_fatal( &
          "a channel's SFR reaches have no LENGTH; the SFR drive splits a channel's lateral inflow by reach length")
        do k = drv_ptr(g), drv_ptr(g + 1) - 1
          drv_wlen(k) = drv_length(drv_reach(k)) / lsum
        end do
      end do

      !! the SWAT+ channel object of each driven gis
      allocate (gis_ob(0:max_gis)); gis_ob = 0
      do i = 1, size(ob)
        if (ob(i)%typ /= "chandeg" .and. ob(i)%typ /= "cha") cycle
        g = int(ob(i)%gis_id)
        if (g < 0 .or. g > max_gis) cycle
        if (drv_ptr(g + 1) == drv_ptr(g)) cycle
        if (gis_ob(g) /= 0) call coupler_fatal("two SWAT+ channels carry the gis id of one driven SFR channel")
        gis_ob(g) = i
      end do
      nnoob = 0
      do g = 0, max_gis
        if (drv_ptr(g + 1) > drv_ptr(g) .and. gis_ob(g) == 0) nnoob = nnoob + 1
      end do
      !! the capture slots: one per inflow hydrograph of each driven channel (mf6_drive_capture)
      allocate (drv_inptr(0:max_gis + 1)); drv_inptr(0) = 1
      do g = 0, max_gis
        k = 0
        if (gis_ob(g) > 0) k = ob(gis_ob(g))%rcv_tot
        drv_inptr(g + 1) = drv_inptr(g) + k
      end do
      allocate (drv_hin(max(1, drv_inptr(max_gis + 1) - 1))); drv_hin = 0.0_c_double

      !! the map: 'n_entries n_sfr', then per removed connection 'r0 h_gis w u0' (0-based reaches; DESIGN.txt Addenda 2, 3b)
      open (newunit=iu, file="mf6_drive.map", status="old", action="read")
      read (iu,*,iostat=ios) nhdr, nsfr_hdr
      if (ios /= 0 .or. nhdr < 0) call coupler_fatal("mf6_drive.map header unreadable")
      if (nsfr_hdr /= n_sfr) call coupler_fatal("mf6_drive.map was written for another SFR (its reach count differs)")
      n_ent = nhdr
      allocate (t_reach(n_ent), t_src(n_ent), t_exit(n_ent), t_g(n_ent), t_w(n_ent))
      do e = 1, n_ent
        read (iu,*,iostat=ios) r0, h, w, u0
        if (ios /= 0) call coupler_fatal("mf6_drive.map truncated or unreadable (fewer rows than its header count)")
        if (r0 < 0 .or. r0 >= n_sfr .or. u0 < 0 .or. u0 >= n_sfr) call coupler_fatal("mf6_drive.map names a reach outside SFR")
        g = drv_key(r0 + 1)
        if (g < 0) call coupler_fatal("mf6_drive.map: an entry reach is not mapped to a SWAT+ channel")
        if (h < 0 .or. drv_key(u0 + 1) /= h) call coupler_fatal("mf6_drive.map: an exit reach is not in its source channel")
        if (h == g) call coupler_fatal("mf6_drive.map: an entry's source channel is its own channel")
        if (drv_exit(u0 + 1) /= u0 + 1) call coupler_fatal("mf6_drive.map: an exit reach still has a downstream reach")
        if (.not. (w > 0.0_c_double .and. w <= 1.0_c_double)) call coupler_fatal("mf6_drive.map: a weight is outside (0, 1]")
        t_reach(e) = r0 + 1; t_src(e) = h; t_w(e) = w; t_exit(e) = u0 + 1; t_g(e) = g
      end do
      read (iu,*,iostat=ios) r0
      if (ios == 0) call coupler_fatal("mf6_drive.map has more rows than its header count")
      close (iu)
      do e = 1, n_ent
        do k = e + 1, n_ent
          if (t_exit(k) == t_exit(e)) call coupler_fatal("mf6_drive.map: one exit reach feeds two entries")
        end do
      end do
      !! group the entries by receiving channel
      allocate (ent_ptr(0:max_gis + 1)); cnt = 0
      do e = 1, n_ent
        cnt(t_g(e)) = cnt(t_g(e)) + 1
      end do
      ent_ptr(0) = 1
      do g = 0, max_gis
        ent_ptr(g + 1) = ent_ptr(g) + cnt(g)
      end do
      allocate (ent_reach(n_ent), ent_src(n_ent), ent_exit(n_ent), ent_w(n_ent)); cnt = 0
      do e = 1, n_ent
        g = t_g(e); k = ent_ptr(g) + cnt(g); cnt(g) = cnt(g) + 1
        ent_reach(k) = t_reach(e); ent_src(k) = t_src(e); ent_exit(k) = t_exit(e); ent_w(k) = t_w(e)
      end do
      !! each (source, receiver) pair's static weights sum to 1; count pairs, two-exit pairs and where the networks disagree
      npair = 0; ntwo = 0; nmiss_map = 0
      allocate (two(n_ent)); two = .false.
      do g = 0, max_gis
        do e = ent_ptr(g), ent_ptr(g + 1) - 1
          found = .false.
          do k = ent_ptr(g), e - 1
            if (ent_src(k) == ent_src(e)) found = .true.
          end do
          if (found) cycle
          npair = npair + 1; wsum = 0.0_c_double; ne = 0
          do k = e, ent_ptr(g + 1) - 1
            if (ent_src(k) /= ent_src(e)) cycle
            wsum = wsum + ent_w(k); ne = ne + 1
          end do
          if (ne > 1) then
            ntwo = ntwo + 1
            do k = e, ent_ptr(g + 1) - 1
              if (ent_src(k) == ent_src(e)) two(k) = .true.
            end do
          end if
          if (abs(wsum - 1.0_c_double) > 1.0e-9_c_double) call coupler_fatal( &
            "mf6_drive.map: the weights of a source -> receiver pair do not sum to 1")
          found = .false.
          if (gis_ob(g) > 0) then
            i = gis_ob(g)
            do in = 1, ob(i)%rcv_tot
              if (ob(i)%obtyp_in(in) /= "chandeg" .and. ob(i)%obtyp_in(in) /= "cha") cycle
              if (int(ob(ob(i)%obj_in(in))%gis_id) == ent_src(e)) found = .true.
            end do
          end if
          if (.not. found) nmiss_map = nmiss_map + 1
        end do
      end do
      nmiss_swat = 0
      do g = 0, max_gis
        if (gis_ob(g) == 0) cycle
        i = gis_ob(g)
        do in = 1, ob(i)%rcv_tot
          if (ob(i)%obtyp_in(in) /= "chandeg" .and. ob(i)%obtyp_in(in) /= "cha") cycle
          h = int(ob(ob(i)%obj_in(in))%gis_id)
          found = .false.
          do e = ent_ptr(g), ent_ptr(g + 1) - 1
            if (ent_src(e) == h) found = .true.
          end do
          if (.not. found) nmiss_swat = nmiss_swat + 1
        end do
      end do
      !! the order: a two-exit pair splits by the water injected into its source that day, so that source must be complete (every
      !! inflow of its own set) before the receiver is. Only the two-exit pairs impose order; single-exit pairs need nothing. SFR's
      !! reaches can leave a SWAT+ channel and re-enter it (the rogue deck: 234 channels in cycles of its h -> g graph), so a cycle
      !! can remain among these dependencies too. It is broken deterministically (the smallest gis waiting goes next), and a pair
      !! whose source is not yet complete keeps the map's static length weight on every day: counted and reported (Addendum 4).
      allocate (done(0:max_gis), drv_order(max_gis + 1), pos(0:max_gis)); n_order = 0; nforced = 0; pos = 0
      do g = 0, max_gis
        done(g) = (drv_ptr(g + 1) == drv_ptr(g))
      end do
      do
        if (all(done)) exit
        progress = .false.
        do g = 0, max_gis
          if (done(g)) cycle
          ready = .true.
          do e = ent_ptr(g), ent_ptr(g + 1) - 1
            if (two(e) .and. .not. done(ent_src(e))) ready = .false.
          end do
          if (.not. ready) cycle
          done(g) = .true.; n_order = n_order + 1; drv_order(n_order) = g; pos(g) = n_order; progress = .true.
        end do
        if (.not. progress) then
          g = findloc(done, .false., dim=1) - 1         !! done is (0:max_gis); findloc counts from 1
          done(g) = .true.; n_order = n_order + 1; drv_order(n_order) = g; pos(g) = n_order; nforced = nforced + 1
        end if
      end do
      allocate (ent_dyn(n_ent)); ndyn = 0; nstat = 0
      do g = 0, max_gis
        do e = ent_ptr(g), ent_ptr(g + 1) - 1
          ent_dyn(e) = two(e) .and. pos(ent_src(e)) < pos(g)
          if (two(e) .and. ent_dyn(e)) ndyn = ndyn + 1
          if (two(e) .and. .not. ent_dyn(e)) nstat = nstat + 1
        end do
      end do
      allocate (drv_s(n_sfr), inflow_day(n_sfr), runoff_day(n_sfr))
      nrain = count(drv_rain(1:n_sfr) /= 0.0_c_double)
      open (newunit=drv_iu, file="mf6_drive.out", status="replace", action="write")
      write (drv_iu,'(a)') trim(adjustl(drv_mode))
      write (drv_iu,'(a,i0,a)') "day gis swat_in_m3 inflow_m3 runoff_m3 chan_to_runoff_m3 aqu_m3   (Q1137, per MF6 day and " // &
        "driven channel: SWAT+'s inflow of that day; inflow + runoff = swat_in - aqu; SFR reaches with RAIN /= 0 at setup: ", &
        nrain, ")"
      flush (drv_iu)
      write (*,'(a,i0,a,i0,a,i0,a)') "   SFR drive: SWAT+ sets INFLOW/RUNOFF on ", size(drv_reach), " reaches of ", n_order, &
        " channels (", nnoob, " of them have no SWAT+ channel object; their reaches get none)"
      write (*,'(a,i0,a,i0,a,i0,a)') "   SFR drive: ", n_ent, " map entries in ", npair, " source -> receiver pairs, ", ntwo, &
        " split over two or more exits"
      write (*,'(a,i0,a,i0,a,i0,a)') "   SFR drive: two-exit entries split by the day's water ", ndyn, &
        ", by the static length weight ", nstat, " (their source waits on them; ", nforced, " dependency cycles broken)"
      write (*,'(a,i0,a,i0,a,i0)') "   SFR drive: the networks disagree on ", nmiss_swat, &
        " SWAT+ channel links (sent as RUNOFF) and ", nmiss_map, " map pairs (no SWAT+ link); SFR reaches with RAIN /= 0: ", nrain
      deallocate (cnt, t_reach, t_src, t_exit, t_g, t_w, done, pos, two)
      call drive_pfas_setup
      drv_ready = .true.
      end subroutine mf6_drive_setup

      !! ================================================================
      subroutine drive_pfas_setup
      !! Q1158: bind SFT's CONCIFLW and CONCROFF beside the drive. A deck with no SFT under sft_path (a flow-only deck) runs the
      !! drive without it and says so in the run's output; an SFT whose reach count is not SFR's is a named stop.
      use pfas_module, only : npfas
      implicit none
      type(c_ptr) :: cp
      integer :: ios
      integer(c_int), pointer :: ncv => null()
      cp = c_null_ptr
      ios = p_get_value_ptr_int(trim(sft_path)//"/NCV"//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) then
        write (*,'(a)') "   SFR drive PFAS: OFF, MF6 has no "//trim(sft_path)//" (no stream transport to price)"
        return
      end if
      call c_f_pointer(cp, ncv)
      if (int(ncv) /= n_sfr) call coupler_fatal("SFR drive PFAS: "//trim(sft_path)//"'s reach count is not SFR's")
      call bind_sft_dbl("CONCIFLW", sft_ciflw)
      call bind_sft_dbl("CONCROFF", sft_croff)
      allocate (drv_pm(size(drv_hin)), drv_pq(size(drv_hin)))
      drv_pm = 0.0_c_double; drv_pq = 0.0_c_double
      allocate (dpf_min(n_sfr), dpf_mro(n_sfr), ciflw_day(n_sfr), croff_day(n_sfr))
      dpf_min = 0.0_c_double; dpf_mro = 0.0_c_double; ciflw_day = 0.0_c_double; croff_day = 0.0_c_double
      open (newunit=dpf_iu, file="mf6_drive_pfas.out", status="replace", action="write")
      write (dpf_iu,'(a,i0,a)') "day swat_kg set_kg dry_kg aqu_kg scale_kg residual_kg   (Q1158, per MF6 day over the driven " // &
        "channels, compound ", pfas_k, ": swat = SWAT+'s PFAS in their inflows; set = SFT CONCIFLW x INFLOW + CONCROFF x " // &
        "RUNOFF as MF6 reads them; residual = swat - set - dry - aqu - scale)"
      flush (dpf_iu)
      dpf_ready = .true.
      write (*,'(a,i0,a,i0,a,a)') "   SFR drive PFAS: ON, compound ", pfas_k, " of the ", npfas, &
        " SWAT+ simulates sets SFT CONCIFLW/CONCROFF on the driven reaches of ", trim(sft_path)
      if (.not. swat_pfas_on) write (*,'(a)') "   SFR drive PFAS: SWAT+ PFAS OFF (mf6.con line 6 = 0), so every concentration set is 0"
      !! Q1158d: the drive cuts SFR at every channel boundary and SWAT+ carries the PFAS between channels (up leg in, drive
      !! out). With no such compound in SWAT+ (no pfas.dat) the groundwater PFAS of each channel leaves at its cut outlet and
      !! reaches no channel below: a named stop, unless mf6.con line 6 = 2 names the run a diagnostic (the routing broken
      !! build, FINDING-TB-DECK-HAS-NO-SWATPLUS-PFAS.md M3).
      if (pfas_k > npfas) then
        if (.not. allow_no_swat_pfas) call coupler_fatal("SFR drive PFAS: the deck runs stream transport (SFT) under the "// &
          "drive but SWAT+ simulates no PFAS compound (no pfas.dat): groundwater PFAS would leave the stream at every channel "// &
          "outlet. Add pfas.dat, or set mf6.con line 6 = 2 for a named diagnostic run")
        write (*,'(a)') "   SFR drive PFAS: DIAGNOSTIC (mf6.con line 6 = 2): SWAT+ simulates no such compound, so every "// &
          "concentration set is 0 and groundwater PFAS leaves the stream at every channel outlet"
      end if
      end subroutine drive_pfas_setup

      subroutine bind_sft_dbl(name, p)
      !! Q1158: bind a per-reach double array of the SFT package at sft_path; a named stop if MF6 does not expose it.
      character(len=*), intent(in) :: name
      real(c_double), pointer, intent(inout) :: p(:)
      type(c_ptr) :: cp
      integer :: ios
      character(len=256) :: addr
      addr = trim(sft_path)//"/"//name
      cp = c_null_ptr
      ios = p_get_value_ptr_double(trim(addr)//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("SFR drive PFAS: cannot bind MF6 variable "//trim(addr))
      call c_f_pointer(cp, p, [n_sfr])
      end subroutine bind_sft_dbl

      !! ================================================================
      subroutine push_drive(first)
      !! Q1137: set SFR INFLOW and RUNOFF from SWAT+'s inflows of this day, after prepare_time_step and before the solve. The day's
      !! first MF6 step computes them; its later sub-steps re-apply them (Q1144). Each two-exit source is processed before its
      !! receiver where the dependencies allow, so its split follows the water injected into the source that day (DESIGN.txt
      !! Addendum 3b); the map's length weight is used for a pair whose source waits on it (a cycle, Addendum 4) and, counted, on a
      !! day the source received none.
      use hydrograph_module, only : ob
      implicit none
      logical, intent(in) :: first
      integer :: k, kk, g, iob, in, e, h, ne, r, s
      real(c_double) :: q, swat, lat, tolat, aqu, ssum, wd, inj, ro
      real(c_double) :: m, latm, pm, d_swat, d_set, d_dry, d_aqu, d_scale
      logical :: dyn
      if (.not. first) then
        drv_inflow(1:n_sfr) = inflow_day(:)
        drv_runoff(1:n_sfr) = runoff_day(:)
        if (dpf_ready) then                            !! Q1158: and the day's PFAS concentrations with them
          sft_ciflw(1:n_sfr) = ciflw_day(:)
          sft_croff(1:n_sfr) = croff_day(:)
        end if
        return
      end if
      d_swat = 0.0_c_double; d_set = 0.0_c_double; d_dry = 0.0_c_double; d_aqu = 0.0_c_double; d_scale = 0.0_c_double
      if (drv_capday /= mf6_daycount) call coupler_fatal( &
        "SFR drive: no inflow capture for this coupled day (mf6_drive_capture must run in command before hydin_output)")
      if (drv_record .and. any(drv_rain(1:n_sfr) /= 0.0_c_double)) drv_raindays = drv_raindays + 1
      drv_s(:) = 0.0_c_double
      do k = 1, size(drv_reach)
        drv_inflow(drv_reach(k)) = 0.0_c_double
        drv_runoff(drv_reach(k)) = 0.0_c_double
        if (dpf_ready) then
          dpf_min(drv_reach(k)) = 0.0_c_double
          dpf_mro(drv_reach(k)) = 0.0_c_double
        end if
      end do
      do k = 1, n_order
        g = drv_order(k); iob = gis_ob(g)
        swat = 0.0_c_double; lat = 0.0_c_double; tolat = 0.0_c_double; aqu = 0.0_c_double; latm = 0.0_c_double
        if (iob > 0) then
          if (ob(iob)%rcv_tot > 0) then
            do in = 1, ob(iob)%rcv_tot
              s = drv_inptr(g) + in - 1
              q = drv_hin(s)                           !! captured before hydin_output zeroed ob%hin_d
              swat = swat + q
              !! Q1158: the PFAS this water carries. The daily drive pushes the captured water itself (q = drv_pq, so m = pm
              !! exactly: q / q is 1 in IEEE arithmetic). The same-day loop pushes a trial's or a mean's volume, priced at the
              !! concentration SWAT+ gave the captured water; the difference is counted as SCALE. Mass with no water is DRY.
              m = 0.0_c_double
              if (dpf_ready) then
                pm = drv_pm(s)
                d_swat = d_swat + pm
                if (drv_pq(s) > 0.0_c_double .and. q > 0.0_c_double) then
                  m = pm * (q / drv_pq(s))
                  d_scale = d_scale + (pm - m)
                else
                  d_dry = d_dry + pm
                end if
              end if
              if (ob(iob)%obtyp_in(in) == "aqu") then
                aqu = aqu + q                          !! Q1130 M1 withholds it (hin_d = 0): injected nowhere
                d_aqu = d_aqu + m                      !! withheld with its water (hcsin_d = 0 there, so 0)
                cycle
              end if
              if (ob(iob)%obtyp_in(in) /= "chandeg" .and. ob(iob)%obtyp_in(in) /= "cha") then
                lat = lat + q                          !! hru, ru, res, recall, ...: lateral
                latm = latm + m
                cycle
              end if
              h = int(ob(ob(iob)%obj_in(in))%gis_id)
              ne = 0; ssum = 0.0_c_double; dyn = .false.
              do e = ent_ptr(g), ent_ptr(g + 1) - 1
                if (ent_src(e) /= h) cycle
                ne = ne + 1; ssum = ssum + drv_s(ent_exit(e)); dyn = ent_dyn(e)   !! one pair: one flag
              end do
              if (ne == 0) then
                lat = lat + q; tolat = tolat + q       !! SWAT+ links h -> g, SFR has no entry for it: lateral, and counted
                latm = latm + m
                cycle
              end if
              if (drv_record .and. ne > 1 .and. dyn .and. .not. (ssum > 0.0_c_double)) drv_fallback = drv_fallback + 1
              do e = ent_ptr(g), ent_ptr(g + 1) - 1
                if (ent_src(e) /= h) cycle
                if (ne == 1) then
                  wd = 1.0_c_double
                else if (ent_dyn(e) .and. ssum > 0.0_c_double) then
                  wd = drv_s(ent_exit(e)) / ssum
                  if (drv_record) drv_cum_moved = drv_cum_moved + 0.5_c_double * abs(wd - ent_w(e)) * q
                else
                  wd = ent_w(e)
                end if
                drv_inflow(ent_reach(e)) = drv_inflow(ent_reach(e)) + wd * q
                if (dpf_ready) dpf_min(ent_reach(e)) = dpf_min(ent_reach(e)) + wd * m
              end do
            end do
          end if
        end if
        inj = 0.0_c_double; ro = 0.0_c_double
        do kk = drv_ptr(g), drv_ptr(g + 1) - 1
          r = drv_reach(kk)
          drv_runoff(r) = lat * drv_wlen(kk)
          if (dpf_ready) dpf_mro(r) = latm * drv_wlen(kk)
          inj = inj + drv_inflow(r); ro = ro + drv_runoff(r)
          drv_s(drv_exit(r)) = drv_s(drv_exit(r)) + drv_inflow(r) + drv_runoff(r)
        end do
        if (iob > 0 .and. drv_record) then
          if (drv_iu /= 0) write (drv_iu,'(i0,1x,i0,5(1x,es16.8))') mf6_daycount, g, swat, inj, ro, tolat, aqu
          drv_cum_swat = drv_cum_swat + swat; drv_cum_in = drv_cum_in + inj; drv_cum_ro = drv_cum_ro + ro
          drv_cum_tolat = drv_cum_tolat + tolat; drv_cum_aqu = drv_cum_aqu + aqu
        end if
      end do
      if (drv_iu /= 0 .and. drv_record) flush (drv_iu)
      inflow_day(:) = drv_inflow(1:n_sfr)
      runoff_day(:) = drv_runoff(1:n_sfr)
      if (dpf_ready) then
        !! Q1158: concentration = mass / volume per driven reach, in ng/L (kg * 1e9 / m3). A reach given mass with no volume
        !! (a zero split weight times a positive flow cannot do it, so only rounding) books it DRY. SET is read back from the
        !! arrays MF6 reads, times the volumes it reads, so the check closes on the object, not on this routine's own sums.
        do k = 1, size(drv_reach)
          r = drv_reach(k)
          sft_ciflw(r) = 0.0_c_double; sft_croff(r) = 0.0_c_double
          if (drv_inflow(r) > 0.0_c_double) then
            sft_ciflw(r) = dpf_min(r) * 1.0e9_c_double / drv_inflow(r)
          else
            d_dry = d_dry + dpf_min(r)
          end if
          if (drv_runoff(r) > 0.0_c_double) then
            sft_croff(r) = dpf_mro(r) * 1.0e9_c_double / drv_runoff(r)
          else
            d_dry = d_dry + dpf_mro(r)
          end if
          d_set = d_set + (sft_ciflw(r) * drv_inflow(r) + sft_croff(r) * drv_runoff(r)) * 1.0e-9_c_double
        end do
        ciflw_day(:) = sft_ciflw(1:n_sfr)
        croff_day(:) = sft_croff(1:n_sfr)
        if (drv_record) then
          dpf_cum_swat = dpf_cum_swat + d_swat; dpf_cum_set = dpf_cum_set + d_set
          dpf_cum_dry = dpf_cum_dry + d_dry; dpf_cum_aqu = dpf_cum_aqu + d_aqu; dpf_cum_scale = dpf_cum_scale + d_scale
          if (dpf_iu /= 0) then
            write (dpf_iu,'(i0,6(1x,es16.8))') mf6_daycount, d_swat, d_set, d_dry, d_aqu, d_scale, &
              d_swat - d_set - d_dry - d_aqu - d_scale
            flush (dpf_iu)
          end if
        end if
      end if
      end subroutine push_drive

      !! ================================================================
      subroutine bind_sfr_dbl(name, p)
      !! Q1137: bind a per-reach double array of the SFR package GWFLOW belongs to; a named stop if MF6 does not expose it.
      character(len=*), intent(in) :: name
      real(c_double), pointer, intent(inout) :: p(:)
      type(c_ptr) :: cp
      integer :: ios
      character(len=256) :: addr
      addr = gwf_addr(1:index(gwf_addr, "/", back=.true.))//name
      cp = c_null_ptr
      ios = p_get_value_ptr_double(trim(addr)//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("SFR drive: cannot bind MF6 variable "//trim(addr))
      call c_f_pointer(cp, p, [n_sfr])
      end subroutine bind_sfr_dbl

      subroutine bind_sfr_int(name, p, n)
      !! Q1137: bind an integer array of that SFR package (IA, JA, IDIR) with n elements; a named stop if MF6 does not expose it.
      character(len=*), intent(in) :: name
      integer(c_int), pointer, intent(inout) :: p(:)
      integer, intent(in) :: n
      type(c_ptr) :: cp
      integer :: ios
      character(len=256) :: addr
      addr = gwf_addr(1:index(gwf_addr, "/", back=.true.))//name
      cp = c_null_ptr
      ios = p_get_value_ptr_int(trim(addr)//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("SFR drive: cannot bind MF6 variable "//trim(addr))
      if (n < 1) call coupler_fatal("SFR drive: MF6 variable "//trim(addr)//" is empty")
      call c_f_pointer(cp, p, [n])
      end subroutine bind_sfr_int

      !! ================================================================
      subroutine file_sha256(path, hex, nbytes)
      !! Q1137: SHA-256 (FIPS 180-4) of a file's bytes, as 64 lowercase hex characters, so the run log names the exact map the
      !! coupler read. 32-bit words are held in int64 and masked, so no signed overflow can occur. hex = "" if the file cannot be
      !! read. Checked against sha256sum on files of 0-100000 bytes, every padding boundary included (q1137 scratch test).
      use iso_fortran_env, only : int8, int64
      character(len=*), intent(in) :: path
      character(len=64), intent(out) :: hex
      integer(int64), intent(out) :: nbytes
      integer(int64), parameter :: M32 = 4294967295_int64
      integer(int64), parameter :: K(64) = [ &
        int(z'428a2f98',int64), int(z'71374491',int64), int(z'b5c0fbcf',int64), int(z'e9b5dba5',int64), &
        int(z'3956c25b',int64), int(z'59f111f1',int64), int(z'923f82a4',int64), int(z'ab1c5ed5',int64), &
        int(z'd807aa98',int64), int(z'12835b01',int64), int(z'243185be',int64), int(z'550c7dc3',int64), &
        int(z'72be5d74',int64), int(z'80deb1fe',int64), int(z'9bdc06a7',int64), int(z'c19bf174',int64), &
        int(z'e49b69c1',int64), int(z'efbe4786',int64), int(z'0fc19dc6',int64), int(z'240ca1cc',int64), &
        int(z'2de92c6f',int64), int(z'4a7484aa',int64), int(z'5cb0a9dc',int64), int(z'76f988da',int64), &
        int(z'983e5152',int64), int(z'a831c66d',int64), int(z'b00327c8',int64), int(z'bf597fc7',int64), &
        int(z'c6e00bf3',int64), int(z'd5a79147',int64), int(z'06ca6351',int64), int(z'14292967',int64), &
        int(z'27b70a85',int64), int(z'2e1b2138',int64), int(z'4d2c6dfc',int64), int(z'53380d13',int64), &
        int(z'650a7354',int64), int(z'766a0abb',int64), int(z'81c2c92e',int64), int(z'92722c85',int64), &
        int(z'a2bfe8a1',int64), int(z'a81a664b',int64), int(z'c24b8b70',int64), int(z'c76c51a3',int64), &
        int(z'd192e819',int64), int(z'd6990624',int64), int(z'f40e3585',int64), int(z'106aa070',int64), &
        int(z'19a4c116',int64), int(z'1e376c08',int64), int(z'2748774c',int64), int(z'34b0bcb5',int64), &
        int(z'391c0cb3',int64), int(z'4ed8aa4a',int64), int(z'5b9cca4f',int64), int(z'682e6ff3',int64), &
        int(z'748f82ee',int64), int(z'78a5636f',int64), int(z'84c87814',int64), int(z'8cc70208',int64), &
        int(z'90befffa',int64), int(z'a4506ceb',int64), int(z'bef9a3f7',int64), int(z'c67178f2',int64) ]
      character(len=16), parameter :: HD = "0123456789abcdef"
      integer(int64) :: H(8), W(64), a, b, c, d, e, f, g, hh, t1, t2, fsize, total, bitlen
      integer(int8), allocatable :: buf(:)
      integer(int64), allocatable :: m(:)
      integer :: iu, ios, i, j, blk, o
      hex = ""; nbytes = -1
      open (newunit=iu, file=path, access="stream", form="unformatted", action="read", status="old", iostat=ios)
      if (ios /= 0) return
      inquire (unit=iu, size=fsize)
      allocate (buf(max(fsize, 1_int64)))
      if (fsize > 0) read (iu, iostat=ios) buf(1:fsize)
      close (iu)
      if (ios /= 0 .or. fsize < 0) return
      nbytes = fsize
      total = ((fsize + 8) / 64 + 1) * 64                    !! message + 0x80 + zeros + 8-byte length, a multiple of 64
      allocate (m(total)); m = 0
      do i = 1, int(fsize)
        m(i) = iand(int(buf(i), int64), 255_int64)
      end do
      m(fsize + 1) = 128
      bitlen = fsize * 8
      do j = 0, 7
        m(total - j) = iand(ishft(bitlen, -8 * j), 255_int64)
      end do
      H = [ int(z'6a09e667',int64), int(z'bb67ae85',int64), int(z'3c6ef372',int64), int(z'a54ff53a',int64), &
            int(z'510e527f',int64), int(z'9b05688c',int64), int(z'1f83d9ab',int64), int(z'5be0cd19',int64) ]
      do blk = 0, int(total / 64) - 1
        o = blk * 64
        do i = 1, 16
          W(i) = ior(ior(ishft(m(o+4*i-3), 24), ishft(m(o+4*i-2), 16)), ior(ishft(m(o+4*i-1), 8), m(o+4*i)))
        end do
        do i = 17, 64
          W(i) = iand(sig1(W(i-2)) + W(i-7) + sig0(W(i-15)) + W(i-16), M32)
        end do
        a = H(1); b = H(2); c = H(3); d = H(4); e = H(5); f = H(6); g = H(7); hh = H(8)
        do i = 1, 64
          t1 = iand(hh + bsig1(e) + ieor(iand(e, f), iand(iand(not(e), M32), g)) + K(i) + W(i), M32)
          t2 = iand(bsig0(a) + ieor(ieor(iand(a, b), iand(a, c)), iand(b, c)), M32)
          hh = g; g = f; f = e; e = iand(d + t1, M32); d = c; c = b; b = a; a = iand(t1 + t2, M32)
        end do
        H(1) = iand(H(1) + a, M32); H(2) = iand(H(2) + b, M32); H(3) = iand(H(3) + c, M32); H(4) = iand(H(4) + d, M32)
        H(5) = iand(H(5) + e, M32); H(6) = iand(H(6) + f, M32); H(7) = iand(H(7) + g, M32); H(8) = iand(H(8) + hh, M32)
      end do
      do i = 1, 8
        do j = 1, 8
          o = int(iand(ishft(H(i), -4 * (8 - j)), 15_int64)) + 1
          hex(8*(i-1)+j:8*(i-1)+j) = HD(o:o)
        end do
      end do
      contains
        integer(int64) function rotr(x, n)
          integer(int64), intent(in) :: x
          integer, intent(in) :: n
          rotr = iand(ior(ishft(x, -n), ishft(x, 32 - n)), M32)
        end function rotr
        integer(int64) function bsig0(x)
          integer(int64), intent(in) :: x
          bsig0 = ieor(ieor(rotr(x, 2), rotr(x, 13)), rotr(x, 22))
        end function bsig0
        integer(int64) function bsig1(x)
          integer(int64), intent(in) :: x
          bsig1 = ieor(ieor(rotr(x, 6), rotr(x, 11)), rotr(x, 25))
        end function bsig1
        integer(int64) function sig0(x)
          integer(int64), intent(in) :: x
          sig0 = ieor(ieor(rotr(x, 7), rotr(x, 18)), ishft(x, -3))
        end function sig0
        integer(int64) function sig1(x)
          integer(int64), intent(in) :: x
          sig1 = ieor(ieor(rotr(x, 17), rotr(x, 19)), ishft(x, -10))
        end function sig1
      end subroutine file_sha256

      !! ---- helpers --------------------------------------------------
      !! ================================================================
      !!  Q1167 (TWO-WAY-SAME-DAY)
      !! ================================================================
      subroutine sameday_mode_line
      !! Q1167: read mf6_sameday.con and print the run's same-day mode once, after the SFR drive's line. The switch is the
      !! file's presence, so the run says itself which side it ran on: ON names the file's sha256, every setting and the
      !! MODFLOW 6 library's version; a planted fault is a setting and is named with the others. A key the reader does not
      !! know, or a value outside its range, is a named stop.
      !!   exchange   sameday | lagged     (default sameday)   lagged = yesterday's exchange, for the identity rows
      !!   phases     2 | 1                (default 2)         1 = the engine's one-pass object order
      !!   trials     0..9                 (default 0)         exchange lagged only: discarded trials a day (row I3)
      !!   tol_rel    real >= 0            (default 1.0e-6)    the loop's tolerance: this share of a channel's inflow ...
      !!   tol_abs    real >= 0            (default 1.0e-3)    ... plus this many m3 per channel-day
      !!   max_sweeps 1..1000              (default 400)       also capped by the flow solution's MXITER
      !!   mean_from  auto | 0..1000       (default auto)      a day's pushes after this many sweeps are the mean of the newest
      !!                                                       trial and the inflows last pushed; auto = the longest chain of
      !!                                                       D plus 2; 0 = never
      !!   wait_s     1..3600              (default 600)       the parent's bound on one trial child
      !!   hold       off | watch | healthy | converged (default off)  exchange sameday only: what the loop does after a
      !!                                                       flow iteration that is broken (healthy) or broken or not
      !!                                                       converged (converged); watch records the test only. It is
      !!                                                       not in the mode line: sameday_setup prints its own line
      !!   cycle      real > 0, m3         (no default: off when absent)  exchange sameday only: a two-state cycle of the
      !!                                                       trials held for 8 tests, at or under this size at every
      !!                                                       channel, closes the day on record. Not in the mode line:
      !!                                                       sameday_setup prints its own line. Once only
      !!   cycle_period  2..8              (default 2; needs cycle)  step 5b: the longest cycle asked about, in states.
      !!                                                       With the key the loop keeps a run for each period from
      !!                                                       2 to this, and the cycle prints name the period. Not
      !!                                                       in the mode line. Once only
      !!   plant      none | second_push | drop_channel | inproc_trial | replay_prev | child_open | child_write | break_iter
      use iso_fortran_env, only : int64
      implicit none
      character(len=64) :: hx, key, val
      character(len=12) :: mftxt
      character(len=600) :: line
      character(kind=c_char) :: cver(512)
      character(len=60) :: ver
      procedure(bmi_str), pointer :: p_get_version
      type(c_funptr) :: fp
      integer(int64) :: nb
      integer :: iu, ios, ix, i
      logical :: have, rule_set, cyc_set, per_set
      rule_set = .false.; cyc_set = .false.; per_set = .false.
      inquire (file="mf6_sameday.con", exist=have)
      if (.not. have) then
        sd_mode = " MF6 COUPLER: same-day OFF (no mf6_sameday.con)"
        write (*,'(a)') trim(sd_mode)
        return
      end if
      call file_sha256("mf6_sameday.con", hx, nb)
      if (len_trim(hx) == 0) call coupler_fatal("mf6_sameday.con is present but cannot be read")
      sd_on = .true.; sd_same = .true.; sd_two = .true.
      open (newunit=iu, file="mf6_sameday.con", status="old", action="read")
      do
        read (iu,'(a)',iostat=ios) line
        if (ios /= 0) exit
        ix = index(line, "!")
        if (ix > 0) line = line(:ix-1)
        do i = 1, len(line)
          if (line(i:i) == char(9)) line(i:i) = " "
        end do
        line = adjustl(line)
        if (len_trim(line) == 0) cycle
        ix = index(trim(line), " ")
        if (ix == 0) call coupler_fatal("mf6_sameday.con: a key without a value: "//trim(line))
        key = line(:ix-1)
        line = adjustl(line(ix+1:))
        ix = index(trim(line), " ")
        if (ix > 0) call coupler_fatal("mf6_sameday.con: more than one value for key "//trim(key))
        val = trim(line)
        ios = 0
        select case (trim(key))
        case ("exchange")
          if (val /= "sameday" .and. val /= "lagged") ios = 1
          sd_same = (val == "sameday")
        case ("phases")
          if (val /= "1" .and. val /= "2") ios = 1
          sd_two = (val == "2")
        case ("trials")
          read (val,*,iostat=ios) sd_trials
          if (ios == 0 .and. (sd_trials < 0 .or. sd_trials > 9)) ios = 1
        case ("tol_rel")
          read (val,*,iostat=ios) sd_tol_rel
          if (ios == 0 .and. .not. (sd_tol_rel >= 0.0_c_double)) ios = 1
        case ("tol_abs")
          read (val,*,iostat=ios) sd_tol_abs
          if (ios == 0 .and. .not. (sd_tol_abs >= 0.0_c_double)) ios = 1
        case ("max_sweeps")
          read (val,*,iostat=ios) sd_cap
          if (ios == 0 .and. (sd_cap < 1 .or. sd_cap > 1000)) ios = 1
        case ("mean_from")
          if (val == "auto") then
            sd_mean_from = -1
          else
            read (val,*,iostat=ios) sd_mean_from
            if (ios == 0 .and. (sd_mean_from < 0 .or. sd_mean_from > 1000)) ios = 1
          end if
        case ("trial_rule")
          if (val /= "share" .and. val /= "plain") ios = 1
          sd_prop = (val == "share"); rule_set = .true.
        case ("trace_from")
          read (val,*,iostat=ios) sd_trace_from
          if (ios == 0 .and. (sd_trace_from < 0 .or. sd_trace_from > 1000)) ios = 1
        case ("trace_day")
          read (val,*,iostat=ios) sd_trace_day
          if (ios == 0 .and. sd_trace_day < 1) ios = 1
        case ("wait_s")
          read (val,*,iostat=ios) sd_wait
          if (ios == 0 .and. (sd_wait < 1 .or. sd_wait > 3600)) ios = 1
        case ("hold")
          select case (trim(val))
          case ("off")
            sd_hold = 0
          case ("watch")
            sd_hold = 1
          case ("healthy")
            sd_hold = 2
          case ("converged")
            sd_hold = 3
          case default
            ios = 1
          end select
        case ("cycle")
          if (cyc_set) call coupler_fatal("mf6_sameday.con: key cycle is given twice")
          cyc_set = .true.
          read (val,*,iostat=ios) sd_cycle
          if (ios == 0) then
            if (.not. (sd_cycle > 0.0_c_double .and. sd_cycle <= huge(sd_cycle))) ios = 1
          end if
          if (ios /= 0) sd_cycle = 0.0_c_double
        case ("cycle_period")
          if (per_set) call coupler_fatal("mf6_sameday.con: key cycle_period is given twice")
          per_set = .true.
          read (val,*,iostat=ios) sd_cyc_pmax
          if (ios == 0 .and. (sd_cyc_pmax < 2 .or. sd_cyc_pmax > sd_cyc_hmax)) ios = 1
          if (ios /= 0) sd_cyc_pmax = 2
        case ("plant")
          select case (trim(val))
          case ("none", "second_push", "drop_channel", "inproc_trial", "replay_prev", "child_open", "child_write", "break_iter")
            sd_plant = val(1:len(sd_plant))
          case default
            ios = 1
          end select
        case default
          call coupler_fatal("mf6_sameday.con: unknown key "//trim(key))
        end select
        if (ios /= 0) call coupler_fatal("mf6_sameday.con: value not accepted for key "//trim(key)//": "//trim(val))
      end do
      close (iu)
      !! settings that do not go together are refused: each planted fault belongs to one row's arm
      if (sd_same .and. .not. sd_two) call coupler_fatal("mf6_sameday.con: exchange sameday needs phases 2")
      if (sd_same .and. sd_trials /= 0) call coupler_fatal( &
        "mf6_sameday.con: trials is for exchange lagged (the same-day loop runs its own trials)")
      if (.not. sd_two .and. sd_trials /= 0) call coupler_fatal("mf6_sameday.con: trials needs phases 2")
      if (.not. sd_same .and. rule_set) call coupler_fatal( &
        "mf6_sameday.con: trial_rule is for exchange sameday (a trial under exchange lagged applies the volume)")
      if (.not. sd_same .and. sd_trace_from > 0) call coupler_fatal("mf6_sameday.con: trace_from needs exchange sameday")
      if (.not. sd_same) sd_prop = .false.
      if (.not. sd_same .and. sd_hold /= 0) call coupler_fatal( &
        "mf6_sameday.con: hold is for exchange sameday (the lagged mode has no exchange loop to hold)")
      if (per_set .and. .not. cyc_set) call coupler_fatal("mf6_sameday.con: cycle_period needs cycle")
      if (.not. sd_same .and. per_set) call coupler_fatal( &
        "mf6_sameday.con: cycle_period is for exchange sameday (the lagged mode has no exchange loop to close)")
      sd_cyc_per = per_set
      if (.not. sd_same .and. cyc_set) call coupler_fatal( &
        "mf6_sameday.con: cycle is for exchange sameday (the lagged mode has no exchange loop to close)")
      select case (trim(sd_plant))
      case ("break_iter")
        if (.not. sd_same .or. sd_hold == 0) call coupler_fatal( &
          "mf6_sameday.con: plant break_iter needs exchange sameday and hold watch, healthy or converged")
      case ("second_push")
        if (sd_same) call coupler_fatal("mf6_sameday.con: plant second_push needs exchange lagged")
      case ("drop_channel")
        if (sd_same .or. .not. sd_two) call coupler_fatal("mf6_sameday.con: plant drop_channel needs exchange lagged and phases 2")
      case ("inproc_trial")
        if (sd_same .or. sd_trials < 1) call coupler_fatal("mf6_sameday.con: plant inproc_trial needs exchange lagged and trials above 0")
      case ("replay_prev")
        if (.not. sd_same) call coupler_fatal("mf6_sameday.con: plant replay_prev needs exchange sameday")
      case ("child_open", "child_write")
        if (.not. sd_same .and. sd_trials < 1) call coupler_fatal( &
          "mf6_sameday.con: plants child_open and child_write need a trial (exchange sameday, or trials above 0)")
      end select
      !! the library's own version text: the solve-level path differs between MODFLOW 6 versions
      ver = "version not exported"
      fp = c_dlsym(mf6_handle, "get_version"//c_null_char)
      if (c_associated(fp)) then
        call c_f_procpointer(fp, p_get_version)
        cver = c_null_char
        if (p_get_version(cver) == 0) then
          ver = ""
          do i = 1, min(len(ver), size(cver))
            if (cver(i) == c_null_char) exit
            ver(i:i) = cver(i)
          end do
        end if
      end if
      if (sd_mean_from < 0) then
        mftxt = "auto"
      else
        write (mftxt,'(i0)') sd_mean_from
      end if
      write (sd_mode,'(a,a,a,a,a,i0,a,i0,a,es9.3,a,es9.3,a,i0,a,i0,a,a,a,a,a,i0,a,i0,a,a,a,a)') &
        " MF6 COUPLER: same-day ON, mf6_sameday.con sha256 ", &
        hx, ", exchange ", merge("sameday", "lagged ", sd_same), ", phases ", merge(2, 1, sd_two), ", trials ", sd_trials, &
        ", tol_rel ", sd_tol_rel, ", tol_abs ", sd_tol_abs, " m3, max_sweeps ", sd_cap, ", wait_s ", sd_wait, &
        ", mean_from ", trim(mftxt), ", trial_rule ", merge("share", "plain", sd_prop), ", trace_from ", sd_trace_from, &
        ", trace_day ", sd_trace_day, ", plant ", trim(sd_plant), ", MODFLOW 6 ", trim(ver)
      write (*,'(a)') trim(sd_mode)
      end subroutine sameday_mode_line

      !! ================================================================
      subroutine sameday_setup
      !! Q1167: same-day mode's named refusals, MF6's solve-level entry points, the set D and mf6_sameday.out. Called at the
      !! end of mf6_coupler_init; a no-op without mf6_sameday.con.
      use hydrograph_module, only : ob, sp_ob, sp_ob1
      use maximum_data_module, only : db_mx
      use basin_module, only : bsn_cc
      use mf6_trial, only : trial_threads
!$    use omp_lib, only : omp_get_max_threads
      implicit none
      type(c_ptr) :: cp
      integer(c_int), pointer :: iarr(:)
      integer(c_int) :: nsol
      integer, allocatable :: lev(:)
      character(len=300) :: msg
      character(len=64) :: addr
      integer :: i, in, e, k, g, iob, ios, nthr, nper, inats, ncha, nres, noth, ndrop, ic
      logical :: found, changed
      real(c_double), pointer :: ztop(:), zbot(:)
      character(len=300) :: hmsg
      character(len=400) :: cmsg         !! step 5: the cycle key's own line
      character(len=80) :: k3txt         !! step 5: the sweeps header's clause for kind 3, empty without the key

      if (.not. sd_on) return
      if (.not. (drv_ready .and. bf_ready)) call coupler_fatal( &
        "same-day: mf6_sameday.con needs mf6_drive.map and mf6_baseflow.map beside it")
      if (gwf_cadence /= 1) call coupler_fatal("same-day: the flow cadence of mf6.con must be 1 day")
      if (db_mx%wallo_db /= 0 .or. db_mx%mallo_db /= 0 .or. bsn_cc%gwflow /= 0) call coupler_fatal( &
        "same-day: water allocation, manure allocation and gwflow are refused (with them the engine reorders no objects)")
      nthr = 1
!$    nthr = omp_get_max_threads()
      if (nthr > 1) then
        write (msg,'(a,i0,a)') "same-day: the run is set for ", nthr, " OpenMP threads; exactly 1 is required"
        call coupler_fatal(trim(msg))
      end if
      nthr = trial_threads()
      if (nthr /= 1) then
        write (msg,'(a,i0,a)') "same-day: the process holds ", nthr, &
          " threads; exactly 1 is required (-1 = the count could not be read)"
        call coupler_fatal(trim(msg))
      end if

      !! --- MF6's solve-level entry points ---
      if (.not. resolve_xmi()) call coupler_fatal( &
        "same-day: the MF6 library does not export get_subcomponent_count, prepare_solve, solve and finalize_solve")
      nsol = 0
      ios = p_get_subcomponent_count(nsol)
      if (ios /= 0 .or. nsol < 1) call coupler_fatal("same-day: MF6 reports no solution")
      sd_nsol = int(nsol)
      allocate (sd_mxiter(sd_nsol))
      do i = 1, sd_nsol
        write (addr,'(a,i0,a)') "SLN_", i, "/MXITER"
        sd_mxiter(i) = mf6_int_scalar(trim(addr), found)
        if (.not. found .or. sd_mxiter(i) < 1) call coupler_fatal("same-day: cannot read MF6 variable "//trim(addr))
      end do
      sd_cap = min(sd_cap, sd_mxiter(1))       !! MF6 sizes its per-iteration arrays by MXITER
      if (trim(sd_plant) == "second_push" .and. sd_mxiter(1) < 2) call coupler_fatal( &
        "same-day: plant second_push needs a flow MXITER above 1")

      !! --- TWO-WAY-SD-NONCONV: the bound of the hold rule's test, from the grid (DIS/TOP and DIS/BOT hold one value for
      !!     each active cell) ---
      hmsg = ""
      if (sd_hold /= 0) then
        sd_h_nodes = mf6_int_scalar("MODFLOW_SFR/DIS/NODES", found)
        if (.not. found .or. sd_h_nodes < 1) call coupler_fatal("same-day: hold: cannot read MF6 variable MODFLOW_SFR/DIS/NODES")
        sd_h_nodesuser = mf6_int_scalar("MODFLOW_SFR/DIS/NODESUSER", found)
        if (.not. found) call coupler_fatal("same-day: hold: cannot read MF6 variable MODFLOW_SFR/DIS/NODESUSER")
        cp = c_null_ptr
        ios = p_get_value_ptr_double("MODFLOW_SFR/DIS/TOP"//c_null_char, cp)
        if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("same-day: hold: cannot read MF6 variable MODFLOW_SFR/DIS/TOP")
        call c_f_pointer(cp, ztop, [sd_h_nodes])
        cp = c_null_ptr
        ios = p_get_value_ptr_double("MODFLOW_SFR/DIS/BOT"//c_null_char, cp)
        if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("same-day: hold: cannot read MF6 variable MODFLOW_SFR/DIS/BOT")
        call c_f_pointer(cp, zbot, [sd_h_nodes])
        sd_ztop = maxval(ztop(1:sd_h_nodes)); sd_zbot = minval(zbot(1:sd_h_nodes))
        sd_span = sd_ztop - sd_zbot
        if (.not. (sd_span > 0.0_c_double .and. sd_span <= huge(sd_span))) call coupler_fatal( &
          "same-day: hold: the flow model's vertical span (largest cell top minus smallest cell bottom) is not a positive number")
        write (hmsg,'(a,a,a,f0.3,a,f0.3,a,f0.3,a,i0,a)') " MF6 COUPLER: same-day hold ", &
          trim(merge("watch    ", merge("healthy  ", "converged", sd_hold == 2), sd_hold == 1)), &
          ": a flow iteration is broken when its largest head change is not finite or above the span ", sd_span, &
          " m (largest cell top ", sd_ztop, " m, smallest cell bottom ", sd_zbot, " m, ", sd_h_nodes, " active cells)"
      end if

      !! --- one MF6 time step per coupled day: no ATS, NSTP = 1 in every stress period ---
      inats = mf6_int_scalar("TDIS/INATS", found)
      if (.not. found) call coupler_fatal("same-day: cannot read MF6 variable TDIS/INATS")
      if (inats > 0) call coupler_fatal("same-day: the simulation has an ATS file; one MF6 time step per day is required")
      nper = mf6_int_scalar("TDIS/NPER", found)
      if (.not. found .or. nper < 1) call coupler_fatal("same-day: cannot read MF6 variable TDIS/NPER")
      cp = c_null_ptr
      ios = p_get_value_ptr_int("TDIS/NSTP"//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("same-day: cannot read MF6 variable TDIS/NSTP")
      call c_f_pointer(cp, iarr, [nper])
      if (any(iarr(1:nper) /= 1)) then
        write (msg,'(a,i0,a,i0,a)') "same-day: ", count(iarr(1:nper) /= 1), " of ", nper, &
          " stress periods have NSTP other than 1; one MF6 time step per day is required"
        call coupler_fatal(trim(msg))
      end if

      !! --- the set D: every coupled channel (a reach of mf6_baseflow.map, or driven) and every object downstream of one ---
      allocate (sd_in_d(sp_ob%objs)); sd_in_d = .false.
      do e = 1, n_bf
        g = bf_gis(e)
        if (g < 0 .or. g > max_gis) cycle
        if (gis_ob(g) > 0) sd_in_d(gis_ob(g)) = .true.
      end do
      do k = 1, n_order
        if (gis_ob(drv_order(k)) > 0) sd_in_d(gis_ob(drv_order(k))) = .true.
      end do
      ndrop = 0
      if (trim(sd_plant) == "drop_channel") then
        !! planted (row I2): the first coupled channel, in command order, that receives from another coupled channel is left
        !! out of D, so it runs in phase 1, before the water it receives exists
        ic = sp_ob1%objs
        do while (ic /= 0 .and. ndrop == 0)
          if (sd_in_d(ic)) then
            do in = 1, ob(ic)%rcv_tot
              if (sd_in_d(ob(ic)%obj_in(in))) then
                ndrop = ic; exit
              end if
            end do
          end if
          ic = ob(ic)%cmd_next
        end do
        if (ndrop == 0) call coupler_fatal("same-day: plant drop_channel found no coupled channel that receives from another")
        sd_drop_gis = int(ob(ndrop)%gis_id)
      end if
      do
        changed = .false.
        do i = 1, sp_ob%objs
          if (sd_in_d(i)) cycle
          do in = 1, ob(i)%rcv_tot
            if (sd_in_d(ob(i)%obj_in(in))) then
              sd_in_d(i) = .true.; changed = .true.; exit
            end if
          end do
        end do
        if (.not. changed) exit
      end do
      if (ndrop > 0) sd_in_d(ndrop) = .false.
      !! counts for the record: D by object type, and the longest chain of D objects (the loop needs at most that many sweeps
      !! at fixed heads, DESIGN.md section 6)
      ncha = 0; nres = 0; noth = 0; sd_levels = 0
      allocate (lev(sp_ob%objs)); lev = 0
      ic = sp_ob1%objs
      do while (ic /= 0)
        if (sd_in_d(ic)) then
          lev(ic) = 1
          do in = 1, ob(ic)%rcv_tot
            iob = ob(ic)%obj_in(in)
            if (sd_in_d(iob)) lev(ic) = max(lev(ic), lev(iob) + 1)
          end do
          sd_levels = max(sd_levels, lev(ic))
          select case (trim(ob(ic)%typ))
          case ("chandeg", "cha")
            ncha = ncha + 1
          case ("res")
            nres = nres + 1
          case default
            noth = noth + 1
          end select
        end if
        ic = ob(ic)%cmd_next
      end do
      deallocate (lev)
      sd_nd = ncha + nres + noth
      if (sd_nd /= count(sd_in_d)) call coupler_fatal("same-day: an object of D is not in the command order")

      allocate (sd_hin_new(size(drv_hin)), sd_hin_push(size(drv_hin)), sd_hin_keep(size(drv_hin)))
      sd_hin_new = 0.0_c_double; sd_hin_push = 0.0_c_double; sd_hin_keep = 0.0_c_double
      allocate (sd_pm_new(size(drv_hin)), sd_pm_push(size(drv_hin)), sd_pm_keep(size(drv_hin)))
      sd_pm_new = 0.0_c_double; sd_pm_push = 0.0_c_double; sd_pm_keep = 0.0_c_double
      allocate (sd_tvec(2 * size(drv_hin) + 1))           !! Q1158c and step 5c: volumes, their PFAS, the unmet volume last
      sd_tvec = 0.0_c_double
      if (sd_cycle > 0.0_c_double) then
        allocate (sd_cyc_t1(size(drv_hin)), sd_cyc_t2(size(drv_hin)))
        sd_cyc_t1 = 0.0_c_double; sd_cyc_t2 = 0.0_c_double
        if (sd_cyc_per) then
          allocate (sd_cyc_th(size(drv_hin), sd_cyc_hmax)); sd_cyc_th = 0.0_c_double
        end if
      end if
      allocate (sd_bf_old(0:max_gis)); sd_bf_old = 0.0_c_double
      allocate (sd_gain(0:max_gis), sd_loss(0:max_gis), sd_supply(0:max_gis), sd_share(0:max_gis), sd_shared(0:max_gis))
      sd_gain = 0.0_c_double; sd_loss = 0.0_c_double; sd_supply = 0.0_c_double; sd_share = 1.0_c_double
      sd_shared = .false.
      cb_record = .not. sd_same
      call sd_day_reset
      !! mean_from auto: the first sweeps push the newest trial whole, for as many sweeps as the longest chain of D is
      !! long, plus 2. Under the share rule a channel SFR dried passes water on only after SFR has been given the new
      !! inflow, so a chain that wets opens one level a sweep; a mean before that would halve each step of it. Whether
      !! the mean is needed at all is not known: smoke s2 (volume trials, the mean from sweep 20) did not close its day 3
      !! in 200 sweeps, and the heads move every sweep, so no count of sweeps is a bound.
      if (sd_mean_from < 0) sd_mean_from = sd_levels + 2

      write (msg,'(11(a,i0))') " MF6 COUPLER: same-day set D holds ", sd_nd, " of ", &
        sp_ob%objs, " objects (", ncha, " channels, ", nres, " reservoirs, ", noth, " other), longest chain ", sd_levels, &
        "; solutions ", sd_nsol, ", flow MXITER ", sd_mxiter(1), ", sweep cap ", sd_cap, "; inflow values per trial ", &
        size(drv_hin), "; mean rule after sweep ", sd_mean_from
      if (ndrop > 0) write (msg(len_trim(msg)+1:),'(a,i0)') "; PLANTED: left out of D the channel with gis ", sd_drop_gis
      write (*,'(a)') trim(msg)
      open (newunit=sd_iu, file="mf6_sameday.out", status="replace", action="write")
      write (sd_iu,'(a)') trim(adjustl(sd_mode))
      write (sd_iu,'(a)') trim(adjustl(msg))
      write (sd_iu,'(a)') "day sweeps trials mean_rule it1 conv1 it2 conv2 dmax_m3 dmax_gis nval ndiff   (Q1167, per coupled " // &
        "day: sweeps = flow outer iterations fed by a trial; trials = trial passes; mean_rule = 1 if a push was the mean of " // &
        "the newest trial and the inflows last pushed; itN convN = solution N's outer iterations and converged flag, -1 = no such solution; dmax = largest " // &
        "change of a channel's inflow at the loop's end and its channel; nval ndiff = inflow values compared between the " // &
        "committed pass and the last trial, and how many differ)"
      flush (sd_iu)
      if (sd_same) then
        !! one row per test of the loop: what the day's row cannot show is how the change fell from sweep to sweep
        k3txt = ""
        if (sd_cycle > 0.0_c_double) k3txt = "; 3 the trial that applies the volume when the day closes by cycle"
        open (newunit=sd_sw_iu, file="mf6_sameday_sweeps.out", status="replace", action="write")
        write (sd_sw_iu,'(a)') "day sweep trials conv mean dmax_m3 dmax_gis nout kind   (Q1167, per test of the " // &
          "exchange loop: sweep = " // &
          "flow outer iterations so far this day; conv = MF6's converged flag of the last one; mean = 1 if the last push " // &
          "was a mean; dmax_m3 dmax_gis = the largest change of a channel's inflow between the newest trial and the last " // &
          "push, and its channel; nout = driven channels outside the tolerance; kind = the trial tested: 0 under the " // &
          "share rule, 1 applying the volume, 2 the confirming trial that applies the volume after a share trial passed" // &
          trim(k3txt) // ")"
        flush (sd_sw_iu)
        if (sd_trace_from > 0) then
          open (newunit=sd_tr_iu, file="mf6_sameday_trace.out", status="replace", action="write")
          write (sd_tr_iu,'(a)') "day sweep kind gis trial_m3 pushed_m3 change_m3 bf_m3 bf_prev_m3 gain_m3 loss_m3 share   " // &
            "(Q1167, per test of the exchange loop from the trace's first sweep and day on, one row for each driven " // &
            "channel outside the tolerance or whose exchange moved since the test before: trial = its inflow in the " // &
            "newest trial; pushed = the inflow MF6 last used; change = the sum over its sources of |trial - pushed|; " // &
            "bf, bf_prev = SFR's exchange under which the newest trial and the one before ran; gain, loss, share = " // &
            "SFR's gains and losses in its reaches in the newest flow iteration and the share of its water passed on)"
          flush (sd_tr_iu)
        end if
        if (sd_cycle > 0.0_c_double) then
          !! MF6 coupling step 5: the key's own line, and one row for each day closed by cycle
          if (sd_cyc_per) then
            !! step 5b: with the key cycle_period the line and the header name the period
            write (cmsg,'(a,es12.5,a,i0,a,i0,a,i0,a)') " MF6 COUPLER: same-day cycle ", sd_cycle, " m3, cycle_period ", &
              sd_cyc_pmax, ": a day whose trials go round a cycle of 2 to ", sd_cyc_pmax, " states for ", sd_cyc_need, &
              " tests in a row (under the mean rule, MODFLOW 6 flagged converged, the trials of one kind), by no " // &
              "more than this between any two of the cycle's trials at any channel, closes by cycle (rows: " // &
              "mf6_sameday_cycle.out)"
            write (*,'(a)') trim(cmsg)
            open (newunit=sd_cyc_iu, file="mf6_sameday_cycle.out", status="replace", action="write")
            write (sd_cyc_iu,'(a)') trim(adjustl(cmsg))
            write (sd_cyc_iu,'(a)') "day sweeps run g_m3 g_gis nout dmax_m3 dmax_gis inflow_g_m3 period   (MF6 coupling " // &
              "step 5b, per day closed by cycle: sweeps = flow outer iterations of the day; period = the cycle's " // &
              "states, the smallest period whose run reached its count; run = tests in a row that were back and " // &
              "forth at that period; g = the largest per-channel distance between any two of the cycle's trials " // &
              "(the newest and the period - 1 before), and its channel; nout = driven channels outside the loop's " // &
              "tolerance at the close; dmax = the largest distance of the committed trial from the inflows MODFLOW " // &
              "6 last used, and its channel; inflow_g = the inflow MODFLOW 6 last used at g's channel)"
            flush (sd_cyc_iu)
          else
            write (cmsg,'(a,es12.5,a,i0,a)') " MF6 COUPLER: same-day cycle ", sd_cycle, &
              " m3: a day whose trials go back and forth between two states for ", sd_cyc_need, &
              " tests in a row (under the mean rule, MODFLOW 6 flagged converged, the trials of one kind), by no more " // &
              "than this at any channel, closes by cycle (rows: mf6_sameday_cycle.out)"
            write (*,'(a)') trim(cmsg)
            open (newunit=sd_cyc_iu, file="mf6_sameday_cycle.out", status="replace", action="write")
            write (sd_cyc_iu,'(a)') trim(adjustl(cmsg))
            write (sd_cyc_iu,'(a)') "day sweeps run g_m3 g_gis nout dmax_m3 dmax_gis inflow_g_m3   (MF6 coupling step 5, " // &
              "per day closed by cycle: sweeps = flow outer iterations of the day; run = tests in a row that were back " // &
              "and forth; g = the largest per-channel distance between the newest trial and the trial of the test " // &
              "before, and its channel; nout = driven channels outside the loop's tolerance at the close; dmax = the " // &
              "largest distance of the committed trial from the inflows MODFLOW 6 last used, and its channel; inflow_g " // &
              "= the inflow MODFLOW 6 last used at g's channel)"
            flush (sd_cyc_iu)
          end if
          !! MF6 coupling step 5c: the rule's own line, and one row for each test of a wait
          write (cmsg,'(a,es12.5,a)') " MF6 COUPLER: same-day unmet: from the cycle test's hit a day closes at the " // &
            "first test whose unmet volume is at or under ", sd_tol_abs, " m3 or is the least of the newest period's " // &
            "(rows: mf6_sameday_unmet.out)"
          write (*,'(a)') trim(cmsg)
          open (newunit=sd_un_iu, file="mf6_sameday_unmet.out", status="replace", action="write")
          write (sd_un_iu,'(a)') trim(adjustl(cmsg))
          write (sd_un_iu,'(a)') "day sweep kind period unmet_m3 least_m3 close   (MF6 coupling step 5c, per test from " // &
            "the cycle test's hit on: sweep = flow outer iterations of the day so far; kind = the test's trial, 0 a " // &
            "share trial, 1 a trial that applied the volume; period = the period named at the test; unmet = the sum " // &
            "over channels of what the channel floor noted in the trial that applies the volume under the test's " // &
            "exchange; least = the least unmet of the newest period tests, -1 with fewer in hand; close = -1 the day " // &
            "goes on, 0 unmet at or under the tolerance, 1 unmet the least of the newest period's, 2 the wait at " // &
            "twice the period, 3 the sweep cap reached; in mf6_sameday_sweeps.out the volume trial that follows a " // &
            "share test is kind 3 when the day closes on it and kind 4 when the day goes on)"
          flush (sd_un_iu)
        end if
        if (sd_hold /= 0) then
          !! TWO-WAY-SD-NONCONV: one row for each flow iteration the test calls broken, or that the loop held
          write (*,'(a)') trim(hmsg)
          open (newunit=sd_h_iu, file="mf6_sameday_hold.out", status="replace", action="write")
          write (sd_h_iu,'(a)') trim(adjustl(hmsg))
          write (sd_h_iu,'(a)') "day sweep kind dv_m inner nbad node head_m top_m bot_m   (TWO-WAY-SD-NONCONV, per flow " // &
            "iteration that is broken or held: sweep = flow outer iterations so far this day; kind = seen (broken, the " // &
            "loop went on: hold watch), held (broken, no exchange pulled and no trial run) or wait (not broken, not " // &
            "converged, held: hold converged); dv = the iteration's largest head change; inner = its linear " // &
            "iterations; nbad = active cells whose head is not finite or more than one span outside the grid; node " // &
            "head top bot = the worst such cell by user node, 0 = none)"
          flush (sd_h_iu)
        end if
      end if
      end subroutine sameday_setup

      !! ================================================================
      integer function mf6_int_scalar(addr, found)
      !! Q1167: the value of one of MF6's integer scalars, by its memory address
      character(len=*), intent(in) :: addr
      logical, intent(out) :: found
      type(c_ptr) :: cp
      integer(c_int), pointer :: ip
      integer :: ios
      cp = c_null_ptr; found = .false.; mf6_int_scalar = 0
      ios = p_get_value_ptr_int(trim(addr)//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) return
      call c_f_pointer(cp, ip)
      mf6_int_scalar = int(ip); found = .true.
      end function mf6_int_scalar

      logical function resolve_xmi()
      !! Q1167: the four solve-level entry points; .false. if the library lacks one
      type(c_funptr) :: fp
      resolve_xmi = .false.
      fp = c_dlsym(mf6_handle, "get_subcomponent_count"//c_null_char)
      if (.not. c_associated(fp)) return
      call c_f_procpointer(fp, p_get_subcomponent_count)
      fp = c_dlsym(mf6_handle, "prepare_solve"//c_null_char)
      if (.not. c_associated(fp)) return
      call c_f_procpointer(fp, p_prepare_solve)
      fp = c_dlsym(mf6_handle, "solve"//c_null_char)
      if (.not. c_associated(fp)) return
      call c_f_procpointer(fp, p_solve)
      fp = c_dlsym(mf6_handle, "finalize_solve"//c_null_char)
      if (.not. c_associated(fp)) return
      call c_f_procpointer(fp, p_finalize_solve)
      resolve_xmi = .true.
      end function resolve_xmi

      !! ================================================================
      logical function mf6_sameday_two_phase()
      !! Q1167: command runs its objects in two phases (outside D, then in D) with mf6_sameday_between in between
      mf6_sameday_two_phase = mf6_active .and. sd_two
      end function mf6_sameday_two_phase

      logical function mf6_sameday_phase2(iob)
      !! Q1167: this object is in D
      integer, intent(in) :: iob
      mf6_sameday_phase2 = .false.
      if (allocated(sd_in_d)) then
        if (iob >= 1 .and. iob <= size(sd_in_d)) mf6_sameday_phase2 = sd_in_d(iob)
      end if
      end function mf6_sameday_phase2

      !! ================================================================
      subroutine mf6_sameday_between (walk)
      !! Q1167: called by command between its two object phases; walk(2) runs phase 2. exchange sameday: the coupled solve
      !! of this day. exchange lagged: row I3's discarded trials, if any (MF6 is stepped after command, as before).
      implicit none
      procedure(sd_walk_if) :: walk
      integer :: k
      if (.not. (mf6_active .and. sd_two)) return
      sd_walk => walk
      if (sd_same) then
        call sameday_solve
      else
        do k = 1, sd_trials
          call run_trial (mf6_daycount + 1)
        end do
      end if
      end subroutine mf6_sameday_between

      !! ================================================================
      subroutine sameday_solve
      !! Q1167: the coupled solve of one day (DESIGN.md section 4). MF6's flow solution is iterated by solve(1); before each
      !! iteration SFR gets the channel inflows that a trial routing pass returned under the exchange of the iteration before.
      !! The loop ends when MF6 reports convergence and the newest trial's inflows are within the tolerance of the ones MF6
      !! last used. bf_chan then holds SFR's exchange of THIS day (GWFLOW is not solved again by finalize_solve), and phase 2
      !! replays the last trial with it.
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
      use ifport, only : chdir          !! gfortran provides CHDIR as a GNU intrinsic
#endif
      implicit none
      integer :: istat, ios, k, nit, cv, gmax, meanpush, kind
      integer(c_int) :: one, conv
      real(c_double) :: tnow, tprev, tday, dt0, dmax
      logical :: within, pushed, held, found, cyc_close
      integer :: it0, cl
      character(len=500) :: msg

      mf6_daycount = mf6_daycount + 1          !! the day is counted here; mf6_coupler_step only closes it
      sd_day_open = .false.
      istat = getcwd_safe(sd_cwd0)
      istat = chdir(trim(mf6_ws))
      call fpe_off(sd_halt)
      sd_in_solve = .true.
      ios = p_get_current_time(tnow)
      sd_tnow = tnow
      if (tnow < mf6_tend) then
        sd_day_open = .true.
        tprev = tnow
        tday = min(tprev + 1.0_c_double, mf6_tend)
        dt0 = 0.0_c_double
        ios = p_prepare_time_step(dt0)
        if (rch_ready) call push_recharge
        call carry_back_unmet                   !! yesterday's floor, if any; its rows were written when that day closed
        if (src_ready) call push_pfas_src
        one = 1_c_int
        ios = p_prepare_solve(one)
        if (ios /= 0) call coupler_fatal("same-day: MF6 prepare_solve failed for solution 1")
        conv = 0_c_int; pushed = .false.; dmax = 0.0_c_double; gmax = -1; meanpush = 0
        sd_d_plain = .not. sd_prop; sd_d_nconf = 0
        held = .false.
        cyc_close = .false.
        if (sd_cycle > 0.0_c_double) then
          sd_cyc_n = 0; sd_cyc_run = 0
          sd_un_n = 0
          if (sd_cyc_per) then
            sd_cyc_nh = 0; sd_cyc_runp = 0; sd_cyc_p = 0
          end if
        end if
        do
          !! TWO-WAY-SD-NONCONV: after a held iteration there is no new exchange, so no trial and no test: the loop goes
          !! straight to the cap check and the next solve. Without the hold key held is never true
          if (.not. held) then
            !! a trial of phase 2 under the exchange now in bf_chan (yesterday's before the first solve)
            kind = merge(1, 0, sd_d_plain)
            sd_share_now = .not. sd_d_plain
            call run_trial (mf6_daycount)
            sd_share_now = .false.
            if (pushed) then
              call inflow_change (sd_hin_new, sd_hin_push, dmax, gmax, within)
              call sweep_record (int(conv), meanpush, kind, dmax, gmax)
              !! step 5: the cycle question, on the first trial of this test. It decides nothing if the test passes
              if (sd_cycle > 0.0_c_double) then
                if (sd_cyc_per) then
                  call cycle_step_p (kind, int(conv), meanpush, cyc_close)
                else
                  call cycle_step (kind, int(conv), meanpush, cyc_close)
                end if
              end if
              if (conv == 1_c_int .and. within) then
                if (kind == 1) exit             !! a trial that applied the volume: the committed pass replays it
                !! a share trial passed: the trial that applies the volume under the same exchange decides. It is the
                !! day's last trial if it passes. If it does not, the share trials go on as if it had not run: the two
                !! rules differ by the part of the tolerance the share trial left, summed down a chain, and that part
                !! falls as the loop goes on. After sd_conf_max such trials in a day the day's remaining trials apply
                !! the volume, and the last of them is pushed
                sd_hin_keep(:) = sd_hin_new(:); sd_pm_keep(:) = sd_pm_new(:)
                call run_trial (mf6_daycount)
                call inflow_change (sd_hin_new, sd_hin_push, dmax, gmax, within)
                call sweep_record (int(conv), meanpush, 2, dmax, gmax)
                if (within) exit
                sd_d_nconf = sd_d_nconf + 1
                if (sd_d_nconf >= sd_conf_max) then
                  sd_d_plain = .true.
                else
                  sd_hin_new(:) = sd_hin_keep(:); sd_pm_new(:) = sd_pm_keep(:)
                  call inflow_change (sd_hin_new, sd_hin_push, dmax, gmax, within)
                end if
              end if
              if (cyc_close) then
                !! step 5c: the cycle test holds at this test. Its U is the unmet volume of the trial that applies the
                !! volume under the exchange in hand: a volume trial is that trial already, a share trial is followed
                !! by one (step 5b's closing trial, now run at every test of a wait). In the sweeps record that trial is
                !! kind 3 when the day closes on it, as before, and kind 4 when the day goes on
                if (kind /= 1) then
                  sd_hin_keep(:) = sd_hin_new(:); sd_pm_keep(:) = sd_pm_new(:)   !! Q1158c: the PFAS goes with its volumes
                  call run_trial (mf6_daycount)
                  call inflow_change (sd_hin_new, sd_hin_push, dmax, gmax, within)
                  call unmet_step (kind, cl)
                  call sweep_record (int(conv), meanpush, merge(3, 4, cl >= 0), dmax, gmax)
                else
                  call unmet_step (kind, cl)
                end if
                if (cl >= 0) then
                  !! step 5: the day closes by cycle. As at an ordinary close the day's last trial applies the volume
                  !! under the exchange in hand, and that trial is the one just read
                  call cycle_row (dmax, gmax)
                  exit
                end if
                if (kind /= 1) then
                  !! the day goes on: the share trial's inflows are the test's, as after a volume trial that did not pass
                  sd_hin_new(:) = sd_hin_keep(:); sd_pm_new(:) = sd_pm_keep(:)
                  call inflow_change (sd_hin_new, sd_hin_push, dmax, gmax, within)
                end if
              else if (sd_un_n > 0) then
                sd_un_n = 0                     !! step 5c: the cycle test stopped holding; the wait ends
              end if
            end if
          end if
          if (sd_d_sweeps >= sd_cap) then
            ios = p_finalize_solve(one)         !! MF6 writes its own lines for the step first
            sd_d_it(1) = sd_d_sweeps; sd_d_cv(1) = 0; sd_d_dmax = dmax; sd_d_gmax = gmax
            write (msg,'(a,i0,a,i0,a,i0,a,es12.5,a,i0,a,i0,a)') "same-day: coupled day ", mf6_daycount, &
              ", solution 1: the exchange loop did not close in ", sd_d_sweeps, " sweeps (MF6 converged flag ", int(conv), &
              "; largest inflow change ", dmax, " m3 at the channel with gis ", gmax, "; channels outside the tolerance ", &
              sd_d_nout, ")"
            if (sd_hold /= 0) write (msg(len_trim(msg)+1:),'(a,i0,a,l1)') "; held sweeps of the day ", sd_d_held, &
              ", held at the stop ", held
            if (sd_cycle > 0.0_c_double) then
              if (sd_cyc_run >= sd_cyc_need .and. sd_cyc_per .and. sd_cyc_p > 2) then
                !! step 5b: the smallest period whose run is at its count
                write (msg(len_trim(msg)+1:),'(a,i0,a,es12.5,a,i0,a,es12.5,a,i0,a)') "; a cycle of ", sd_cyc_p, &
                  " states of ", sd_cyc_g, " m3 at the channel with gis ", sd_cyc_gg, ", over the cycle bar ", &
                  sd_cycle, " m3, for ", sd_cyc_run, " tests in a row"
              else if (sd_cyc_run >= sd_cyc_need) then
                write (msg(len_trim(msg)+1:),'(a,es12.5,a,i0,a,es12.5,a,i0,a)') &
                  "; a two-state cycle of ", sd_cyc_g, " m3 at the channel with gis ", sd_cyc_gg, ", over the cycle bar ", &
                  sd_cycle, " m3, for ", sd_cyc_run, " tests in a row"
              end if
            end if
            call sd_write_row                   !! after the message: the row's writer clears the day's counts
            call coupler_fatal(trim(msg))
          end if
          if (.not. held) then
            !! the mean rule counts the sweeps a trial fed (sd_d_fed): with no hold that is the sweep count
            if (pushed .and. sd_mean_from > 0 .and. sd_d_fed >= sd_mean_from) then
              !! a day not closed in the longest chain's length: from here the push is the mean of the newest trial and
              !! the inflows MF6 last used (under-relaxation by one half). The loop's test is the same either way.
              sd_hin_push(:) = 0.5_c_double * (sd_hin_new(:) + sd_hin_push(:))
              sd_pm_push(:) = 0.5_c_double * (sd_pm_new(:) + sd_pm_push(:))   !! Q1158c: the mass by the volume's rule
              sd_d_mean = 1; meanpush = 1
            else
              sd_hin_push(:) = sd_hin_new(:); sd_pm_push(:) = sd_pm_new(:)
              meanpush = 0
            end if
            call drive_apply (sd_hin_push, sd_pm_push, .false.)
            sd_d_fed = sd_d_fed + 1
          end if
          sd_d_sweeps = sd_d_sweeps + 1
          it0 = 0
          if (sd_hold /= 0) it0 = mf6_int_scalar("SLN_1/ITERTOT_TIMESTEP", found)
          ios = p_solve(one, conv)
          if (ios /= 0) call coupler_fatal("same-day: MF6 solve failed for solution 1")
          if (sd_hold /= 0) then
            call sd_health (int(conv), it0, held)
            if (held) then
              sd_d_held = sd_d_held + 1
              cycle                             !! SFR keeps the inflows it has; bf_chan keeps the last pulled exchange
            end if
          end if
          sd_bf_old(:) = bf_chan(:)
          call pull_exchange                    !! SFR's exchange after this iteration, for the next trial
          pushed = .true.
        end do
        ios = p_finalize_solve(one)
        if (ios /= 0) call coupler_fatal("same-day: MF6 finalize_solve failed for solution 1")
        sd_d_it(1) = sd_d_sweeps; sd_d_cv(1) = 1; sd_d_dmax = dmax; sd_d_gmax = gmax
        !! Q1158f: the loop tests volumes only and ends when the newest trial's are within the tolerance of the push; the
        !! committed phase 2 replays that newest trial. Its PFAS (sd_pm_new) is what SWAT+ carries, so it goes to SFT before
        !! the transport solutions; the volumes stay the push MF6 solved with. Before Q1158f SFT kept the push's PFAS, a
        !! trial earlier, and the run set 13.216 kg against 13.527 committed (q3, q4: C1 FAIL at 2.298e-2).
        if (dpf_ready) then
          sd_cum_gap_pm = sd_cum_gap_pm + sum(sd_pm_new(:) - sd_pm_push(:))
          sd_pm_push(:) = sd_pm_new(:)
          call drive_apply (sd_hin_push, sd_pm_push, .false.)
        end if
        !! the other solutions (transport) exactly as MF6 runs them
        do k = 2, sd_nsol
          call xmi_solution (k, nit, cv)
          if (k == 2) then
            sd_d_it(2) = nit; sd_d_cv(2) = cv
          end if
          if (cv /= 1) then
            call sd_write_row
            write (msg,'(a,i0,a,i0,a,i0,a,es12.5,a,i0,a)') "same-day: coupled day ", mf6_daycount, ", solution ", k, &
              " did not converge in ", nit, " outer iterations (largest inflow change of the flow loop ", dmax, &
              " m3 at the channel with gis ", gmax, "; see the MF6 listings)"
            call coupler_fatal(trim(msg))
          end if
        end do
        ios = p_finalize_time_step()
        if (ios /= 0) then
          write (*,*) "MF6 COUPLER: finalize_time_step failed day ", mf6_daycount, " status ", ios
          call coupler_fatal("MF6 finalize_time_step failed on a coupled day (see mfsim.lst)")
        end if
        ios = p_get_current_time(tnow)
        sd_tnow = tnow
        if (.not. (tnow > tprev)) call clock_stop(tprev, tnow, tday, 1, "MF6 clock did not advance within a coupled day")
        if (tnow > tday + 1.0e-6_c_double) call clock_stop(tprev, tnow, tday, 1, &
          "MF6 clock overshot the SWAT+ day end (an MF6 time step is longer than the coupling step)")
        if (tnow < tday - 1.0e-6_c_double) call clock_stop(tprev, tnow, tday, 1, &
          "same-day: MF6 took a time step shorter than the coupled day (NSTP above 1 and ATS are refused)")
        !! commit: the day's drive record is of the inflows MF6 used; the exchange is SFR's of this day
        call drive_apply (sd_hin_push, sd_pm_push, .true.)
        call pull_baseflow
        !! drain return: pulled here, given tomorrow as in the lagged mode; the drain is not part of the same-day loop
        if (drn_ready) call pull_drain(tnow - tprev)
        if (trim(sd_plant) == "replay_prev") bf_chan(:) = sd_bf_old(:)   !! planted (row I4): the next-to-last trial's exchange
        !! Q1158e: the up leg's groundwater PFAS of this day's transport solve is pulled here and given tomorrow, as in the
        !! daily mode (mf6_channel_pfas: "from the previous day's MF6 solve") and as the drain is. The trials that priced the
        !! push to SFT ran on the value pfas_chan holds now; the committed phase 2 runs on the same, so the PFAS it carries is
        !! the PFAS pushed (row C1). Pulled into pfas_chan at once, the committed pass carried 13.527 kg against 13.216 pushed.
        if (pdis_ready) then
          if (.not. allocated(sd_pchan_new)) allocate (sd_pchan_new(0:max_gis))
          sd_pchan_new(:) = pfas_chan(:)              !! the value the trials and the committed pass use (yesterday's solve)
          call pull_pfas_discharge                    !! today's, into pfas_chan (and its cumulative total)
          call swap_pchan                             !! pfas_chan back to the trials' value; today's held in sd_pchan_new
          sd_pchan_due = .true.
        end if
        clk_days = clk_days + 1
        clk_maxsub = max(clk_maxsub, 1)
        if (clk_iu /= 0) then
          write (clk_iu,'(i0,1x,f18.8,1x,f18.8,1x,i0)') mf6_daycount, tprev, tnow, 1
          flush (clk_iu)
        end if
      end if
      sd_in_solve = .false.
      call fpe_restore(sd_halt)
      istat = chdir(trim(sd_cwd0))
      end subroutine sameday_solve

      !! ================================================================
      subroutine swap_pchan
      !! Q1158e: exchange pfas_chan and sd_pchan_new (the trials' value back in pfas_chan; the day's pull held)
      implicit none
      real(c_double), allocatable :: t(:)
      t = pfas_chan
      pfas_chan(:) = sd_pchan_new(:)
      sd_pchan_new(:) = t(:)
      end subroutine swap_pchan

      subroutine sameday_close_day
      !! Q1167: after command on a same-day day. Row I4: the inflows of the committed phase 2 against the last trial's, value
      !! by value. The floor's rows of this day are written here, labelled with the day the floor acted; MF6 takes them back
      !! at tomorrow's solve.
      implicit none
      integer :: g
      if (sd_day_open) then
        if (drv_capday /= mf6_daycount) call coupler_fatal( &
          "same-day: no inflow capture after phase 2 of this coupled day (mf6_drive_capture must run in command)")
        sd_d_nval = size(drv_hin)
        sd_d_ndiff = count(drv_hin(:) /= sd_hin_new(:))
        if (dpf_ready) sd_cum_commit_pm = sd_cum_commit_pm + sum(drv_pm(:))   !! Q1158c: the committed phase 2's PFAS
        if (sd_pchan_due) then                        !! Q1158e: today's groundwater PFAS reaches the channels tomorrow
          pfas_chan(:) = sd_pchan_new(:)
          sd_pchan_due = .false.
        end if
        if (cb_iu /= 0) then
          do g = 0, max_gis
            if (unmet_chan(g) > 0.0_c_double) write (cb_iu,'(i0,1x,i0,1x,es16.8)') mf6_daycount, g, unmet_chan(g)
          end do
        end if
        call sd_write_row
        sd_day_open = .false.
      end if
      if (drn_ready) call drain_close_day     !! drain return: the day's row; today's pull is given tomorrow
      call year_line(sd_tnow)
      end subroutine sameday_close_day

      !! ================================================================
      subroutine run_trial (day)
      !! Q1167: one trial of phase 2 in a discarded copy of the process; its inflows come back in sd_hin_new and (step 5c)
      !! the volume its channel floor noted in sd_un_new. Any failure of the child is a named stop with the day and the
      !! trial's number.
      use mf6_trial, only : trial_run
      implicit none
      integer, intent(in) :: day
      logical :: ok
      character(len=200) :: why
      character(len=300) :: msg
      sd_d_trials = sd_d_trials + 1
      call trial_run (sd_trial_body, sd_tvec, sd_wait, trim(sd_plant) == "inproc_trial", ok, why)
      if (.not. ok) then
        write (msg,'(a,i0,a,i0,a,a)') "same-day: coupled day ", day, ", trial ", sd_d_trials, ": ", trim(why)
        call coupler_fatal(trim(msg))
      end if
      !! Q1158c: the volumes, then the PFAS they carried; step 5c: the trial's unmet volume from the vector's last slot
      sd_hin_new(:) = sd_tvec(1:size(sd_hin_new))
      sd_pm_new(:) = sd_tvec(size(sd_hin_new) + 1:2 * size(sd_hin_new))
      sd_un_new = sd_tvec(size(sd_tvec))
      end subroutine run_trial

      !! ================================================================
      subroutine sd_trial_body (vec)
      !! Q1167: what a trial child runs: phase 2 as the committed pass will run it, then the same capture that feeds the
      !! drive, then (step 5c) the sum the channel floor noted in the pass. It never calls MF6. Under plant inproc_trial
      !! it runs in the parent itself.
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
      use ifport, only : chdir          !! gfortran provides CHDIR as a GNU intrinsic
#endif
      implicit none
      real(c_double), intent(out) :: vec(:)
      integer :: istat, iu, n
      sd_trial = .true.
      !! step 5c: vec is the slots of drv_hin, their PFAS (Q1158c), and one more, the unmet volume the channel floor notes in
      !! this pass (mf6_note_unmet sums it in sd_un_trial while sd_trial is set; unmet_chan itself is not touched by a trial)
      n = size(drv_hin)                                   !! vec: volumes (1:n), their PFAS (n+1:2n), the unmet volume (2n+1)
      sd_un_trial = 0.0_c_double
      if (sd_in_solve) then
        call fpe_restore(sd_halt)               !! the engine's own floating-point halting, as in the committed pass
        istat = chdir(trim(sd_cwd0))
      end if
      if (trim(sd_plant) == "child_open" .or. trim(sd_plant) == "child_write") then
        !! planted (row I7): the child creates a file, and under child_write writes to it
        open (newunit=iu, file="mf6_sameday_plant.tmp", status="replace", action="write")
        if (trim(sd_plant) == "child_write") then
          write (iu,'(a)') "planted write from a trial child"
          flush (iu)
        end if
        close (iu)
      end if
      vec(:) = 0.0_c_double
      call sd_walk (2)
      call drive_capture_into (vec(1:n))
      if (dpf_ready) vec(n + 1:2 * n) = drv_pm(:)          !! Q1158c: the PFAS of the same capture, back with its volumes
      vec(2 * n + 1) = sd_un_trial
      sd_trial = .false.
      end subroutine sd_trial_body

      !! ================================================================
      subroutine inflow_change (a, b, dmax, gmax, within)
      !! Q1167: the loop's test. Per driven channel, the sum over its sources of |a - b| (a = the newest trial's inflows,
      !! b = the inflows MF6 last used) against sd_tol_rel times the channel's inflow in b plus sd_tol_abs. dmax and gmax:
      !! the largest such sum and its channel.
      implicit none
      real(c_double), intent(in) :: a(:), b(:)
      real(c_double), intent(out) :: dmax
      integer, intent(out) :: gmax
      logical, intent(out) :: within
      integer :: k, g, j
      real(c_double) :: d, s
      within = .true.; dmax = 0.0_c_double; gmax = -1; sd_d_nout = 0
      do k = 1, n_order
        g = drv_order(k)
        d = 0.0_c_double; s = 0.0_c_double
        do j = drv_inptr(g), drv_inptr(g + 1) - 1
          d = d + abs(a(j) - b(j)); s = s + abs(b(j))
        end do
        if (.not. (d <= sd_tol_rel * s + sd_tol_abs)) then                  !! a NaN is not within
          within = .false.; sd_d_nout = sd_d_nout + 1
        end if
        if (d > dmax .or. gmax < 0) then
          dmax = d; gmax = g
        end if
      end do
      end subroutine inflow_change

      !! ================================================================
      subroutine trial_distance (a, b, dmax, gmax, nout)
      !! MF6 coupling step 5: inflow_change's measure between two trials, with no side effect: per driven channel the sum
      !! over its sources of |a - b| against sd_tol_rel times the channel's inflow in b plus sd_tol_abs. dmax and gmax:
      !! the largest such sum and its channel; nout: the channels outside (a NaN is outside).
      implicit none
      real(c_double), intent(in) :: a(:), b(:)
      real(c_double), intent(out) :: dmax
      integer, intent(out) :: gmax, nout
      integer :: k, g, j
      real(c_double) :: d, s
      dmax = 0.0_c_double; gmax = -1; nout = 0
      do k = 1, n_order
        g = drv_order(k)
        d = 0.0_c_double; s = 0.0_c_double
        do j = drv_inptr(g), drv_inptr(g + 1) - 1
          d = d + abs(a(j) - b(j)); s = s + abs(b(j))
        end do
        if (.not. (d <= sd_tol_rel * s + sd_tol_abs)) nout = nout + 1
        if (d > dmax .or. gmax < 0) then
          dmax = d; gmax = g
        end if
      end do
      end subroutine trial_distance

      !! ================================================================
      subroutine cycle_step (kind, cv, meanpush, hit)
      !! MF6 coupling step 5: the cycle question of one test (see sd_cycle). sd_hin_new is the test's first trial, of
      !! kind `kind`; cv is MODFLOW 6's converged flag of the iteration before it and meanpush is 1 if the push before
      !! it was a mean. hit: the run has reached sd_cyc_need and G is at or under the key's value.
      implicit none
      integer, intent(in) :: kind, cv, meanpush
      logical, intent(out) :: hit
      real(c_double) :: d1, d2
      integer :: g1, g2, n1, n2
      logical :: ok
      hit = .false.; ok = .false.
      if (sd_cyc_n >= 2 .and. meanpush == 1 .and. cv == 1 .and. kind == sd_cyc_k1 .and. kind == sd_cyc_k2) then
        call trial_distance (sd_hin_new, sd_cyc_t2, d2, g2, n2)       !! back
        call trial_distance (sd_hin_new, sd_cyc_t1, d1, g1, n1)       !! forth
        ok = (n2 == 0 .and. n1 > 0)
      end if
      if (ok) then
        sd_cyc_run = sd_cyc_run + 1
        sd_cyc_g = d1; sd_cyc_gg = g1
        hit = (sd_cyc_run >= sd_cyc_need .and. sd_cyc_g <= sd_cycle)
      else
        sd_cyc_run = 0
      end if
      sd_cyc_t2(:) = sd_cyc_t1(:); sd_cyc_k2 = sd_cyc_k1
      sd_cyc_t1(:) = sd_hin_new(:); sd_cyc_k1 = kind
      sd_cyc_n = min(sd_cyc_n + 1, 2)
      end subroutine cycle_step

      !! ================================================================
      subroutine cycle_step_p (kind, cv, meanpush, hit)
      !! MF6 coupling step 5b: the cycle question of one test at every period from 2 to sd_cyc_pmax (see sd_cyc_per).
      !! Arguments as cycle_step's. hit: a run has reached sd_cyc_need and the G of the smallest such period is at or
      !! under the cycle key's value. At period 2 the test is cycle_step's and G is its G.
      implicit none
      integer, intent(in) :: kind, cv, meanpush
      logical, intent(out) :: hit
      real(c_double) :: d(sd_cyc_hmax), dd
      integer :: g(sd_cyc_hmax), n(sd_cyc_hmax), p, i, j, m, gg, nn
      logical :: asked, ok
      hit = .false.; sd_cyc_p = 0
      m = min(sd_cyc_nh, sd_cyc_pmax)
      asked = (meanpush == 1 .and. cv == 1 .and. m >= 2)
      d = 0.0_c_double; g = -1; n = 0
      if (asked) then
        do i = 1, m
          call trial_distance (sd_hin_new, sd_cyc_th(:,i), d(i), g(i), n(i))
        end do
      end if
      do p = 2, sd_cyc_pmax
        ok = .false.
        if (asked .and. p <= m) then
          !! the p trials before of this trial's kind; back at lag p at every channel; forth at one lag under p
          ok = all(sd_cyc_kh(1:p) == kind) .and. n(p) == 0 .and. any(n(1:p-1) > 0)
        end if
        if (ok) then
          sd_cyc_runp(p) = sd_cyc_runp(p) + 1
        else
          sd_cyc_runp(p) = 0
        end if
        if (sd_cyc_p == 0 .and. sd_cyc_runp(p) >= sd_cyc_need) sd_cyc_p = p
      end do
      if (sd_cyc_p > 0) then
        !! G over the period's trials: the newest against the p - 1 before (in hand), then those among themselves
        p = sd_cyc_p
        sd_cyc_run = sd_cyc_runp(p)
        sd_cyc_g = d(1); sd_cyc_gg = g(1)
        do i = 2, p - 1
          if (d(i) > sd_cyc_g) then
            sd_cyc_g = d(i); sd_cyc_gg = g(i)
          end if
        end do
        do i = 1, p - 2
          do j = i + 1, p - 1
            call trial_distance (sd_cyc_th(:,i), sd_cyc_th(:,j), dd, gg, nn)
            if (dd > sd_cyc_g) then
              sd_cyc_g = dd; sd_cyc_gg = gg
            end if
          end do
        end do
        hit = (sd_cyc_g <= sd_cycle)
      else
        sd_cyc_run = 0
      end if
      do i = min(sd_cyc_nh, sd_cyc_hmax - 1), 1, -1
        sd_cyc_th(:,i+1) = sd_cyc_th(:,i); sd_cyc_kh(i+1) = sd_cyc_kh(i)
      end do
      sd_cyc_th(:,1) = sd_hin_new(:); sd_cyc_kh(1) = kind
      sd_cyc_nh = min(sd_cyc_nh + 1, sd_cyc_hmax)
      end subroutine cycle_step_p

      !! ================================================================
      subroutine unmet_step (kind, cl)
      !! MF6 coupling step 5c: one test of a wait (see sd_tvec). kind: the test's kind (0 a share trial, 1 a trial that
      !! applied the volume); sd_un_new is the U of the volume trial under the test's exchange. cl: -1 the day goes on;
      !! 0 U at or under the loop's absolute tolerance; 1 the newest p values in hand and U the least of them (a tie
      !! counts); 2 the wait is at 2p tests; 3 the sweep cap is reached, so the next sweep would stop the run. p is the
      !! period named at this test (2 without the key cycle_period). The test's row of mf6_sameday_unmet.out is
      !! written here.
      implicit none
      integer, intent(in) :: kind
      integer, intent(out) :: cl
      integer :: p, i
      real(c_double) :: least
      p = 2
      if (sd_cyc_per) p = max(2, min(sd_cyc_p, sd_cyc_hmax))
      if (sd_un_lastday /= mf6_daycount) then
        sd_un_lastday = mf6_daycount; sd_un_days = sd_un_days + 1
      end if
      do i = min(sd_un_n, sd_cyc_hmax - 1), 1, -1
        sd_un_h(i + 1) = sd_un_h(i)
      end do
      sd_un_h(1) = sd_un_new
      sd_un_n = sd_un_n + 1
      sd_un_tests = sd_un_tests + 1
      cl = -1; least = -1.0_c_double
      if (sd_un_n >= p) least = minval(sd_un_h(1:p))
      if (sd_un_new <= sd_tol_abs) then
        cl = 0
      else if (sd_un_n >= p .and. sd_un_new <= least) then
        cl = 1
      else if (sd_un_n >= 2 * p) then
        cl = 2
      else if (sd_d_sweeps >= sd_cap) then
        cl = 3
      end if
      if (cl >= 0) sd_un_close(cl) = sd_un_close(cl) + 1
      if (sd_un_iu /= 0) then
        write (sd_un_iu,'(i0,3(1x,i0),2(1x,es16.8),1x,i0)') mf6_daycount, sd_d_sweeps, kind, p, sd_un_new, least, cl
        flush (sd_un_iu)
      end if
      end subroutine unmet_step

      !! ================================================================
      subroutine cycle_row (dmax, gmax)
      !! MF6 coupling step 5: the row of a day closed by cycle, and the run's totals. dmax and gmax: the committed
      !! trial's largest distance from the inflows MODFLOW 6 last used, and its channel.
      implicit none
      real(c_double), intent(in) :: dmax
      integer, intent(in) :: gmax
      real(c_double) :: s
      integer :: j
      s = 0.0_c_double
      if (sd_cyc_gg >= 0) then
        do j = drv_inptr(sd_cyc_gg), drv_inptr(sd_cyc_gg + 1) - 1
          s = s + sd_hin_push(j)
        end do
      end if
      sd_cyc_days = sd_cyc_days + 1
      sd_cyc_gmax = max(sd_cyc_gmax, sd_cyc_g)
      if (sd_cyc_per .and. sd_cyc_p > 2) sd_cyc_days_p = sd_cyc_days_p + 1
      if (sd_cyc_iu /= 0) then
        if (sd_cyc_per) then
          write (sd_cyc_iu,'(i0,2(1x,i0),1x,es16.8,2(1x,i0),1x,es16.8,1x,i0,1x,es16.8,1x,i0)') mf6_daycount, &
            sd_d_sweeps, sd_cyc_run, sd_cyc_g, sd_cyc_gg, sd_d_nout, dmax, gmax, s, sd_cyc_p
        else
          write (sd_cyc_iu,'(i0,2(1x,i0),1x,es16.8,2(1x,i0),1x,es16.8,1x,i0,1x,es16.8)') mf6_daycount, sd_d_sweeps, &
            sd_cyc_run, sd_cyc_g, sd_cyc_gg, sd_d_nout, dmax, gmax, s
        end if
        flush (sd_cyc_iu)
      end if
      end subroutine cycle_row

      !! ================================================================
      subroutine pull_exchange
      !! Q1167: bf_chan from SFR's GWFLOW as pull_baseflow sets it, and nothing else (no totals, no carry-back weights).
      !! With it, for the share rule: per driven channel SFR's gains and its losses apart, the inflow this iteration was
      !! given (the drive injects every source but an aquifer's), and the share of the channel's water SFR passed on.
      use hydrograph_module, only : ob
      implicit none
      integer :: e, r, k, g, iob, in
      real(c_double) :: q, sup
      bf_chan = 0.0_c_double; sd_gain = 0.0_c_double; sd_loss = 0.0_c_double
      do e = 1, n_bf
        r = bf_reach(e)
        if (r >= 0 .and. r < n_sfr) then
          q = -gwf_arr(r+1)
          bf_chan(bf_gis(e)) = bf_chan(bf_gis(e)) + q
          if (q > 0.0_c_double) then
            sd_gain(bf_gis(e)) = sd_gain(bf_gis(e)) + q
          else
            sd_loss(bf_gis(e)) = sd_loss(bf_gis(e)) - q
          end if
        end if
      end do
      sd_supply = 0.0_c_double; sd_share = 1.0_c_double; sd_shared = .false.
      do k = 1, n_order
        g = drv_order(k); iob = gis_ob(g)
        if (iob <= 0) cycle
        sup = 0.0_c_double
        do in = 1, ob(iob)%rcv_tot
          if (ob(iob)%obtyp_in(in) == "aqu") cycle
          sup = sup + sd_hin_push(drv_inptr(g) + in - 1)
        end do
        sd_supply(g) = sup
        q = sup + sd_gain(g)
        if (q > 0.0_c_double) sd_share(g) = min(1.0_c_double, max(0.0_c_double, (q - sd_loss(g)) / q))
        sd_shared(g) = .true.
      end do
      end subroutine pull_exchange

      !! ================================================================
      subroutine sweep_record (cv, meanpush, kind, dmax, gmax)
      !! Q1167: one row of mf6_sameday_sweeps.out for a test of the loop; and, from sweep sd_trace_from of a day on, the
      !! rows of mf6_sameday_trace.out: each driven channel outside the tolerance or whose exchange moved since the
      !! test before. Written by the parent only.
      implicit none
      integer, intent(in) :: cv, meanpush, kind, gmax
      real(c_double), intent(in) :: dmax
      integer :: k, g, j
      real(c_double) :: d, s, t
      if (sd_sw_iu /= 0) then
        write (sd_sw_iu,'(i0,4(1x,i0),1x,es16.8,3(1x,i0))') mf6_daycount, sd_d_sweeps, sd_d_trials, cv, meanpush, dmax, &
          gmax, sd_d_nout, kind
        flush (sd_sw_iu)
      end if
      if (sd_tr_iu == 0 .or. sd_d_sweeps < sd_trace_from .or. mf6_daycount < sd_trace_day) return
      if (sd_tr_rows >= sd_tr_max) return
      do k = 1, n_order
        g = drv_order(k)
        d = 0.0_c_double; s = 0.0_c_double; t = 0.0_c_double
        do j = drv_inptr(g), drv_inptr(g + 1) - 1
          d = d + abs(sd_hin_new(j) - sd_hin_push(j)); s = s + abs(sd_hin_push(j)); t = t + sd_hin_new(j)
        end do
        if (d <= sd_tol_rel * s + sd_tol_abs .and. &
            abs(bf_chan(g) - sd_bf_old(g)) <= sd_tol_rel * abs(bf_chan(g)) + sd_tol_abs) cycle
        write (sd_tr_iu,'(i0,3(1x,i0),8(1x,es13.6))') mf6_daycount, sd_d_sweeps, kind, g, t, s, d, bf_chan(g), &
          sd_bf_old(g), sd_gain(g), sd_loss(g), sd_share(g)
        sd_tr_rows = sd_tr_rows + 1
        if (sd_tr_rows >= sd_tr_max) then
          write (sd_tr_iu,'(a,i0,a)') "TRACE STOPPED at ", sd_tr_max, " rows"
          exit
        end if
      end do
      flush (sd_tr_iu)
      end subroutine sweep_record

      !! ================================================================
      subroutine drive_apply (v, pm, record)
      !! Q1167: set SFR's INFLOW and RUNOFF from the inflows in v by the Q1137 drive. record = .false. inside the loop;
      !! .true. once, at the day's commit, for the inflows MF6 used (mf6_drive.out and the drive's totals).
      !! Q1158c: pm is the PFAS (kg) those inflows carried, slot by slot; it becomes the capture push_drive prices from,
      !! so the mass pushed is pm itself (q / pq is 1) and the ledger's SCALE term is 0 by construction.
      implicit none
      real(c_double), intent(in) :: v(:), pm(:)
      logical, intent(in) :: record
      drv_hin(:) = v(:)
      if (dpf_ready) then
        drv_pm(:) = pm(:)
        drv_pq(:) = v(:)
      end if
      drv_capday = mf6_daycount
      drv_record = record
      call push_drive(.true.)
      drv_record = .true.
      end subroutine drive_apply

      !! ================================================================
      subroutine xmi_solution (isol, nit, conv)
      !! Q1167: one solution as MF6's own driver runs it: prepare_solve, solve until it reports convergence or its MXITER
      !! is reached, finalize_solve. conv is solve's own flag: finalize_solve returns success on non-convergence, and
      !! nothing on this path sets the flag finalize_time_step reads.
      implicit none
      integer, intent(in) :: isol
      integer, intent(out) :: nit, conv
      integer(c_int) :: i, cv
      integer :: ios
      character(len=120) :: msg
      i = int(isol, c_int)
      ios = p_prepare_solve(i)
      nit = 0; cv = 0_c_int
      if (ios == 0) then
        do
          nit = nit + 1
          ios = p_solve(i, cv)
          if (ios /= 0) exit
          if (isol == 1 .and. nit == 1 .and. trim(sd_plant) == "second_push") then
            !! planted (row I1): other inflows after the first iteration, and one more iteration at least
            drv_inflow(1:n_sfr) = 0.5_c_double * drv_inflow(1:n_sfr)
            cv = 0_c_int
          end if
          if (cv == 1_c_int .or. nit >= sd_mxiter(isol)) exit
        end do
        if (ios == 0) ios = p_finalize_solve(i)
      end if
      if (ios /= 0) then
        write (msg,'(a,i0,a,i0)') "same-day: MF6 failed inside the solve of solution ", isol, " on coupled day ", mf6_daycount
        call coupler_fatal(trim(msg))
      end if
      conv = int(cv)
      end subroutine xmi_solution

      !! ================================================================
      subroutine xmi_step_solutions
      !! Q1167: exchange lagged: every solution of this MF6 time step by the solve-level entry points, in MF6's order
      implicit none
      integer :: k, nit, cv
      character(len=200) :: msg
      do k = 1, sd_nsol
        call xmi_solution (k, nit, cv)
        if (k <= 2) then
          sd_d_it(k) = nit; sd_d_cv(k) = cv
        end if
        if (cv /= 1) then
          call sd_write_row
          write (msg,'(a,i0,a,i0,a,i0,a)') "same-day stepping: coupled day ", mf6_daycount, ", solution ", k, &
            " did not converge in ", nit, " outer iterations (see the MF6 listings)"
          call coupler_fatal(trim(msg))
        end if
      end do
      end subroutine xmi_step_solutions

      !! ================================================================
      subroutine sd_write_row
      !! Q1167: the day's row of mf6_sameday.out, the run's totals, and a clean record for the next day
      implicit none
      if (sd_iu /= 0) then
        write (sd_iu,'(i0,3(1x,i0),4(1x,i0),1x,es16.8,3(1x,i0))') mf6_daycount, sd_d_sweeps, sd_d_trials, sd_d_mean, &
          sd_d_it(1), sd_d_cv(1), sd_d_it(2), sd_d_cv(2), sd_d_dmax, sd_d_gmax, sd_d_nval, sd_d_ndiff
        flush (sd_iu)
      end if
      sd_days = sd_days + 1
      sd_tot_sweeps = sd_tot_sweeps + sd_d_sweeps
      sd_max_sweeps = max(sd_max_sweeps, sd_d_sweeps)
      sd_tot_trials = sd_tot_trials + sd_d_trials
      sd_meandays = sd_meandays + sd_d_mean
      sd_tot_nval = sd_tot_nval + int(sd_d_nval, c_long_long)
      sd_tot_ndiff = sd_tot_ndiff + sd_d_ndiff
      call sd_day_reset
      end subroutine sd_write_row

      subroutine sd_day_reset
      implicit none
      sd_d_sweeps = 0; sd_d_trials = 0; sd_d_mean = 0; sd_d_gmax = -1; sd_d_nval = 0; sd_d_ndiff = 0; sd_d_nout = 0
      sd_d_it(:) = 0; sd_d_cv(:) = -1; sd_d_dmax = 0.0_c_double
      sd_d_fed = 0; sd_d_held = 0
      end subroutine sd_day_reset

      !! ================================================================
      subroutine sd_health (conv, it0, held)
      !! TWO-WAY-SD-NONCONV: the test on the flow iteration just solved (sweep sd_d_sweeps of this day), its row in
      !! mf6_sameday_hold.out and the run's counts. MF6 keeps each outer iteration's largest head change in SLN_1/HNCG,
      !! indexed by the iteration of the time step, which is the sweep: the XMI's solve() counts its calls from
      !! prepare_solve on and passes that count to the solution. The pointers are taken at each call: MF6 reallocates
      !! HNCG when it reads its solver options, and a call is cheap beside a solve.
      implicit none
      integer, intent(in) :: conv         !! MF6's converged flag of the iteration
      integer, intent(in) :: it0          !! the solution's linear iterations of this time step before the solve
      logical, intent(out) :: held
      type(c_ptr) :: cp
      real(c_double), pointer :: hncg(:), x(:), ztop(:), zbot(:)
      integer(c_int), pointer :: nu(:)
      real(c_double) :: dv, far, d, hw, tw, bw
      integer :: ios, i, nbad, iw, node, inner
      logical :: broken, found
      character(len=4) :: kind

      held = .false.
      cp = c_null_ptr
      ios = p_get_value_ptr_double("SLN_1/HNCG"//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("same-day: hold: cannot read MF6 variable SLN_1/HNCG")
      call c_f_pointer(cp, hncg, [sd_mxiter(1)])
      if (sd_d_sweeps < 1 .or. sd_d_sweeps > sd_mxiter(1)) call coupler_fatal( &
        "same-day: hold: the sweep is outside the flow solution's MXITER")
      dv = hncg(sd_d_sweeps)
      broken = .not. (abs(dv) <= sd_span)        !! true for a NaN too
      !! planted (control K6): the test reads broken once, on day 3 after sweep 2, on an iteration that is not
      if (trim(sd_plant) == "break_iter" .and. mf6_daycount == 3 .and. sd_d_sweeps == 2) broken = .true.
      if (broken) then
        held = (sd_hold >= 2)
        kind = merge("held", "seen", held)
      else
        held = (sd_hold == 3 .and. conv /= 1)
        kind = "wait"
      end if
      if (.not. (broken .or. held)) return

      sd_h_broken = sd_h_broken + merge(1, 0, broken)
      if (broken .and. sd_h_lastb /= mf6_daycount) then
        sd_h_bdays = sd_h_bdays + 1; sd_h_lastb = mf6_daycount
      end if
      if (broken .and. .not. held) sd_h_seen = sd_h_seen + 1
      if (broken .and. held) sd_h_held = sd_h_held + 1
      if (held .and. .not. broken) sd_h_wait = sd_h_wait + 1
      if (held .and. sd_h_lasth /= mf6_daycount) then
        sd_h_hdays = sd_h_hdays + 1; sd_h_lasth = mf6_daycount
      end if

      inner = mf6_int_scalar("SLN_1/ITERTOT_TIMESTEP", found) - it0
      if (.not. found) inner = -1
      !! the heads as the iteration left them: how many lie outside anything a head of this grid can be, and the worst
      nbad = 0; iw = 0; far = 0.0_c_double
      cp = c_null_ptr
      ios = p_get_value_ptr_double("MODFLOW_SFR/X"//c_null_char, cp)
      if (ios /= 0 .or. .not. c_associated(cp)) call coupler_fatal("same-day: hold: cannot read MF6 variable MODFLOW_SFR/X")
      call c_f_pointer(cp, x, [sd_h_nodes])
      do i = 1, sd_h_nodes
        if (.not. (abs(x(i)) <= huge(far))) then
          nbad = nbad + 1
          if (far < huge(far)) then
            far = huge(far); iw = i
          end if
        else
          d = max(x(i) - (sd_ztop + sd_span), (sd_zbot - sd_span) - x(i))
          if (d > 0.0_c_double) then
            nbad = nbad + 1
            if (d > far) then
              far = d; iw = i
            end if
          end if
        end if
      end do
      node = 0; hw = 0.0_c_double; tw = 0.0_c_double; bw = 0.0_c_double
      if (iw > 0) then
        node = iw
        if (sd_h_nodes < sd_h_nodesuser) then
          cp = c_null_ptr
          ios = p_get_value_ptr_int("MODFLOW_SFR/DIS/NODEUSER"//c_null_char, cp)
          if (ios == 0 .and. c_associated(cp)) then
            call c_f_pointer(cp, nu, [sd_h_nodes])
            node = int(nu(iw))
          else
            node = -iw                            !! the reduced node, marked: the map to user nodes was not readable
          end if
        end if
        hw = x(iw)
        cp = c_null_ptr
        ios = p_get_value_ptr_double("MODFLOW_SFR/DIS/TOP"//c_null_char, cp)
        if (ios == 0 .and. c_associated(cp)) then
          call c_f_pointer(cp, ztop, [sd_h_nodes]); tw = ztop(iw)
        end if
        cp = c_null_ptr
        ios = p_get_value_ptr_double("MODFLOW_SFR/DIS/BOT"//c_null_char, cp)
        if (ios == 0 .and. c_associated(cp)) then
          call c_f_pointer(cp, zbot, [sd_h_nodes]); bw = zbot(iw)
        end if
      end if
      if (sd_h_iu /= 0) then
        write (sd_h_iu,'(i0,1x,i0,1x,a,1x,es16.8e3,3(1x,i0),1x,es16.8e3,2(1x,f0.3))') mf6_daycount, sd_d_sweeps, kind, dv, &
          inner, nbad, node, hw, tw, bw
        flush (sd_h_iu)
      end if
      end subroutine sd_health

      subroutine fpe_off(saved)
      !! The engine is built with -fpe0 (trap on invalid/divzero/overflow),
      !! a PROCESS-WIDE FPU setting.  MODFLOW 6 legitimately produces and
      !! handles Inf/NaN (dry cells, etc.); under -fpe0 those would SIGFPE.
      !! Disable FP halting around MF6 BMI calls, saving the engine's modes.
      use ieee_exceptions, only : ieee_get_halting_mode, ieee_set_halting_mode, ieee_all
      logical, intent(out) :: saved(:)
      call ieee_get_halting_mode(ieee_all, saved)
      call ieee_set_halting_mode(ieee_all, .false.)
      end subroutine fpe_off

      subroutine fpe_restore(saved)
      use ieee_exceptions, only : ieee_set_halting_mode, ieee_all
      logical, intent(in) :: saved(:)
      call ieee_set_halting_mode(ieee_all, saved)
      end subroutine fpe_restore

      subroutine clock_stop(t0, tnow, tday, nsub, msg)
      !! Q1144: this coupled day cannot be completed on MF6's own clock. Print where the clock stands, keep the
      !! day rows already written, and stop with a named error.
      real(c_double), intent(in) :: t0, tnow, tday
      integer, intent(in) :: nsub
      character(len=*), intent(in) :: msg
      write (*,'(a,i0,a,f16.6,a,f16.6,a,f16.6,a,i0)') " MF6 COUPLER: clock day ", mf6_daycount, &
        "  MF6 t before ", t0, "  now ", tnow, "  day end ", tday, "  sub-steps ", nsub
      if (clk_iu /= 0) flush (clk_iu)
      call coupler_fatal(msg)
      end subroutine clock_stop

      subroutine coupler_fatal(msg)
      !! Q1040(a): mf6.con requested MODFLOW 6 coupling and it cannot be delivered. Stop with a named
      !! error and a non-zero status instead of continuing UNCOUPLED with a success status.
      use iso_fortran_env, only : error_unit
      character(len=*), intent(in) :: msg
      write (*,'(a)') " MF6 COUPLER FATAL: "//msg
      write (error_unit,'(a)') " MF6 COUPLER FATAL: "//msg
      flush (error_unit)
      error stop 2
      end subroutine coupler_fatal

      subroutine trace(msg)
      !! unbuffered diagnostic to stderr (survives a hard crash)
      use iso_fortran_env, only : error_unit
      character(len=*), intent(in) :: msg
      write (error_unit,'(a)') " [mf6_coupler] "//msg
      flush (error_unit)
      end subroutine trace

      logical function bind_bmi()
      !! resolve the five BMI entry points; .false. if any is missing
      bind_bmi = .false.
      if (.not. resolve("initialize",       p_initialize))       return
      if (.not. resolve("update",           p_update))           return
      if (.not. resolve("finalize",         p_finalize))         return
      if (.not. resolve_dbl("get_current_time", p_get_current_time)) return
      if (.not. resolve_dbl("get_end_time",     p_get_end_time))     return
      if (.not. resolve("do_time_step",       p_do_time_step))       return
      if (.not. resolve("finalize_time_step", p_finalize_time_step)) return
      if (.not. resolve_dt("prepare_time_step", p_prepare_time_step)) return
      if (.not. resolve_ptr("get_value_ptr_double", p_get_value_ptr_double)) return
      if (.not. resolve_ptr("get_value_ptr_int", p_get_value_ptr_int)) return
      bind_bmi = .true.
      end function bind_bmi

      logical function resolve_dt(name, ptr)
      character(len=*), intent(in) :: name
      procedure(bmi_dt), pointer, intent(out) :: ptr
      type(c_funptr) :: fp
      fp = c_dlsym(mf6_handle, trim(name)//c_null_char)
      resolve_dt = c_associated(fp)
      if (resolve_dt) call c_f_procpointer(fp, ptr)
      end function resolve_dt

      logical function resolve_ptr(name, ptr)
      character(len=*), intent(in) :: name
      procedure(bmi_getptr), pointer, intent(out) :: ptr
      type(c_funptr) :: fp
      fp = c_dlsym(mf6_handle, trim(name)//c_null_char)
      resolve_ptr = c_associated(fp)
      if (resolve_ptr) call c_f_procpointer(fp, ptr)
      end function resolve_ptr

      logical function resolve(name, ptr)
      character(len=*), intent(in) :: name
      procedure(bmi_noarg), pointer, intent(out) :: ptr
      type(c_funptr) :: fp
      fp = c_dlsym(mf6_handle, trim(name)//c_null_char)
      resolve = c_associated(fp)
      if (resolve) call c_f_procpointer(fp, ptr)
      end function resolve

      logical function resolve_dbl(name, ptr)
      character(len=*), intent(in) :: name
      procedure(bmi_dbl), pointer, intent(out) :: ptr
      type(c_funptr) :: fp
      fp = c_dlsym(mf6_handle, trim(name)//c_null_char)
      resolve_dbl = c_associated(fp)
      if (resolve_dbl) call c_f_procpointer(fp, ptr)
      end function resolve_dbl

      integer function getcwd_safe(path)
#if defined(__INTEL_COMPILER) || defined(__INTEL_LLVM_COMPILER)
      use ifport, only : getcwd          !! gfortran provides GETCWD as a GNU intrinsic
#endif
      character(len=*), intent(out) :: path
      getcwd_safe = getcwd(path)
      end function getcwd_safe

      subroutine read_setting(iu, val)
      !! read next non-comment, non-blank token into val.  NB: we extract the
      !! first whitespace-delimited token MANUALLY -- a list-directed read
      !! (read(line,*) val) truncates a path at the first "/" because "/"
      !! terminates list-directed input, which silently turned "./mf6" -> ".".
      integer, intent(in) :: iu
      character(len=*), intent(out) :: val
      character(len=600) :: line
      integer :: ios, ix
      val = ""
      do
        read (iu,'(a)',iostat=ios) line
        if (ios /= 0) return
        line = adjustl(line)
        if (len_trim(line) == 0) cycle
        if (line(1:1) == "!") cycle
        ix = index(line, "!")               ! strip inline comment
        if (ix > 0) line = line(:ix-1)
        ix = scan(trim(line), " "//char(9))  ! first space or tab
        if (ix > 0) then
          val = line(:ix-1)
        else
          val = trim(line)
        end if
        return
      end do
      end subroutine read_setting

      subroutine read_int_setting(iu, ival)
      integer, intent(in) :: iu
      integer, intent(inout) :: ival
      character(len=256) :: tok
      integer :: ios, tmp
      tok = ""
      call read_setting(iu, tok)
      if (len_trim(tok) == 0) return
      read (tok,*,iostat=ios) tmp
      if (ios == 0) ival = tmp
      end subroutine read_int_setting

      end module mf6_coupler
