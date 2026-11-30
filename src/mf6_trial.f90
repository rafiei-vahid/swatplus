      module mf6_trial
      !! ------------------------------------------------------------------
      !!  Q1167 (TWO-WAY-SAME-DAY): run a piece of the engine in a forked copy of the process and get one vector back.
      !!
      !!  The same-day coupler needs every driven channel's inflow under a trial exchange. The routing pass that
      !!  computes it changes channel storage, sediment, constituents, the reservoirs and per-object counters, spread
      !!  over many modules, so it cannot be undone by a written list that is complete. The pass therefore runs in a
      !!  child made by fork(): the child computes, writes the vector to a pipe and ends with _exit. Nothing the child
      !!  touched exists in the parent, whatever state the pass changes.
      !!
      !!  What the child is kept from:
      !!    - its file-size limit is 0, so a write to a regular file ends it by a signal (the parent stops by name);
      !!    - its core-file limit is 0, so that end leaves no file either;
      !!    - every descriptor it holds, except its pipe, is pointed first at the null device: a Fortran buffer that
      !!      fills during the pass is flushed to nowhere, and a read meets the end of the file. A descriptor's position
      !!      is shared with the parent, so without this a read in the child would move the parent's place in that file.
      !!      The end of file is a Fortran condition every runtime reports: a READ without IOSTAT= or END= ends the child
      !!      with a status the parent names. A READ that handles the condition itself goes on with nothing read; the
      !!      coupler's value-by-value comparison of the committed pass with the last trial is what reads that case.
      !!      (The null device opened for writing only was tried first: gfortran 11 then reads nothing and reports
      !!      nothing, test/mf6_trial, 2026-11-30.)
      !!    - it ends with _exit, which runs no Fortran or C shutdown and so flushes nothing.
      !!  The parent waits with a bound. A child that does not answer in time is killed and the caller stops the run.
      !!
      !!  POSIX only (the coupler already needs dlopen), and one thread only: fork() copies the calling thread alone,
      !!  so the count is read from the kernel at every fork and anything but 1 is refused.
      !!
      !!  Descriptors 0 to FD_SCAN-1 are examined in the child. So that this is all of them, the parent, before its first
      !!  fork, refuses a descriptor at or above FD_SCAN that is already open and lowers its own soft limit on open files
      !!  to FD_SCAN, so none can be made later.
      !!
      !!  fcntl is variadic in C. It is called here with F_GETFL only, whose third argument is unused; on Linux x86-64
      !!  and aarch64 integer arguments of a variadic call travel in the same registers as named ones.
      !! ------------------------------------------------------------------
      use iso_c_binding
      implicit none

      private
      public :: trial_run, trial_threads, trial_body

      abstract interface
        subroutine trial_body (vec)
          import :: c_double
          real(c_double), intent(out) :: vec(:)
        end subroutine
      end interface

      integer(c_int), parameter :: RLIMIT_FSIZE = 1, RLIMIT_CORE = 4, RLIMIT_NOFILE = 7        !! Linux resource numbers
      integer(c_int), parameter :: F_GETFL = 3
      integer(c_int), parameter :: WNOHANG = 1, SIGKILL = 9
      integer(c_short), parameter :: POLLIN = 1
      integer, parameter :: FD_SCAN = 4096      !! the child examines descriptors 0..FD_SCAN-1; the parent allows no other
      integer, parameter :: FD_TOP = 1048576    !! the parent's one look above FD_SCAN reaches its soft limit, or here if that is higher

      type, bind(c) :: pollfd_t
        integer(c_int) :: fd
        integer(c_short) :: events
        integer(c_short) :: revents
      end type
      type, bind(c) :: rlimit_t
        integer(c_long) :: cur
        integer(c_long) :: mx
      end type

      interface
        integer(c_int) function c_fork() bind(c, name="fork")
          import :: c_int
        end function
        integer(c_int) function c_pipe(fds) bind(c, name="pipe")
          import :: c_int
          integer(c_int), intent(out) :: fds(2)
        end function
        integer(c_long) function c_read(fd, buf, n) bind(c, name="read")
          import :: c_int, c_long, c_ptr, c_size_t
          integer(c_int), value :: fd
          type(c_ptr), value :: buf
          integer(c_size_t), value :: n
        end function
        integer(c_long) function c_write(fd, buf, n) bind(c, name="write")
          import :: c_int, c_long, c_ptr, c_size_t
          integer(c_int), value :: fd
          type(c_ptr), value :: buf
          integer(c_size_t), value :: n
        end function
        integer(c_int) function c_close(fd) bind(c, name="close")
          import :: c_int
          integer(c_int), value :: fd
        end function
        integer(c_int) function c_dup2(oldfd, newfd) bind(c, name="dup2")
          import :: c_int
          integer(c_int), value :: oldfd, newfd
        end function
        integer(c_int) function c_fcntl(fd, cmd, arg) bind(c, name="fcntl")
          import :: c_int
          integer(c_int), value :: fd, cmd, arg
        end function
        integer(c_int) function c_waitpid(pid, wstatus, options) bind(c, name="waitpid")
          import :: c_int
          integer(c_int), value :: pid
          integer(c_int), intent(out) :: wstatus
          integer(c_int), value :: options
        end function
        subroutine c_exit_now(code) bind(c, name="_exit")
          import :: c_int
          integer(c_int), value :: code
        end subroutine
        integer(c_int) function c_kill(pid, sig) bind(c, name="kill")
          import :: c_int
          integer(c_int), value :: pid, sig
        end function
        integer(c_int) function c_poll(fds, nfds, timeout) bind(c, name="poll")
          import :: c_int, c_long, pollfd_t
          type(pollfd_t), intent(inout) :: fds(*)
          integer(c_long), value :: nfds
          integer(c_int), value :: timeout
        end function
        integer(c_int) function c_setrlimit(resource, rl) bind(c, name="setrlimit")
          import :: c_int, rlimit_t
          integer(c_int), value :: resource
          type(rlimit_t), intent(in) :: rl
        end function
        integer(c_int) function c_getrlimit(resource, rl) bind(c, name="getrlimit")
          import :: c_int, rlimit_t
          integer(c_int), value :: resource
          type(rlimit_t), intent(out) :: rl
        end function
        function c_fopen(path, mode) bind(c, name="fopen") result(f)
          import :: c_char, c_ptr
          character(kind=c_char), intent(in) :: path(*), mode(*)
          type(c_ptr) :: f
        end function
        integer(c_int) function c_fileno(stream) bind(c, name="fileno")
          import :: c_int, c_ptr
          type(c_ptr), value :: stream
        end function
      end interface

      integer(c_int) :: null_fd = -1      !! the null device, opened once in the parent for reading and writing

      contains

      !! ================================================================
      integer function trial_threads ()
      !! The number of threads this process holds, from the kernel ("Threads:" in /proc/self/status, which is the
      !! number of entries of /proc/self/task). -1 = the count could not be read; the caller treats that as a refusal.
      implicit none
      character(len=200) :: line
      integer :: iu, ios
      trial_threads = -1
      open (newunit=iu, file="/proc/self/status", status="old", action="read", iostat=ios)
      if (ios /= 0) return
      do
        read (iu,'(a)',iostat=ios) line
        if (ios /= 0) exit
        if (line(1:8) == "Threads:") then
          read (line(9:),*,iostat=ios) trial_threads
          if (ios /= 0) trial_threads = -1
          exit
        end if
      end do
      close (iu)
      end function trial_threads

      !! ================================================================
      subroutine trial_run (body, vec, wait_s, inproc, ok, why)
      !! Run body(vec) in a forked child and return its vec. ok = .false.: vec is not valid and why says what happened;
      !! the caller stops the run. inproc = .true. is a planted fault (acceptance row I3): body runs in THIS process, so
      !! everything it changes stays.
      use iso_fortran_env, only : int64
      implicit none
      procedure(trial_body) :: body
      real(c_double), intent(out), target :: vec(:)
      integer, intent(in) :: wait_s
      logical, intent(in) :: inproc
      logical, intent(out) :: ok
      character(len=*), intent(out) :: why
      character(kind=c_char), pointer :: bytes(:)
      type(pollfd_t) :: pf(1)
      type(c_ptr) :: fp
      integer(c_int) :: fds(2), pid, st, rc
      integer(c_size_t) :: need, got
      integer(c_long) :: k
      integer(int64) :: c0, c1, rate
      integer :: nthr
      logical :: late
      type(rlimit_t) :: rl
      integer(c_int) :: fd
      integer(c_long) :: top

      ok = .false.; why = ""
      if (size(vec) < 1) then
        why = "an empty vector was asked of a trial"; return
      end if
      if (inproc) then
        call body (vec)
        ok = .true.; return
      end if

      nthr = trial_threads()
      if (nthr /= 1) then
        write (why,'(a,i0,a)') "the process holds ", nthr, " threads at a fork (exactly 1 is required; -1 = the count could not be read)"
        return
      end if
      if (null_fd < 0) then
        !! once, before the first fork: every descriptor of this process is below FD_SCAN, now and later
        if (c_getrlimit(RLIMIT_NOFILE, rl) /= 0) then
          why = "getrlimit() failed for the limit on open files"; return
        end if
        top = rl%cur
        if (top < 0 .or. top > FD_TOP) top = FD_TOP           !! an unlimited value reads negative here
        do fd = int(FD_SCAN, c_int), int(top - 1, c_int)
          if (c_fcntl(fd, F_GETFL, 0_c_int) >= 0) then
            write (why,'(a,i0,a,i0,a)') "descriptor ", fd, " is open; a trial needs every descriptor below ", FD_SCAN, &
              " (the child examines no other)"
            return
          end if
        end do
        if (rl%cur < 0 .or. rl%cur > FD_SCAN) then
          rl%cur = int(FD_SCAN, c_long)
          if (c_setrlimit(RLIMIT_NOFILE, rl) /= 0) then
            why = "setrlimit() failed for the limit on open files"; return
          end if
        end if
        fp = c_fopen("/dev/null"//c_null_char, "r+"//c_null_char)
        if (c_associated(fp)) null_fd = c_fileno(fp)
        if (null_fd < 0) then
          why = "the null device could not be opened"; return
        end if
      end if
      if (c_pipe(fds) /= 0) then
        why = "pipe() failed"; return
      end if
      need = int(size(vec), c_size_t) * 8_c_size_t
      call c_f_pointer (c_loc(vec(1)), bytes, [need])

      pid = c_fork()
      if (pid < 0) then
        rc = c_close(fds(1)); rc = c_close(fds(2))
        why = "fork() failed"; return
      end if

      if (pid == 0) then
        !! ---- the child: never returns to the caller ----
        rc = c_close(fds(1))
        call child_guard (fds(2))
        call body (vec)
        got = 0
        do while (got < need)
          k = c_write(fds(2), c_loc(bytes(got + 1)), need - got)
          if (k <= 0) call c_exit_now (84_c_int)
          got = got + int(k, c_size_t)
        end do
        call c_exit_now (0_c_int)
      end if

      !! ---- the parent ----
      rc = c_close(fds(2))
      call system_clock (c0, rate)
      got = 0; late = .false.
      do
        if (got >= need) exit
        call system_clock (c1)
        if (real(c1 - c0) / real(rate) > real(wait_s)) then
          late = .true.; exit
        end if
        pf(1)%fd = fds(1); pf(1)%events = POLLIN; pf(1)%revents = 0
        rc = c_poll(pf, 1_c_long, 200_c_int)
        if (rc > 0) then
          k = c_read(fds(1), c_loc(bytes(got + 1)), need - got)
          if (k == 0) exit                                        !! the child closed its end before the vector was complete
          if (k > 0) got = got + int(k, c_size_t)
        end if
      end do
      rc = c_close(fds(1))
      if (.not. late) then
        do
          rc = c_waitpid(pid, st, WNOHANG)
          if (rc == pid) exit
          if (rc < 0) then
            why = "waitpid() failed for a trial child"; return
          end if
          call system_clock (c1)
          if (real(c1 - c0) / real(rate) > real(wait_s)) then
            late = .true.; exit
          end if
          pf(1)%fd = -1; pf(1)%events = 0; pf(1)%revents = 0
          rc = c_poll(pf, 1_c_long, 1_c_int)                      !! 1 ms; poll ignores a negative descriptor
        end do
      end if
      if (late) then
        rc = c_kill(pid, SIGKILL)
        rc = c_waitpid(pid, st, 0_c_int)
        write (why,'(a,i0,a)') "the trial child did not finish within ", wait_s, " s and was killed"
        return
      end if
      if (iand(st, 127) /= 0) then
        write (why,'(a,i0)') "the trial child was ended by signal ", iand(st, 127)
      else if (iand(ishft(st, -8), 255) /= 0) then
        write (why,'(a,i0)') "the trial child ended with status ", iand(ishft(st, -8), 255)
      else if (got < need) then
        write (why,'(a,i0,a,i0,a)') "the trial child returned a short vector (", got, " of ", need, " bytes)"
      else
        ok = .true.
      end if
      end subroutine trial_run

      !! ================================================================
      subroutine child_guard (keep)
      !! In the child, before the pass runs: no file may grow, no core file, and every open descriptor except the pipe
      !! becomes the null device (a write goes nowhere, a read meets the end of the file). A step that fails ends the
      !! child with its own status (81, 82).
      implicit none
      integer(c_int), intent(in) :: keep
      type(rlimit_t) :: rl
      integer(c_int) :: fd
      rl%cur = 0_c_long; rl%mx = 0_c_long
      if (c_setrlimit(RLIMIT_FSIZE, rl) /= 0) call c_exit_now (81_c_int)
      if (c_setrlimit(RLIMIT_CORE, rl) /= 0) call c_exit_now (81_c_int)
      do fd = 0, FD_SCAN - 1
        if (fd == keep .or. fd == null_fd) cycle
        if (c_fcntl(fd, F_GETFL, 0_c_int) < 0) cycle       !! not open
        if (c_dup2(null_fd, fd) < 0) call c_exit_now (82_c_int)
      end do
      end subroutine child_guard

      end module mf6_trial
