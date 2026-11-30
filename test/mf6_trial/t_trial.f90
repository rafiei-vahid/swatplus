      !! Q1167: a stand-alone test of src/mf6_trial.f90 (no engine, no MODFLOW 6). One case per run; each run prints FACT
      !! lines that test/mf6_trial/judge.py reads. Run through test/mf6_trial/run.sh.
      !!
      !!   t_trial <case> [inproc]
      !!
      !! "inproc" runs the body in the parent itself: that is the broken build each isolation check is read against.
      module t_state
      use iso_c_binding
      implicit none
      integer :: counter = 5            !! the body adds 1: a child's change must not reach the parent
      integer :: mode = 0
      integer :: u_out = -1, u_in = -1  !! units the PARENT holds open, for writing and for reading

      interface                         !! for the one control that forks WITHOUT the module's guard
        integer(c_int) function t_fork() bind(c, name="fork")
          import :: c_int
        end function
        integer(c_int) function t_waitpid(pid, wstatus, options) bind(c, name="waitpid")
          import :: c_int
          integer(c_int), value :: pid
          integer(c_int), intent(out) :: wstatus
          integer(c_int), value :: options
        end function
        subroutine t_exit_now(code) bind(c, name="_exit")
          import :: c_int
          integer(c_int), value :: code
        end subroutine
      end interface

      contains

      subroutine body (vec)
      real(c_double), intent(out) :: vec(:)
      integer :: i, iu
      character(len=64) :: line
      counter = counter + 1
      select case (mode)
      case (2)                          !! write far more than a buffer to a unit the parent holds, and print
        do i = 1, 20000
          write (u_out,'(a,i0)') "CHILD-LINE ", i
        end do
        write (*,'(a)') "CHILD-PRINT"
      case (3, 7)                       !! make a new file; mode 3 also writes to it
        open (newunit=iu, file="t_child_new.txt", status="replace", action="write")
        if (mode == 3) then
          write (iu,'(a)') "CHILD-NEW"
          flush (iu)
        end if
        close (iu)
      case (4)                          !! read far past the buffer (64 KiB in gfortran 11) of a unit the parent holds open for reading
        do i = 1, 50000
          read (u_in,'(a)') line
        end do
      case (5)                          !! never ends
        do
          call sleep (1)
        end do
      case (6)
        stop 3
      end select
      do i = 1, size(vec)
        vec(i) = 1000.0_c_double * real(counter, c_double) + real(i, c_double)
      end do
      end subroutine body

      function nofile () result (s)
      !! the soft limit on open files, as the kernel reports it
      character(len=24) :: s
      character(len=200) :: line
      character(len=24) :: t1, t2, t3
      integer :: iu, ios
      s = "unread"
      open (newunit=iu, file="/proc/self/limits", status="old", action="read", iostat=ios)
      if (ios /= 0) return
      do
        read (iu,'(a)',iostat=ios) line
        if (ios /= 0) exit
        if (line(1:14) == "Max open files") then
          read (line,*,iostat=ios) t1, t2, t3, s
          exit
        end if
      end do
      close (iu)
      end function nofile

      function children () result (s)
      !! the pids of this process's children that still exist (a child that was not waited for stays listed)
      character(len=120) :: s
      character(len=80) :: path
      integer :: iu, ios
      interface
        integer(c_int) function c_getpid() bind(c, name="getpid")
          import :: c_int
        end function
      end interface
      s = "unread"
      write (path,'(a,i0,a,i0,a)') "/proc/", c_getpid(), "/task/", c_getpid(), "/children"
      open (newunit=iu, file=trim(path), status="old", action="read", iostat=ios)
      if (ios /= 0) return
      s = ""
      read (iu,'(a)',iostat=ios) s
      if (ios /= 0) s = ""
      close (iu)
      end function children

      end module t_state

      program t_trial
      use iso_c_binding
      use iso_fortran_env, only : int64
      use mf6_trial, only : trial_run, trial_threads
      use t_state
      implicit none
      character(len=32) :: cs, a2
      real(c_double), allocatable :: vec(:)
      logical :: ok, inproc
      character(len=200) :: why
      character(len=64) :: line, line1, want
      integer :: n, i, k, nrep, wait_s, nmatch, ios, nth, nseq
      integer(c_int) :: pid, st, rc
      integer(int64) :: c0, c1, rate

      call get_command_argument (1, cs)
      call get_command_argument (2, a2)
      inproc = (trim(a2) == "inproc")
      n = 1000; nrep = 1; wait_s = 20
      select case (trim(cs))
      case ("plain");       mode = 1
      case ("big");         mode = 1; n = 300000
      case ("repeat");      mode = 1; nrep = 200
      case ("write_open");  mode = 2
      case ("new_file");    mode = 3
      case ("new_open");    mode = 7
      case ("read_shared", "read_shared_noguard"); mode = 4
      case ("hang");        mode = 5; wait_s = 2
      case ("stop3");       mode = 6
      case ("threads");     mode = 1
      case ("empty");       mode = 1; n = 0
      case default
        write (*,'(a)') "usage: t_trial <case> [inproc]"
        stop 2
      end select
      allocate (vec(n))
      if (mode == 2) then
        open (newunit=u_out, file="t_parent_out.txt", status="replace", action="write")
        write (u_out,'(a)') "PARENT-1"                 !! stays in the unit's buffer across the fork
      end if
      if (mode == 4) then
        open (newunit=u_in, file="t_lines.txt", status="old", action="read")
        read (u_in,'(a)') line
      end if
      if (trim(cs) == "threads") then
        nth = 0
        !$omp parallel num_threads(4)
        !$omp atomic
        nth = nth + 1
        !$omp end parallel
      end if
      write (*,'(a,a,a,i0,a,a)') "FACT ", trim(cs), " threads_before=", trial_threads(), " nofile_before=", trim(nofile())

      ok = .false.; why = ""
      call system_clock (c0, rate)
      if (trim(cs) == "read_shared_noguard") then
        !! the broken build of the shared-read check: a child of a plain fork, with no guard, reads the parent's unit
        pid = t_fork()
        if (pid == 0) then
          do i = 1, 50000
            read (u_in,'(a)') line
          end do
          call t_exit_now (0_c_int)
        end if
        rc = t_waitpid(pid, st, 0_c_int)
        ok = (st == 0); why = "a plain fork without the guard"
      else
        do k = 1, nrep
          call trial_run (body, vec, wait_s, inproc, ok, why)
          if (.not. ok) exit
        end do
      end if
      call system_clock (c1)
      nmatch = 0
      if (ok) then
        do i = 1, n
          if (vec(i) == 6000.0_c_double + real(i, c_double)) nmatch = nmatch + 1
        end do
      end if
      write (*,'(a,a,a,l1,a,i0,a,i0,a,i0,a,f9.3,a,a,a)') "FACT ", trim(cs), " ok=", ok, " counter=", counter, &
        " nmatch=", nmatch, " n=", n, " elapsed_s=", real(c1 - c0) / real(rate), " why=[", trim(why), "]"
      if (mode == 2) then
        write (u_out,'(a)') "PARENT-2"
        close (u_out)
      end if
      if (mode == 4) then
        !! the parent reads on, far past its own buffer: lines 2 to 50001, each in its place
        line1 = "none"; nseq = 0
        do k = 2, 50001
          read (u_in,'(a)',iostat=ios) line
          if (ios /= 0) exit
          if (k == 2) line1 = line
          write (want,'(a,i0)') "LINE ", k
          if (trim(line) == trim(want)) nseq = nseq + 1
        end do
        write (*,'(a,a,a,a,a,i0)') "FACT ", trim(cs), " next_line=[", trim(line1), "] seq_ok=", nseq
        close (u_in)
      end if
      write (*,'(a,a,a,a,a,a,a)') "FACT ", trim(cs), " nofile_after=", trim(nofile()), " children=[", trim(children()), "]"
      end program t_trial
