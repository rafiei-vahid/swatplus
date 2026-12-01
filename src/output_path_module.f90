      module output_path_module
      
      use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
      
      implicit none
      
      !! C library calls (POSIX mkdir/access; on Windows the C runtime's mkdir/access, where the
      !! mode argument is not read). They replace the shell commands that made and checked out_path.
      interface
        function c_mkdir(path, mode) bind(c, name="mkdir") result(r)
          import :: c_int, c_char
          character(kind=c_char), dimension(*), intent(in) :: path
          integer(c_int), value :: mode
          integer(c_int) :: r
        end function c_mkdir
        function c_access(path, amode) bind(c, name="access") result(r)
          import :: c_int, c_char
          character(kind=c_char), dimension(*), intent(in) :: path
          integer(c_int), value :: amode
          integer(c_int) :: r
        end function c_access
      end interface
      private :: c_mkdir, c_access, c_int, c_char, c_null_char
      
      !! Output path for all output files
      character(len=256) :: out_path = ""
      
      contains
      
      !! Initialize output path - validates and creates directory if needed
      subroutine init_output_path(path_in)
      
      implicit none
      
      character(len=*), intent(in) :: path_in
      character(len=256) :: path_work, path_mkdir
      character(len=32) :: os_env
      integer :: i, path_len, stat
      logical :: is_windows
      logical :: dir_exists
      
      !! Detect OS - Runtime check is more robust if preprocessor fails
      is_windows = .false.
      call get_environment_variable("OS", os_env, status=stat)
      if (stat == 0 .and. index(os_env, "Windows") > 0) then
         is_windows = .true.
      end if
      
      !! If null or empty, use current directory (no prefix needed)
      if (trim(path_in) == "null" .or. trim(path_in) == "" .or. &
          trim(path_in) == "NULL" .or. trim(path_in) == " ") then
        out_path = ""
        return
      end if
      
      !! Copy and process the path
      path_work = trim(adjustl(path_in))
      path_len = len_trim(path_work)
      
      !! Handle path separators based on OS
      if (is_windows) then
        !! On Windows: convert forward slashes to backslashes
        do i = 1, path_len
          if (path_work(i:i) == '/') path_work(i:i) = '\'
        end do
        
        !! Check if this looks like a Unix absolute path on Windows (starts with /)
        !! If so, prepend C:
        if (path_in(1:1) == '/') then
          path_work = 'C:' // trim(path_work)
          path_len = len_trim(path_work)
        end if
        
        !! Remove trailing backslash(es) for consistent processing
        do while (path_len > 0 .and. path_work(path_len:path_len) == '\')
          path_work(path_len:path_len) = ' '
          path_len = path_len - 1
        end do
      else
        !! On Unix: convert backslashes to forward slashes
        do i = 1, path_len
          if (path_work(i:i) == '\') path_work(i:i) = '/'
        end do
        
        !! Check if this looks like a Windows path on Unix
        if (index(path_work, ':') > 0) then
          write (*,*) "! ERROR: cannot create path specified in file.cio (out_path)"
          write (*,*) "  > Windows-style path detected on Unix system: ", trim(path_in)
          stop 1
        end if
        
        !! Remove trailing slash(es) for consistent processing
        do while (path_len > 1 .and. path_work(path_len:path_len) == '/')
          path_work(path_len:path_len) = ' '
          path_len = path_len - 1
        end do
      end if
      
      !! Store path for mkdir (without trailing separator)
      path_mkdir = trim(path_work)
      
      !! Add trailing separator for out_path (used when building file paths)
      if (is_windows) then
        out_path = trim(path_work) // '\'
      else
        out_path = trim(path_work) // '/'
      end if
      
      !! Create the directory (make_dir below: the C library, no shell)
      call make_dir(trim(path_mkdir))

      !! Verify the directory exists (access mode 0: existence only; INQUIRE(FILE=) on a
      !! directory is not portable across compilers)
      dir_exists = (c_access(trim(path_mkdir) // c_null_char, 0_c_int) == 0)
      if (.not. dir_exists) then
        write (*,*) "! ERROR: cannot create or access path specified in file.cio (out_path)"
        write (*,*) "  > Path: ", trim(path_in)
        stop 1
      end if
      
      !! Write confirmation
      write (*,*) "Output path set to: ", trim(out_path)
      
      return
      end subroutine init_output_path
      
      !! Make a directory and its missing parents, one level at a time, through the C library.
      !! No shell: a path is never part of a command line, so quotes or & in a model's file
      !! cannot run anything. A level that exists already, or cannot be made, is skipped; the
      !! caller checks the result. Mode 511 is octal 777 (the umask applies).
      subroutine make_dir(path)
      
      implicit none
      
      character(len=*), intent(in) :: path
      integer :: i
      integer(c_int) :: r
      
      do i = 2, len_trim(path)
        if (path(i:i) == '/' .or. path(i:i) == '\') then
          if (path(i-1:i-1) /= ':' .and. path(i-1:i-1) /= '/' .and. &
              path(i-1:i-1) /= '\') then
            r = c_mkdir(path(1:i-1) // c_null_char, 511_c_int)
          end if
        end if
      end do
      r = c_mkdir(trim(path) // c_null_char, 511_c_int)
      
      return
      end subroutine make_dir
      
      !! Get full output file path by prepending out_path to filename
      function get_output_filename(filename) result(full_path)
      
      implicit none
      
      character(len=*), intent(in) :: filename
      character(len=512) :: full_path
      
      if (len_trim(out_path) > 0) then
        full_path = trim(out_path) // trim(filename)
      else
        full_path = trim(filename)
      end if
      
      return
      end function get_output_filename
      
      !! Open an output file with proper path handling
      !! This is a convenience wrapper that prepends out_path if set
      subroutine open_output_file(iunit, filename, recl_val)
      
      implicit none
      
      integer, intent(in) :: iunit                   !! unit number
      character(len=*), intent(in) :: filename       !! output filename
      integer, intent(in), optional :: recl_val      !! record length (optional)
      character(len=512) :: full_path
      
      !! Get full path
      full_path = get_output_filename(filename)
      
      !! Open with or without recl
      if (present(recl_val)) then
        open (iunit, file=trim(full_path), recl=recl_val)
      else
        open (iunit, file=trim(full_path))
      end if
      
      return
      end subroutine open_output_file
      
      end module output_path_module
