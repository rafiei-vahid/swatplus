      subroutine snowdb_read
      
      use input_file_module
      use maximum_data_module
      use hru_module
      use basin_module, only : bsn_snow_mth
      
      implicit none

      character (len=80) :: titldum  !           |title of file
      character (len=80) :: header  !           |header of file
      integer :: eof !           |end of file
      integer :: imax !none       |determine max number for array (imax) and total number in file
      logical :: i_exist              !none       |check to determine if file exists
      integer :: msno !           |
      integer :: isno !none       |counter
      character (len=2000) :: sno_line  !     |SWATPLUS-SNOW-FIX: a snow.sno row, read once (snow_mth 2 only)
      integer :: ios17 !          |iostat of the read with the SNOW-17 columns
      
      msno = 0
      eof = 0
      imax = 0
      
      
      !! read snow database data from snow.sno
      inquire (file=in_parmdb%snow, exist=i_exist)
      if (.not. i_exist .or. in_parmdb%snow == "null") then
        allocate (snodb(0:0))
        allocate (snodb17(0:0))
      else 
      do 
        open (107,file=in_parmdb%snow)
        read (107,*,iostat=eof) titldum
        if (eof < 0) exit
        read (107,*,iostat=eof) header
        if (eof < 0) exit
          do while (eof == 0)
            read (107,*,iostat=eof) titldum
            if (eof < 0) exit
            imax = imax + 1
          end do
          
        rewind (107)
        read (107,*,iostat=eof) titldum
        if (eof < 0) exit
        read (107,*,iostat=eof) header
        if (eof < 0) exit
        
        allocate (snodb(0:imax))
    
        allocate (snodb17(0:imax))
        do isno = 1, imax
          if (bsn_snow_mth == 2) then
            !! SWATPLUS-SNOW-FIX: at snow_mth 2 the row is read into a string; the nine stock columns are read from it as
            !! before, then the SNOW-17 columns after them (scf mfmax mfmin uadj si nmf tipm mbase pxtemp plwhc daygm adc1..adc11).
            !! Missing trailing values keep the defaults of snow17_parameters; a value that is not a number stops the run.
            read (107,'(a)',iostat=eof) sno_line
            if (eof < 0) exit
            read (sno_line,*,iostat=eof) snodb(isno)
            if (eof < 0) exit
            !! the slash ends the list, so a row without the trailing columns leaves them at their defaults (a defined
            !! outcome, unlike an end-of-record read, after which every item is undefined)
            sno_line = trim(sno_line)//' /'
            read (sno_line,*,iostat=ios17) snodb(isno), snodb17(isno)
            if (ios17 > 0) then
              write (*,'(a,a,a)') "snow.sno: a SNOW-17 column of row ", trim(snodb(isno)%name), " is not a number; stopping"
              stop 1
            end if
          else
            read (107,*,iostat=eof) snodb(isno)         
            if (eof < 0) exit
          end if
        end do

      exit
      enddo
      
      endif
      close (107)
      
      db_mx%sno = imax
      
      return
      end subroutine snowdb_read
