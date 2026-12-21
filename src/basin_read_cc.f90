       subroutine basin_read_cc
      
       use input_file_module
       use basin_module
       use snow17_module, only : snow17_built
      
       implicit none
       
       character (len=80) :: titldum  !             |title of file
       character (len=80) :: header  !             |header
       integer :: eof !             |end of file
       logical :: i_exist               !             |check to determine if file exists
       character (len=4000) :: codes_line  !        |SWATPLUS-SNOW-FIX: the codes line, read once, parsed twice
       integer :: ios_snow                 !        |iostat of the read with the trailing snow_mth

       eof = 0

       !! read basin
       inquire (file=in_basin%codes_bas, exist=i_exist)
       if (i_exist .or. in_basin%codes_bas /= "null") then
       do
         open (107,file=in_basin%codes_bas)
         read (107,*,iostat=eof) titldum
         if (eof < 0) exit
         read (107,*,iostat=eof) header
         if (eof < 0) exit
         !! SWATPLUS-SNOW-FIX: the codes line is read into a string, and bsn_cc is read from it as it was read from the file.
         !! A second read of the same string takes one more value, snow_mth, if the line carries one. The read never takes a
         !! second record, so a codes.bsn written before the switch keeps snow_mth = 0 and every other value it had.
         read (107,'(a)',iostat=eof) codes_line
         if (eof < 0) exit
         read (codes_line,*,iostat=eof) bsn_cc
         if (eof < 0) exit
         !! the slash ends the list, so a line without snow_mth leaves it at 0 (a defined outcome, unlike an end-of-record
         !! read, after which every item is undefined)
         bsn_snow_mth = 0
         bsn_wet_sno = 0
         codes_line = trim(codes_line)//' /'
         read (codes_line,*,iostat=ios_snow) bsn_cc, bsn_snow_mth, bsn_wet_sno
         if (ios_snow > 0) then
           write (*,'(a)') "codes.bsn: a value after idc_till (snow_mth, wet_sno) is not an integer; stopping"
           stop 1
         end if
         if (ios_snow < 0) then
           bsn_snow_mth = 0
           bsn_wet_sno = 0
         end if
         if (bsn_snow_mth == 2 .and. .not. snow17_built) then
           write (*,'(a)') "codes.bsn: snow_mth 2 (SNOW-17) is not in this build; stopping"
           stop 1
         end if
         if (bsn_snow_mth < 0 .or. bsn_snow_mth > 2) then
           write (*,'(a,i0,a)') "codes.bsn: snow_mth ", bsn_snow_mth, &
             " is not a snow method (0 as coded, 1 the pack temperature carried, 2 SNOW-17); stopping"
           stop 1
         end if
         if (bsn_wet_sno < 0 .or. bsn_wet_sno > 1) then
           write (*,'(a,i0,a)') "codes.bsn: wet_sno ", bsn_wet_sno, &
             " is not a wetland snow choice (0 as coded, 1 the snow in the pack or the pond, never both); stopping"
           stop 1
         end if
         if (bsn_snow_mth /= 0) write (*,'(a,i0)') "codes.bsn: snow method snow_mth = ", bsn_snow_mth
         if (bsn_wet_sno /= 0) write (*,'(a,i0)') "codes.bsn: wetland snow wet_sno = ", bsn_wet_sno
         exit
       enddo
       endif
       
       if (bsn_cc%pet == 3) then 
        open (140,file = 'pet.cli')
       do
        read (140,*,iostat=eof) titldum
        if (eof < 0) exit
        read (140,*,iostat=eof) header
        if (eof < 0) exit
        read (140,*,iostat = eof) titldum
        exit
       end do
       end if

       close(107)

       !! cfac override, RELOCATED FROM ero_cfactor.f90:51 (2026-08-03).
       !! It was executed there on every HRU on every day, from inside the HRU-parallel
       !! region, so every worker thread wrote this one address concurrently -- ThreadSanitizer
       !! reported it 14 times with both accesses at that line. Every thread wrote the SAME
       !! constant, so the race could not alter results; moving it here removes the race with
       !! no change of value.
       !! Behaviour is unchanged: bsn_cc%cfac is referenced NOWHERE else in the engine except
       !! the `if (bsn_cc%cfac == 0)` test two lines below the old assignment, which the
       !! assignment made unreachable. The configured value was already dead.
       bsn_cc%cfac = 1

       return
      end subroutine basin_read_cc
