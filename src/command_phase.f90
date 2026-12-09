      subroutine command_phase (iphase)
      !! Q1167 (same-day SWAT+ and MODFLOW 6): one phase of the day's object walk, in command order.
      !!   iphase 1: every object outside the set D (no coupled channel feeds it);
      !!   iphase 2: the objects of D (the coupled channels and everything downstream of one).
      !! The two phases together call command_object once for every object of the serial walk in command.f90, and each
      !! phase keeps that walk's order. D is closed downstream, so an object of phase 1 never waits on one of phase 2.
      !! A same-day trial runs phase 2 through this same routine, in a discarded copy of the process (mf6_trial.f90).
      !!
      !! The walk steps by ob(icmd)%cmd_next after an object ran, as command.f90 does: command_object sets the module
      !! variable icmd to the object it ran. (It moves icmd further only for gwflow, which this mode refuses at start.)
      use hydrograph_module, only : ob, sp_ob1, icmd
      use mf6_coupler, only : mf6_sameday_phase2
      implicit none
      integer, intent(in) :: iphase
      external :: command_object
      integer :: ic

      ic = sp_ob1%objs
      do while (ic /= 0)
        if (mf6_sameday_phase2(ic) .eqv. (iphase == 2)) then
          call command_object (ic)
          ic = ob(icmd)%cmd_next
        else
          ic = ob(ic)%cmd_next
        end if
      end do
      end subroutine command_phase
