module budget

  !! Column budget of the conserved quantities, split by process.
  !!
  !! After every process main calls budget_step(iproc); the change of the column
  !! totals since the previous call is attributed to that process and accumulated
  !! until the next output. budget.dat then gets one line per output:
  !!
  !!   time, total(1:Nq), change(1:Nq) by process 1, change(1:Nq) by process 2, ...
  !!
  !! Quantities (column amounts, m-2):
  !!   1 sulfur atoms       : H2SO4 + 8*S8, gas + particles (the core is not included)
  !!   2 water equivalents  : H2O + H2SO4, gas + particles (H2SO4 production consumes H2O 1:1)
  !!   3 core material      : molecules of the dry (core) species in particles
  !! Microphysics should not change any of them: its columns are a conservation check.
  !! The other columns are the sources and the transport through the boundaries.

  use constants, only: dp
  use params,    only: Nz, dz, out_dir
  use vars,      only: Cgas, Ccond, Cdry
  use species,   only: ig_H2SO4, ig_H2O, ig_S8, ic_H2SO4, ic_H2O, ic_S8, id_core

  implicit none
  private
  public :: init_budget, budget_step, budget_out, end_budget

  integer, parameter, public :: Nq = 3
  integer, parameter, public :: ip_chem = 1, ip_msp = 2, ip_micro = 3,      &
  &                             ip_diff = 4, ip_adv = 5, ip_bcond = 6
  integer, parameter :: Nproc = 6

  real(dp), save :: tot_prev(Nq), acc(Nq,Nproc)
  integer, save  :: iu_budget

contains

  subroutine column_totals(tot)
    real(dp), dimension(Nq), intent(out) :: tot

    tot(1) = ( SUM(Cgas(ig_H2SO4,:)) + 8.0_dp*SUM(Cgas(ig_S8,:))               &
    &        + SUM(Ccond(ic_H2SO4,:,:,:)) + 8.0_dp*SUM(Ccond(ic_S8,:,:,:)) )*dz
    tot(2) = ( SUM(Cgas(ig_H2O,:)) + SUM(Cgas(ig_H2SO4,:))                     &
    &        + SUM(Ccond(ic_H2O,:,:,:)) + SUM(Ccond(ic_H2SO4,:,:,:)) )*dz
    tot(3) = SUM(Cdry(id_core,:,:,:))*dz

  end subroutine column_totals

  !! call once the initial state is complete (after the restart files are read)
  subroutine init_budget()

    acc(:,:) = 0.0_dp
    call column_totals(tot_prev)
    open(newunit=iu_budget, file=trim(out_dir)//'budget.dat', status='unknown')
    write(iu_budget,'(A)') "# time(s) | total: S atoms, water equivalents, core (m-2) | "//      &
    &   "change of the three totals since the previous line by: chemistry, MSP influx, "//       &
    &   "microphysics, diffusion, advection+sedimentation, boundary condition"

  end subroutine init_budget

  !! attribute the change since the previous call to process iproc
  subroutine budget_step(iproc)
    integer, intent(in) :: iproc
    real(dp)  tot(Nq)

    call column_totals(tot)
    acc(:,iproc) = acc(:,iproc) + (tot(:) - tot_prev(:))
    tot_prev(:)  = tot(:)

  end subroutine budget_step

  subroutine budget_out(time)
    real(dp), intent(in) :: time

    write(iu_budget,'(*(ES24.16))') time, tot_prev(:), acc(:,:)
    flush(iu_budget)
    acc(:,:) = 0.0_dp

  end subroutine budget_out

  subroutine end_budget()

    close(iu_budget)

  end subroutine end_budget

end module budget
