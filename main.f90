program main

  use constants
  use params,         only: init_params, sim_time, dtime, intv, M_air,     &
  &                         Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, dz, OFLAG,   &
  &                         end_params
  use vars,           only: init_vars, time, vol_c, rho_p, Csat, sulf_frac, &
  &                         Cgas, Caer, Ccond, Cdry, Temp, Pres,            &
  &                         end_vars
  use chemistry,      only: init_chemistry, chemistry_exe,                 &
  &                         end_chemistry
  use microphysics,   only: init_microphysics, microphysics_exe,           &
  &                         MSP_flux_fac, MSP_flux_ref,                    &
  &                         end_microphysics
  use diffusion,      only: init_diffusion, diffusion_exe,                 &
  &                         end_diffusion
  use advection,      only: init_advection, advection_exe,                 &
  &                         end_advection
  use history,        only: hist_in, hist_out, hist_end
  use bcond,          only: init_bcond, set_bcond, msp_influx,             &
  &                         end_bcond
  use restart,        only: init_restart
  use budget,         only: init_budget, budget_step, budget_out, end_budget,      &
  &                         ip_chem, ip_msp, ip_micro, ip_diff, ip_adv, ip_bcond
  use species,        only: init_species, end_species, ig_H2SO4

  implicit none
  real(dp)  n1, n2
  real(dp)  t1, t2, nt
  real(dp)  time0
  integer   iz, istep, nstep, nout
  real(dp), allocatable :: gas_src(:,:)   !! change of Cgas by the chemistry in one step (Nspg,Nz)

  call init_params()
  call init_species(Ntyp, Nspg, Nspc, Nspd)
  call init_vars()
  call init_bcond()
  call init_chemistry()
  call init_microphysics()
  call init_diffusion()
  call init_advection()
  call hist_in()
  call init_restart()
  call init_budget()
  allocate(gas_src(Nspg,Nz))

  nt = 0.0_dp
  n1 = 0.0_dp
  n2 = 0.0_dp

  !! Steps are counted with integers so that the number of steps and the output
  !! times do not depend on round-off in the accumulated time.
  nstep = nint(sim_time/dtime)
  nout  = max(1, nint(intv/dtime))
  time0 = time

  !! initial state
  call hist_out()

  do iz=1,Nz
    n1 = n1 + dz*Cgas(ig_H2SO4,iz)
  enddo

  call CPU_time(t1)

  do istep=1,nstep

    !! OFLAG = 1 on the steps whose result is written out
    !! (also switches on the diagnostic output inside the physics modules)
    if (mod(istep,nout)==0) then
      OFLAG = 1
    end if

    !! "time" is the time at the beginning of the step
    !! gas_src: what the chemistry adds to the gas in this step. It is passed to the
    !! microphysics, which spreads it over its sub-steps (if there are any).
    gas_src(:,:) = Cgas(:,:)
    call chemistry_exe(Nz, Nspg, dtime, Cgas)
    gas_src(:,:) = Cgas(:,:) - gas_src(:,:)
    call budget_step(ip_chem)
    !! sources
    call msp_influx(Nz, Ntyp, Nbin, Nspc, Nspd, dtime, dz, MSP_flux_fac*MSP_flux_ref,      &
    &               rho_p, Caer, Ccond, Cdry)
    call budget_step(ip_msp)
    !! column microphysics (no transport inside)
    call microphysics_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, time, dtime, M_air,       &
    &                     Temp, Pres, vol_c, rho_p, Csat, sulf_frac,                  &
    &                     Cgas, Caer, Ccond, Cdry, gas_src)
    call budget_step(ip_micro)
    !! transport and boundary conditions
    call diffusion_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd,              &
    &                  Cgas, Caer, Ccond, Cdry)
    call budget_step(ip_diff)
    call advection_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, time, dtime, dz, rho_p,         &
    &                  Cgas, Caer, Ccond, Cdry)
    call budget_step(ip_adv)
    call set_bcond(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd,          &
    &              Cgas, Caer, Ccond, Cdry)
    call budget_step(ip_bcond)

    !! the state now belongs to the end of the step
    time = time0 + dtime*real(istep,dp)
    nt = nt + 1.0_dp

    if (OFLAG==1) then
      call hist_out()
      call budget_out(time)
      print*, "OUTPUT:", time
      flush(6)
    end if
    OFLAG = 0

  end do

  call CPU_time(t2)
  do iz=1,Nz
    n2 = n2 + dz*Cgas(ig_H2SO4,iz)
  enddo
  print*, "simulation time:", t2-t1
  print*, "number of time step:", int(nt)
  print*, "timestep:", dtime
  print*, "simulation time per loop:", (t2-t1)/nt
  print*, "number before simulation", n1
  print*, "number after simulation", n2

  call hist_end()
  call end_budget()

  call end_species()
  call end_params()
  call end_vars()
  call end_chemistry()
  call end_microphysics()
  call end_diffusion()
  call end_advection()
  call end_bcond()
  deallocate(gas_src)

end program main