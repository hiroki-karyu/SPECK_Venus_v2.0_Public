module microphysics

  use constants
  use species,      only: mcond, rhocond, mdry, rhodry, sigma_S8,                 &
  &                       latent_heat_flag, latent_q, alpha_h, sigmacond, ic_S8
  use coagulation,  only: coagulation_exe, init_coagulation, end_coagulation
  use condensation, only: condensation_exe, init_condensation, end_condensation,  &
  &                       condensation_timescale
  use params,       only: OFLAG
  use nucleation,   only: init_nucleation, nucleation_exe, nucleation_hist_out, end_nucleation,   &
  &                       nucleation_timescale

  implicit none
  public  :: init_microphysics, microphysics_exe, end_microphysics

  !! Parameters of the &microphysics namelist group. The MSP influx itself is a
  !! source applied outside the column microphysics (bcond: msp_influx); its
  !! parameters live in this group for compatibility with the run scripts.
  real(dp), save, public  :: MSP_flux_fac   !! scale factor of the MSP influx
  real(dp), save, public  :: MSP_flux_ref   !! reference MSP number flux at the top (m-2 s-1)

  !! Sub-steps of condensation and nucleation inside one model step (&microphysics).
  !! Coagulation keeps its own step dtime_coag (&coagulation). The gas source of
  !! the step (argument gas_src of microphysics_exe) is spread over the sub-steps.
  !!   dtime_micro      : sub-step (s). 0 (default) or >= dtime: one step of dtime.
  !!                      The step is divided into ceiling(dtime/dtime_micro) equal parts.
  !!   micro_adapt_flag : 1 = at every level the sub-step is also limited by the
  !!                      condensation time scale of that level (condensation_timescale),
  !!                      evaluated before every sub-step:
  !!                         sub-step = min(sub-step, micro_adapt_fac * tau_cond)
  !!                      Levels where condensation is slow keep the long step.
  !!   micro_adapt_fac  : factor in the line above (default 1)
  !!   micro_nsub_max   : the adaptive sub-step is never shorter than
  !!                      dtime/micro_nsub_max, which bounds the cost (default 100)
  real(dp), save, public  :: dtime_micro
  integer, save, public   :: micro_adapt_flag
  real(dp), save, public  :: micro_adapt_fac
  integer, save, public   :: micro_nsub_max
  !!   micro_nuc_fac    : with micro_adapt_flag = 1 the sub-step is also limited to
  !!                      micro_nuc_fac * tau_nuc, tau_nuc being the time in which
  !!                      homogeneous nucleation adds as many particles as there are
  !!                      (nucleation_timescale). Default 0.1; 0 = not used. This
  !!                      catches a nucleation burst, when there are still few
  !!                      particles and the condensation time scale is long: the
  !!                      condensation criterion alone leaves the result as without
  !!                      sub-steps.
  !!   micro_nuc_nmin   : particle number (m-3) below which the existing population is
  !!                      counted as this value in tau_nuc
  real(dp), save, public  :: micro_nuc_fac
  real(dp), save, public  :: micro_nuc_nmin

contains

  subroutine microphysics_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, time, dtime, M_air,        &
    &                         Temp, Pres, vol_c, rho_p, Csat, sulf_frac,               &
    &                         Cgas, Caer, Ccond, Cdry, gas_src)
    !! Condensation, nucleation and coagulation of one column over one time step.
    !! No transport, sources or boundary conditions here.
    !! (Conservation is monitored from outside: see budget.f90 / budget.dat.)
    integer, intent(in)                                   :: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd
    real(dp), intent(in)                                  :: time, dtime, M_air
    real(dp), dimension(Nz), intent(in)                   :: Temp, Pres
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)      :: vol_c, rho_p
    real(dp), dimension(Nspc,Nz), intent(inout)           :: Csat       !! saturation concentration over the particles
    real(dp), dimension(Nz), intent(inout)                :: sulf_frac  !! H2SO4 mole fraction of the solution
    real(dp), dimension(Nspg,Nz), intent(inout)           :: Cgas
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)      :: Caer
    real(dp), dimension(Nspc,Nbin,Ntyp,Nz), intent(inout) :: Ccond
    real(dp), dimension(Nspd,Nbin,Ntyp,Nz), intent(inout) :: Cdry

    !! Change of Cgas by the sources of this step (chemistry) that the caller has
    !! already added to Cgas. Without sub-steps it is not used. With sub-steps it is
    !! taken out again and added in proportion to the length of each sub-step, as a
    !! source acting through the whole step: all of it at once would be seen by the
    !! first sub-steps as a vapour concentration far above the real one (in the
    !! upper cloud one step of H2SO4 production is 30 to 100 times the vapour
    !! present) and make nucleation wrong.
    real(dp), dimension(Nspg,Nz), intent(in), optional    :: gas_src
    !! work
    real(dp)  dt_base, dt, t_done, remain, tau, dt_min
    integer   nsub, isub, iz, nsub_tot, nsub_top, iz_top
    logical   first, last

    nsub = 1
    if (dtime_micro > 0.0_dp .and. dtime_micro < dtime) then
      nsub = ceiling(dtime/dtime_micro*(1.0_dp - 1.0e-12_dp))
    end if

    if (nsub == 1 .and. micro_adapt_flag == 0) then
      !! ---- default: one step of dtime for the whole column ----
      call condensation_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, dtime,                    &
      &                     M_air, mcond, mdry, rhocond, rhodry,                          &
      &                     Temp, Pres, vol_c, rho_p, Csat, sulf_frac, Cgas, Caer, Ccond, Cdry)

      call nucleation_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, time, dtime,     &
      &                   mcond, mdry, rhocond, rhodry,                  &
      &                   Temp, Pres, vol_c, rho_p,                    &
      &                   Cgas, Csat, Caer, Ccond, Cdry)
    else
      !! ---- sub-steps of condensation and nucleation, level by level ----
      !! (the levels do not interact inside the microphysics, so each one can
      !!  take the number of sub-steps it needs)
      dt_base  = dtime/real(nsub,dp)
      dt_min   = dtime
      nsub_tot = 0
      nsub_top = 0
      iz_top   = 1
      do iz=1,Nz
        if (present(gas_src)) Cgas(:,iz) = Cgas(:,iz) - gas_src(:,iz)
        t_done = 0.0_dp
        isub   = 0
        last   = .false.
        do while (.not. last)
          isub   = isub + 1
          first  = (isub == 1)
          remain = dtime - t_done
          dt     = dt_base
          if (micro_adapt_flag == 1) then
            tau = condensation_timescale(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, iz,                   &
            &                            M_air, mcond, mdry, rhocond, rhodry,                    &
            &                            Temp, Pres, Csat, sulf_frac, Cgas, Caer, Ccond, Cdry)
            dt = min(dt, micro_adapt_fac*min(tau, 1.0e100_dp))
            if (micro_nuc_fac > 0.0_dp) then
              tau = nucleation_timescale(Nz, Ntyp, Nbin, Nspg, Nspc, iz, time + t_done,          &
              &                          micro_nuc_nmin, mcond, rhocond, Temp, Pres, Cgas, Csat, Caer)
              dt = min(dt, micro_nuc_fac*min(tau, 1.0e100_dp))
            end if
            dt = max(dt, dtime/real(micro_nsub_max,dp))
          end if
          !! the last sub-step ends exactly at the end of the model step; a remainder
          !! of less than 1 % of a sub-step is taken together with it
          if (dt >= remain - 0.01_dp*dt) then
            dt   = remain
            last = .true.
          end if

          !! source of this sub-step (the last one takes what is left, so that
          !! exactly gas_src has been added at the end of the step)
          if (present(gas_src)) then
            if (last) then
              Cgas(:,iz) = Cgas(:,iz) + gas_src(:,iz)*(1.0_dp - t_done/dtime)
            else
              Cgas(:,iz) = Cgas(:,iz) + gas_src(:,iz)*(dt/dtime)
            end if
          end if

          call condensation_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, dt,                       &
          &                     M_air, mcond, mdry, rhocond, rhodry,                          &
          &                     Temp, Pres, vol_c, rho_p, Csat, sulf_frac, Cgas, Caer, Ccond, Cdry,  &
          &                     iz_first=iz, iz_last=iz)

          call nucleation_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, time + t_done, dt,     &
          &                   mcond, mdry, rhocond, rhodry,                  &
          &                   Temp, Pres, vol_c, rho_p,                    &
          &                   Cgas, Csat, Caer, Ccond, Cdry,               &
          &                   iz_first=iz, iz_last=iz, first_sub=first, last_sub=last)

          t_done = t_done + dt
          dt_min = min(dt_min, dt)
        enddo
        nsub_tot = nsub_tot + isub
        if (isub > nsub_top) then
          nsub_top = isub
          iz_top   = iz
        end if
      enddo

      if (OFLAG == 1) then
        write(6,'(A,I5,A,I4,A,F8.2,A,ES10.3,A)') " microphysics sub-steps: max", nsub_top,     &
        &     " at level", iz_top, ", mean over the levels", real(nsub_tot,dp)/real(Nz,dp),   &
        &     ", shortest", dt_min, " s"
      end if
    end if

    !! nucleation rates of this step (history files)
    if (OFLAG == 1) call nucleation_hist_out()

    !! Coagulation has its own step dtime_coag (>= dtime): it acts once the time
    !! elapsed since its last call has reached it.
    call coagulation_exe(Nz, Ntyp, Nbin, Nspc, Nspd, time, dtime,          &
    &                    Temp, Pres, Caer, Ccond, Cdry)

  end subroutine microphysics_exe

  subroutine init_microphysics()
    integer   iu_nml
    namelist /microphysics/ MSP_flux_fac, MSP_flux_ref, sigma_S8,      &
    &                       latent_heat_flag, latent_q, alpha_h,       &
    &                       dtime_micro, micro_adapt_flag, micro_adapt_fac, micro_nsub_max,   &
    &                       micro_nuc_fac, micro_nuc_nmin

    MSP_flux_fac = 1.0_dp
    MSP_flux_ref = 68223839.7738_dp   !! olivine case (FeCO3 case: 13059732.579)
    dtime_micro      = 0.0_dp          !! no sub-steps
    micro_adapt_flag = 0
    micro_adapt_fac  = 1.0_dp
    micro_nsub_max   = 100
    micro_nuc_fac    = 0.1_dp
    micro_nuc_nmin   = 1.0e3_dp
    !! sigma_S8, latent_heat_flag, latent_q and alpha_h keep the defaults given in
    !! species.f90 unless set here
    open(newunit=iu_nml, file = "config.nml", status='old')
    read(iu_nml, nml=microphysics)
    close(iu_nml)
    sigmacond(ic_S8) = sigma_S8
    if (latent_heat_flag /= 0 .and. latent_heat_flag /= 1) then
      write(6,*) "Error: latent_heat_flag must be 0 or 1"
      stop 1
    end if
    if (alpha_h <= 0.0_dp .or. alpha_h > 1.0_dp .or. any(latent_q < 0.0_dp)) then
      write(6,*) "Error: 0 < alpha_h <= 1 and latent_q >= 0 are required. alpha_h, latent_q =", alpha_h, latent_q
      stop 1
    end if

    if (micro_adapt_flag /= 0 .and. micro_adapt_flag /= 1) then
      write(6,*) "Error: micro_adapt_flag must be 0 or 1"
      stop 1
    end if
    if (micro_nuc_fac < 0.0_dp .or. micro_nuc_nmin <= 0.0_dp) then
      write(6,*) "Error: micro_nuc_fac >= 0 and micro_nuc_nmin > 0 are required.",   &
      &          " micro_nuc_fac, micro_nuc_nmin =", micro_nuc_fac, micro_nuc_nmin
      stop 1
    end if
    if (dtime_micro < 0.0_dp .or. micro_adapt_fac <= 0.0_dp .or. micro_nsub_max < 1) then
      write(6,*) "Error: dtime_micro >= 0, micro_adapt_fac > 0 and micro_nsub_max >= 1 are required.",   &
      &          " dtime_micro, micro_adapt_fac, micro_nsub_max =", dtime_micro, micro_adapt_fac, micro_nsub_max
      stop 1
    end if

    call init_coagulation()
    call init_condensation()
    call init_nucleation()

  end subroutine init_microphysics

  subroutine end_microphysics()

    call end_coagulation()
    call end_condensation()
    call end_nucleation()

  end subroutine end_microphysics

end module microphysics