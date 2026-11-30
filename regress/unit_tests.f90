program unit_tests

  !! Unit tests of the routines that can be checked in isolation.
  !! Run with "make unit" (also part of "make test"); exits with status 1 on failure.

  use constants
  use particle,    only: particle_density, particle_volume, particle_clamp_to_bin
  use params,      only: read_profile, set_bins, air_viscosity, ita_air, ita_model, ita_T0, ita_S,      &
  &                      air_thermal_cond, kappa_air, kappa_model, kappa_T0, kappa_n
  use species,     only: H2SO4_svc, H2O_svc, S8_svc, init_species, end_species, latent_q,      &
  &                      ic_H2SO4, ic_H2O, ic_S8
  use condensation, only: thermal_omega, latent_heat_factor
  use coagulation, only: set_partition_table, f_tab, ii_lo, ii_hi, set_kernel
  use nucleation,  only: homo_nuc

  implicit none
  integer :: nfail = 0, ntest = 0

  call test_particle()
  call test_read_profile()
  call test_partition_table()
  call test_kernel()
  call test_homo_nuc()
  call test_viscosity()
  call test_vapour_pressure()
  call test_latent_heat()

  print '(A,I0,A,I0,A)', "unit tests: ", ntest - nfail, " of ", ntest, " passed"
  if (nfail > 0) stop 1

contains

  subroutine check(name, ok)
    character(*), intent(in) :: name
    logical, intent(in)      :: ok
    ntest = ntest + 1
    if (.not. ok) then
      nfail = nfail + 1
      print '(2A)', "  FAIL: ", name
    end if
  end subroutine check

  logical function close_to(a, b, rtol)
    real(dp), intent(in) :: a, b, rtol
    close_to = abs(a - b) <= rtol*max(abs(a), abs(b))
  end function close_to

  subroutine test_particle()
    integer, parameter :: Nspc = 3, Nspd = 1
    real(dp) :: mcond(Nspc) = (/ 98.0e-3_dp, 18.0e-3_dp, 256.0e-3_dp /)
    real(dp) :: rhocond(Nspc) = (/ 1800.0_dp, 1000.0_dp, 2060.0_dp /)
    real(dp) :: mdry(Nspd) = (/ 256.0e-3_dp /), rhodry(Nspd) = (/ 2060.0_dp /)
    real(dp) :: Ccond(Nspc), Cdry(Nspd), condfrac(Nspc), dryfrac(Nspd)
    real(dp) :: wtotal, rho, Caer, vol, vl, vh

    !! pure H2SO4
    Ccond = (/ 1.0e12_dp, 0.0_dp, 0.0_dp /); Cdry = 0.0_dp
    call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry, Ccond, Cdry, wtotal, condfrac, dryfrac, rho)
    call check("density: mass of pure H2SO4", close_to(wtotal, 98.0e-3_dp*1.0e12_dp/C_NA, 1.0e-14_dp))
    call check("density: pure H2SO4 density", close_to(rho, 1800.0_dp, 1.0e-14_dp))
    call check("density: fractions sum to one", close_to(SUM(condfrac) + SUM(dryfrac), 1.0_dp, 1.0e-14_dp))

    !! equal masses of water and sulfur core: mass-weighted mean of the densities
    Ccond = (/ 0.0_dp, 1.0_dp/18.0e-3_dp, 0.0_dp /); Cdry = (/ 1.0_dp/256.0e-3_dp /)
    call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry, Ccond, Cdry, wtotal, condfrac, dryfrac, rho)
    call check("density: two-component mixture", close_to(rho, 0.5_dp*(1000.0_dp + 2060.0_dp), 1.0e-13_dp))

    !! empty bin: mean of all species densities
    Ccond = 0.0_dp; Cdry = 0.0_dp
    call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry, Ccond, Cdry, wtotal, condfrac, dryfrac, rho)
    call check("density: empty bin has zero mass", wtotal == 0.0_dp)
    call check("density: empty bin density", close_to(rho, 1730.0_dp, 1.0e-13_dp))

    vl = 1.0e-21_dp; vh = 2.0e-21_dp
    !! mean volume from mass and number
    wtotal = 3.0e-9_dp; rho = 1500.0_dp; Caer = wtotal/rho/1.2e-21_dp
    call particle_volume(wtotal, rho, vl, vh, Caer, vol)
    call check("volume: mass/(number*density)", close_to(vol, 1.2e-21_dp, 1.0e-13_dp))
    !! mass without number: number rebuilt at the bin centre
    Caer = 0.0_dp
    call particle_volume(wtotal, rho, vl, vh, Caer, vol)
    call check("volume: rebuilt number is positive", Caer > 0.0_dp)
    call check("volume: rebuilt at bin centre", close_to(vol, 1.5e-21_dp, 1.0e-13_dp))
    call check("volume: rebuild keeps the mass", close_to(Caer*vol*rho, wtotal, 1.0e-13_dp))
    !! empty bin
    Caer = 0.0_dp
    call particle_volume(0.0_dp, rho, vl, vh, Caer, vol)
    call check("volume: empty bin gets bin centre", close_to(vol, 1.5e-21_dp, 1.0e-13_dp) .and. Caer == 0.0_dp)

    !! clamp above and below the bin, mass conserved
    Caer = wtotal/rho/3.0e-21_dp; vol = 3.0e-21_dp
    call particle_clamp_to_bin(wtotal, rho, vl, vh, Caer, vol)
    call check("clamp: above the bin", vol < vh .and. vol > 0.99_dp*vh)
    call check("clamp: mass kept (above)", close_to(Caer*vol*rho, wtotal, 1.0e-13_dp))
    Caer = wtotal/rho/0.5e-21_dp; vol = 0.5e-21_dp
    call particle_clamp_to_bin(wtotal, rho, vl, vh, Caer, vol)
    call check("clamp: below the bin", vol > vl .and. vol < 1.01_dp*vl)
    call check("clamp: mass kept (below)", close_to(Caer*vol*rho, wtotal, 1.0e-13_dp))
    Caer = 5.0_dp; vol = 1.5e-21_dp
    call particle_clamp_to_bin(0.0_dp, rho, vl, vh, Caer, vol)
    call check("clamp: no mass gives no number", Caer == 0.0_dp)
  end subroutine test_particle

  subroutine test_read_profile()
    integer, parameter :: Nz = 5
    real(dp) :: alt(Nz) = (/ 0.0_dp, 500.0_dp, 1000.0_dp, 1500.0_dp, 2000.0_dp /)
    real(dp) :: prof(Nz)
    integer  :: iu, i

    open(newunit=iu, file='ut_one.dat', status='replace')
    write(iu,'(A)') "# one value per model level"
    do i=1,Nz+2
      write(iu,*) 10.0_dp*i
    enddo
    close(iu)
    call read_profile('ut_one.dat', Nz, alt, prof)
    call check("profile: one column read by level", all(prof == (/ 10.0_dp, 20.0_dp, 30.0_dp, 40.0_dp, 50.0_dp /)))

    open(newunit=iu, file='ut_two.dat', status='replace')
    write(iu,'(A)') "! altitude (km), value"
    write(iu,*) 0.0_dp, 1.0_dp
    write(iu,*) 1.0_dp, 100.0_dp
    write(iu,*) 3.0_dp, 300.0_dp
    close(iu)
    call read_profile('ut_two.dat', Nz, alt, prof)
    call check("profile: nodes are reproduced exactly", prof(1) == 1.0_dp .and. prof(3) == 100.0_dp)
    call check("profile: linear interpolation", close_to(prof(2), 50.5_dp, 1.0e-14_dp) .and.      &
    &                                           close_to(prof(4), 150.0_dp, 1.0e-14_dp) .and.     &
    &                                           close_to(prof(5), 200.0_dp, 1.0e-14_dp))
    call read_profile('ut_two.dat', Nz, alt, prof, logint=.true.)
    call check("profile: log interpolation", close_to(prof(2), 10.0_dp, 1.0e-13_dp) .and.         &
    &                                        close_to(prof(4), 100.0_dp*3.0_dp**0.25_dp, 1.0e-13_dp))
  end subroutine test_read_profile

  subroutine test_partition_table()
    integer, parameter :: Nbin = 20
    real(dp) :: vol_l(Nbin), vol_h(Nbin), rad(Nbin), vol(Nbin)
    real(dp) :: fsum, err
    integer  :: ii, jj, kk
    logical  :: range_ok, bounds_ok

    call set_bins(Nbin, 4.0_dp/3.0_dp*C_pi*1.0e-27_dp, 2.0_dp, vol_l, vol_h, rad)
    vol(:) = 0.5_dp*(vol_l(:) + vol_h(:))
    call set_partition_table(Nbin, vol)

    err = 0.0_dp
    range_ok = .true.
    bounds_ok = .true.
    do jj=1,Nbin
      do ii=1,Nbin
        fsum = 0.0_dp
        do kk=1,Nbin
          fsum = fsum + f_tab(ii,jj,kk)
          if (f_tab(ii,jj,kk) < 0.0_dp .or. f_tab(ii,jj,kk) > 1.0_dp + 1.0e-14_dp) bounds_ok = .false.
          if (f_tab(ii,jj,kk) /= 0.0_dp .and. (ii < ii_lo(jj,kk) .or. ii > ii_hi(jj,kk))) range_ok = .false.
        enddo
        err = max(err, abs(fsum - 1.0_dp))
      enddo
    enddo
    !! the volume of every coagulated pair is distributed completely
    call check("partition: fractions sum to one", err < 1.0e-12_dp)
    call check("partition: fractions within [0,1]", bounds_ok)
    call check("partition: non-zero entries inside ii_lo..ii_hi", range_ok)
    call check("partition: symmetric in the two partners", maxval(abs(f_tab(2,7,:) - f_tab(7,2,:))) == 0.0_dp)
  end subroutine test_partition_table

  subroutine test_kernel()
    integer, parameter :: Nbin = 30, Ntyp = 2
    real(dp) :: vol_l(Nbin), vol_h(Nbin), rad(Nbin), vol(Nbin)
    real(dp) :: rho_typ(Ntyp) = (/ 2060.0_dp, 1800.0_dp /)
    real(dp) :: k1(Nbin,Nbin,Ntyp,Ntyp), k2(Nbin,Nbin,Ntyp,Ntyp)
    real(dp) :: kcont
    integer  :: i, j, ib

    call set_bins(Nbin, 4.0_dp/3.0_dp*C_pi*1.0e-27_dp, 2.0_dp, vol_l, vol_h, rad)
    vol(:) = 0.5_dp*(vol_l(:) + vol_h(:))
    call set_kernel(Nbin, Ntyp, 300.0_dp, 1.0e5_dp, 29.0e-3_dp, 1.8e-5_dp, 9.8_dp, vol, rho_typ, k1)

    call check("kernel: positive", all(k1 > 0.0_dp))
    !! exchanging the two partners (bin and type) must not change the kernel
    call check("kernel: symmetric", maxval(abs(k1(:,:,1,2) - transpose(k1(:,:,2,1)))/k1(:,:,1,2)) < 1.0e-13_dp .and.      &
    &                               maxval(abs(k1(:,:,1,1) - transpose(k1(:,:,1,1)))/k1(:,:,1,1)) < 1.0e-13_dp)
    !! equal particles of ~1 um in air at 300 K: close to the continuum limit 8kT/(3 eta)
    ib = minloc(abs(rad - 1.0e-6_dp), 1)
    kcont = 8.0_dp*C_kB*300.0_dp/(3.0_dp*1.8e-5_dp)
    call check("kernel: continuum limit for equal particles", k1(ib,ib,1,1) > kcont .and. k1(ib,ib,1,1) < 1.3_dp*kcont)
    !! equal size and equal type: no gravitational collection; different density: there is
    call check("kernel: different densities collide by differential settling", k1(Nbin,Nbin,1,2) > k1(Nbin,Nbin,1,1))
    !! small particles coagulate faster when it is warmer
    call set_kernel(Nbin, Ntyp, 400.0_dp, 1.0e5_dp, 29.0e-3_dp, 1.8e-5_dp, 9.8_dp, vol, rho_typ, k2)
    call check("kernel: increases with temperature for small particles", k2(1,1,1,1) > k1(1,1,1,1))
    !! without gravity only the Brownian part remains: independent of the partner order and smaller
    call set_kernel(Nbin, Ntyp, 300.0_dp, 1.0e5_dp, 29.0e-3_dp, 1.8e-5_dp, 0.0_dp, vol, rho_typ, k2)
    call check("kernel: gravity only adds", all(k2 <= k1))
    i = 1; j = 1
    call check("kernel: gravity negligible for the smallest particles", abs(k2(i,j,1,2)/k1(i,j,1,2) - 1.0_dp) < 1.0e-6_dp)
  end subroutine test_kernel

  subroutine test_homo_nuc()
    real(dp), parameter :: Temp = 300.0_dp, m = 256.0e-3_dp, rho = 2060.0_dp, sigma = 60.0e-3_dp
    real(dp) :: Csat, Cgas, J, J2, Jref
    real(dp) :: S, m1, v1, r_c, beta, Zf, dG

    Csat = 1.0e16_dp
    call homo_nuc(Temp, 0.5_dp*Csat, Csat, m, sigma, rho, J)
    call check("nucleation: no nucleation below saturation", J == 0.0_dp)

    !! classical nucleation theory written out independently
    S = 50.0_dp; Cgas = S*Csat
    m1 = m/C_NA; v1 = m1/rho
    r_c  = 2.0_dp*sigma*v1/(C_kB*Temp*log(S))
    dG   = 4.0_dp*C_pi*sigma*r_c**2/3.0_dp
    beta = Cgas*sqrt(C_kB*Temp/(2.0_dp*C_pi*m1))
    Zf   = m1/(2.0_dp*C_pi*r_c**2*rho)*sqrt(sigma/(C_kB*Temp))
    Jref = 4.0_dp*C_pi*r_c**2*beta*Zf*Cgas*exp(-dG/(C_kB*Temp))
    call homo_nuc(Temp, Cgas, Csat, m, sigma, rho, J)
    call check("nucleation: classical rate", close_to(J, Jref, 1.0e-10_dp))
    call homo_nuc(Temp, 2.0_dp*Cgas, Csat, m, sigma, rho, J2)
    call check("nucleation: rate increases with supersaturation", J2 > J)
    call homo_nuc(Temp, Cgas, Csat, m, 1.2_dp*sigma, rho, J2)
    call check("nucleation: rate decreases with surface tension", J2 < J)
  end subroutine test_homo_nuc

  subroutine test_viscosity()
    ita_air = 1.5e-5_dp; ita_model = 0
    call check("viscosity: constant model", air_viscosity(200.0_dp) == 1.5e-5_dp .and. air_viscosity(700.0_dp) == 1.5e-5_dp)
    ita_air = 1.37e-5_dp; ita_model = 1; ita_T0 = 273.0_dp; ita_S = 222.0_dp
    call check("viscosity: Sutherland at the reference temperature", close_to(air_viscosity(273.0_dp), 1.37e-5_dp, 1.0e-14_dp))
    call check("viscosity: Sutherland increases with temperature", air_viscosity(400.0_dp) > air_viscosity(273.0_dp))
  end subroutine test_viscosity

  subroutine test_vapour_pressure()
    real(dp) :: c1, c2
    call H2SO4_svc(250.0_dp, c1); call H2SO4_svc(300.0_dp, c2)
    call check("vapour: H2SO4 positive and increasing", c1 > 0.0_dp .and. c2 > c1)
    call H2O_svc(250.0_dp, c1); call H2O_svc(300.0_dp, c2)
    call check("vapour: H2O positive and increasing", c1 > 0.0_dp .and. c2 > c1)
    !! water at 300 K: about 3.5 kPa
    call check("vapour: H2O at 300 K", close_to(c2*C_kB*300.0_dp, 3.5e3_dp, 0.05_dp))
    call S8_svc(300.0_dp, c1); call S8_svc(380.0_dp, c2)
    call check("vapour: S8 positive and increasing below 390 K", c1 > 0.0_dp .and. c2 > c1)
    call S8_svc(400.0_dp, c1); call S8_svc(450.0_dp, c2)
    call check("vapour: S8 increasing above 390 K", c2 > c1)
  end subroutine test_vapour_pressure

  !! Clausius-Clapeyron latent heat (J mol-1) of a saturation routine: R T^2 dln(p_s)/dT
  real(dp) function latent_cc(svc, Temp)
    interface
      subroutine svc(Temp, Csat)
        import :: dp
        real(dp), intent(in)  :: Temp
        real(dp), intent(out) :: Csat
      end subroutine svc
    end interface
    real(dp), intent(in) :: Temp
    real(dp) :: c1, c2, dT
    dT = 0.01_dp
    call svc(Temp - dT, c1); call svc(Temp + dT, c2)
    !! p_s = Csat*kB*T
    latent_cc = C_R*Temp**2*(log(c2*(Temp + dT)) - log(c1*(Temp - dT)))/(2.0_dp*dT)
  end function latent_cc

  subroutine test_latent_heat()
    real(dp) :: Temp, Pres, rho_a, m_a, kappa, cp, Dv, Cs, fac, fac2, om, ref

    kappa_air = 1.68e-2_dp; kappa_model = 0
    call check("conductivity: constant model", air_thermal_cond(200.0_dp) == 1.68e-2_dp)
    kappa_model = 1; kappa_T0 = 300.0_dp; kappa_n = 1.4_dp
    call check("conductivity: power law at the reference temperature", close_to(air_thermal_cond(300.0_dp), 1.68e-2_dp, 1.0e-14_dp))
    call check("conductivity: power law increases with temperature", air_thermal_cond(400.0_dp) > air_thermal_cond(300.0_dp))
    kappa_model = 0

    !! the default latent heats agree with the slope of the vapour-pressure routines
    call init_species(3, 3, 3, 1)
    call check("latent heat: H2SO4 default vs Clausius-Clapeyron at 300 K",      &
    &          close_to(latent_q(ic_H2SO4), latent_cc(H2SO4_svc, 300.0_dp), 0.02_dp))
    call check("latent heat: H2O default vs Clausius-Clapeyron at 273 K",        &
    &          close_to(latent_q(ic_H2O), latent_cc(H2O_svc, 273.0_dp), 0.02_dp))
    call check("latent heat: S8 default vs Clausius-Clapeyron at 300 K",         &
    &          close_to(latent_q(ic_S8), latent_cc(S8_svc, 300.0_dp), 0.02_dp))

    !! water drop in air at 273.15 K, 1 bar, continuum regime: Mason's growth equation
    Temp = 273.15_dp; Pres = 1.0e5_dp; m_a = 28.966e-3_dp
    rho_a = m_a*Pres/C_R/Temp; kappa = 2.4e-2_dp; cp = 1004.0_dp; Dv = 2.2e-5_dp
    call H2O_svc(Temp, Cs); Cs = Cs/C_NA
    fac = latent_heat_factor(Temp, Dv, 4.5e4_dp, Cs, kappa)
    ref = 1.0_dp/(Dv*4.5e4_dp*Cs/(kappa*Temp)*(4.5e4_dp/(C_R*Temp) - 1.0_dp) + 1.0_dp)
    call check("latent heat: factor follows eq. 16.55", close_to(fac, ref, 1.0e-14_dp))
    call check("latent heat: water growth roughly halved at 273 K", fac > 0.5_dp .and. fac < 0.65_dp)
    call check("latent heat: no latent heat gives no correction", latent_heat_factor(Temp, Dv, 0.0_dp, Cs, kappa) == 1.0_dp)
    fac2 = latent_heat_factor(Temp, Dv, 4.5e4_dp, 1.0e-6_dp*Cs, kappa)
    call check("latent heat: negligible for an involatile species", fac2 < 1.0_dp .and. fac2 > 1.0_dp - 1.0e-5_dp)
    call check("latent heat: stronger for a poorer heat conductor", latent_heat_factor(Temp, Dv, 4.5e4_dp, Cs, 0.5_dp*kappa) < fac)

    !! thermal correction: 1 in the continuum limit, small for free-molecular particles
    om = thermal_omega(Temp, rho_a, m_a, kappa, cp, 1.0_dp, 1.0e-3_dp)
    call check("thermal omega: continuum limit", om < 1.0_dp .and. om > 0.999_dp)
    om = thermal_omega(Temp, rho_a, m_a, kappa, cp, 1.0_dp, 1.0e-9_dp)
    call check("thermal omega: small in the free-molecular regime", om > 0.0_dp .and. om < 0.02_dp)
    call check("thermal omega: lower accommodation, less conduction",      &
    &          thermal_omega(Temp, rho_a, m_a, kappa, cp, 0.5_dp, 1.0e-7_dp) < thermal_omega(Temp, rho_a, m_a, kappa, cp, 1.0_dp, 1.0e-7_dp))
    call end_species()
  end subroutine test_latent_heat

end program unit_tests
