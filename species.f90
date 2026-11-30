module species

  !! Single place for "which species/particle type is which index" and for the
  !! material properties of each species. Plain integer parameters and arrays
  !! (no derived types). To add or change a species, edit this module.

  use constants

  implicit none
  private
  public :: init_species, end_species
  public :: H2SO4_svc, H2O_svc, S8_svc

  !! ---- index of each gas species: Cgas(ig_*,iz) ----
  integer, parameter, public :: ig_H2SO4 = 1, ig_H2O = 2, ig_S8 = 3

  !! ---- index of each condensed species (liquid or solid): Ccond(ic_*,ibin,ityp,iz) ----
  !! The condensation scheme pairs Cgas(i) with Ccond(i), so the order must be
  !! the same as that of the gas species.
  integer, parameter, public :: ic_H2SO4 = 1, ic_H2O = 2, ic_S8 = 3

  !! ---- index of each involatile ("dry") species: Cdry(id_*,ibin,ityp,iz) ----
  !! The core material currently has the properties of sulfur (see init_species).
  integer, parameter, public :: id_core = 1

  !! ---- particle types: Caer(ibin,it_*,iz) ----
  !!   it_S8  : sulfur particles / bare condensation nuclei (no H2SO4-H2O condensation)
  !!   it_SA  : H2SO4-H2O solution droplets formed by homogeneous nucleation
  !!   it_mix : droplets with a core (formed by heterogeneous nucleation on it_S8)
  integer, parameter, public :: it_S8 = 1, it_SA = 2, it_mix = 3

  !! ---- properties of the condensed species (Nspc) ----
  real(dp), allocatable, save, public :: mcond(:)      !! molar mass (kg mol-1)
  real(dp), allocatable, save, public :: rhocond(:)    !! bulk density (kg m-3)
  real(dp), allocatable, save, public :: d_q(:)       !! molecular collision diameter (m)
  real(dp), allocatable, save, public :: alpha_q(:)   !! mass accommodation coefficient
  real(dp), allocatable, save, public :: latent_q(:)  !! latent heat of vaporisation (J mol-1)
  !! Surface tension (N m-1), used for the Kelvin effect and S8 homogeneous nucleation.
  !! Initial values are set in init_species. The H2SO4 and H2O entries are the surface
  !! tension of the H2SO4-H2O solution, which depends on composition and temperature:
  !! condensation_exe replaces them at every level of every step, so between calls
  !! they hold the value of the level treated last.
  real(dp), allocatable, save, public :: sigmacond(:)

  !! ---- properties of the dry species (Nspd) ----
  real(dp), allocatable, save, public :: mdry(:)      !! molar mass (kg mol-1)
  real(dp), allocatable, save, public :: rhodry(:)    !! bulk density (kg m-3)

  !! Surface tension of sulfur (N m-1): the value of sigma_S8 in &microphysics.
  !! It is copied to sigmacond(ic_S8) (init_species, and init_microphysics after the
  !! namelist is read); the physics modules use sigmacond.
  !!   31.5e-3: surface energy of sulfur crystalized in air (Terpilowski+ 2007)
  !!   72.0e-3: Onischuk+ 2016
  real(dp), save, public :: sigma_S8 = 31.5e-3_dp

  !! Latent heat in the growth equation (Jacobson 2005, eq. 16.55): the drop surface
  !! is warmed by condensation (cooled by evaporation), which slows the growth.
  !! Set by latent_heat_flag, latent_q and alpha_h in &microphysics.
  integer,  save, public :: latent_heat_flag = 0   !! 0: ignored (default), 1: included
  real(dp), save, public :: alpha_h = 1.0_dp       !! thermal accommodation coefficient

contains

  subroutine init_species(Ntyp, Nspg, Nspc, Nspd)
    integer, intent(in) :: Ntyp, Nspg, Nspc, Nspd

    if (Nspc < 3 .or. Nspd < 1) then
      write(6,*) "Error: species.f90 defines 3 condensed species and 1 dry species;"
      write(6,*) "       Nspc >= 3 and Nspd >= 1 are required. Nspc, Nspd =", Nspc, Nspd
      stop 1
    end if
    !! the condensation scheme pairs Cgas(i) with Ccond(i) (ig_* = ic_*)
    if (Nspg < Nspc) then
      write(6,*) "Error: Nspg >= Nspc is required (each condensed species has its gas). Nspg, Nspc =", Nspg, Nspc
      stop 1
    end if
    !! particle types it_S8, it_SA, it_mix; the coagulation matrices are 3 x 3
    if (Ntyp /= 3) then
      write(6,*) "Error: Ntyp = 3 is required (it_S8, it_SA, it_mix). Ntyp =", Ntyp
      stop 1
    end if

    allocate(mcond(Nspc), rhocond(Nspc), d_q(Nspc), alpha_q(Nspc), latent_q(Nspc), sigmacond(Nspc))
    allocate(mdry(Nspd), rhodry(Nspd))

    mcond(ic_H2SO4)   = C_m_H2SO4
    mcond(ic_H2O)     = C_m_H2O
    mcond(ic_S8)      = C_m_S*8.0_dp     !! S8 property

    rhocond(ic_H2SO4) = C_rho_H2SO4
    rhocond(ic_H2O)   = C_rho_H2O
    rhocond(ic_S8)    = C_rho_S

    d_q(ic_H2SO4)    = C_d_H2SO4
    d_q(ic_H2O)      = C_d_H2O
    d_q(ic_S8)       = C_d_S8

    alpha_q(:)       = 1.0_dp
    alpha_q(ic_S8)   = 0.1_dp           !! Onischuk+ (2016)

    sigmacond(:)        = 0.0_dp         !! no Kelvin effect for a species without a value
    sigmacond(ic_H2SO4) = 48.0e-3_dp     !! pure H2SO4 at 300 K (Vehkamaki+ 2002); updated every step
    sigmacond(ic_H2O)   = 72.0e-3_dp     !! pure water at 298 K; updated every step (solution value)
    sigmacond(ic_S8)    = sigma_S8

    !! Constant values close to the Clausius-Clapeyron slope R T^2 dln(p_s)/dT of the
    !! saturation vapour pressures below (checked in regress/unit_tests.f90).
    latent_q(:)        = 0.0_dp
    latent_q(ic_H2SO4) = 9.0e4_dp       !! H2SO4_svc at 300 K (9.3e4 at 250 K, 8.5e4 at 370 K)
    latent_q(ic_H2O)   = 4.5e4_dp       !! water at 273 K
    latent_q(ic_S8)    = 9.27e4_dp      !! S8_svc below 390 K (7.89e4 above)

    mdry(id_core)    = C_m_S*8.0_dp     !! alternative: C_m_MgFeSiO4
    rhodry(id_core)  = C_rho_S          !! alternative: C_rho_MgFeSiO4_bulk

  end subroutine init_species

  subroutine end_species()

    deallocate(mcond, rhocond, d_q, alpha_q, latent_q, sigmacond)
    deallocate(mdry, rhodry)

  end subroutine end_species

  !! ---- saturation vapour concentration (m-3) of the pure species at temperature Temp ----

  subroutine H2SO4_svc(Temp, Csat)
    real(dp), intent(in)   :: Temp
    real(dp), intent(out)  :: Csat
    real(dp)  p_bar1, T_0

    p_bar1 = 100000.0_dp
    T_0   = 385.0_dp
   
    !! H2SO4 vapor pressure (Kulmala and Laaksonen)
    Csat = p_bar1 * exp(16.259_dp - 10156.0_dp / Temp   &
    &               + 7.42_dp * ( 1.0_dp + log(T_0/Temp) - T_0/Temp)) / C_kB / Temp
    return

  end subroutine H2SO4_svc

  subroutine H2O_svc(Temp, Csat)
    real(dp), intent(in)   :: Temp
    real(dp), intent(out)  :: Csat
    real(dp)  alpha_w, beta_w, delta_w, eps_w, gamma_w, ita_w, ksi_w, zeta_w

    alpha_w = 24.021415_dp
    beta_w  = 4616.9134_dp
    gamma_w = 3.1934553e-4_dp
    delta_w = 2.7550431e-11_dp
    eps_w   = 1.0131374e-2_dp 
    ita_w   = 1.3158813e-2_dp

    ksi_w  = (Temp + 0.01_dp)**2 -293700.0_dp
    zeta_w = (647.26_dp - Temp)**(5.0_dp/4.0_dp)
    
    Csat = exp(alpha_w - beta_w / Temp   &
    &    + gamma_w * ksi_w *( exp(delta_w*ksi_w*ksi_w) - 1.0_dp ) / (Temp + 0.01_dp)  &
    &    - eps_w * exp(-ita_w*zeta_w)) / C_kB / Temp
    return

  end subroutine H2O_svc

  subroutine S8_svc(Temp, Csat)
    real(dp), intent(in)   :: Temp
    real(dp), intent(out)  :: Csat
    real(dp)  Ps

    !! Two fits to experimental vapour-pressure data; they do not join at 390 K
    !! (about 3.7 Pa above, 2.6 Pa below). The step comes from the data and is kept.
    if (Temp > 390.0_dp) then
      Ps = 1.33e11_dp * exp(-9484.7_dp / Temp)
      !Ps = 6.60e12 * exp(-11145.1 / Temp)
    else
      Ps = 6.60e12_dp * exp(-11145.1_dp / Temp)
    end if
    !log10P = 4.1879 - 3269.1/Temp
    !Ps = 10**(log10P)*1.0e5
    Csat = Ps / C_kB / Temp
    return

  end subroutine S8_svc

end module species
