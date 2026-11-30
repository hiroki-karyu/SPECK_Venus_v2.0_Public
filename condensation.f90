module condensation

  use constants
  use params,     only: Nz, Ntyp, Nbin, Nspc, Vrat, M_air, vol_h, vol_l, SCENARIO,      &
  &                     air_thermal_cond, cp_air
  use particle,   only: particle_density, particle_volume, particle_clamp_to_bin
  use species,    only: ig_H2SO4, ig_H2O, ig_S8, ic_H2SO4, ic_H2O, ic_S8, id_core,      &
  &                     it_S8, it_SA, it_mix, d_q, alpha_q, sigmacond,      &
  &                     latent_heat_flag, latent_q, alpha_h,               &
  &                     H2SO4_svc, H2O_svc, S8_svc

  implicit none
  private :: do_allocate, set_cond_transfer_rate, set_Kelvin, set_Kohler,       &
  &          APC_scheme, MovingCenter_C, MovingCenter_N, EqSolve_Sulf,          &
  &          chem_pot_H2SO4, chem_pot_H2O, SurfTensionSulf
  public  :: init_condensation, condensation_exe, end_condensation
  public  :: thermal_omega, latent_heat_factor
  public  :: condensation_timescale
  real(dp), allocatable, save             :: Csat_pure(:,:)
  real(dp), allocatable, save             :: kappa(:)
  integer,  allocatable, save             :: dry_flag(:)

contains

  subroutine condensation_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, dtime,                    &
    &                         M_air, mcond, mdry, rhocond, rhodry,              &
    &                         Temp, Pres, vol_c, rho_p, Csat, sulf_frac, Cgas, Caer, Ccond, Cdry,  &
    &                         iz_first, iz_last)
    integer, intent(in)                                   :: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd
    real(dp), intent(in)                                  :: dtime, M_air
    !! range of levels to work on (default: all); used for sub-steps of single levels
    integer, intent(in), optional                         :: iz_first, iz_last
    integer   ia, ib
    real(dp), dimension(Nz), intent(in)                   :: Temp, Pres
    real(dp), dimension(Nspc), intent(in)                 :: mcond, rhocond
    real(dp), dimension(Nspd), intent(in)                 :: mdry, rhodry
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)      :: vol_c, rho_p
    real(dp), dimension(Nspc,Nz), intent(inout)           :: Csat
    real(dp), dimension(Nz), intent(inout)                :: sulf_frac
    real(dp), dimension(Nspg,Nz), intent(inout)           :: Cgas
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)      :: Caer
    real(dp), dimension(Nspc,Nbin,Ntyp,Nz), intent(inout) :: Ccond
    real(dp), dimension(Nspd,Nbin,Ntyp,Nz), intent(inout) :: Cdry
    !! work
!    real(dp), dimension(Nbin,Ntyp)      :: S_q
    real(dp), dimension(Nspc,Nbin,Ntyp) :: k_q, k_q_cond, S_q
    real(dp), dimension(Nspc)           :: k_q_hom
    real(dp), dimension(Nspc)           :: condfrac
    real(dp), dimension(Nspd)           :: dryfrac
    real(dp), dimension(Nspd)           :: dCdry
    real(dp), dimension(Nspc)           :: dCcond
    real(dp)  dCaer
    real(dp)  rho_a, kappa_a
    real(dp)  rho_sol
    real(dp)  wtotal
    real(dp)  mu_sulf
    real(dp)  eps_Caer
    integer   i, ityp, iz, flag, zc

    flag = 1
    eps_Caer = 1.0e-20_dp
    zc = 50
    ia = 1
    ib = Nz
    if (present(iz_first)) ia = iz_first
    if (present(iz_last))  ib = iz_last
    do iz=ia,ib
      !print*, "ALT:", iz
      !print*, "check 1", Caer(1,1,iz), Ccond(3,1,1,iz)
      k_q_cond(:,:,:) = 0.0_dp
      k_q_hom(:)      = 0.0_dp
      S_q(:,:,:)        = 0.0_dp
      
      rho_a = M_air*Pres(iz)/C_R/Temp(iz)
      kappa_a = air_thermal_cond(Temp(iz))

      do ityp=1,Ntyp
        do i=1,Nbin
          call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry,                    &
          &                     Ccond(:,i,ityp,iz), Cdry(:,i,ityp,iz),                      &
          &                     wtotal, condfrac, dryfrac, rho_p(i,ityp,iz))
          call particle_volume(wtotal, rho_p(i,ityp,iz), vol_l(i), vol_h(i),               &
          &                    Caer(i,ityp,iz), vol_c(i,ityp,iz))
        enddo
      enddo

      rho_sol = sulf_frac(iz)*rhocond(ic_H2SO4) + (1.0_dp - sulf_frac(iz))*rhocond(ic_H2O)
      !! surface tension of the H2SO4-H2O solution at this level (both solution species)
      call SurfTensionSulf(sulf_frac(iz), Temp(iz), sigmacond(ic_H2SO4))
      sigmacond(ic_H2O) = sigmacond(ic_H2SO4)
      do ityp=1,Ntyp
        !if (ityp==1) then
          !nsol(:) = Cdry(1,:,ityp,iz)/C_NA
          !call set_Kohler(Nbin, Temp(iz), sigmacond(ic_H2O), mcond(1), rhocond(1), vol_c(:,ityp,iz), nsol(:), S_q(:,ityp))
        !else
        call set_Kelvin(Nbin, Nspc, Temp(iz), sigmacond, mcond, rhocond, vol_c(:,ityp,iz), S_q(:,:,ityp))
        !end if
        !! after set_Kelvin: the latent-heat correction needs the saturation
        !! concentration over the curved surface, S_q*Csat
        call set_cond_transfer_rate(Nbin, Nspc, Temp(iz), rho_a, M_air, mcond, d_q, alpha_q,      &
        &                           Caer(:,ityp,iz), vol_c(:,ityp,iz),                           &
        &                           latent_heat_flag, latent_q, alpha_h, kappa_a, cp_air,        &
        &                           Csat(:,iz), S_q(:,:,ityp), k_q_cond(:,:,ityp))
        !do i=1,Nbin
        !  if (Cdry(1,i,ityp,iz)>0.0_dp) then
        !    solute_eff = (Ccond(1,i,ityp,iz) + Ccond(2,i,ityp,iz))    &
        !    &          / (Ccond(1,i,ityp,iz) + Ccond(2,i,ityp,iz) + Cdry(1,i,ityp,iz))
        !    S_q(i,ityp) = solute_eff*S_q(i,ityp)
        !  end if
        !enddo
        k_q(:,:,ityp) = k_q_cond(:,:,ityp)
          !print*, "type", ityp, "k_q_S8", k_q(3,:,ityp)
        !if (iz<15) then
        !  print*, "alt:", iz, "type", ityp
        !  do i=1,Nbin
        !    print*, "rad", (3.0_dp/4.0_dp/C_pi*vol_c(i,ityp,iz))**(1.0_dp/3.0_dp), "S_q", S_q(i,ityp)
        !  enddo
        !end if
        !print*, "k_q_sulf", k_q(1,:,ityp)
        !k_q(1,:,ityp) = 0.0_dp
        !k_q(2,:,ityp) = 0.0_dp
        !k_q(3,:,ityp) = 0.0_dp
        !print*, "mass transfer rate", k_q(3,:,ityp)
        !print*, "supersaturation", S_q(3,:,ityp)
        !! ### condensation condition ###
        if (ityp == it_S8) then
          !! no H2SO4 and H2O condensation
          k_q(ic_H2SO4,:,ityp) = 0.0_dp
          k_q(ic_H2O,:,ityp) = 0.0_dp
        else if (ityp == it_SA) then
          !! no S8 condensation
          k_q(ic_S8,:,ityp) = 0.0_dp
        else if (ityp == it_mix) then
          !! no S8 condensation
          k_q(ic_S8,:,ityp) = 0.0_dp
        end if
      enddo
      !! ### This APC scheme treatment is for H2SO4-H2O system only ###
      call APC_scheme(Ntyp, Nbin, Nspc, dtime, k_q, S_q,      &
      &               Csat(:,iz), Cgas(:,iz), Ccond(:,:,:,iz))
      call EqSolve_Sulf(Ntyp, Nbin, Temp(iz), Csat_pure(ic_H2O,iz),      &
      &                 Ccond(ic_H2SO4,:,:,iz), Cgas(ig_H2O,iz), Ccond(ic_H2O,:,:,iz), sulf_frac(iz))
      call chem_pot_H2SO4(sulf_frac(iz), Temp(iz), mu_sulf)
      !! ### CARMA settings
      Csat(ic_H2SO4,iz) = Csat_pure(ic_H2SO4,iz) * exp(-mu_sulf)
      !print*, "check 2", Caer(1,1,iz), Ccond(3,1,1,iz)

      do ityp=1,Ntyp
        do i=1,Nbin
          call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry,                    &
          &                     Ccond(:,i,ityp,iz), Cdry(:,i,ityp,iz),                      &
          &                     wtotal, condfrac, dryfrac, rho_p(i,ityp,iz))
          call particle_volume(wtotal, rho_p(i,ityp,iz), vol_l(i), vol_h(i),               &
          &                    Caer(i,ityp,iz), vol_c(i,ityp,iz))
        enddo

        !! radial mass transfer by growth
        call MovingCenter_C(Nbin, Nspc, vol_c(:,ityp,iz), vol_l, vol_h,      &
        &                   Caer(:,ityp,iz), Ccond(:,:,ityp,iz))
        call MovingCenter_C(Nbin, Nspd, vol_c(:,ityp,iz), vol_l, vol_h,      &
        &                   Caer(:,ityp,iz), Cdry(:,:,ityp,iz))
        call MovingCenter_N(Nbin, vol_c(:,ityp,iz), vol_l, vol_h, Caer(:,ityp,iz))

        !! update volume
        do i=1,Nbin
          call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry,                    &
          &                     Ccond(:,i,ityp,iz), Cdry(:,i,ityp,iz),                      &
          &                     wtotal, condfrac, dryfrac, rho_p(i,ityp,iz))
          call particle_volume(wtotal, rho_p(i,ityp,iz), vol_l(i), vol_h(i),               &
          &                    Caer(i,ityp,iz), vol_c(i,ityp,iz))
          !! keep the mean volume inside the bin after the particles have been moved
          call particle_clamp_to_bin(wtotal, rho_p(i,ityp,iz), vol_l(i), vol_h(i),         &
          &                          Caer(i,ityp,iz), vol_c(i,ityp,iz))
          if (vol_c(i,ityp,iz) > 1.0e-10_dp) then
            print*, 'check2, type:', ityp, 'ibin:', i
            print*, vol_l(i), vol_c(i,ityp,iz), vol_h(i)
          end if
          if (ityp /= it_S8 .and. condfrac(ic_H2SO4) == 0.0_dp) then
            if (dryfrac(id_core) /= 0.0_dp .or. condfrac(ic_S8) /= 0.0_dp) then
              dCdry(:) = Cdry(:,i,ityp,iz)
              dCcond(:) = Ccond(:,i,ityp,iz)
              dCaer    = Caer(i,ityp,iz)
              Cdry(:,i,ityp,iz) = Cdry(:,i,ityp,iz) - dCdry(:)
              Ccond(:,i,ityp,iz) = Ccond(:,i,ityp,iz) - dCcond(:)
              Caer(i,ityp,iz)   = Caer(i,ityp,iz) - dCaer
              Cdry(:,i,it_S8,iz) = Cdry(:,i,it_S8,iz) + dCdry(:)
              Ccond(:,i,it_S8,iz) = Ccond(:,i,it_S8,iz) + dCcond(:)
              Caer(i,it_S8,iz)   = Caer(i,it_S8,iz) + dCaer
            end if  
          !else if (ityp == 1 .and. condfrac(1) /= 0.0_dp .and. condfrac(3) /= 0.0_dp) then
          !else if (ityp == 1 .and. condfrac(1) /= 0.0_dp) then
          !  dCdry(:) = Cdry(:,i,ityp,iz)
          !  dCcond(:) = Ccond(:,i,ityp,iz)
          !  dCaer    = Caer(i,ityp,iz)
          !  Cdry(:,i,ityp,iz) = Cdry(:,i,ityp,iz) - dCdry(:)
          !  Ccond(:,i,ityp,iz) = Ccond(:,i,ityp,iz) - dCcond(:)
          !  Caer(i,ityp,iz)   = Caer(i,ityp,iz) - dCaer
          !  Cdry(:,i,3,iz) = Cdry(:,i,3,iz) + dCdry(:)
          !  Ccond(:,i,3,iz) = Ccond(:,i,3,iz) + dCcond(:)
          !  Caer(i,3,iz)   = Caer(i,3,iz) + dCaer
          end if
        enddo
      enddo      
      do ityp=1,Ntyp
        do i=1,Nbin
          call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry,                    &
          &                     Ccond(:,i,ityp,iz), Cdry(:,i,ityp,iz),                      &
          &                     wtotal, condfrac, dryfrac, rho_p(i,ityp,iz))
          !! final diagnosis: bins with a negligible number keep the bin-centre volume
          if (Caer(i,ityp,iz)>eps_Caer .and. wtotal>0.0_dp) then
            vol_c(i,ityp,iz) = wtotal/Caer(i,ityp,iz)/rho_p(i,ityp,iz)
          else
            vol_c(i,ityp,iz) = 0.5_dp*(vol_h(i) + vol_l(i))
          end if
          if (vol_c(i,ityp,iz) > 1.0e-10_dp) then
            print*, 'check3, type:', ityp, 'ibin:', i
            print*, vol_l(i), vol_c(i,ityp,iz), vol_h(i)
          end if
        enddo
      enddo
      !print*, "check 3", Caer(1,1,iz), Ccond(3,1,1,iz)

    enddo

  end subroutine condensation_exe

  !! Condensation time scale of level iz (s).
  !!
  !! For a condensing species q the particles of the level take up (or release)
  !! vapour at the rate  dCgas/dt = -sum_i k_q,i (Cgas - S_q,i Csat),  so the vapour
  !! relaxes to its equilibrium with the time scale  tau_q = 1/sum_i k_q,i  (the sum
  !! runs over all bins and types that exchange q; k_q is the mass-transfer
  !! coefficient used by condensation_exe). The result is the smaller of tau_q for
  !! H2SO4 and S8 (H2O follows the equilibrium with the solution and has no time
  !! scale of its own). A species that is present neither as vapour nor in the
  !! particles of the level is skipped. huge() if nothing condenses.
  !!
  !! The state is not changed.
  function condensation_timescale(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, iz,                      &
    &                             M_air, mcond, mdry, rhocond, rhodry,                       &
    &                             Temp, Pres, Csat, sulf_frac, Cgas, Caer, Ccond, Cdry) result(tau)
    integer, intent(in)                                   :: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd
    integer, intent(in)                                   :: iz
    real(dp), intent(in)                                  :: M_air
    real(dp), dimension(Nz), intent(in)                   :: Temp, Pres
    real(dp), dimension(Nspc), intent(in)                 :: mcond, rhocond
    real(dp), dimension(Nspd), intent(in)                 :: mdry, rhodry
    real(dp), dimension(Nspc,Nz), intent(in)              :: Csat
    real(dp), dimension(Nz), intent(in)                   :: sulf_frac
    real(dp), dimension(Nspg,Nz), intent(in)              :: Cgas
    real(dp), dimension(Nbin,Ntyp,Nz), intent(in)         :: Caer
    real(dp), dimension(Nspc,Nbin,Ntyp,Nz), intent(in)    :: Ccond
    real(dp), dimension(Nspd,Nbin,Ntyp,Nz), intent(in)    :: Cdry
    real(dp)  tau
    !! work
    real(dp), dimension(Nspc,Nbin)      :: k_q, S_q
    real(dp), dimension(Nspc)           :: ksum, sigma, condfrac
    real(dp), dimension(Nspd)           :: dryfrac
    real(dp), dimension(Nbin)           :: vol, num
    real(dp)  rho_a, kappa_a, wtotal, rho
    integer   i, ityp, isp, k
    integer, parameter :: kinetic(2) = (/ ic_H2SO4, ic_S8 /)

    tau = huge(1.0_dp)
    rho_a   = M_air*Pres(iz)/C_R/Temp(iz)
    kappa_a = air_thermal_cond(Temp(iz))
    !! surface tension as in condensation_exe: the solution value for H2SO4 and H2O
    sigma(:) = sigmacond(:)
    call SurfTensionSulf(sulf_frac(iz), Temp(iz), sigma(ic_H2SO4))
    sigma(ic_H2O) = sigma(ic_H2SO4)

    ksum(:) = 0.0_dp
    do ityp=1,Ntyp
      do i=1,Nbin
        call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry,                    &
        &                     Ccond(:,i,ityp,iz), Cdry(:,i,ityp,iz), wtotal, condfrac, dryfrac, rho)
        num(i) = Caer(i,ityp,iz)
        call particle_volume(wtotal, rho, vol_l(i), vol_h(i), num(i), vol(i))
      enddo
      call set_Kelvin(Nbin, Nspc, Temp(iz), sigma, mcond, rhocond, vol, S_q)
      call set_cond_transfer_rate(Nbin, Nspc, Temp(iz), rho_a, M_air, mcond, d_q, alpha_q,      &
      &                           num, vol,                                                    &
      &                           latent_heat_flag, latent_q, alpha_h, kappa_a, cp_air,        &
      &                           Csat(:,iz), S_q, k_q)
      !! which type exchanges which species: as in condensation_exe
      if (ityp == it_S8) then
        k_q(ic_H2SO4,:) = 0.0_dp
        k_q(ic_H2O,:)   = 0.0_dp
      else
        k_q(ic_S8,:)    = 0.0_dp
      end if
      do isp=1,Nspc
        ksum(isp) = ksum(isp) + sum(k_q(isp,:))
      enddo
    enddo

    do k=1,size(kinetic)
      isp = kinetic(k)
      if (ksum(isp) <= 1.0e-200_dp) cycle      !! (also keeps 1/ksum from overflowing)
      if (Cgas(isp,iz) <= 0.0_dp .and. sum(Ccond(isp,:,:,iz)) <= 0.0_dp) cycle
      tau = min(tau, 1.0_dp/ksum(isp))
    enddo

  end function condensation_timescale

  subroutine init_condensation()
    !! initial saturation state; Csat and sulf_frac are column state owned by vars
    use vars, only: Temp, Cgas, Csat, sulf_frac
    integer   iz

    call do_allocate()

    do iz=1,Nz
      call H2SO4_svc(Temp(iz),Csat_pure(ic_H2SO4,iz))
      !! the initial vapour (set in init_vars) is capped at saturation
      Cgas(ig_H2SO4,iz) = MIN(Csat_pure(ic_H2SO4,iz),Cgas(ig_H2SO4,iz))
      call H2O_svc(Temp(iz),Csat_pure(ic_H2O,iz))
      call S8_svc(Temp(iz),Csat_pure(ic_S8,iz))
      Cgas(ig_S8,iz) = MIN(Csat_pure(ic_S8,iz),Cgas(ig_S8,iz))

      !! NoS8
      if (SCENARIO==3) then
        Cgas(ig_S8,iz) = 0.0_dp
      end if
      
    enddo

    Csat(:,:) = Csat_pure(:,:)

    sulf_frac(:) = 1.0_dp

  end subroutine

  subroutine do_allocate()

    allocate(Csat_pure(Nspc,Nz))

  end subroutine

  subroutine MovingCenter_C(Nbin, Nsp, vol_c, vol_l, vol_h, N_aer, C_q)
    integer, intent(in)                            :: Nbin, Nsp
    real(dp), dimension(Nbin), intent(in)          :: vol_c, vol_l, vol_h
    real(dp), dimension(Nbin), intent(in)          :: N_aer
    real(dp), dimension(Nsp,Nbin), intent(inout)   :: C_q
    ! internal
    real(dp), dimension(Nsp,Nbin)                  :: delta_C
    integer   i, j

    delta_C(:,:) = 0.0_dp

    j=1
    if (vol_c(1)>=vol_h(1) .and. N_aer(1)>0.0_dp) then
      do while (vol_c(1)>vol_h(j))
        j=j+1
        if (j==Nbin) exit
      enddo
      delta_C(:,1) = delta_C(:,1) - C_q(:,1)
      delta_C(:,j) = delta_C(:,j) + C_q(:,1)
    end if
  
    do i=2,Nbin-1
      j=i
      if (vol_c(i)<vol_l(i) .and. N_aer(i)>0.0_dp) then
        do while (vol_l(j)>vol_c(i))
          j=j-1
          if (j==1) exit
        enddo
        delta_C(:,i) = delta_C(:,i) - C_q(:,i)
        delta_C(:,j) = delta_C(:,j) + C_q(:,i)
      else if (vol_c(i)>=vol_h(i) .and. N_aer(i)>0.0_dp) then
        do while (vol_c(i)>vol_h(j))
          j=j+1
          if (j==Nbin) exit
        enddo
        delta_C(:,i) = delta_C(:,i) - C_q(:,i)
        delta_C(:,j) = delta_C(:,j) + C_q(:,i)
      end if
    enddo

    j=Nbin
    if (vol_c(Nbin)<vol_l(Nbin) .and. N_aer(Nbin)>0.0_dp) then
      do while (vol_l(j)>vol_c(Nbin))
        j=j-1
        if (j==1) exit
      enddo
      delta_C(:,Nbin) = delta_C(:,Nbin) - C_q(:,Nbin)
      delta_C(:,j) = delta_C(:,j) + C_q(:,Nbin)
    end if
  
    C_q(:,:) = C_q(:,:) + delta_C(:,:)
  
    return
  
  end subroutine MovingCenter_C
  
  subroutine MovingCenter_N(Nbin, vol_c, vol_l, vol_h, N_aer)
    integer, intent(in)                       :: Nbin
    real(dp), dimension(Nbin), intent(in)     :: vol_l, vol_h
    real(dp), dimension(Nbin), intent(inout)  :: vol_c, N_aer
    ! internal
    real(dp), dimension(Nbin)                 :: delta_N
    integer   i, j

    delta_N(:) = 0.0_dp

    j=1
    if (vol_c(1)>=vol_h(1) .and. N_aer(1)>0.0_dp) then
      do while (vol_c(1)>vol_h(j))
        j=j+1
        if (j==Nbin) exit
      enddo
      delta_N(1) = delta_N(1) - N_aer(1)
      delta_N(j) = delta_N(j) + N_aer(1)
      vol_c(1) = vol_h(1)
    end if
  
    do i=2,Nbin-1
      j=i
      if (vol_c(i)<vol_l(i) .and. N_aer(i)>0.0_dp) then
        do while (vol_l(j)>vol_c(i))
          j=j-1
          if (j==1) exit
        enddo
        delta_N(i) = delta_N(i) - N_aer(i)
        delta_N(j) = delta_N(j) + N_aer(i)
        vol_c(i) = vol_l(i)
      else if (vol_c(i)>=vol_h(i) .and. N_aer(i)>0.0_dp) then
        do while (vol_c(i)>vol_h(j))
          j=j+1
          if (j==Nbin) exit
        enddo
        delta_N(i) = delta_N(i) - N_aer(i)
        delta_N(j) = delta_N(j) + N_aer(i)
        vol_c(i) = vol_h(i)
      end if
    enddo
  
    j=Nbin
    if (vol_c(Nbin)<vol_l(Nbin) .and. N_aer(Nbin)>0.0_dp) then
      do while (vol_l(j)>vol_c(Nbin))
        j=j-1
        if (j==1) exit
      enddo
      delta_N(Nbin) = delta_N(Nbin) - N_aer(Nbin)
      delta_N(j) = delta_N(j) + N_aer(Nbin)
      vol_c(Nbin) = vol_l(Nbin)
    end if
  
    N_aer(:) = N_aer(:) + delta_N(:)
  
    return
  
  end subroutine MovingCenter_N

  subroutine APC_scheme(Ntyp, Nbin, Nspc, dtime, k_q_i, S_q_i, Csat, Cgas, Ccond)
    integer, intent(in)                                :: Ntyp, Nbin, Nspc
    real(dp), intent(in)                               :: dtime
    real(dp), dimension(Nspc,Nbin,Ntyp), intent(in)    :: S_q_i
    real(dp), dimension(Nspc,Nbin,Ntyp), intent(in)    :: k_q_i
    real(dp), dimension(Nspc), intent(in)              :: Csat
    real(dp), dimension(Nspc), intent(inout)           :: Cgas
    real(dp), dimension(Nspc,Nbin,Ntyp), intent(inout) :: Ccond
    ! internal
    real(dp), dimension(Nspc)           :: C_q_tot
    real(dp), dimension(Nspc)           :: Ccond_tot
    real(dp), dimension(Nspc,Nbin,Ntyp) :: Ccond_old, Ccond_new
    real(dp), dimension(Nspc)           :: Cgas_old, Cgas_new
    real(dp), dimension(Nspc)           :: sig1, sig2, sig3, sig4, sig5, sig6, sig7
    integer   ityp, i, isp

    Cgas_old(:) = Cgas(:)
    Cgas_new(:) = 0.0_dp
    Ccond_old(:,:,:) = Ccond(:,:,:)
    Ccond_new(:,:,:) = 0.0_dp
    Ccond_tot(:) = 0.0_dp
    C_q_tot(:) = 0.0_dp

    sig1(:) = 0.0_dp
    sig2(:) = 0.0_dp
    sig3(:) = 0.0_dp
    sig4(:) = 0.0_dp
    sig5(:) = 0.0_dp
    sig6(:) = 0.0_dp
    sig7(:) = 0.0_dp

    do ityp=1,Ntyp
      do i=1,Nbin
        do isp=1,Nspc
          C_q_tot(isp) = C_q_tot(isp) + Ccond(isp,i,ityp)
          sig1(isp) = sig1(isp) + dtime*k_q_i(isp,i,ityp)*S_q_i(isp,i,ityp)*Csat(isp)
          sig2(isp) = sig2(isp) + dtime*k_q_i(isp,i,ityp)
        enddo
      enddo
    enddo
    C_q_tot(:) = Cgas(:) + C_q_tot(:)
    do isp=1,Nspc
      Cgas_new(isp) = (Cgas_old(isp) + sig1(isp)) / (1.0_dp + sig2(isp))
      Cgas(isp) = min(Cgas_new(isp), C_q_tot(isp))
    enddo

    do ityp=1,Ntyp
      do i=1,Nbin
        do isp=1,Nspc
          Ccond_new(isp,i,ityp) = Ccond_old(isp,i,ityp)        &
          &                    + dtime*k_q_i(isp,i,ityp)*(Cgas(isp) - S_q_i(isp,i,ityp)*Csat(isp))
          Ccond_new(isp,i,ityp) = max(Ccond_new(isp,i,ityp), 0.0_dp)
          sig3(isp) = sig3(isp) + max(Ccond_old(isp,i,ityp) - Ccond_new(isp,i,ityp), 0.0_dp)
          sig4(isp) = sig4(isp) + max(Ccond_new(isp,i,ityp) - Ccond_old(isp,i,ityp), 0.0_dp)
        enddo
      enddo
    enddo

    do ityp=1,Ntyp
      do i=1,Nbin
        do isp=1,Nspc
          if (Ccond_new(isp,i,ityp)>Ccond_old(isp,i,ityp)) then
            Ccond(isp,i,ityp) = (Cgas_old(isp) - Cgas(isp) + sig3(isp))                       &
            &                * (Ccond_new(isp,i,ityp) - Ccond_old(isp,i,ityp)) / sig4(isp)     &
            &                + Ccond_old(isp,i,ityp) 
            if (Ccond(isp,i,ityp)<0.0_dp) then
              Ccond(isp,i,ityp) = 0.0_dp
            end if
          else 
            Ccond(isp,i,ityp) = Ccond_new(isp,i,ityp)
          end if
          sig7(isp) = sig7(isp) + Ccond(isp,i,ityp)
        enddo
      enddo
    enddo
    Cgas(:) = C_q_tot(:) - sig7(:)

  end subroutine APC_scheme

  subroutine set_Kelvin(Nbin, Nspc, Temp, sigmacond, mcond, rhocond, vol_c, S_q)
    integer, intent(in)                         :: Nbin, Nspc
    real(dp), intent(in)                        :: Temp
    real(dp), dimension(Nspc), intent(in)       :: sigmacond, mcond, rhocond
    real(dp), dimension(Nbin), intent(in)       :: vol_c
    real(dp), dimension(Nspc,Nbin), intent(out) :: S_q
    !! internal
    real(dp)  rad
    integer   i

    do i=1,Nbin
      rad = (3.0_dp*vol_c(i)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
      S_q(:,i) = exp(2.0_dp*sigmacond(:)*mcond(:)/rad/C_R/Temp/rhocond(:))
    enddo
    return

  end subroutine set_Kelvin

  subroutine set_Kohler(Nbin, Temp, sigma_w, m_w, rho_w, vol_c, n_s, S_q)
    integer, intent(in)                    :: Nbin
    real(dp), intent(in)                   :: Temp, sigma_w, m_w, rho_w
    real(dp), dimension(Nbin), intent(in)  :: n_s, vol_c
    real(dp), dimension(Nbin), intent(out) :: S_q
    !! internal
    real(dp)  rad
    real(dp)  Kelvin_eff, solute_eff
    integer   i

    do i=1,Nbin
      rad = (3.0_dp*vol_c(i)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
      Kelvin_eff = 2.0_dp*sigma_w*m_w/rad/C_R/Temp/rho_w
      solute_eff = 3.0_dp*n_s(i)*m_w/(4.0_dp*C_pi*rho_w*rad**3.0_dp)
      S_q(i) = exp(Kelvin_eff - solute_eff)
    enddo
    return

  end subroutine set_Kohler

  subroutine SurfTensionSulf(xm,Temp,sigma)
    real(dp), intent(in)     :: xm, Temp
    real(dp), intent(out)    :: sigma
    real(dp)  ax, bx, xw

    !! Vehkamäki (2002)
    xw = 98.0_dp*xm / (98.0_dp*xm + 18.0_dp*(1.0_dp - xm))
    ax = 0.1184_dp - 0.11651_dp*xw + 0.76582_dp*xw**2.0_dp - 2.40909_dp*xw**3.0_dp   &
    &  + 2.95434_dp*xw**4.0_dp - 1.25852_dp*xw**5.0_dp 
    bx = - 0.00015709_dp + 0.00040102_dp*xw - 0.00239950_dp*xw**2.0_dp         &
    &  + 0.007611235_dp*xw**3.0_dp - 0.00937386_dp*xw**4.0_dp + 0.00389722_dp*xw**5.0_dp
    sigma = ax + Temp*bx
    return

  end subroutine SurfTensionSulf

  subroutine set_cond_transfer_rate(Nbin, Nspc, Temp, rho_a, m_a,      &
    &                                  m_q, d_q, alpha_q,                 &
    &                                  Caer, vol_c,                       &
    &                                  lh_flag, latent_q, alpha_h, kappa_a, cp_a,      &
    &                                  Csat, S_q,                         &
    &                                  k_q_cond)
    !! Mass-transfer coefficient k_q (s-1) of every condensed species to every bin
    !! (Jacobson 2005, eq. 16.64). With lh_flag = 1 the diffusion coefficient is
    !! replaced by the effective one that includes the latent heat (eq. 16.55).
    integer, intent(in)                         :: Nbin, Nspc
    real(dp), intent(in)                        :: Temp, rho_a, m_a
    real(dp), dimension(Nspc), intent(in)       :: m_q, d_q, alpha_q
    real(dp), dimension(Nbin), intent(in)       :: Caer, vol_c
    integer, intent(in)                         :: lh_flag    !! 1: include the latent heat
    real(dp), dimension(Nspc), intent(in)       :: latent_q   !! latent heat (J mol-1)
    real(dp), intent(in)                        :: alpha_h    !! thermal accommodation coefficient
    real(dp), intent(in)                        :: kappa_a    !! thermal conductivity of air (W m-1 K-1)
    real(dp), intent(in)                        :: cp_a       !! specific heat of air (J kg-1 K-1)
    real(dp), dimension(Nspc), intent(in)       :: Csat       !! saturation concentration, flat surface (m-3)
    real(dp), dimension(Nspc,Nbin), intent(in)  :: S_q        !! equilibrium saturation ratio (Kelvin effect)
    real(dp), dimension(Nspc,Nbin), intent(out) :: k_q_cond
    ! internal
    real(dp), dimension(Nspc)              :: Diff_q, lambda_q, Kn_q_i, omega_q_i
    real(dp)  rad, kappa_p
    integer   i, isp

    Diff_q(:) = 5.0_dp/16.0_dp/C_NA/d_q(:)**2.0_dp/rho_a     &
    &      * sqrt(C_R*Temp*m_a/2.0_dp/C_pi*(m_q(:)+m_a)/m_q(:))

    lambda_q(:) = m_a/C_pi/C_NA/d_q(:)**2.0_dp/rho_a         &
    &        * sqrt(m_a/(m_a+m_q(:)))

    do i=1,Nbin
      rad = (3.0_dp*vol_c(i)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
      Kn_q_i(:) = lambda_q(:) / rad
      omega_q_i(:) = 1.0_dp/( 1.0_dp + ((1.33_dp + 0.71_dp/Kn_q_i(:))/(1.0_dp + 1.0_dp/Kn_q_i(:))     &
      &         + 4.0_dp*(1.0_dp - alpha_q(:))/3.0_dp/alpha_q(:))*Kn_q_i(:) )
      k_q_cond(:,i) = 4.0_dp * C_pi * rad * Caer(i) * Diff_q(:) * omega_q_i(:)
      if (lh_flag == 1) then
        kappa_p = kappa_a * thermal_omega(Temp, rho_a, m_a, kappa_a, cp_a, alpha_h, rad)
        do isp=1,Nspc
          k_q_cond(isp,i) = k_q_cond(isp,i)                                                   &
          &               * latent_heat_factor(Temp, Diff_q(isp)*omega_q_i(isp), latent_q(isp),    &
          &                                    S_q(isp,i)*Csat(isp)/C_NA, kappa_p)
        enddo
      end if
    enddo
    return

  end subroutine set_cond_transfer_rate

  !! Correction of the thermal conductivity of air for collision geometry and
  !! thermal accommodation (Jacobson 2005, eq. 16.27-16.29): kappa' = kappa * omega_h.
  !! No ventilation factor (none is applied to the vapour either).
  pure function thermal_omega(Temp, rho_a, m_a, kappa_a, cp_a, alpha_h, rad) result(omega_h)
    real(dp), intent(in) :: Temp       !! temperature (K)
    real(dp), intent(in) :: rho_a      !! air density (kg m-3)
    real(dp), intent(in) :: m_a        !! molar mass of air (kg mol-1)
    real(dp), intent(in) :: kappa_a    !! thermal conductivity of air (W m-1 K-1)
    real(dp), intent(in) :: cp_a       !! specific heat of air (J kg-1 K-1)
    real(dp), intent(in) :: alpha_h    !! thermal accommodation coefficient
    real(dp), intent(in) :: rad        !! particle radius (m)
    real(dp)  omega_h
    real(dp)  v_a, lambda_h, Kn_h

    v_a      = sqrt(8.0_dp*C_R*Temp/C_pi/m_a)          !! thermal speed of an air molecule
    lambda_h = 3.0_dp*kappa_a/(rho_a*cp_a)/v_a         !! thermal mean free path
    Kn_h     = lambda_h/rad
    omega_h  = 1.0_dp/( 1.0_dp + ((1.33_dp + 0.71_dp/Kn_h)/(1.0_dp + 1.0_dp/Kn_h)     &
    &        + 4.0_dp*(1.0_dp - alpha_h)/3.0_dp/alpha_h)*Kn_h )

  end function thermal_omega

  !! Ratio D_eff/D' of the effective diffusion coefficient that includes the latent
  !! heat to the corrected diffusion coefficient (Jacobson 2005, eq. 16.55), in SI
  !! units and per mole:
  !!   D_eff/D' = 1 / [ D' L Cs/(kappa' T) * (L/(R T) - 1) + 1 ]
  !! Always <= 1 for L >= R T; equal to 1 for L = 0.
  pure function latent_heat_factor(Temp, Diff_p, latent, Cs_mol, kappa_p) result(fac)
    real(dp), intent(in) :: Temp       !! temperature (K)
    real(dp), intent(in) :: Diff_p     !! corrected diffusion coefficient D' (m2 s-1)
    real(dp), intent(in) :: latent     !! latent heat (J mol-1)
    real(dp), intent(in) :: Cs_mol     !! saturation concentration over the particle (mol m-3)
    real(dp), intent(in) :: kappa_p    !! corrected thermal conductivity kappa' (W m-1 K-1)
    real(dp)  fac

    fac = 1.0_dp/( Diff_p*latent*Cs_mol/(kappa_p*Temp)*(latent/(C_R*Temp) - 1.0_dp) + 1.0_dp )

  end function latent_heat_factor

  subroutine EqSolve_Sulf(Ntyp, Nbin, Temp, CsatH2O, CcondH2SO4, CgasH2O, CcondH2O, sulf_frac)  ! inout
    integer, intent(in)                              :: Ntyp, Nbin
    real(dp), intent(in)                             :: Temp, CsatH2O
    real(dp), dimension(Nbin,Ntyp), intent(in)       :: CcondH2SO4
    real(dp), intent(inout)                          :: CgasH2O    
    real(dp), dimension(Nbin,Ntyp), intent(inout)    :: CcondH2O
    real(dp), intent(out)                            :: sulf_frac
    real(dp)  eps
    real(dp)  n_H2O_tot           !! total H2O number density
    real(dp)  n_H2O_liq
    real(dp)  n_H2SO4_liq
    real(dp)  x1, x2, xm, x
    real(dp)  y1, y2, ym
    real(dp)  delta_mu_1, delta_mu_2, delta_mu_m
    integer   it, itmax, ind
    integer   ityp, i

    !! bisection (calculation of mole concentration)
    
    eps = 1.0e-10_dp
    itmax = 100
    
    x1 = 0.0001_dp
    x2 = 1.0_dp

    n_H2O_tot   = 0.0_dp
    n_H2O_liq   = 0.0_dp
    n_H2SO4_liq = 0.0_dp

    do ityp=1,Ntyp
      do i=1,Nbin
        n_H2O_tot = n_H2O_tot + CcondH2O(i,ityp)
        n_H2SO4_liq = n_H2SO4_liq + CcondH2SO4(i,ityp)
      enddo
    enddo

    n_H2O_tot = n_H2O_tot + CgasH2O
    
    call chem_pot_H2O(x1, temp, delta_mu_1)
    call chem_pot_H2O(x2, temp, delta_mu_2)

    y1 = n_H2O_tot - CsatH2O * exp(-delta_mu_1)   &
    &         - (1.0_dp / x1 - 1.0_dp) * n_H2SO4_liq
    
    y2 = n_H2O_tot - CsatH2O * exp(-delta_mu_2)   &
    &         - (1.0_dp / x2 - 1.0_dp) * n_H2SO4_liq
    
    !print*, 'check 1', y1, y2
    ind = 0
    if (y1 == 0) then
      x = x1
    else if (y2 == 0) then
      x = x2
    else if (y1*y2 > 0) then
      ind = -1
    end if
    
    if (ind==-1) then
      sulf_frac = 1.0_dp

    else
    do it = 1, itmax

      xm = (x1 + x2)/2.0_dp
      call chem_pot_H2O(xm, temp, delta_mu_m)

      ym = n_H2O_tot - CsatH2O * exp(-delta_mu_m)   &
      &         - (1.0_dp / xm - 1.0_dp) * n_H2SO4_liq

      if (ym == 0) then 
        exit
      end if
      if (ym*y1 < 0) then
        x2 = xm 
        y2 = ym
      else
        x1 = xm
        y1 = ym
      end if
         !print*, 'it=', it, 'xm=', xm, 'cpot=', delta_mu_m
      if (abs(x2-x1) <= eps) exit
    enddo
    ! mole fraction constraint
    sulf_frac = xm
    
    if (it > itmax) then
      ind = -itmax
        print*, "thermal equilibrium calculation not converged"
      else
        ind = it
      end if
    end if

    CcondH2O(:,:) = (1.0_dp - sulf_frac)/sulf_frac*CcondH2SO4(:,:)
    do ityp=1,Ntyp
      do i=1,Nbin
        n_H2O_liq = n_H2O_liq + CcondH2O(i,ityp)
      enddo
    enddo
    CgasH2O = n_H2O_tot - n_H2O_liq

  end subroutine EqSolve_Sulf

  subroutine chem_pot_H2O(x,temp,mu)
    real(dp)  x
    real(dp)  mu
    real(dp)  temp
    real(dp)  T_c, T_1, T_2
    real(dp)  m, n 
    real(dp)  f_1, f_2
  
    T_c = temp
    if (temp < 300.0_dp) then
      T_1 = 250.0_dp
      T_2 = 300.0_dp
      m   = T_c - T_1
      n   = T_2 - T_c
      f_1 = 1.71397776e2_dp*x**5.0_dp - 3.46253173e2_dp*x**4.0_dp + 2.04505510e2_dp*x**3.0_dp   &
      &    - 1.85901290e1_dp*x**2.0_dp + 7.94732257_dp*x + 2.45946180e-2_dp
      f_2 = 1.51218196e2_dp*x**5.0_dp - 3.09908462e2_dp*x**4.0_dp + 1.90557432e2_dp*x**3.0_dp   &
      &    - 2.37679839e1_dp*x**2.0_dp + 7.62380863_dp*x - 1.21384295e-1_dp
      mu = (n*f_1 + m*f_2)/(T_2 - T_1)
    else
      T_1 = 300.0_dp
      T_2 = 350.0_dp
      m   = T_c - T_1
      n   = T_2 - T_c
      f_1 = 1.51218196e2_dp*x**5.0_dp - 3.09908462e2_dp*x**4.0_dp + 1.90557432e2_dp*x**3.0_dp   &
      &    - 2.37679839e1_dp*x**2.0_dp + 7.62380863_dp*x - 1.21384295e-1_dp
      f_2 = 1.51583665e2_dp*x**5.0_dp - 3.25585286e2_dp*x**4.0_dp + 2.20258141e2_dp*x**3.0_dp   &
      &    - 4.21886134e1_dp*x**2.0_dp + 8.95241372_dp*x - 3.80930016e-2_dp
      mu = (n*f_1 + m*f_2)/(T_2 - T_1)
    end if
  
  end subroutine chem_pot_H2O


  subroutine chem_pot_H2SO4(x,temp,mu)
    real(dp)  x
    real(dp)  mu
    real(dp)  temp
    real(dp)  T_c, T_1, T_2
    real(dp)  m, n 
    real(dp)  f_1, f_2
  
    T_c = temp
    if (temp < 300.0_dp) then
      T_1 = 250.0_dp
      T_2 = 300.0_dp
      m = T_c - T_1
      n = T_2 - T_c
      f_1 = -44.95165656_dp*x**3.0_dp + 120.71007339_dp*x**2.0_dp - 109.63194877_dp*x + 34.13658681_dp
      f_2 = -37.91307798_dp*x**3.0_dp + 100.49121642_dp*x**2.0_dp -  90.35063928_dp*x + 27.75488813_dp
      mu = (n*f_1 + m*f_2)/(T_2 - T_1)
    else
      T_1 = 300.0_dp
      T_2 = 350.0_dp
      m = T_c - T_1
      n = T_2 - T_c
      f_1 = -37.91307798_dp*x**3.0_dp + 100.49121642_dp*x**2.0_dp - 90.35063928_dp*x + 27.75488813_dp
      f_2 = -30.77835016_dp*x**3.0_dp +  81.70514967_dp*x**2.0_dp - 73.7816466_dp*x + 23.0231022_dp
      mu = (n*f_1 + m*f_2)/(T_2 - T_1)
    end if
  
  end subroutine chem_pot_H2SO4

  subroutine end_condensation()

    deallocate(Csat_pure)

  end subroutine end_condensation

end module condensation