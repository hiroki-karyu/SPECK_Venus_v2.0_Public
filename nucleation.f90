module nucleation

  use constants
  use params,     only: Nz, Nbin, alt, vol_h, vol_l, out_dir, SCENARIO, OFLAG, read_profile
  use particle,   only: particle_density
  use species,    only: ig_H2SO4, ig_H2O, ig_S8, ic_H2SO4, ic_H2O, ic_S8, it_S8, it_SA, it_mix,      &
  &                     sigmacond, H2O_svc

  implicit none
  private :: binnuc_M18, hetero_nuc_I02, read_IPR
  public  :: homo_nuc   !! exposed for the unit tests
  public  :: init_nucleation, nucleation_exe, nucleation_hist_out, end_nucleation, IPR_solar_cycle
  public  :: nucleation_timescale
  real(dp), save  :: CA     !! contact angle
  real(dp), allocatable, save  :: IPR_prof(:)      !! IPR profile for fixed solar activity
  real(dp), allocatable, save  :: IPR_prof_min(:)  !! IPR profile at solar maximum (GCR minimum)
  real(dp), allocatable, save  :: IPR_prof_max(:)  !! IPR profile at solar minimum (GCR maximum)
  integer, save   :: flag_homo, flag_hetero, flag_ion, flag_solcyc
  real(dp), save  :: T_solcyc      !! solar cycle period in second
  real(dp), save  :: phase_solcyc  !! phase offset of the solar cycle in radian
  character(512)  fn_IPR, fn_IPR_min, fn_IPR_max
  integer, save   :: iu_Jhom_SA, iu_Jhom_S8, iu_Jhet   !! units of the nucleation-rate history files
  !! nucleation rates of the current model step (m-3 s-1): homogeneous H2SO4 and S8
  !! (Nz), heterogeneous (Nbin,Nz); with sub-steps the time mean over them
  real(dp), allocatable, save  :: Jstep_SA(:), Jstep_S8(:), Jstep_het(:,:)
  !! rate*time and time summed over the sub-steps of each level (see nucleation_exe)
  real(dp), allocatable, save  :: acc_Jhom_SA(:), acc_Jhom_S8(:), acc_Jhet(:,:), acc_time(:)

contains

  subroutine nucleation_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, time, dtime,      &
    &                       mcond, mdry, rhocond, rhodry,                    &
    &                       Temp, Pres, vol_c, rho_p,                      &
    &                       Cgas, Csat, Caer, Ccond, Cdry,             &
    &                       iz_first, iz_last, first_sub, last_sub)
    integer, intent(in)                                   :: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd
    real(dp), intent(in)                                  :: time, dtime
    real(dp), dimension(Nz), intent(in)                   :: Temp, Pres
    real(dp), dimension(Nspc), intent(in)                 :: mcond, rhocond
    real(dp), dimension(Nspd), intent(in)                 :: mdry, rhodry
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)      :: vol_c, rho_p
    real(dp), dimension(Nspg,Nz), intent(inout)           :: Cgas
    real(dp), dimension(Nspc,Nz), intent(inout)           :: Csat
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)      :: Caer
    real(dp), dimension(Nspc,Nbin,Ntyp,Nz), intent(inout) :: Ccond
    real(dp), dimension(Nspd,Nbin,Ntyp,Nz), intent(inout) :: Cdry
    !! Optional arguments, for sub-steps of the microphysics:
    !!   iz_first, iz_last   : range of levels to work on (default: all)
    !!   first_sub, last_sub : whether this is the first / the last of the calls that
    !!                         cover one model step for these levels (default: a
    !!                         single call)
    !! The rates of the step are kept in Jstep_* (time mean over the sub-steps) and
    !! written by nucleation_hist_out.
    integer, intent(in), optional       :: iz_first, iz_last
    logical, intent(in), optional       :: first_sub, last_sub
    logical   is_first, is_last
    integer   ia, ib
    real(dp), dimension(Nspc)           :: condfrac
    real(dp), dimension(Nspd)           :: dryfrac
    real(dp), dimension(Nz)             :: homo_nuc_rate_SA, homo_nuc_rate_S8
    real(dp), dimension(Nbin,Nz)        :: hetero_nuc_rate
    real(dp)  wtotal, rho_new
    !! internal
    real(dp)  J_tot     ! total binary nucleation rate
    real(dp)  dCa, dCw  ! mass tranfer between gas and liquid
    !! binary nucleation
    real(dp)  Csat_H2O
    real(dp)  satrat    ! saturatio ratio of water (between zero and 1)
    real(dp)  rhoa      ! sulfuric acid concentration in 1/cm3
    real(dp)  csi       ! Ion condensation sink (s-1)
    real(dp)  airn      ! Air molecule concentration in (cm-3)
    real(dp)  ipr       ! Ion pair production rate (cm-3 s-1)
    real(dp)  jnuc_n    ! Neutral nucleation rate in 1/cm3s (J>10^-7 1/cm3s)
    real(dp)  jnuc_i    ! Charged nucleation rate in 1/cm3s (J>10^-7 1/cm3s)
    real(dp)  ntot_n, nmol_n
    real(dp)  ntot_i
    real(dp)  x_n
    real(dp)  x_i
    real(dp)  na_n
    real(dp)  na_i
    real(dp)  rc_n
    real(dp)  rc_i
    real(dp)  vol
    !! heterogeneous
    real(dp), dimension(Nbin,Nz)      :: P_nuc   ! nucleation probability
    real(dp), dimension(Nspd)         :: dCdry
    real(dp), dimension(Nspc)         :: dCcond
    real(dp)  sigma, mh
    real(dp)  dCaer
    !! homogeneous S8
    real(dp)  J_hom_S8
    real(dp)  dCaer_S8, dCS8
    real(dp)  scale_fac
    real(dp)  eps_Caer
    integer   iz, ibin, zc
    
    is_first = .true.
    is_last  = .true.
    if (present(first_sub)) is_first = first_sub
    if (present(last_sub))  is_last  = last_sub
    ia = 1
    ib = Nz
    if (present(iz_first)) ia = iz_first
    if (present(iz_last))  ib = iz_last

    zc = min(27, Nz)
    eps_Caer = 1.0e-20_dp
    homo_nuc_rate_SA(:)  = 0.0_dp
    homo_nuc_rate_S8(:)  = 0.0_dp
    hetero_nuc_rate(:,:) = 0.0_dp
    do iz=ia,ib
      if (flag_homo == 1) then
        jnuc_n = 0.0_dp
        jnuc_i = 0.0_dp
        csi    = 1.0_dp/480.0_dp
        ipr    = 0.0_dp
        if (flag_ion == 1) then
          if (flag_solcyc == 1) then
            !! IPR modulated by the solar activity cycle
            call IPR_solar_cycle(IPR_prof_min(iz), IPR_prof_max(iz), time, ipr)
          else
            ipr = IPR_prof(iz)
          end if
        end if

        ! ########## binary nucleation (Määttänen et al., 2018) ##########
        call H2O_svc(Temp(iz),Csat_H2O)
        satrat = Cgas(ig_H2O,iz) / Csat_H2O
        rhoa   = Cgas(ig_H2SO4,iz)*1.0e-6_dp
        airn   = Pres(iz)/Temp(iz)/C_kB*1.0e-6_dp
        call binnuc_M18(Temp(iz), satrat, rhoa, csi, airn, ipr, jnuc_n, jnuc_i,        &
        &                    ntot_n, ntot_i, x_n, x_i, na_n, na_i, rc_n, rc_i)
        jnuc_n = jnuc_n*1.0e6_dp
        jnuc_i = jnuc_i*1.0e6_dp
        !print*, "altitude:", iz, "Temp:", Temp(iz)
        !print*, "RH:", satrat*100, "Nacid:", rhoa
        !print*, "jnuc_n:", jnuc_n, "jnuc_i:", jnuc_i
        !print*, "  "
  
        J_tot = jnuc_n + jnuc_i

        !! No H2SO4 nucleation
        if (SCENARIO==2) then
          J_tot = 0.0_dp
        end if

        homo_nuc_rate_SA(iz) = J_tot
        !print*, "alt:", iz, "rc:", rc_n, "jnuc:", jnuc_n
        !if (iz == zc) print*, 'Caer 1', Caer(1,2,iz), rho_p(1,2,iz)
        if (J_tot > 0.0_dp) then
          !! molecules per new particle: the kinetic neutral regime returns ntot_n = 1
          !! although a dimer is formed; ion-induced particles use their own composition
          nmol_n = ntot_n
          if (ntot_n <= 1.0_dp) nmol_n = 2.0_dp
          dCa = (jnuc_n*nmol_n*x_n + jnuc_i*ntot_i*x_i)*dtime
          dCw = (jnuc_n*nmol_n*(1.0_dp-x_n) + jnuc_i*ntot_i*(1.0_dp-x_i))*dtime
          !if (iz == zc) print*, "HomoNuc", J_tot, dCa, dCw
          if (dCa > Cgas(ig_H2SO4,iz)) then
            scale_fac = Cgas(ig_H2SO4,iz)/dCa*0.1_dp
            dCa = dCa*scale_fac
            dCw = dCw*scale_fac
          end if
          Ccond(ic_H2SO4,1,it_SA,iz) = Ccond(ic_H2SO4,1,it_SA,iz) + dCa
          Ccond(ic_H2O,1,it_SA,iz) = Ccond(ic_H2O,1,it_SA,iz) + dCw
          Cgas(ig_H2SO4,iz)   = Cgas(ig_H2SO4,iz) - dCa
          Cgas(ig_H2O,iz)   = Cgas(ig_H2O,iz) - dCw
  
          call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry,                    &
          &                     Ccond(:,1,it_SA,iz), Cdry(:,1,it_SA,iz),                            &
          &                     wtotal, condfrac, dryfrac, rho_new)
          if (wtotal>0.0_dp) then
            !! new droplets enter the smallest bin at its centre volume
            rho_p(1,it_SA,iz) = rho_new
            vol = 0.5_dp*(vol_l(1) + vol_h(1))
            Caer(1,it_SA,iz)  = wtotal/rho_p(1,it_SA,iz)/vol
          end if
        end if
        !if (iz == zc) print*, 'Caer 2', Caer(1,2,iz), rho_p(1,2,iz)

        !print*, "check 1", Cgas(3,iz)
        call homo_nuc(Temp(iz), Cgas(ig_S8,iz), Csat(ic_S8,iz), mcond(ic_S8),      &
        &             sigmacond(ic_S8), rhocond(ic_S8), J_hom_S8)
        !print*, 'alt:', iz
        !print*, 'J_hom_S8:', J_hom_S8
        !print*, 'dCaer_S8:', dCaer_S8
        dCaer_S8 = J_hom_S8*dtime
        homo_nuc_rate_S8(iz) = J_hom_S8

        !! NoS8
        if (SCENARIO==3) then
          dCaer_S8 = 0.0_dp
        end if

        dCS8 = dCaer_S8*vol_c(1,it_S8,iz)*rhocond(ic_S8)/mcond(ic_S8)*C_NA
        if (dCS8 > Cgas(ig_S8,iz)) then
          scale_fac = Cgas(ig_S8,iz)/dCS8*0.1_dp
          dCS8 = dCS8*scale_fac
          dCaer_S8 = scale_fac*dCaer_S8
        end if
        Caer(1,it_S8,iz) = Caer(1,it_S8,iz) + dCaer_S8
        Ccond(ic_S8,1,it_S8,iz) = Ccond(ic_S8,1,it_S8,iz) + dCS8
        Cgas(ig_S8,iz) = Cgas(ig_S8,iz) - dCS8
        !print*, "  "
        !print*, "ALT:", iz
        !print*, "##### homo nuc #####"
        !print*, "dCaer_S8", dCaer_S8
        !print*, "SatRatio_S8", Cgas(3,iz)/Csat(3,iz)
        !print*, "check 2", Cgas(3,iz)
        !if (iz == zc) print*, "Nuc", J_hom_S8

        call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry,                      &
        &                     Ccond(:,1,it_S8,iz), Cdry(:,1,it_S8,iz),                              &
        &                     wtotal, condfrac, dryfrac, rho_p(1,it_S8,iz))
        !Caer(1,1,iz)  = wtotal/rho_p(1,1,iz)/vol_c(1,1,iz)
      
      end if

      do ibin=1,Nbin
        !! default
        P_nuc(ibin,iz) = 0.0_dp  !! less than 1
        if (flag_hetero == 1) then
          mh = COS(2.0_dp*C_pi*CA/360.0_dp)
          if (mh>=1.0_dp) mh = 0.99_dp
          sigma =71.1e-3_dp
          call hetero_nuc_I02(dtime, Temp(iz), Cgas(ig_H2SO4,iz), Csat(ic_H2SO4,iz), vol_c(ibin,it_S8,iz),      &
          &                   mcond(ic_H2SO4), mh, sigma, rhocond(ic_H2SO4), P_nuc(ibin,iz))
          !if (ibin==1) then
          !  print*, "##### hetero nuc #####"
          !  print*, "P_nuc", P_nuc(ibin,iz)
          !end if
          !if (P_nuc(ibin,iz) > 1.0_dp) P_nuc(ibin,iz) = 1.0_dp
          dCdry(:) = P_nuc(ibin,iz) * Cdry(:,ibin,it_S8,iz)
          dCcond(:) = P_nuc(ibin,iz) * Ccond(:,ibin,it_S8,iz)
          dCaer    = P_nuc(ibin,iz) * Caer(ibin,it_S8,iz)
          hetero_nuc_rate(ibin,iz) = dCaer/dtime
          !if (ibin==1) print*, "dCaer", dCaer
          Cdry(:,ibin,it_S8,iz) = Cdry(:,ibin,it_S8,iz) - dCdry(:)
          Ccond(:,ibin,it_S8,iz) = Ccond(:,ibin,it_S8,iz) - dCcond(:)
          Caer(ibin,it_S8,iz)   = Caer(ibin,it_S8,iz) - dCaer
          Cdry(:,ibin,it_mix,iz) = Cdry(:,ibin,it_mix,iz) + dCdry(:)
          Ccond(:,ibin,it_mix,iz) = Ccond(:,ibin,it_mix,iz) + dCcond(:)
          Caer(ibin,it_mix,iz)   = Caer(ibin,it_mix,iz) + dCaer
        end if
      enddo
      !do ityp=1,Ntyp
      !  do ibin=1,Nbin
      !    wtotal = SUM(mcond(:)*Ccond(:,ibin,ityp,iz))/C_NA + SUM(mdry(:)*Cdry(:,ibin,ityp,iz))/C_NA
      !    if (wtotal>0.0_dp) then
      !      condfrac(:) = mcond(:)*Ccond(:,ibin,ityp,iz)/C_NA/wtotal
      !      dryfrac(:) = mdry(:)*Cdry(:,ibin,ityp,iz)/C_NA/wtotal
      !    else 
      !      condfrac(:) = 1.0_dp/dble(Nspc+Nspd)
      !      dryfrac(:) = 1.0_dp/dble(Nspc+Nspd)
      !    end if
      !    rho_p(ibin,ityp,iz) = SUM(condfrac(:)*rhocond(:)) + SUM(dryfrac(:)*rhodry(:))
      !    m_p(ibin,ityp)   = SUM(condfrac(:)*mcond(:)) + SUM(dryfrac(:)*mdry(:))
      !    if (rho_p(ibin,ityp,iz)<=0.0_dp) rho_p(ibin,ityp,iz) = 1800.0_dp  !! fractions can be zero because of low value
      !    if (Caer(ibin,ityp,iz)>eps_Caer .and. wtotal>0.0_dp) then
      !    !if (wtotal>0.0_dp) then
      !      vol_c(ibin,ityp,iz) = wtotal/Caer(ibin,ityp,iz)/rho_p(ibin,ityp,iz)
      !    else 
      !      vol_c(ibin,ityp,iz) = 0.5_dp*(vol_h(ibin) + vol_l(ibin))
      !    end if
      !    if (Caer(ibin,ityp,iz)>eps_Caer) then
      !      if (wtotal>0.0_dp) then
      !        vol_c(ibin,ityp,iz) = wtotal/Caer(ibin,ityp,iz)/rho_p(ibin,ityp,iz)
      !        if (vol_c(ibin,ityp,iz)>vol_h(ibin)) then
      !          vol_c(ibin,ityp,iz) = 0.999999999_dp*vol_h(ibin)
      !          Caer(ibin,ityp,iz)  = wtotal/rho_p(ibin,ityp,iz)/vol_c(ibin,ityp,iz)
      !        else if (vol_c(ibin,ityp,iz)<vol_l(ibin)) then
      !          vol_c(ibin,ityp,iz) = 1.000000001_dp*vol_l(ibin)
      !          Caer(ibin,ityp,iz)  = wtotal/rho_p(ibin,ityp,iz)/vol_c(ibin,ityp,iz)
      !        end if
      !      else 
      !        vol_c(ibin,ityp,iz) = 0.5_dp*(vol_h(ibin) + vol_l(ibin))
      !        !print*, "wtotal", wtotal, "Caer", Caer(ibin,ityp,iz)
      !        Caer(ibin,ityp,iz)  = 0.0_dp
      !      end if
      !    end if  
      !    !if (vol_c(ibin,ityp,iz) > 1.0e-10_dp) then
      !    !  print*, 'check3, type:', ityp, 'ibin:', ibin
      !    !  print*, vol_l(ibin), vol_c(ibin,ityp,iz), vol_h(ibin)
      !    !end if
      !  enddo
      !enddo
    enddo

    !! rates of this model step for the levels ia..ib
    if (is_first .and. is_last) then
      Jstep_SA(ia:ib)    = homo_nuc_rate_SA(ia:ib)
      Jstep_S8(ia:ib)    = homo_nuc_rate_S8(ia:ib)
      Jstep_het(:,ia:ib) = hetero_nuc_rate(:,ia:ib)
    else
      !! several sub-steps: time mean
      if (is_first) then
        acc_Jhom_SA(ia:ib) = 0.0_dp
        acc_Jhom_S8(ia:ib) = 0.0_dp
        acc_Jhet(:,ia:ib)  = 0.0_dp
        acc_time(ia:ib)    = 0.0_dp
      end if
      acc_Jhom_SA(ia:ib) = acc_Jhom_SA(ia:ib) + homo_nuc_rate_SA(ia:ib)*dtime
      acc_Jhom_S8(ia:ib) = acc_Jhom_S8(ia:ib) + homo_nuc_rate_S8(ia:ib)*dtime
      acc_Jhet(:,ia:ib)  = acc_Jhet(:,ia:ib)  + hetero_nuc_rate(:,ia:ib)*dtime
      acc_time(ia:ib)    = acc_time(ia:ib) + dtime
      if (is_last) then
        do iz=ia,ib
          Jstep_SA(iz)    = acc_Jhom_SA(iz)/acc_time(iz)
          Jstep_S8(iz)    = acc_Jhom_S8(iz)/acc_time(iz)
          Jstep_het(:,iz) = acc_Jhet(:,iz)/acc_time(iz)
        enddo
      end if
    end if

  end subroutine nucleation_exe

  !! Nucleation time scale of level iz (s): the time in which homogeneous
  !! nucleation, at its present rate, adds as many particles as there are already.
  !!
  !!   H2SO4 : tau = N_ref/(dN/dt), N_ref = number of the droplets (types SA and mix),
  !!           dN/dt = number of new droplets per time as nucleation_exe makes them
  !!           (the nucleated mass put into the smallest bin at its centre volume)
  !!   S8    : tau = N_ref/J, N_ref = number of the sulfur-type particles
  !!
  !! N_ref is not taken smaller than n_min (m-3), so nucleation that would only make
  !! a negligible number of particles gives a long time scale. The result is the
  !! smaller of the two, huge() if there is no nucleation. During a nucleation burst
  !! it is short, however few particles (i.e. however slow condensation) there are
  !! yet; this is what the adaptive sub-step of the microphysics needs in addition
  !! to the condensation time scale.
  !!
  !! The rates are computed as in nucleation_exe. The state is not changed.
  function nucleation_timescale(Nz, Ntyp, Nbin, Nspg, Nspc, iz, time, n_min,           &
    &                           mcond, rhocond, Temp, Pres, Cgas, Csat, Caer) result(tau)
    integer, intent(in)                                   :: Nz, Ntyp, Nbin, Nspg, Nspc
    integer, intent(in)                                   :: iz
    real(dp), intent(in)                                  :: time, n_min
    real(dp), dimension(Nspc), intent(in)                 :: mcond, rhocond
    real(dp), dimension(Nz), intent(in)                   :: Temp, Pres
    real(dp), dimension(Nspg,Nz), intent(in)              :: Cgas
    real(dp), dimension(Nspc,Nz), intent(in)              :: Csat
    real(dp), dimension(Nbin,Ntyp,Nz), intent(in)         :: Caer
    real(dp)  tau
    real(dp)  Csat_H2O, satrat, rhoa, csi, airn, ipr, jnuc_n, jnuc_i
    real(dp)  ntot_n, ntot_i, x_n, x_i, na_n, na_i, rc_n, rc_i, nmol_n
    real(dp)  dCa, dCw, mass_a, mass_w, rho_new, rate, n_ref, J_hom_S8

    tau = huge(1.0_dp)
    if (flag_homo /= 1) return

    !! ---- H2SO4-H2O droplets ----
    if (SCENARIO /= 2) then
      jnuc_n = 0.0_dp
      jnuc_i = 0.0_dp
      csi    = 1.0_dp/480.0_dp
      ipr    = 0.0_dp
      if (flag_ion == 1) then
        if (flag_solcyc == 1) then
          call IPR_solar_cycle(IPR_prof_min(iz), IPR_prof_max(iz), time, ipr)
        else
          ipr = IPR_prof(iz)
        end if
      end if
      call H2O_svc(Temp(iz),Csat_H2O)
      satrat = Cgas(ig_H2O,iz) / Csat_H2O
      rhoa   = Cgas(ig_H2SO4,iz)*1.0e-6_dp
      airn   = Pres(iz)/Temp(iz)/C_kB*1.0e-6_dp
      call binnuc_M18(Temp(iz), satrat, rhoa, csi, airn, ipr, jnuc_n, jnuc_i,        &
      &                    ntot_n, ntot_i, x_n, x_i, na_n, na_i, rc_n, rc_i)
      jnuc_n = jnuc_n*1.0e6_dp
      jnuc_i = jnuc_i*1.0e6_dp
      if (jnuc_n + jnuc_i > 0.0_dp) then
        nmol_n = ntot_n
        if (ntot_n <= 1.0_dp) nmol_n = 2.0_dp
        !! molecules going into new droplets per time, then their mass and volume
        dCa = jnuc_n*nmol_n*x_n + jnuc_i*ntot_i*x_i
        dCw = jnuc_n*nmol_n*(1.0_dp-x_n) + jnuc_i*ntot_i*(1.0_dp-x_i)
        mass_a = dCa*mcond(ic_H2SO4)/C_NA
        mass_w = dCw*mcond(ic_H2O)/C_NA
        if (mass_a + mass_w > 0.0_dp) then
          rho_new = (mass_a*rhocond(ic_H2SO4) + mass_w*rhocond(ic_H2O))/(mass_a + mass_w)
          rate  = (mass_a + mass_w)/rho_new/(0.5_dp*(vol_l(1) + vol_h(1)))
          n_ref = max(sum(Caer(:,it_SA,iz)) + sum(Caer(:,it_mix,iz)), n_min)
          if (rate > 1.0e-200_dp) tau = min(tau, n_ref/rate)     !! (the bound keeps the division from overflowing)
        end if
      end if
    end if

    !! ---- sulfur particles ----
    if (SCENARIO /= 3) then
      call homo_nuc(Temp(iz), Cgas(ig_S8,iz), Csat(ic_S8,iz), mcond(ic_S8),      &
      &             sigmacond(ic_S8), rhocond(ic_S8), J_hom_S8)
      n_ref = max(sum(Caer(:,it_S8,iz)), n_min)
      if (J_hom_S8 > 1.0e-200_dp) tau = min(tau, n_ref/J_hom_S8)
    end if

  end function nucleation_timescale

  !! Write the nucleation rates of the last model step (history and restart files).
  !! Called by the microphysics on output steps, after all levels are done.
  subroutine nucleation_hist_out()
    integer   iz, ibin
    integer   ir_SA, ir_S8, ir_het

    do iz=1,Nz
      write(iu_Jhom_SA,*) Jstep_SA(iz)
      write(iu_Jhom_S8,*) Jstep_S8(iz)
      do ibin=1,Nbin
        write(iu_Jhet,*) Jstep_het(ibin,iz)
      enddo
    enddo
    flush(iu_Jhom_SA)
    flush(iu_Jhom_S8)
    flush(iu_Jhet)

    open(newunit=ir_SA, file=trim(out_dir)//'rst_Jhom_H2SO4.dat', status='unknown')
    open(newunit=ir_S8, file=trim(out_dir)//'rst_Jhom_S8.dat', status='unknown')
    open(newunit=ir_het, file=trim(out_dir)//'rst_Jhet.dat', status='unknown')
    do iz=1,Nz
      write(ir_SA,*) Jstep_SA(iz)
      write(ir_S8,*) Jstep_S8(iz)
      do ibin=1,Nbin
        write(ir_het,*) Jstep_het(ibin,iz)
      enddo
    enddo
    close(ir_SA)
    close(ir_S8)
    close(ir_het)

  end subroutine nucleation_hist_out

  subroutine homo_nuc(Temp, Cgas, Csat, mcond, sigma, rhocond, J_hom)
    real(dp), intent(in)   :: Temp, Cgas, Csat, mcond, sigma, rhocond
    real(dp), intent(out)  :: J_hom
    real(dp)  S
    real(dp)  r_c
    real(dp)  m_mono, v_mono       !! monomer mass, volume
    real(dp)  beta, Z_fac
    real(dp)  G_hom

    S = Cgas/Csat
    if (S==1.0_dp) S = 1.0_dp + 1.0e-5_dp
    if (S>1.0_dp) then
      m_mono = mcond/C_NA
      v_mono = m_mono/rhocond
  
      r_c = 2.0_dp*v_mono*sigma/(C_kB*Temp*log(S))
      beta = Cgas*sqrt(C_kB*Temp/(2.0_dp*C_pi*m_mono))
      Z_fac = m_mono/(2.0_dp*C_pi*r_c**2.0_dp*rhocond)     &
      &     * sqrt(sigma/C_kB/Temp)
  
      G_hom = 4.0_dp*C_pi*r_c**2.0_dp*sigma/3.0_dp
  
      J_hom = 4.0_dp*C_pi*r_c**2.0_dp*beta*Z_fac*Cgas*exp(-G_hom/C_kB/Temp)
    else 
      J_hom = 0.0_dp
    end if
    
    return

  end subroutine homo_nuc

  subroutine hetero_nuc_I02(dtime, Temp, Cgas, Csat, vol_CN, mcond, mh, sigma, rho_i, P_nuc)
    real(dp), intent(in)   :: dtime, Temp, Cgas, Csat, vol_CN, mcond, mh, sigma, rho_i
    real(dp), intent(out)  :: P_nuc
    real(dp)  S
    real(dp)  p_v
    real(dp)  r_CN
    real(dp)  mm
    real(dp)  v_i, r_i
    real(dp)  r_cr, n_cr
    real(dp)  delta_F_hom
    real(dp)  Z_hom, Z_het
    real(dp)  c_1s
    real(dp)  fh, fh_cr, gh, xh, fac1, fac2, fac3
    real(dp)  J_het
    real(dp)  t_nuc

    r_CN = (3.0_dp*vol_CN/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
    !print*, "r_CN: ", r_CN
    S = Cgas/Csat
    p_v = Cgas*C_kB*Temp
    !print*, "mh:", mh
    !print*, "S: ", S

    if (S>1.0_dp) then
      mm  = mcond/C_NA
      v_i = mm/rho_i
      r_i = (3.0_dp*v_i/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
      c_1s = 2.0_dp*r_i/v_i
  
      r_cr = 2.0_dp*v_i*sigma/(C_kB*Temp*log(S))
      n_cr = 4.0_dp/3.0_dp*C_pi*r_cr**3.0_dp/v_i
      !print*, "r_cr:  ", r_cr
  
      delta_F_hom = 16.0_dp*C_pi*v_i**2.0_dp*sigma**3.0_dp     &
      &           / (3.0_dp*(C_kB*Temp*log(S))**2.0_dp)
      Z_hom = sqrt(delta_F_hom/(3.0_dp*C_kB*Temp*n_cr**2.0_dp))
      !print*, "delta_F_hom: ", delta_F_hom
      !print*, "Z_hom:       ", Z_hom
  
      xh = r_CN/r_cr
      if (xh>1.0e2_dp) xh = 1.0e2_dp  ! to avoid numerical instability
      gh = sqrt(1.0_dp+xh**2.0_dp-2.0_dp*mh*xh)
      !print*, "xh: ", xh, "gh: ", gh
  
      fac1 = 0.0_dp; fac2 = 0.0_dp; fac3 = 0.0_dp
      fac1 = 1.0_dp + ((1.0_dp - mh*xh)/gh)**3.0_dp
      fac2 = xh**3.0_dp * (2.0_dp - 3.0_dp*((xh - mh)/gh) + ((xh - mh)/gh)**3.0_dp)
      fac3 = 3.0_dp * mh*xh**2.0_dp * ((xh-mh)/gh - 1.0_dp)
      !print*, "fac", fac1, fac2, fac3
      fh   = 0.5_dp * (fac1 + fac2 + fac3)
  
      fac1 = 0.0_dp; fac2 = 0.0_dp; fac3 = 0.0_dp
      fac1 = 2.0_dp + 3.0_dp*((1.0_dp - xh*mh)/gh)
      fac2 = - ((1.0_dp - xh*mh)/gh)**3.0_dp
      fac3 = - xh**3.0_dp*(2.0_dp - 3.0_dp*((xh - mh)/gh) + ((xh - mh)/gh)**3.0_dp)
      fh_cr = 0.25_dp*(fac1 + fac2 + fac3)
      !print*, "fh: ", fh, "fh_cr: ", fh_cr
  
      Z_het = sqrt(fh)/fh_cr*Z_hom
      J_het = C_pi*r_cr**2.0_dp*Z_het*p_v*c_1s/sqrt(2.0_dp*C_pi*mm*C_kB*Temp)     &
      &     * exp(-fh*delta_F_hom/C_kB/Temp)
      J_het = J_het*4.0_dp*C_pi*r_CN**2.0_dp
      !print*, "exp(): ", fh*delta_F_hom/C_kB/Temp

    else 
      J_het = 0.0_dp
    end if

    t_nuc = dtime
    P_nuc = 1.0_dp - exp(-J_het*t_nuc)
   !print*, "J_het: ", J_het
   !print*, "P_nuc: ", P_nuc

  end subroutine hetero_nuc_I02

  !! ##########################################################################
  !! Ion pair production rate (GCR) modulated by the solar activity cycle
  !!
  !!   IPR(t) = IPR_min + 0.5*(IPR_max - IPR_min)*(cos(omega*t + phase) + 1)
  !!
  !! omega = 2*pi/T_solcyc, T_solcyc being the solar cycle period (default 11 yr).
  !! With phase = 0 the run starts at solar minimum (i.e. GCR/IPR maximum),
  !! reaches IPR_min after half a cycle, and returns to IPR_max after one cycle.
  !! ##########################################################################
  subroutine IPR_solar_cycle(IPR_min, IPR_max, time, ipr)
    real(dp), intent(in)  :: IPR_min   ! IPR at solar maximum (cm-3 s-1)
    real(dp), intent(in)  :: IPR_max   ! IPR at solar minimum (cm-3 s-1)
    real(dp), intent(in)  :: time      ! elapsed time (s)
    real(dp), intent(out) :: ipr       ! IPR at the given time (cm-3 s-1)
    real(dp)  :: omega                 ! angular frequency of the solar cycle (rad s-1)

    omega = 2.0_dp*C_pi/T_solcyc
    ipr   = IPR_min + 0.5_dp*(IPR_max - IPR_min)         &
    &     * (cos(omega*time + phase_solcyc) + 1.0_dp)

  end subroutine IPR_solar_cycle

  subroutine init_nucleation()
    real(dp)  T_solcyc_yr     !! solar cycle period in Earth year
    real(dp)  phase_solcyc_yr !! phase offset of the solar cycle in Earth year
    real(dp), parameter  :: C_yr = 3.15576e7_dp   !! Earth year in second (365.25 days)
    integer   iu_nml
    namelist /nucleation/ CA, flag_homo, flag_hetero, flag_ion, fn_IPR,        &
    &                     flag_solcyc, fn_IPR_min, fn_IPR_max,                 &
    &                     T_solcyc_yr, phase_solcyc_yr

    open(newunit=iu_nml, file = "config.nml", status='old')
    !! default
    CA = 0.5_dp
    flag_homo = 1
    flag_hetero = 1
    flag_ion = 0
    flag_solcyc = 0
    fn_IPR     = ''
    fn_IPR_min = ''
    fn_IPR_max = ''
    T_solcyc_yr = 11.0_dp
    phase_solcyc_yr = 0.0_dp
    read(iu_nml, nml=nucleation)
    close(iu_nml)

    T_solcyc = T_solcyc_yr*C_yr
    phase_solcyc = 2.0_dp*C_pi*phase_solcyc_yr/T_solcyc_yr

    open(newunit=iu_Jhom_SA, file=trim(out_dir)//'Jhom_H2SO4.dat', status='unknown')
    open(newunit=iu_Jhom_S8, file=trim(out_dir)//'Jhom_S8.dat', status='unknown')
    open(newunit=iu_Jhet, file=trim(out_dir)//'Jhet.dat', status='unknown')

    allocate(Jstep_SA(Nz), Jstep_S8(Nz), Jstep_het(Nbin,Nz))
    allocate(acc_Jhom_SA(Nz), acc_Jhom_S8(Nz), acc_Jhet(Nbin,Nz), acc_time(Nz))
    Jstep_SA(:)    = 0.0_dp
    Jstep_S8(:)    = 0.0_dp
    Jstep_het(:,:) = 0.0_dp
    acc_time(:)    = 0.0_dp
    allocate(IPR_prof(Nz))
    allocate(IPR_prof_min(Nz))
    allocate(IPR_prof_max(Nz))
    IPR_prof(:)     = 0.0_dp
    IPR_prof_min(:) = 0.0_dp
    IPR_prof_max(:) = 0.0_dp

    !! IPR profiles are needed only when ion-induced nucleation is switched on
    if (flag_ion == 1) then
      if (flag_solcyc == 1) then
        call read_IPR(fn_IPR_min, IPR_prof_min)
        call read_IPR(fn_IPR_max, IPR_prof_max)
        print*, "IPR is modulated by the solar cycle of", T_solcyc_yr, "yr"
      else
        call read_IPR(fn_IPR, IPR_prof)
      end if
    end if

  end subroutine init_nucleation

  subroutine read_IPR(fn, prof)
    character(*), intent(in)              :: fn
    real(dp), dimension(Nz), intent(out)  :: prof

    if (len_trim(fn) == 0) then
      write(6,*) "Error: flag_ion = 1 but the IPR file name is not set in &nucleation"
      stop 1
    end if
    !! two columns: altitude (km), ion pair production rate (cm-3 s-1)
    call read_profile(fn, Nz, alt, prof, logint=.true.)

  end subroutine read_IPR

  subroutine end_nucleation()

    close(iu_Jhom_SA)
    close(iu_Jhom_S8)
    close(iu_Jhet)
    deallocate(Jstep_SA, Jstep_S8, Jstep_het)
    deallocate(acc_Jhom_SA, acc_Jhom_S8, acc_Jhet, acc_time)

  end subroutine end_nucleation

  subroutine binnuc_M18(t, satrat, rhoa, csi,airn, ipr,jnuc_n, jnuc_i,        &
    &                    ntot_n, ntot_i, x_n, x_i, na_n, na_i, rc_n, rc_i)

  !    Fortran 90 subroutine newbinapara
  !
  !    Calculates parametrized values for neutral and ion-induced sulfuric acid-water particle formation rate
  !    of critical clusters, 
  !    number of particles in the critical clusters, the radii of the critical clusters
  !    in H2O-H2SO4-ion system if temperature, saturation ratio of water, sulfuric acid concentration, 
  !    and, optionally, either condensation sink due to pre-existing particles and ion pair production rate,
  !    or atmospheric concentration of negative ions are given. 
  !
  !    The code calculates also the kinetic limit and the particle formation rate
  !    above this limit (in which case we set ntot=1 and na=1)
  !
  !    Copyright (C)2018 Määttänen et al. 2018
  !    
  !    anni.maattanen@latmos.ipsl.fr
  !    joonas.merikanto@fmi.fi
  !    hanna.vehkamaki@helsinki.fi
  !
  !    References
  !    A. Määttänen, J. Merikanto, H. Henschel, J. Duplissy, R. Makkonen, 
  !    I. K. Ortega and H. Vehkamäki (2018), New parameterizations for 
  !    neutral and ion-induced sulfuric acid-water particle formation in 
  !    nucleation and kinetic regimes, J. Geophys. Res. Atmos., 122, doi:10.1002/2017JD027429.
  !
  !    Brasseur, G., and A.  Chatel (1983),  paper  presented  at  the  9th  Annual  Meeting  of  the  
  !    European Geophysical Society, Leeds, Great Britain, August 1982.
  !  
  !    Dunne, Eimear M., et al.(2016), Global atmospheric particle formation from CERN CLOUD measurements,
  !    Science 354.6316, 1119-1124.   
  !

    IMPLICIT NONE 

    !----------------------------------------------------
  
    !Global
    real(dp), intent(in)  :: t        ! temperature in K 
    real(dp), intent(in)  :: satrat   ! saturatio ratio of water (between zero and 1)
    real(dp), intent(in)  :: rhoa     ! sulfuric acid concentration in 1/cm3
    real(dp), intent(in)  :: csi      ! Ion condensation sink (s-1)
    real(dp), intent(in)  :: airn     ! Air molecule concentration in (cm-3)
    real(dp), intent(in)  :: ipr      ! Ion pair production rate (cm-3 s-1)
    real(dp), intent(out) :: jnuc_n   ! Neutral nucleation rate in 1/cm3s (J>10^-7 1/cm3s)
    real(dp), intent(out) :: jnuc_i   ! Charged nucleation rate in 1/cm3s (J>10^-7 1/cm3s)
    real(dp), intent(out) :: ntot_n   ! total number of molecules in the neutral critical cluster
    real(dp), intent(out) :: ntot_i   ! total number of molecules in the charged critical cluster
    real(dp), intent(out) :: x_n      ! mole fraction of H2SO4 in the neutral critical cluster 
    real(dp), intent(out) :: x_i      ! mole fraction of H2SO4 in the charged critical cluster 
                                      ! (note that x_n=x_i in nucleation regime) 
    real(dp), intent(out) :: na_n     ! sulfuric acid molecules in the neutral critical cluster
    real(dp), intent(out) :: na_i     ! sulfuric molecules in the charged critical cluster
    real(dp), intent(out) :: rc_n     ! radius of the charged critical cluster in nm 
    real(dp), intent(out) :: rc_i     ! radius of the charged critical cluster in nm 
    real(dp)  :: n_i                  ! number of ion pairs in air (cm-3) 
    real(dp)  :: rhoatres             ! treshold concentration of h2so4 (1/cm^3) for neutral kinetic nucleation
    logical :: kinetic_n              ! true if kinetic neutral nucleation
    logical :: kinetic_i              ! true if kinetic ion-induced nucleation
  
    ! Local
    real(dp) :: x           ! mole fraction of H2SO4 in the critical cluster 
    real(dp) :: satratln    ! bounded water saturation ratio for neutral case (between 5.E-6 - 1.0)
    real(dp) :: satratli    ! bounded water saturation ratio for ion-induced case (between 1.E-7 - 0.95)
    real(dp) :: rhoaln      ! bounded concentration of h2so4 for neutral case (between 10^10 - 10^19 m-3)
    real(dp) :: rhoali      ! bounded concentration of h2so4 for ion-induced case (between 10^10 - 10^22 m-3)
    real(dp) :: tln         ! bounded temperature for neutral case (between 165-400 K)
    real(dp) :: tli         ! bounded temperature for ion-induced case (195-400 K)
    real(dp) :: kinrhotresn ! threshold sulfuric acid for neutral kinetic nucleation   
    real(dp) :: kinrhotresi ! threshold sulfuric acid for ion-induced kinetic nucleation 
    real(dp) :: jnuc_i1     ! Ion-induced rate for n_i=1 cm-3 
    real(dp) :: xloss       ! Ion loss rate 
    real(dp) :: recomb      ! Ion-ion recombination rate 
  
    !--- 0) Initializations:
  
    kinetic_n=.false.
    kinetic_i=.false.
    jnuc_n=0.0_dp
    jnuc_i=0.0_dp
    ntot_n=0.0_dp
    ntot_i=0.0_dp
    na_n=0.0_dp
    na_i=0.0_dp
    rc_n=0.0_dp
    rc_i=0.0_dp
    x=0.0_dp
    x_n=0.0_dp
    x_i=0.0_dp
    satratln=satrat
    satratli=satrat
    rhoaln=rhoa
    rhoali=rhoa
    tln=t
    tli=t
    n_i=0.0_dp
  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
    !Boundary values according to parameterization limits   
  
    !Temperature bounds
    if(t.le.165._dp) then
       !print *,'Warning: temperature < 165.0 K, using 165.0 K in neutral nucleation calculation'
       tln=165.0_dp
    end if
    if(t.le.195._dp) then
       !print *,'Warning: temperature < 195.0 K, using 195.0 K in ion-induced nucleation calculation'
       tli=195.0_dp
    end if
    if(t.ge.400._dp) then
       !print *,'Warning: temperature > 400. K, using 400. K in nucleation calculations'
       tln=400._dp
       tli=400._dp
    end if
    
    ! Saturation ratio bounds
    if(satrat.lt.1.E-7_dp) then
       !print *,'Warning: saturation ratio of water < 1.e-7, using 1.e-7 in ion-induced nucleation calculation'
       satratli=1.E-7_dp
    end if
    ! ## to be consistent with the original paper output
    !if(satrat.lt.1.E-5) then
    !   !print *,'Warning: saturation ratio of water < 1.e-5, using 1.e-5 in neutral nucleation calculation'
    !   satratln=1.E-5
    !end if
    if(satrat.gt.0.95_dp) then
       !print *,'Warning: saturation ratio of water > 0.95, using 0.95 in ion-induced nucleation calculation'
       satratli=0.95_dp
    end if
    if(satrat.gt.1.0_dp) then
       !print *,'Warning: saturation ratio of water > 1 using 1 in neutral nucleation calculation'
       satratln=1.0_dp
    end if
    
    ! Sulfuric acid concentration bounds
    if(rhoa.le.1.e4_dp) then
       !print *,'Warning: sulfuric acid < 1e4 1/cm3, using 1e4 1/cm3 in nucleation calculation'
       rhoaln=1.e4_dp
       rhoali=1.e4_dp
    end if
    if(rhoa.gt.1.e13_dp) then
       !print *,'Warning: sulfuric acid > 1e13 1/cm3, using 1e13 1/cm3 in neutral nucleation calculation'
       rhoaln=1.e13_dp
    end if
    if(rhoa.gt.1.e16_dp) then
       !print *,'Warning: sulfuric acid concentration > 1e16 1/cm3, using 1e16 1/cm3 in ion-induced nucleation calculation'
       rhoali=1.e16_dp
    end if
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    !Critical cluster composition
    x_n=  7.9036365428891719e-1_dp - 2.8414059650092153e-3_dp*tln + 1.4976802556584141e-2_dp*LOG(satratln) &
         & - 2.4511581740839115e-4_dp*tln*LOG(satratln) + 3.4319869471066424e-3_dp *LOG(satratln)**2     &  
         & - 2.8799393617748428e-5_dp*tln*LOG(satratln)**2 + 3.0174314126331765e-4_dp*LOG(satratln)**3 & 
         & - 2.2673492408841294e-6_dp*tln*LOG(satratln)**3 - 4.3948464567032377e-3_dp*LOG(rhoaln)&
         & + 5.3305314722492146e-5_dp*tln*LOG(rhoaln)
    x_i=  7.9036365428891719e-1_dp - 2.8414059650092153e-3_dp*tli + 1.4976802556584141e-2_dp*LOG(satratli) &
         & - 2.4511581740839115e-4_dp*tli*LOG(satratli) + 3.4319869471066424e-3_dp *LOG(satratli)**2     &  
         & - 2.8799393617748428e-5_dp*tli*LOG(satratli)**2 + 3.0174314126331765e-4_dp*LOG(satratli)**3 & 
         & - 2.2673492408841294e-6_dp*tli*LOG(satratli)**3 - 4.3948464567032377e-3_dp*LOG(rhoali)&
         & + 5.3305314722492146e-5_dp*tli*LOG(rhoali)
         
    x_n=MIN(MAX(x_n,1.e-30_dp),1._dp) 
    x_i=MIN(MAX(x_i,1.e-30_dp),1._dp) 
    
    !Neutral nucleation
    
    !Kinetic limit check
    if (satratln .ge. 1.e-2_dp .and. satratln .le. 1._dp) then
       kinrhotresn=exp(7.8920778706888086e+1_dp + 7.3665492897447082_dp*satratln - 1.2420166571163805e+4_dp/tln &
            & + (-6.1831234251470971e+2_dp*satratln)/tln - 2.4501159970109945e-2_dp*tln &
            & -1.3463066443605762e-2_dp*satratln*tln + 8.3736373989909194e-06_dp*tln**2   &
            & -1.4673887785408892_dp*Log(satratln) + (-3.2141890006517094e+1_dp*Log(satratln))/tln & 
            & + 2.7137429081917556e-3_dp*tln*Log(satratln)) !1/cm3     
       if(kinrhotresn.lt.rhoaln) kinetic_n=.true.
    endif
    if (satratln .ge. 1.e-4_dp  .and. satratln .lt. 1.e-2_dp) then     
       kinrhotresn=exp(7.9074383049843647e+1_dp - 2.8746005462158347e+1_dp*satratln - 1.2070272068458380e+4_dp/tln &
            & + (-5.9205040320056632e+3_dp*satratln)/tln - 2.4800372593452726e-2_dp*tln &
            & -4.3983007681295948e-2_dp*satratln*tln + 2.5943854791342071e-5_dp*tln**2   &
            & -2.3141363245211317_dp*Log(satratln) + (9.9186787997857735e+1_dp*Log(satratln))/tln & 
            & + 5.6819382556144681e-3_dp*tln*Log(satratln)) !1/cm3
       if(kinrhotresn.lt.rhoaln) kinetic_n=.true.
    endif
    if (satratln .ge. 5.e-6_dp  .and. satratln .lt. 1.e-4_dp) then
       kinrhotresn=exp(8.5599712000361677e+1_dp + 2.7335119660796581e+3_dp*satratln - 1.1842350246291651e+4_dp/tln &
            & + (-1.2439843468881438e+6_dp*satratln)/tln - 5.4536964974944230e-2_dp*tln &
            & + 5.0886987425326087_dp*satratln*tln + 7.1964722655507067e-5_dp*tln**2   &
            & -2.4472627526306372_dp*Log(satratln) + (1.7561478001423779e+2_dp*Log(satratln))/tln & 
            & + 6.2640132818141811e-3_dp*tln*Log(satratln)) !1/cm3
       if(kinrhotresn.lt.rhoaln) kinetic_n=.true. 
    endif
    
    if(kinetic_n) then    
       ! Dimer formation rate
       jnuc_n=1.E6_dp*(2._dp*0.3E-9_dp)**2._dp*sqrt(8._dp*3.141593_dp*1.38E-23_dp*(1._dp/(1.661e-27_dp* &
               & 98.07_dp)+1._dp/(1.661e-27_dp*98.07_dp)))/2._dp*sqrt(t)*rhoa**2._dp
       ntot_n=1._dp !set to 1 
       na_n=1._dp   ! The critical cluster contains one molecule, but the produced cluster contains 2 molecules
       x_n=na_n/ntot_n  ! so also set this to 1
       rc_n=0.3E-9_dp
    else
       jnuc_n= 2.1361182605986115e-1_dp + 3.3827029855551838_dp *tln -3.2423555796175563e-2_dp*tln**2 +  &
            &  7.0120069477221989e-5_dp*tln**3 +8.0286874752695141_dp/x_n +  &
            &  -2.6939840579762231e-1_dp*LOG(satratln) +1.6079879299099518_dp*tln*LOG(satratln) +  &
            &  -1.9667486968141933e-2_dp*tln**2*LOG(satratln) +  &
            &  5.5244755979770844e-5_dp*tln**3*LOG(satratln) + (7.8884704837892468_dp*LOG(satratln))/x_n +  &
            &  4.6374659198909596_dp*LOG(satratln)**2 - 8.2002809894792153e-2_dp*tln*LOG(satratln)**2 +  &
            &  8.5077424451172196e-4_dp*tln**2*LOG(satratln)**2 +  &
            &  -2.6518510168987462e-6_dp*tln**3*LOG(satratln)**2 +  &
            &  (-1.4625482500575278_dp*LOG(satratln)**2)/x_n - 5.2413002989192037e-1_dp*LOG(satratln)**3 +  &
            &  5.2755117653715865e-3_dp*tln*LOG(satratln)**3 +  &
            &  -2.9491061332113830e-6_dp*tln**2*LOG(satratln)**3 +  &
            &  -2.4815454194486752e-8_dp*tln**3*LOG(satratln)**3 +  &
            &  (-5.2663760117394626e-2_dp*LOG(satratln)**3)/x_n +  &
            &  1.6496664658266762_dp*LOG(rhoaln) +  &
            &  -8.0809397859218401e-1_dp*tln*LOG(rhoaln) +  &
            &  8.9302927091946642e-3_dp*tln**2*LOG(rhoaln) +  &
            &  -1.9583649496497497e-5_dp*tln**3*LOG(rhoaln) +  &
            &  (-8.9505572676891685_dp*LOG(rhoaln))/x_n +  &
            &  -3.0025283601622881e+1_dp*LOG(satratln)*LOG(rhoaln) +  &
            &  3.0783365644763633e-1_dp*tln*LOG(satratln)*LOG(rhoaln) +  &
            &  -7.4521756337984706e-4_dp*tln**2*LOG(satratln)*LOG(rhoaln) +  &
            &  -5.7651433870681853e-7_dp*tln**3*LOG(satratln)*LOG(rhoaln) +  &
            &  (1.2872868529673207_dp*LOG(satratln)*LOG(rhoaln))/x_n +  &
            &  -6.1739867501526535e-1_dp*LOG(satratln)**2*LOG(rhoaln) +  &
            &  7.2347385705333975e-3_dp*tln*LOG(satratln)**2*LOG(rhoaln) +  &
            &  -3.0640494530822439e-5_dp*tln**2*LOG(satratln)**2*LOG(rhoaln) +  &
            &  6.5944609194346214e-8_dp*tln**3*LOG(satratln)**2*LOG(rhoaln) +  &
            &  (-2.8681650332461055e-2_dp*LOG(satratln)**2*LOG(rhoaln))/x_n +  &
            &  6.5213802375160306_dp*LOG(rhoaln)**2 +  &
            &  -4.7907162004793016e-2_dp*tln*LOG(rhoaln)**2 +  &
            &  -1.0727890114215117e-4_dp*tln**2*LOG(rhoaln)**2 +  &
            &  5.6401818280534507e-7_dp*tln**3*LOG(rhoaln)**2 +  &
            &  (5.4113070888923009e-1_dp*LOG(rhoaln)**2)/x_n +  &
            &  5.2062808476476330e-1_dp*LOG(satratln)*LOG(rhoaln)**2 +  &
            &  -6.0696882500824584e-3_dp*tln*LOG(satratln)*LOG(rhoaln)**2 +  &
            &  2.3851383302608477e-5_dp*tln**2*LOG(satratln)*LOG(rhoaln)**2 +  &
            &  -1.5243837103067096e-8_dp*tln**3*LOG(satratln)*LOG(rhoaln)**2 +  &
            &  (-5.6543192378015687e-2_dp*LOG(satratln)*LOG(rhoaln)**2)/x_n +  &
            &  -1.1630806410696815e-1_dp*LOG(rhoaln)**3 +  &
            &  1.3806404273119610e-3_dp*tln*LOG(rhoaln)**3 +  &
            &  -2.0199865087650833e-6_dp*tln**2*LOG(rhoaln)**3 +  &
            &  -3.0200284885763192e-9_dp*tln**3*LOG(rhoaln)**3 +  &
            &  (-6.9425267104126316e-3_dp*LOG(rhoaln)**3)/x_n
       jnuc_n=EXP(jnuc_n) 
       
       ntot_n =-3.5863435141979573e-3_dp - 1.0098670235841110e-1_dp *tln + 8.9741268319259721e-4_dp *tln**2 - &
               & 1.4855098605195757e-6_dp*tln**3 &
            &   - 1.2080330016937095e-1_dp/x_n + 1.1902674923928015e-3_dp*LOG(satratln) - &
               & 1.9211358507172177e-2_dp*tln*LOG(satratln) +  &
            &   2.4648094311204255e-4_dp*tln**2*LOG(satratln) - 7.5641448594711666e-7_dp*tln**3*LOG(satratln) +  &
            &   (-2.0668639384228818e-02_dp*LOG(satratln))/x_n - 3.7593072011595188e-2_dp*LOG(satratln)**2 + &
            &   9.0993182774415718e-4_dp *tln*LOG(satratln)**2 +&
            &   -9.5698412164297149e-6_dp*tln**2*LOG(satratln)**2 + 3.7163166416110421e-8_dp*tln**3*LOG(satratln)**2 +  &
            &   (1.1026579525210847e-2_dp*LOG(satratln)**2)/x_n + 1.1530844115561925e-2_dp *LOG(satratln)**3 +  &
            &   - 1.8083253906466668e-4_dp *tln*LOG(satratln)**3 + 8.0213604053330654e-7_dp*tln**2*LOG(satratln)**3 +  &
            &   -8.5797885383051337e-10_dp*tln**3*LOG(satratln)**3 + (1.0243693899717402e-3_dp*LOG(satratln)**3)/x_n +  &
            &   -1.7248695296299649e-2_dp*LOG(rhoaln) + 1.1294004162437157e-2_dp*tln*LOG(rhoaln) +  &
            &   -1.2283640163189278e-4_dp*tln**2*LOG(rhoaln) + 2.7391732258259009e-7_dp*tln**3*LOG(rhoaln) +  &
            &   (6.8505583974029602e-2_dp*LOG(rhoaln))/x_n +2.9750968179523635e-1_dp*LOG(satratln)*LOG(rhoaln) +  &
            &   -3.6681154503992296e-3_dp *tln*LOG(satratln)*LOG(rhoaln) + &
               & 1.0636473034653114e-5_dp*tln**2*LOG(satratln)*LOG(rhoaln) +  &
            &   5.8687098466515866e-9_dp*tln**3*LOG(satratln)*LOG(rhoaln) + &
               & (-5.2028866094191509e-3_dp*LOG(satratln)*LOG(rhoaln))/x_n +  &
            &   7.6971988880587231e-4_dp*LOG(satratln)**2*LOG(rhoaln) - &
               & 2.4605575820433763e-5_dp*tln*LOG(satratln)**2*LOG(rhoaln) +  &
            &   2.3818484400893008e-7_dp*tln**2*LOG(satratln)**2*LOG(rhoaln) +  &
            &   -8.8474102392445200e-10_dp*tln**3*LOG(satratln)**2*LOG(rhoaln) +  &
            &   (-1.6640566678168968e-4_dp*LOG(satratln)**2*LOG(rhoaln))/x_n - 7.7390093776705471e-2_dp*LOG(rhoaln)**2 +  &
            &   5.8220163188828482e-4_dp*tln*LOG(rhoaln)**2 + 1.2291679321523287e-6_dp*tln**2*LOG(rhoaln)**2 +  &
            &   -7.4690997508075749e-9_dp*tln**3*LOG(rhoaln)**2 + (-5.6357941220497648e-3_dp*LOG(rhoaln)**2)/x_n +  &
            &   -4.7170109625089768e-3_dp*LOG(satratln)*LOG(rhoaln)**2 + &
               & 6.9828868534370193e-5_dp*tln*LOG(satratln)*LOG(rhoaln)**2 +  &
            &   -3.1738912157036403e-7_dp*tln**2*LOG(satratln)*LOG(rhoaln)**2 +  &
            &   2.3975538706787416e-10_dp*tln**3*LOG(satratln)*LOG(rhoaln)**2 +  &
            &   (4.2304213386288567e-4_dp*LOG(satratln)*LOG(rhoaln)**2)/x_n + 1.3696520973423231e-3_dp*LOG(rhoaln)**3 +  &
            &   -1.6863387574788199e-5_dp*tln*LOG(rhoaln)**3 + 2.7959499278844516e-8_dp*tln**2*LOG(rhoaln)**3 +  &
            &   3.9423927013227455e-11_dp*tln**3*LOG(rhoaln)**3 + (8.6136359966337272e-5_dp*LOG(rhoaln)**3)/x_n
       ntot_n=EXP(ntot_n)
       
       rc_n=EXP(-22.378268374023630_dp+0.44462953606125100_dp*x_n+0.33499495707849131_dp*LOG(ntot_n)) !in meters
       
       na_n=x_n*ntot_n
       if (na_n .lt. 1._dp) then
          !print *, 'Warning: number of acid molecules < 1 in nucleation regime, setting na_n=1'
          na_n=1.0_dp
       endif
    endif
    
    ! Set the neutral nucleation rate to 0.0 if less than 1.0e-7      
    if(jnuc_n.lt.1.e-7_dp) then
       jnuc_n=0.0_dp
    endif
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    ! Threshold neutral nucleation rate (j > 1/cm3s) parameterization (can be commented out if not needed)
    if (tln .ge. 310._dp) then
       rhoatres=exp(-2.8220714121794250_dp + 1.1492362322651116e+1_dp*satratln -3.3034839106184218e+3_dp/tln &
            & + (-7.1828571490168133e+2_dp*satratln)/tln + 1.4649510835204091e-1_dp*tln &
            & -3.0442736551916524e-2_dp*satratln*tln -9.3258567137451497e-5_dp*tln**2   &
            & -1.1583992506895649e+1_dp*Log(satratln) + (1.5184848765906165e+3_dp*Log(satratln))/tln & 
            & + 1.8144983916747057e-2_dp*tln*Log(satratln)) !1/cm3
    endif
    if (tln .gt. 190._dp .and. tln .lt. 310._dp) then
       rhoatres=exp(-3.1820396091231999e+2_dp + 7.2451289153199676_dp*satratln + 2.6729355170089486e+4_dp/tln &
            & + (-7.1492506076423069e+2_dp*satratln)/tln + 1.2617291148391978_dp*tln &
            & - 1.6438112080468487e-2_dp*satratln*tln -1.4185518234553220e-3_dp*tln**2   &
            & -9.2864597847386694_dp*Log(satratln) + (1.2607421852455602e+3_dp*Log(satratln))/tln & 
            & + 1.3324434472218746e-2_dp*tln*Log(satratln)) !1/cm3
    endif
    if (tln .lt. 185._dp .and. tln .gt. 155._dp) then
       rhoatres=1.1788859232398459e+5_dp - 1.0244255702550814e+4_dp*satratln + &
            & 4.6815029684321962e+3_dp*satratln**2 -1.6755952338499657e+2_dp*tln
    endif
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    
    ! Ion-induced nucleation parameterization 
   
    if(ipr.gt.0.0_dp) then ! if the ion production rate is above zero
       
       ! Calculate the ion induced nucleation rate wrt. concentration of 1 ion/cm3
       
       kinrhotresi = 5.3742280876674478e1_dp  - 6.6837931590012266e-3_dp *log(satratli)**(-2) &
            & - 1.0142598385422842e-01_dp * log(satratli)**(-1) - 6.4170597272606873e+00_dp * log(satratli) &
            & - 6.4315798914824518e-01_dp * log(satratli)**2 - 2.4428391714772721e-02_dp * log(satratli)**3 & 
            & - 3.5356658734539019e-04_dp * log(satratli)**4 + 2.5400015099140506e-05_dp * tli * log(satratli)**(-2) & 
            & - 2.7928900816637790e-04_dp * tli * log(satratli)**(-1) + 4.4108573484923690e-02_dp * tli * log(satratli) &
            & + 6.3943789012475532e-03_dp * tli * log(satratli)**(2) + 2.3164296174966580e-04_dp * tli * log(satratli)**(3) &
            & + 3.0372070669934950e-06_dp * tli * log(satratli)**4 + 3.8255873977423475e-06_dp * tli**2 * log(satratli)**(-1) &
            & - 1.2344793083561629e-04_dp * tli**2 * log(satratli) - 1.7959048869810192e-05_dp * tli**2 * log(satratli)**(2) &
            & - 3.2165622558722767e-07_dp * tli**2 * log(satratli)**3 - 4.7136923780988659e-09_dp * tli**3 * &
               & log(satratli)**(-1) &
            & + 1.1873317184482216e-07_dp * tli**3 * log(satratli) + 1.5685860354866621e-08_dp * tli**3 * log(satratli)**2 &
            & - 1.4329645891059557e+04_dp * tli**(-1) + 1.3842599842575321e-01_dp * tli &
            & - 4.1376265912842938e-04_dp * tli**(2) + 3.9147639775826004e-07_dp * tli**3
       
       kinrhotresi=exp(kinrhotresi) !1/cm3
       
       if(kinrhotresi.lt.rhoali) kinetic_i=.true.
       
       if(kinetic_i) then    
          jnuc_i1=1.0E6_dp*(0.3E-9_dp + &
               & 0.487E-9_dp)**2._dp*sqrt(8._dp*3.141593_dp*1.38E-23_dp*(1._dp/(1.661e-27_dp* &
               & 98.07_dp)+1._dp/(1.661e-27_dp*98.07_dp)))*&
               &sqrt(tli)*rhoali !1/cm3s  
          ntot_i=1._dp !set to 1 
          na_i=1._dp
          x_i=na_i/ntot_i  ! so also set this to 1
          rc_i=0.487E-9_dp
       else
          jnuc_i1 = 3.0108954259038608e+01_dp+tli*6.1176722090512577e+01_dp+(tli**2)*8.7240333618891663e-01_dp+(tli**3)* &
               & -4.6191788649375719e-03_dp+(tli**(-1))*8.3537059107024481e-01_dp + & 
               & (1.5028549216690628e+01_dp+tli*-1.9310989753720623e-01_dp+(tli**2)*8.0155514634860480e-04_dp+(tli**3)* &
               & -1.0832730707799128e-06_dp+(tli**(-1))*1.7577660457989019_dp)*(LOG(satratli)**(-2)) + &
               & (-2.0487870170216488e-01_dp +  tli * 1.3263949252910405e-03_dp +  (tli**2) * -8.4195688402450274e-06_dp + &
               & (tli**3) * 1.6154895940993287e-08_dp + (tli**(-1)) * 3.8734212545203874e+01_dp) * (LOG(satratli)**(-2) &
               & * LOG(rhoali)) + &
               & (1.4955918863858371_dp +  tli * 9.2290004245522454e+01_dp +  (tli**2) * -8.9006965195392618e-01_dp + &
               & (tli**3) * 2.2319123411013099e-03_dp + (tli**(-1)) * 4.0180079996840852e-03_dp) * &
               & (LOG(satratli)**(-1) * LOG(rhoali)**(-1)) + &
               & (7.9018031228561085_dp +  tli * -1.1649433968658949e+01_dp +  (tli**2) * 1.1400827854910951e-01_dp + &
               & (tli**3) * -3.1941526492127755e-04_dp + (tli**(-1)) * -3.7662115740271446e-01_dp) * (LOG(satratli)**(-1)) + &
               & (1.5725237111225979e+02_dp +  tli * -1.0051649979836277_dp +  (tli**2) * 1.1866484014507624e-03_dp + &
               & (tli**3) * 7.3557614998540389e-06_dp + (tli**(-1)) * 2.6270197023115189_dp) * (LOG(satratli)**(-1) * &
               & LOG(rhoali)) + &
               & (-1.6973840122470968e+01_dp +  tli * 1.1258423691432135e-01_dp +  (tli**2) * &
               & -2.9850139351463793e-04_dp + (tli**3) * &
               & 1.4301286324827064e-07_dp + (tli**(-1)) * 1.3163389235253725e+01_dp) * (LOG(satratli)**(-1) * &
               & LOG(rhoali)**2) + &
               & (-1.0399591631839757_dp +  tli * 2.7022055588257691e-03_dp +  (tli**2) * -2.1507467231330936e-06_dp + &
               & (tli**3) * &
               & 3.8059489037584171e-10_dp + (tli**(-1)) * 1.5000492788553410e+02_dp) * (LOG(satratli)**(-1) * &
               & LOG(rhoali)**3) + &
               & (1.2250990965305315_dp +  tli * 3.0495946490079444e+01_dp +  (tli**2) * 2.1051563135187106e+01_dp + &
               & (tli**3) * &
               & -8.2200682916580878e-02_dp + (tli**(-1)) * 2.9965871386685029e-02_dp) * (LOG(rhoali)**(-2)) + &
               & (4.8281605955680433_dp +  tli * 1.7346551710836445e+02_dp +  (tli**2) * -1.0113602140796010e+01_dp + &
               & (tli**3) * &
               & 3.7482518458685089e-02_dp + (tli**(-1)) * -1.4449998158558205e-01_dp) * (LOG(rhoali)**(-1)) + &
               & (2.3399230964451237e+02_dp +  tli * -2.3099267235261948e+01_dp +  (tli**2) * 8.0122962140916354e-02_dp + &
               & (tli**3) * 6.1542576994557088e-05_dp + (tli**(-1)) * 5.3718413254843007_dp) * (LOG(rhoali)) + &
               & (1.0299715519499360e+02_dp +  tli * -6.4663357203364136e-02_dp +  (tli**2) * -2.0487150565050316e-03_dp + &
               & (tli**3) * 8.7935289055530897e-07_dp + (tli**(-1)) * 3.6013204601215229e+01_dp) * (LOG(rhoali)**2) + &
               & (-3.5452115439584042_dp +  tli * 1.7083445731159330e-02_dp +  (tli**2) * -1.2552625290862626e-05_dp + &
               & (tli**3) * &
               & 1.2968447449182847e-09_dp + (tli**(-1)) * 1.5748687512056560e+02_dp) * (LOG(rhoali)**3) + &
               & (2.2338490119517975_dp +  tli * 1.0229410216045540e+02_dp +  (tli**2) * -3.2103611955174052_dp + (tli**3) * &
               & 1.3397152304977591e-02_dp + (tli**(-1)) * -2.4155187776460030e-02_dp) * (LOG(satratli)* LOG(rhoali)**(-2)) + &
               & (3.7592282990713963_dp +  tli * -1.5257988769009816e+02_dp +  (tli**2) * 2.6113805420558802_dp + (tli**3) * &
               & -9.0380721653694363e-03_dp + (tli**(-1)) * -1.3974197138171082e-01_dp) * (LOG(satratli)* LOG(rhoali)**(-1)) + &
               & (1.8293600730573988e+01_dp +  tli * 1.8344728606002992e+01_dp +  (tli**2) * -4.0063363221106751e-01_dp &
               & + (tli**3) &
               & * 1.4842749371258522e-03_dp + (tli**(-1)) * 1.1848846003282287_dp) * (LOG(satratli)) + &
               & (-1.7634531623032314e+02_dp +  tli * 4.9011762441271278_dp +  (tli**2) * -1.3195821562746339e-02_dp + &
               & (tli**3) * &
               & -2.8668619526430859e-05_dp + (tli**(-1)) * -2.9823396976393551e-01_dp) * (LOG(satratli)* LOG(rhoali)) + &
               & (-3.2944043694275727e+01_dp +  tli * 1.2517571921051887e-01_dp +  (tli**2) * 8.3239769771186714e-05_dp &
               & + (tli**3) * &
               & 2.8191859341519507e-07_dp + (tli**(-1)) * -2.7352880736682319e+01_dp) * (LOG(satratli)* LOG(rhoali)**2) + &
               & (-1.1451811137553243_dp +  tli * 2.0625997485732494e-03_dp +  (tli**2) * -3.4225389469233624e-06_dp + &
               & (tli**3) * &
               & 4.4437613496984567e-10_dp + (tli**(-1)) * 1.8666644332606754e+02_dp) * (LOG(satratli)* LOG(rhoali)**3) + &
               & (3.2270897099493567e+01_dp +  tli * 7.7898447327513687e-01_dp +  (tli**2) * -6.5662738484679626e-03_dp &
               & + (tli**3) * &
               & 3.7899330796456790e-06_dp + (tli**(-1)) * 7.1106427501756542e-01_dp) * (LOG(satratli)**2 * &
               & LOG(rhoali)**(-1)) + &
               & (-2.8901906781697811e+01_dp +  tli * -1.5356398793054860_dp +  (tli**2) * 1.9267271774384788e-02_dp + &
               & (tli**3) * &
               & -5.3886270475516162e-05_dp + (tli**(-1)) * 5.0490415975693426e-01_dp) * (LOG(satratli)**2) + &
               & (3.3365683645733924e+01_dp +  tli * -3.6114561564894537e-01_dp +  (tli**2) * 9.2977354471929262e-04_dp &
               & + (tli**3) * &
               & 1.9549769069511355e-07_dp + (tli**(-1)) * -8.8865930095112855_dp) * (LOG(satratli)**2 * LOG(rhoali)) + &
               & (2.4592563042806375_dp +  tli * -8.3227071743101084e-03_dp +  (tli**2) * 8.2563338043447783e-06_dp + &
               & (tli**3) * &
               & -8.4374976698593496e-09_dp + (tli**(-1)) * -2.0938173949893473e+02_dp) * (LOG(satratli)**2 * &
               & LOG(rhoali)**2) + &
               & (4.4099823444352317e+01_dp +  tli * 2.5915665826835252_dp +  (tli**2) * -1.6449091819482634e-02_dp + &
               & (tli**3) * &
               & 2.6797249816144721e-05_dp + (tli**(-1)) * 5.5045672663909995e-01_dp)* satratli
          jnuc_i1=EXP(jnuc_i1)
          
          ntot_i = abs((-4.8324296064013375e+04_dp +  tli * 5.0469120697428906e+02_dp +  (tli**2) * &
               & -1.1528940488496042e+00_dp + &
               & (tli**(-1)) * -8.6892744676239192e+02_dp + (tli**(3)) * 4.0030302028120469e-04_dp) + &
               & (-6.7259105232039847e+03_dp +  tli * 1.9197488157452008e+02_dp +  (tli**2) * -1.3602976930126354e+00_dp + &
               & (tli**(-1)) * -1.1212637938360332e+02_dp + (tli**(3)) * 2.8515597265933207e-03_dp) * &
               & LOG(satratli)**(-2) * LOG(rhoali)**(-2) + &
               & (2.6216455217763342e+02_dp +  tli * -2.3687553252750821e+00_dp +  (tli**2) * 7.4074554767517521e-03_dp + &
               & (tli**(-1)) * -1.9213956820114927e+03_dp + (tli**(3)) * -9.3839114856129453e-06_dp) * LOG(satratli)**(-2) + &
               & (3.9652478944137344e+00_dp +  tli * 1.2469375098256536e-02_dp +  (tli**2) * -9.9837754694045633e-05_dp &
               & + (tli**(-1)) * &
               & -5.1919499210175138e+02_dp + (tli**(3)) * 1.6489001324583862e-07_dp) * LOG(satratli)**(-2) * LOG(rhoali) + &
               & (2.4975714429096206e+02_dp +  tli * 1.7107594562445172e+02_dp +  (tli**2) * -7.8988711365135289e-01_dp &
               & + (tli**(-1)) * &
               & -2.2243599782483177e+01_dp + (tli**(3)) * -1.6291523004095427e-04_dp) * LOG(satratli)**(-1) * &
               & LOG(rhoali)**(-2) + &
               & (-8.9270715592533611e+02_dp +  tli * 1.2053538883338946e+02_dp +  (tli**2) * &
               & -1.5490408828541018e+00_dp + (tli**(-1)) * &
               & -1.1243275579419826e+01_dp + (tli**(3)) * 4.8053105606904655e-03_dp) * LOG(satratli)**(-1) * &
               & LOG(rhoali)**(-1) + &
               & (7.6426441642091631e+03_dp +  tli * -7.1785462414656578e+01_dp +  (tli**2) * 2.3851864923199523e-01_dp &
               & + (tli**(-1)) * &
               & 8.5591775688708395e+01_dp + (tli**(3)) * -3.7000473243342858e-04_dp) * LOG(satratli)**(-1) + &
               & (-5.1516826398607911e+01_dp +  tli * 9.1385720811460558e-01_dp +  (tli**2) * -3.5477100262158974e-03_dp + &
               & (tli**(-1)) * 2.7545544507625586e+03_dp + (tli**(3)) * 5.4708262093640928e-06_dp) * &
               & LOG(satratli)**(-1) * LOG(rhoali) + &
               & (-3.0386767129196176e+02_dp +  tli * -1.1033438883583569e+04_dp +  (tli**2) * &
               & 8.1296859732896067e+01_dp + (tli**(-1)) * &
               & 1.2625883141097162e+01_dp + (tli**(3)) * -1.2728497822219101e-01_dp) * LOG(rhoali)**(-2) + &
               & (-3.3763494256461472e+03_dp +  tli * 3.1916579136391006e+03_dp +  (tli**2) * &
               & -2.7234339474441143e+01_dp + (tli**(-1)) * &
               & -2.1897653262707397e+01_dp + (tli**(3)) * 5.1788505812259071e-02_dp) * LOG(rhoali)**(-1) + &
               & (-1.8817843873687068e+03_dp +  tli * 4.3038072285882070e+00_dp +  (tli**2) * 6.6244087689671860e-03_dp &
               & + (tli**(-1)) * &
               & -2.7133073605696295e+03_dp + (tli**(3)) * -1.7951557394285043e-05_dp) * LOG(rhoali) + &
               & (-1.7668827539244447e+02_dp +  tli * 4.8160932330629913e-01_dp +  (tli**2) * &
               & -6.3133007671100293e-04_dp + (tli**(-1)) * &
               & 2.5631774669873157e+04_dp + (tli**(3)) * 4.1534484127873519e-07_dp) * LOG(rhoali)**(2) + &
               & (-1.6661835889222382e+03_dp +  tli * 1.3708900504682877e+03_dp +  (tli**2) * &
               & -1.7919060052198969e+01_dp + (tli**(-1)) * &
               & -3.5145029804436405e+01_dp + (tli**(3)) * 5.1047240947371224e-02_dp) * LOG(satratli)* LOG(rhoali)**(-2) + &
               & (1.0843549363030939e+04_dp +  tli * -7.3557073636139577e+01_dp +  (tli**2) * 1.2054625131778862e+00_dp &
               & + (tli**(-1)) * &
               & 1.9358737917864391e+02_dp + (tli**(3)) * -4.2871620775911338e-03_dp) * LOG(satratli)* LOG(rhoali)**(-1) + &
               & (-2.4269802549752835e+03_dp +  tli * 1.1348265061941714e+01_dp +  (tli**2) * &
               & -5.0430423939495157e-02_dp + (tli**(-1)) * &
               & 2.3709874548950634e+03_dp + (tli**(3)) * 1.4091851828620244e-04_dp) * LOG(satratli) + &
               & (5.2745372575251588e+02_dp +  tli * -2.6080675912627314e+00_dp +  (tli**2) * 5.6902218056670145e-03_dp &
               & + (tli**(-1)) * &
               & -3.2149319482897838e+04_dp + (tli**(3)) * -5.4121996056745853e-06_dp) * LOG(satratli)* LOG(rhoali) + &
               & (-1.6401959518360403e+01_dp +  tli * 2.4322962162439640e-01_dp +  (tli**2) * 1.1744366627725344e-03_dp &
               & + (tli**(-1)) * &
               & -8.2694427518413195e+03_dp + (tli**(3)) * -5.0028379203873102e-06_dp)* LOG(satratli)**(2) + &
               & (-2.7556572017167782e+03_dp +  tli * 4.9293344495058264e+01_dp +  (tli**2) * &
               & -2.6503456520676050e-01_dp + (tli**(-1)) * &
               & 1.2130698030982167e+03_dp + (tli**(3)) * 4.3530610668042957e-04_dp)* LOG(satratli)**2 * LOG(rhoali)**(-1) + &
               & (-6.3419182228959192e+00_dp +  tli * 4.0636212834605827e-02_dp +  (tli**2) * &
               & -1.0450112687842742e-04_dp + (tli**(-1)) * &
               & 3.1035882189759656e+02_dp + (tli**(3)) * 9.4328418657873500e-08_dp)* LOG(satratli)**(-3) + &
               & (3.0189213304689042e+03_dp +  tli * -2.3804654203861684e+01_dp +  (tli**2) * 6.8113013411972942e-02_dp &
               & + (tli**(-1)) * &
               & 6.3112071081188913e+02_dp + (tli**(3)) * -9.4460854261685723e-05_dp)* (satratli) * LOG(rhoali) + &
               & (1.1924791930673702e+04_dp +  tli * -1.1973824959206000e+02_dp +  (tli**2) * 1.6888713097971020e-01_dp &
               & + (tli**(-1)) * &
               & 1.8735938211539585e+02_dp + (tli**(3)) * 5.0974564680442852e-04_dp)* (satratli) + &
               & (3.6409071302482083e+01_dp +  tli * 1.7919859306449623e-01_dp +  (tli**2) * -1.0020116255895206e-03_dp &
               & + (tli**(-1)) * &
               & -8.3521083354432303e+03_dp + (tli**(3)) * 1.5879900546795635e-06_dp)* satratli * LOG(rhoali)**(2))
            
            
          rc_i = (-3.6318550637865524e-08_dp +  tli * 2.1740704135789128e-09_dp   +  (tli**2) * &
               & -8.5521429066506161e-12_dp + (tli**3) * -9.3538647454573390e-15_dp) + &
               & (2.1366936839394922e-08_dp +  tli * -2.4087168827395623e-10_dp +  (tli**2) * 8.7969869277074319e-13_dp + &
               & (tli**3) * -1.0294466881303291e-15_dp)* LOG(satratli)**(-2) * LOG(rhoali)**(-1) + &
               & (-7.7804007761164303e-10_dp +  tli * 1.0327058173517932e-11_dp +  (tli**2) * -4.2557697639692428e-14_dp + &
               & (tli**3) * 5.4082507061618662e-17_dp)* LOG(satratli)**(-2) + &
               & (3.2628927397420860e-12_dp +  tli * -7.6475692919751066e-14_dp +  (tli**2) * 4.1985816845259788e-16_dp + &
               & (tli**3) * -6.2281395889592719e-19_dp)* LOG(satratli)**(-2) * LOG(rhoali) + &
               & (2.0442205540818555e-09_dp +  tli * 4.0441858911249830e-08_dp +  (tli**2) * -3.3423487629482825e-10_dp + &
               & (tli**3) * 6.8000404742985678e-13_dp)* LOG(satratli)**(-1) * LOG(rhoali)**(-2) + &
               & (1.8381489183824627e-08_dp +  tli * -8.9853322951518919e-09_dp +  (tli**2) * 7.5888799566036185e-11_dp + &
               & (tli**3) * -1.5823457864755549e-13_dp)* LOG(satratli)**(-1) * LOG(rhoali)**(-1) + &
               & (1.1795760639695057e-07_dp +  tli * -8.1046722896375875e-10_dp +  (tli**2) * 9.1868604369041857e-14_dp + &
               & (tli**3) * 4.7882428237444610e-15_dp)* LOG(satratli)**(-1) + &
               & (-4.4028846582545952e-09_dp +  tli * 4.6541269232626618e-11_dp +  (tli**2) * -1.1939929984285194e-13_dp + &
               & (tli**3) * 2.3602037016614437e-17_dp)* LOG(satratli)**(-1) * LOG(rhoali) + &
               & (2.7885056884209128e-11_dp +  tli * -4.5167129624119121e-13_dp +  (tli**2) * 1.6558404997394422e-15_dp + &
               & (tli**3) * -1.2037336621218054e-18_dp)* LOG(satratli)**(-1) * LOG(rhoali)**2 + &
               & (-2.3719627171699983e-09_dp +  tli * -1.5260127909292053e-07_dp +  (tli**2) * 1.7177017944754134e-09_dp + &
               & (tli**3) * -4.7031737537526395e-12_dp)* LOG(rhoali)**(-2) + &
               & (-5.6946433724699646e-09_dp +  tli * 8.4629788237081735e-09_dp +  (tli**2) * -1.7674135187061521e-10_dp + &
               & (tli**3) * 6.6236547903091862e-13_dp)* LOG(rhoali)**(-1) + &
               & (-2.2808617930606012e-08_dp +  tli * 1.4773376696847775e-10_dp +  (tli**2) * -1.3076953119957355e-13_dp + &
               & (tli**3) * 2.3625301497914000e-16_dp)* LOG(rhoali) + &
               & (1.4014269939947841e-10_dp +  tli * -2.3675117757377632e-12_dp +  (tli**2) * 5.1514033966707879e-15_dp + &
               & (tli**3) * -4.8864233454747856e-18_dp)* LOG(rhoali)**2 + &
               & (6.5464943868885886e-11_dp +  tli * 1.6494354816942769e-08_dp +  (tli**2) * -1.7480097393483653e-10_dp + &
               & (tli**3) * 4.7460075628523984e-13_dp)* LOG(satratli)* LOG(rhoali)**(-2) + &
               & (8.4737893183927871e-09_dp +  tli * -6.0243327445597118e-09_dp +  (tli**2) * 5.8766070529814883e-11_dp + &
               & (tli**3) * -1.4926748560042018e-13_dp)* LOG(satratli)* LOG(rhoali)**(-1) + &
               & (1.0761964135701397e-07_dp +  tli * -1.0142496009071148e-09_dp +  (tli**2) * 2.1337312466519190e-12_dp + &
               & (tli**3) * 1.6376014957685404e-15_dp)* LOG(satratli) + &
               & (-3.5621571395968670e-09_dp +  tli * 4.1175339587760905e-11_dp +  (tli**2) * -1.3535372357998504e-13_dp + &
               & (tli**3) * 8.9334219536920720e-17_dp)* LOG(satratli)* LOG(rhoali) + &
               & (2.0700482083136289e-11_dp +  tli * -3.9238944562717421e-13_dp +  (tli**2) * 1.5850961422040196e-15_dp + &
               & (tli**3) * -1.5336775610911665e-18_dp)* LOG(satratli)* LOG(rhoali)**2 + &
               & (1.8524255464416206e-09_dp +  tli * -2.1959816152743264e-11_dp +  (tli**2) * -6.4478119501677012e-14_dp + &
               & (tli**3) * 5.5135243833766056e-16_dp)* LOG(satratli)**2 * LOG(rhoali)**(-1) + &
               & (1.9349488650922679e-09_dp +  tli * -2.2647295919976428e-11_dp +  (tli**2) * 9.2917479748268751e-14_dp + &
               & (tli**3) * -1.2741959892173170e-16_dp)* LOG(satratli)**2 + &
               & (2.1484978031650972e-11_dp +  tli * -9.3976642475838013e-14_dp +  (tli**2) * -4.8892738002751923e-16_dp + &
               & (tli**3) * 1.4676120441783832e-18_dp)* LOG(satratli)**2 * LOG(rhoali) + &
               & (6.7565715216420310e-13_dp +  tli * -3.5421162549480807e-15_dp +  (tli**2) * -3.4201196868693569e-18_dp + &
               & (tli**3) * 2.2260187650412392e-20_dp)* LOG(satratli)**3 * LOG(rhoali)
                      
          na_i=x_i*ntot_i
          if (na_i .lt. 1._dp) then
             !print *, 'Warning: number of acid molecules < 1 in nucleation regime, setting na_n=1'
             na_i=1.0_dp
          endif
       endif
      
       jnuc_i=jnuc_i1 
       ! Ion loss rate (1/s)
       xloss=csi+jnuc_i
       
       ! Recombination (here following Brasseur and Chatel, 1983)   
       recomb=6.0e-8_dp*sqrt(300._dp/tli)+6.0e-26_dp*airn*(300._dp/tli)**4
       
       ! Small ion concentration in air (1/cm3) (following Dunne et al., 2016)
       ! max function is to avoid n_i to go practically zero at very high J_ion 
       n_i=max(0.01_dp,(sqrt(xloss**2.0_dp+4.0_dp*recomb*ipr)-xloss)/(2.0_dp*recomb))
       
       ! Ion-induced nucleation rate
       ! Min function is to ensure that max function above does not cause J_ion to overshoot 
       jnuc_i=min(ipr,n_i*jnuc_i1)
       ! Set the ion-induced nucleation rate to 0.0 if less than 1.0e-7      
       if(jnuc_i.lt.1.e-7_dp) then
          jnuc_i=0.0_dp
       endif
  
    endif
  
  end subroutine binnuc_M18
  
end module nucleation