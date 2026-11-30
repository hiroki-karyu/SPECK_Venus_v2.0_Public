module vars

  use constants
  use params, only: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, alt, vol_h, vol_l, SCENARIO, read_profile
  use species, only: ig_H2SO4, ig_H2O, ig_S8

  implicit none

  private :: do_allocate
  public  :: init_vars, end_vars

  real(dp), allocatable, public     :: Temp(:), Pres(:), Cair(:), Keddy(:)
  real(dp), allocatable, public     :: wair(:)    !! vertical velocity of the air (m s-1, upward positive)
  !! prognostic
  real(dp), allocatable, public     :: Cgas(:,:)
  real(dp), allocatable, public     :: Caer(:,:,:)
  real(dp), allocatable, public     :: Ccond(:,:,:,:), Cdry(:,:,:,:)
  !! saturation state carried between steps
  real(dp), allocatable, public     :: Csat(:,:)     !! saturation concentration over the particles (Nspc,Nz)
  real(dp), allocatable, public     :: sulf_frac(:)  !! H2SO4 mole fraction of the solution (Nz)
  !! diagnostic
  real(dp), allocatable, public     :: vol_c(:,:,:), rho_p(:,:,:)
  !! work
  real(dp), public                  :: time

  character(512)  fn_Temp, fn_Pres, fn_Keddy, fn_wair

contains

  subroutine do_allocate()
  
    allocate(Temp(Nz), Pres(Nz), Cair(Nz), Keddy(Nz), wair(Nz))
    allocate(Cgas(Nspg,Nz))
    allocate(Caer(Nbin,Ntyp,Nz))
    allocate(Ccond(Nspc,Nbin,Ntyp,Nz))
    allocate(Cdry(Nspd,Nbin,Ntyp,Nz))
    allocate(vol_c(Nbin,Ntyp,Nz))
    allocate(rho_p(Nbin,Ntyp,Nz))
    allocate(Csat(Nspc,Nz), sulf_frac(Nz))

    Temp(:)       = 0.0_dp
    wair(:)       = 0.0_dp
    Cgas(:,:)     = 0.0_dp
    Caer(:,:,:)   = 0.0_dp
    Ccond(:,:,:,:) = 0.0_dp
    Cdry(:,:,:,:) = 0.0_dp
    vol_c(:,:,:)  = 0.0_dp
    rho_p(:,:,:)  = 0.0_dp
    Csat(:,:)     = 0.0_dp
    sulf_frac(:)  = 1.0_dp
  
  end subroutine do_allocate
  
  subroutine init_vars()
    implicit none
    real(dp)  K_max, K_mid, K_min
    real(dp)  z_mid_2, z_mid_3
    real(dp)  h_c_eddy, conv_amp 
    real(dp)  z_conv_top             !! top of the lower (K_min) region
    real(dp)  h_w_eddy_low, h_w_eddy_mid   !! width of the convective bump below/above z_conv_top
    real(dp), allocatable :: vmr_init(:)   !! initial volume mixing ratio of each gas
    integer   isp
    integer   iz, ityp
    integer   iu_nml
    namelist /vars/ fn_Temp, fn_Pres, K_max, K_mid, K_min,     &
    &               z_mid_2, z_mid_3,                          &
    &               h_c_eddy, conv_amp,                        &
    &               z_conv_top, h_w_eddy_low, h_w_eddy_mid,    &
    &               vmr_init, fn_Keddy, fn_wair

    call do_allocate()
    allocate(vmr_init(Nspg))

    time = 0.0_dp

    open(newunit=iu_nml, file = "config.nml", status='old')
    
    !! $$ default atmospheric settings
    fn_Temp = "./data/Venus/VIRA_Temp_40-100_45deg.dat"
    fn_Pres = "./data/Venus/VIRA_Pres_40-100_45deg.dat"
    !! optional profile files; empty = analytic Keddy below / no vertical wind
    fn_Keddy = ''
    fn_wair  = ''
    !! $$ default eddy diffusion settings 
    K_max    = 360.0_dp    !6.0_dp
    K_mid    = 2.0_dp
    K_min    = 10.0_dp   !1.0_dp
    z_mid_2  = 75.0e3_dp
    z_mid_3  = 90.0e3_dp
    h_c_eddy = 53.0e3_dp
    conv_amp = 1000.0_dp   !! 246.0_dp
    z_conv_top   = 55.0e3_dp
    h_w_eddy_low = 3.0e3_dp
    h_w_eddy_mid = 1.0e3_dp
    !! $$ default initial gas mixing ratios (1: H2SO4, 2: H2O, 3: S8)
    vmr_init(:) = 0.0_dp
    if (Nspg>=1) vmr_init(ig_H2SO4) = 4.0e-6_dp
    if (Nspg>=2) vmr_init(ig_H2O) = 3.0e-5_dp
    if (Nspg>=3) vmr_init(ig_S8) = 3.0e-5_dp/8.0_dp   !! S8 property

    read(iu_nml, nml=vars)
    close(iu_nml)

    call read_profile(fn_Temp, Nz, alt, Temp)
    call read_profile(fn_Pres, Nz, alt, Pres, logint=.true.)
    do iz=1,Nz
      Cair(iz) = Pres(iz) / Temp(iz) / C_kB
      do ityp=1,Ntyp
        vol_c(:,ityp,iz) = 0.5_dp*(vol_h(:)+vol_l(:))
      enddo
    enddo

    ! Default
    !   alt <  z_conv_top        : K_min + convective bump (width h_w_eddy_low)
    !   z_conv_top <= alt <= z_mid_2 : K_mid + convective bump (width h_w_eddy_mid)
    !   z_mid_2 < alt < z_mid_3  : exponential increase from K_mid to K_max
    !   alt >= z_mid_3           : K_max
    do iz=1,Nz
      if (alt(iz) < z_conv_top) then
        Keddy(iz) = K_min + conv_amp * exp( -(alt(iz) - h_c_eddy)**2.0_dp / h_w_eddy_low**2.0_dp)
      else if (alt(iz) <= z_mid_2) then
        Keddy(iz) = K_mid + conv_amp * exp( -(alt(iz) - h_c_eddy)**2.0_dp / h_w_eddy_mid**2.0_dp)
      else if (alt(iz) < z_mid_3) then
        Keddy(iz) = exp( log(K_max/K_mid) * (alt(iz) - z_mid_2) / (z_mid_3 - z_mid_2) + log(K_mid) )
      else
        Keddy(iz) = K_max
      end if
    enddo

    !! profiles from files replace the analytic ones
    if (len_trim(fn_Keddy) > 0) call read_profile(fn_Keddy, Nz, alt, Keddy, logint=.true.)
    if (len_trim(fn_wair) > 0)  call read_profile(fn_wair, Nz, alt, wair)

    !! ### CARMA settings
    !h_c_eddy = 54.0e3_dp
    !conv_amp = 50.0_dp
    !do iz=1,15
    !  Keddy(iz) = 10.0_dp + conv_amp * exp( -(alt(iz) - h_c_eddy)**2.0_dp / 3.0e3**2.0_dp)
    !enddo
    !do iz=16,Nz
    !  Keddy(iz) = 2.0_dp + conv_amp * exp( -(alt(iz) - h_c_eddy)**2.0_dp / 1.0e3**2.0_dp)
    !enddo

    do isp=1,Nspg
      Cgas(isp,:) = Cair(:)*vmr_init(isp)
    enddo
    deallocate(vmr_init)

    !! NoS8
    if (SCENARIO==3) then
      Cgas(ig_S8,:) = 0.0_dp
    end if
    
    rho_p(:,:,:) = C_rho_H2SO4

  end subroutine init_vars

  subroutine end_vars()
  
    deallocate(Temp, Pres, Cair, Keddy, wair)
    deallocate(Cgas)
    deallocate(Caer)
    deallocate(Ccond)
    deallocate(Cdry)
    deallocate(vol_c)
    deallocate(rho_p)
    deallocate(Csat, sulf_frac)
  
  end subroutine end_vars

end module vars