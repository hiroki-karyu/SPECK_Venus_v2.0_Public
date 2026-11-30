module bcond

  use constants
  use params, only: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, vol_h, vol_l, out_dir, SCENARIO, OFLAG
  use vars,   only: Cair
  use species, only: ig_H2SO4, ig_H2O, ig_S8, id_core, it_S8, mcond, rhocond, mdry, rhodry
  use particle, only: particle_density

  implicit none
  private :: do_allocate, set_lognormal
  public  :: init_bcond, set_bcond, msp_influx, end_bcond

  !cyclic, free, fixed
  character(len=10), allocatable, save :: lb_type_Cgas(:), lb_type_Caer(:,:),           &
  &                                       lb_type_Ccond(:,:,:), lb_type_Cdry(:,:,:)   
  real(dp), allocatable, save     :: lb_Cgas(:), lb_Caer(:,:), lb_Ccond(:,:,:), lb_Cdry(:,:,:)
  real(dp), allocatable, save     :: lb_gas_VMR(:)   !! gas mixing ratio at the lower boundary

contains

  subroutine set_bcond(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd,          &
    &                  Cgas, Caer, Ccond, Cdry)
    integer, intent(in)                                  :: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd
    real(dp), dimension(Nspg,Nz), intent(inout)          :: Cgas
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)     :: Caer
    real(dp), dimension(Nspc,Nbin,Ntyp,Nz), intent(inout):: Ccond
    real(dp), dimension(Nspd,Nbin,Ntyp,Nz), intent(inout):: Cdry
    integer  isp, ityp, ibin

    do isp=1,Nspg
      if (lb_type_Cgas(isp)=="fixed") Cgas(isp,1) = lb_Cgas(isp)
    enddo

    do ityp=1,Ntyp
      do ibin=1,Nbin
        if (lb_type_Caer(ibin,ityp)=="fixed") Caer(ibin,ityp,1) = lb_Caer(ibin,ityp)
      enddo
  
      do ibin=1,Nbin
        do isp=1,Nspc
          if (lb_type_Ccond(isp,ibin,ityp)=="fixed") Ccond(isp,ibin,ityp,1) = lb_Ccond(isp,ibin,ityp)
        enddo
        do isp=1,Nspd
          if (lb_type_Cdry(isp,ibin,ityp)=="fixed") Cdry(isp,ibin,ityp,1) = lb_Cdry(isp,ibin,ityp)
        enddo
      enddo
    enddo

  end subroutine set_bcond
  
  !! Influx of meteoric smoke particles (condensation nuclei) into the top level.
  !! MSP_flux (m-2 s-1) is the number flux of particles of volume vol_l(1). They are
  !! injected at the bin-centre volume (a particle sitting exactly on the bin
  !! edge would make the bin assignment depend on round-off), with the number
  !! scaled by vol_l/vol_MSP so that the mass flux is unchanged.
  subroutine msp_influx(Nz, Ntyp, Nbin, Nspc, Nspd, dtime, dz, MSP_flux, rho_p, Caer, Ccond, Cdry)
    integer, intent(in)                                   :: Nz, Ntyp, Nbin, Nspc, Nspd
    real(dp), intent(in)                                  :: dtime, dz, MSP_flux
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)      :: rho_p
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)      :: Caer
    real(dp), dimension(Nspc,Nbin,Ntyp,Nz), intent(in)    :: Ccond
    real(dp), dimension(Nspd,Nbin,Ntyp,Nz), intent(inout) :: Cdry
    real(dp), dimension(Nspc)  :: condfrac
    real(dp), dimension(Nspd)  :: dryfrac
    real(dp)  wtotal
    real(dp)  dC_MSP, vol_MSP
    integer   icn

    icn = 1
    vol_MSP = 0.5_dp*(vol_l(icn) + vol_h(icn))
    dC_MSP = MSP_flux / dz * dtime * vol_l(icn)/vol_MSP
    Caer(icn,it_S8,Nz) = Caer(icn,it_S8,Nz) + dC_MSP
    Cdry(id_core,icn,it_S8,Nz) = Cdry(id_core,icn,it_S8,Nz) + dC_MSP*rhodry(id_core)*vol_MSP/mdry(id_core)*C_NA
    call particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry,                          &
    &                     Ccond(:,icn,it_S8,Nz), Cdry(:,icn,it_S8,Nz),                      &
    &                     wtotal, condfrac, dryfrac, rho_p(icn,it_S8,Nz))

    if (OFLAG==1) then
      print*, "flux top:", dC_MSP*rhodry(id_core)*vol_MSP/mdry(id_core)*C_NA
    end if

  end subroutine msp_influx

  subroutine do_allocate()

    allocate(lb_Cgas(Nspg))
    allocate(lb_Caer(Nbin,Ntyp))
    allocate(lb_Ccond(Nspc,Nbin,Ntyp))
    allocate(lb_Cdry(Nspd,Nbin,Ntyp))
    allocate(lb_type_Cgas(Nspg))
    allocate(lb_type_Caer(Nbin,Ntyp))
    allocate(lb_type_Ccond(Nspc,Nbin,Ntyp))
    allocate(lb_type_Cdry(Nspd,Nbin,Ntyp))
    allocate(lb_gas_VMR(Nspg))

  end subroutine do_allocate

  subroutine init_bcond()
    implicit none
    real(dp)  bd_fac_S8
    integer   isp
    integer   iu_nml
    namelist /bcond/ bd_fac_S8, lb_gas_VMR

    call do_allocate()
    bd_fac_S8 = 1.0_dp
    !! default mixing ratios at the lower boundary (1: H2SO4, 2: H2O, 3: S8)
    lb_gas_VMR(:) = 0.0_dp
    if (Nspg>=1) lb_gas_VMR(ig_H2SO4) = 4.0e-6_dp
    if (Nspg>=2) lb_gas_VMR(ig_H2O) = 3.0e-5_dp
    if (Nspg>=3) lb_gas_VMR(ig_S8) = 3.8e-6_dp
    open(newunit=iu_nml, file = "config.nml", status='old')
    read(iu_nml, nml=bcond)
    close(iu_nml)

    !! boundary condition for gas
    lb_type_Cgas(:) = "fixed"
    do isp=1,Nspg
      lb_Cgas(isp) = Cair(1)*lb_gas_VMR(isp)
    enddo
    !! bd_fac_S8 scales the S8 boundary value
    if (Nspg>=3) lb_Cgas(ig_S8) = bd_fac_S8*Cair(1)*lb_gas_VMR(ig_S8)
    
    !! NoS8
    if (SCENARIO==3) then
      lb_Cgas(ig_S8) = 0.0_dp
    end if

    !! boundary condition for aerosol
    lb_type_Caer(:,:) = "free"
    lb_type_Cdry(:,:,:) = "free"
    lb_type_Ccond(:,:,:) = "free"
    lb_Caer(:,:)   = 0.0_dp
    lb_Ccond(:,:,:) = 0.0_dp
    lb_Cdry(:,:,:) = 0.0_dp

    !lb_type_Caer(:,1) = "fixed"
    !lb_type_Cdry(:,:,1) = "fixed"
    !lb_type_Ccond(:,:,1) = "fixed"
    !sigma0 = 1.57_dp ; N0 = 2.0e8_dp ; mu0 = 0.125e-6_dp
    !call set_lognormal(Nbin, vol_l, vol_h, sigma0, N0, mu0, lb_Caer(:,1))
    !do i=1,Nbin
    !  vol = 0.5_dp * (vol_h(i) + vol_l(i))
    !  lb_Cdry(1,i,1) = vol*lb_Caer(i,1)*C_rho_S/C_m_S/8.0_dp*C_NA
    !enddo
    !lb_Caer(:,1) = -1.0_dp
    !lb_Cdry(1,:,1) = -1.0_dp
    !lb_Ccond(:,:,:) = -1.0_dp

    !! No lower haze
    !! (currently has no effect: the fixed lower-haze boundary above is commented out,
    !!  so the aerosol lower boundary is already free with zero values in every scenario)
    if (SCENARIO==4) then
      lb_Caer(:,it_S8) = 0.0_dp
      lb_Cdry(id_core,:,it_S8) = 0.0_dp
    end if

  end subroutine init_bcond

  subroutine end_bcond()

    deallocate(lb_Cgas)
    deallocate(lb_Caer)
    deallocate(lb_Ccond)
    deallocate(lb_Cdry)
    deallocate(lb_type_Cgas, lb_type_Caer, lb_type_Ccond, lb_type_Cdry)
    deallocate(lb_gas_VMR)

  end subroutine end_bcond

  subroutine set_lognormal(Nbin,vol_l,vol_h,sigma0,N0,mu0,Caer)
    integer, intent(in)                      :: Nbin
    real(dp), dimension(Nbin), intent(in)    :: vol_l, vol_h
    real(dp), intent(in)                     :: sigma0, N0, mu0
    real(dp), dimension(Nbin), intent(inout) :: Caer
    !! internal
    real(dp)  rad, vol, rad_l, rad_h, logdrad
    integer   i

    do i=1,Nbin
      vol = 0.5_dp*(vol_l(i)+vol_h(i))
      rad = (3.0_dp*vol/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
      rad_l = (3.0_dp*vol_l(i)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
      rad_h = (3.0_dp*vol_h(i)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
      logdrad = log(rad_h/rad_l)
      Caer(i) = Caer(i) + N0/sqrt(2.0_dp*C_pi)/log(sigma0)*logdrad                 &
      &        * exp(-0.5_dp*(log(rad)-log(mu0))**2.0_dp/log(sigma0)**2.0_dp)
    enddo
    return

  end subroutine set_lognormal

end module bcond