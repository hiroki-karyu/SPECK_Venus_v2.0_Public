module particle

  !! Diagnosis of the properties of the particles in one size bin
  !! (bulk density and mean volume) from the number and composition.
  !! Pure routines on plain arrays/scalars: no module state, no I/O.

  use constants, only: dp, C_NA

  implicit none
  private
  public :: particle_density, particle_volume, particle_clamp_to_bin

contains

  !! Total mass concentration, mass fractions and bulk density of one bin.
  !!   Ccond, Cdry : molecule number concentration of each species in the bin (m-3)
  !!   wtotal     : total mass concentration of the bin (kg m-3)
  !! An empty bin (wtotal <= 0) gets equal fractions, i.e. the mean density of all species.
  subroutine particle_density(Nspc, Nspd, mcond, mdry, rhocond, rhodry, Ccond, Cdry,      &
    &                         wtotal, condfrac, dryfrac, rho_p)
    integer, intent(in)                    :: Nspc, Nspd
    real(dp), dimension(Nspc), intent(in)  :: mcond, rhocond, Ccond
    real(dp), dimension(Nspd), intent(in)  :: mdry, rhodry, Cdry
    real(dp), intent(out)                  :: wtotal
    real(dp), dimension(Nspc), intent(out) :: condfrac
    real(dp), dimension(Nspd), intent(out) :: dryfrac
    real(dp), intent(out)                  :: rho_p

    wtotal = SUM(mcond(:)*Ccond(:))/C_NA + SUM(mdry(:)*Cdry(:))/C_NA
    if (wtotal>0.0_dp) then
      condfrac(:) = mcond(:)*Ccond(:)/C_NA/wtotal
      dryfrac(:) = mdry(:)*Cdry(:)/C_NA/wtotal
    else
      condfrac(:) = 1.0_dp/dble(Nspc+Nspd)
      dryfrac(:) = 1.0_dp/dble(Nspc+Nspd)
    end if
    rho_p = SUM(condfrac(:)*rhocond(:)) + SUM(dryfrac(:)*rhodry(:))
    if (rho_p<=0.0_dp) rho_p = 1800.0_dp  !! fractions can be zero because of low value

  end subroutine particle_density

  !! Mean particle volume of one bin, vol_c = wtotal/(Caer*rho_p).
  !! Mass without number (e.g. after an underflow of Caer) gets its number
  !! rebuilt at the bin-centre volume; an empty bin gets the bin-centre volume.
  subroutine particle_volume(wtotal, rho_p, vol_l, vol_h, Caer, vol_c)
    real(dp), intent(in)    :: wtotal, rho_p
    real(dp), intent(in)    :: vol_l, vol_h   !! lower/upper volume edge of the bin
    real(dp), intent(inout) :: Caer
    real(dp), intent(out)   :: vol_c

    if (wtotal>0.0_dp .and. Caer<=0.0_dp) then
      Caer = wtotal/rho_p/(0.5_dp*(vol_h + vol_l))
    end if
    if (wtotal>0.0_dp .and. Caer>0.0_dp) then
      vol_c = wtotal/Caer/rho_p
    else
      vol_c = 0.5_dp*(vol_h + vol_l)
    end if

  end subroutine particle_volume

  !! Force the mean volume into the bin (call after particle_volume, once the
  !! particles have been moved to their bins): the number is adjusted so that
  !! the mass is kept. A bin without mass gets zero number.
  subroutine particle_clamp_to_bin(wtotal, rho_p, vol_l, vol_h, Caer, vol_c)
    real(dp), intent(in)    :: wtotal, rho_p
    real(dp), intent(in)    :: vol_l, vol_h
    real(dp), intent(inout) :: Caer, vol_c

    if (wtotal>0.0_dp .and. Caer>0.0_dp) then
      if (vol_c>vol_h) then
        vol_c = 0.999999999_dp*vol_h
        Caer  = wtotal/rho_p/vol_c
      else if (vol_c<vol_l) then
        vol_c = 1.000000001_dp*vol_l
        Caer  = wtotal/rho_p/vol_c
      end if
    else
      Caer = 0.0_dp
    end if

  end subroutine particle_clamp_to_bin

end module particle
