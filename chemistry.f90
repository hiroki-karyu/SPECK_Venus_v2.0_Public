module chemistry

  use constants
  use params,       only: Nz, alt, SCENARIO, read_profile
  use species,      only: ig_H2SO4, ig_H2O, ig_S8

  implicit none
  private :: do_allocate
  public  :: init_chemistry, chemistry_exe, end_chemistry
  real(dp), allocatable, public     :: Sulf_prod_rate(:)
  real(dp)  :: lat_prod
  real(dp)  :: S8_prod_fac   !! S atoms going to S8 per H2SO4 molecule produced
  character(512)  fn_Sulf_prod_rate

contains

  subroutine chemistry_exe(Nz, Nspg, dtime, Cgas)
    integer, intent(in)                              :: Nz, Nspg
    real(dp), intent(in)                             :: dtime
    real(dp), dimension(Nspg,Nz), intent(inout)      :: Cgas

    Cgas(ig_H2SO4,:) = Cgas(ig_H2SO4,:) + dtime*Sulf_prod_rate(:)
    Cgas(ig_H2O,:) = Cgas(ig_H2O,:) - dtime*Sulf_prod_rate(:)
    Cgas(ig_S8,:) = Cgas(ig_S8,:) + S8_prod_fac*dtime*Sulf_prod_rate(:)/8.0_dp  !! S8 property

    !! NoS8
    if (SCENARIO==3) then
      Cgas(ig_S8,:) =  0.0_dp
    end if
    
  end subroutine

  subroutine init_chemistry()
    real(dp)  lat_fac
    integer   iu_nml
    namelist /chemistry/ fn_Sulf_prod_rate, lat_prod, S8_prod_fac

    call do_allocate()

    open(newunit=iu_nml, file = "config.nml", status='old')
    !! default
    fn_Sulf_prod_rate = "./data/Venus/Sulf_prod_rate_nom.dat"
    lat_prod = 45.0_dp
    S8_prod_fac = 0.5_dp
    read(iu_nml, nml=chemistry)
    close(iu_nml)

    call read_profile(fn_Sulf_prod_rate, Nz, alt, Sulf_prod_rate)

    lat_fac = COS(lat_prod/360.0_dp*2.0_dp*C_pi)/COS(C_pi/3.0_dp)
    print*, "lat_fac", lat_fac
    Sulf_prod_rate(:) = lat_fac*Sulf_prod_rate(:)

    !! ### CARMA settings
!    Phi_H2SO4 = 6.0e15_dp
!    h_c       = 61.0e3_dp     !61.0e3_dp
!    h_w       = 2.0e3_dp * (1/log(4.0_dp))**0.5_dp     !1.0e3_dp * (1/log(4.0_dp))**0.5_dp
!    lat_fac   = 1.0_dp
!
!    do iz=1,Nz
!      f_G = exp( - ( ( alt(iz) - h_c)   &
!      &                   / h_w )**2.0_dp / 2.0_dp ) &
!      &        / h_w / (2.0_dp * C_pi)**0.5
!      Sulf_prod_rate(iz) = lat_fac*f_G*Phi_H2SO4
!    enddo

  end subroutine init_chemistry

  subroutine do_allocate()

    allocate(Sulf_prod_rate(Nz))

  end subroutine do_allocate

  subroutine end_chemistry()

    deallocate(Sulf_prod_rate)

  end subroutine end_chemistry

end module chemistry