module diffusion

  use constants
  use params, only: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, dz, dtime, M_air, grav
  use vars,   only: Temp, Pres, Keddy

  implicit none
  private :: do_allocate, set_diffusion_matrix, diffuse_column
  public  :: init_diffusion, diffusion_exe, end_diffusion
  real(dp), allocatable, save     :: Afac(:), Bfac(:), Cfac(:)

contains

  subroutine diffusion_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd,     &
    &                      Cgas, Caer, Ccond, Cdry)
    integer, intent(in)                                    :: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd
    real(dp), dimension(Nspg,Nz),intent(inout)             :: Cgas
    real(dp), dimension(Nbin,Ntyp,Nz),intent(inout)        :: Caer
    real(dp), dimension(Nspc,Nbin,Ntyp,Nz),intent(inout)   :: Ccond
    real(dp), dimension(Nspd,Nbin,Ntyp,Nz),intent(inout)   :: Cdry
    integer   isp, ibin, ityp

    !! every quantity is mixed with the same implicit operator (Afac, Bfac, Cfac)
    do isp=1,Nspg
      call diffuse_column(Nz, Afac, Bfac, Cfac, Cgas(isp,:))
    enddo
    do ityp=1,Ntyp
      do ibin=1,Nbin
        call diffuse_column(Nz, Afac, Bfac, Cfac, Caer(ibin,ityp,:))
        do isp=1,Nspc
          call diffuse_column(Nz, Afac, Bfac, Cfac, Ccond(isp,ibin,ityp,:))
        enddo
        do isp=1,Nspd
          call diffuse_column(Nz, Afac, Bfac, Cfac, Cdry(isp,ibin,ityp,:))
        enddo
      enddo
    enddo

  end subroutine diffusion_exe


  !! Solve the tridiagonal system A(iz)*u(iz-1) + B(iz)*u(iz) + C(iz)*u(iz+1) = u_old(iz)
  !! for one column (Thomas algorithm).
  subroutine diffuse_column(Nz, Afac, Bfac, Cfac, u)
    integer, intent(in)                    :: Nz
    real(dp), dimension(Nz), intent(in)    :: Afac, Bfac, Cfac
    real(dp), dimension(Nz), intent(inout) :: u
    real(dp), dimension(Nz)  :: alpha, gamma
    integer   iz

    !! decomposition
    gamma(1) = -Cfac(1)/Bfac(1)
    alpha(1) = u(1)/Bfac(1)
    do iz=2,Nz
      gamma(iz) = -Cfac(iz)/(Bfac(iz) + Afac(iz)*gamma(iz-1))
      alpha(iz) = (u(iz) - Afac(iz)*alpha(iz-1))        &
      &         / (Bfac(iz) + Afac(iz)*gamma(iz-1))
    enddo

    !! back substitution
    u(Nz) = alpha(Nz)
    do iz=Nz-1,1,-1
      u(iz) = alpha(iz) + gamma(iz)*u(iz+1)
    enddo

  end subroutine diffuse_column


  subroutine set_diffusion_matrix(Nz, Temp, Keddy, dz, dtime, Afac, Bfac, Cfac)
    integer, intent(in)                  :: Nz
    real(dp), intent(in)                 :: dz, dtime
    real(dp), dimension(Nz), intent(in)  :: Temp, Keddy
    real(dp), dimension(Nz), intent(out) :: Afac, Bfac, Cfac
    !! local
    real(dp)  K0, Ku, Kl, Kp, Km
    real(dp)  T0, Tu, Tl, Tp, Tm
    real(dp)  Hp, Hm, Zp, Zm
    integer   iz

    Afac(:) = 0.0_dp
    Bfac(:) = 0.0_dp
    Cfac(:) = 0.0_dp

    K0 = Keddy(1)
    Ku = Keddy(2)
    Kp = 0.5_dp*(K0+Ku)

    T0 = Temp(1)
    Tu = Temp(2)
    Tp = 0.5_dp*(T0+Tu)

    Hp = C_R * Tp / M_air / grav

    Zp = Kp * (1.0_dp/Hp + (Tu-T0) / Tp / dz)

    Afac(1) = 0.0_dp
    Bfac(1) = 1.0_dp - dtime * ( - Kp / dz / dz + 0.5_dp * Zp / dz )
    Cfac(1) = - dtime * (Kp / dz / dz + 0.5_dp * Zp / dz)

    do iz=2,Nz-1
  
      K0 = Keddy(iz)
      Ku = Keddy(iz+1)
      Kl = Keddy(iz-1)
      Kp = 0.5_dp*(K0+Ku)
      Km = 0.5_dp*(Kl+K0)
  
      T0 = Temp(iz)
      Tu = Temp(iz+1)
      Tl = Temp(iz-1)
      Tp = 0.5_dp*(T0+Tu)
      Tm = 0.5_dp*(Tl+T0)
  
      Hp = C_R * Tp / M_air / grav
      Hm = C_R * Tm / M_air / grav
  
      Zp = Kp * (1.0_dp/Hp + (Tu-T0) / Tp / dz)
      Zm = Km * (1.0_dp/Hm + (T0-Tl) / Tm / dz)

      Afac(iz) = - dtime * (Km / dz / dz - 0.5_dp * Zm / dz)
      Bfac(iz) = 1.0_dp - dtime *( - Kp / dz / dz + 0.5_dp * Zp / dz     &
      &    - Km / dz / dz - 0.5_dp * Zm / dz )
      Cfac(iz) = - dtime * (Kp / dz / dz + 0.5_dp * Zp / dz)

    enddo

    K0 = Keddy(Nz)
    Kl = Keddy(Nz-1)
    Km = 0.5_dp*(Kl+K0)

    T0 = Temp(Nz)
    Tl = Temp(Nz-1)
    Tm = 0.5_dp*(Tl+T0)

    Hm = C_R * Tm / M_air / grav

    Zm = Km * (1.0_dp/Hm + (T0-Tl) / Tm / dz)

    Afac(Nz) = - dtime *(Km / dz / dz - 0.5_dp * Zm / dz)
    Bfac(Nz) = 1.0_dp - dtime *( - Km / dz / dz - 0.5_dp * Zm / dz )
    Cfac(Nz) = 0.0_dp

  end subroutine set_diffusion_matrix


  subroutine do_allocate()

    allocate(Afac(Nz), Bfac(Nz), Cfac(Nz))

  end subroutine do_allocate


  subroutine init_diffusion()

    call do_allocate()
    call set_diffusion_matrix(Nz, Temp, Keddy, dz, dtime, Afac, Bfac, Cfac)

  end subroutine init_diffusion

  
  subroutine end_diffusion()

    deallocate(Afac, Bfac, Cfac)

  end subroutine end_diffusion


end module diffusion