module advection
  use constants
  use params, only: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd,           &
  &                 dz, dtime, out_dir, rad, M_air,             &
  &                 grav, air_viscosity, OFLAG
  use vars,   only: Temp, Pres, Keddy, Cair, wair
  use bcond,  only: lb_type_Cgas, lb_type_Caer, lb_type_Cdry, lb_type_Ccond,     &
                    lb_Cgas, lb_Caer, lb_Cdry, lb_Ccond

  implicit none

  private
  public :: init_advection, advection_exe, end_advection

  real(dp), allocatable, save :: wsed(:,:,:)
  real(dp), save              :: t_sed_update, itv_sed_update
  logical, save               :: first_call

contains

  subroutine advection_exe(Nz, Ntyp, Nbin, Nspg, Nspc, Nspd, time, dtime, dz, rho_p,      &
    &                          Cgas, Caer, Ccond, Cdry)
    integer, intent(in)                                    :: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd
    real(dp), intent(in)                                   :: time, dtime, dz
    real(dp), dimension(Nbin,Ntyp,Nz), intent(in)          :: rho_p
    real(dp), dimension(Nspg,Nz), intent(inout)            :: Cgas
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)       :: Caer
    real(dp), dimension(Nspc,Nbin,Ntyp,Nz),intent(inout)   :: Ccond
    real(dp), dimension(Nspd,Nbin,Ntyp,Nz),intent(inout)   :: Cdry
    
    ! -- Local variables --
    character(len=10) :: upper_bc_type  !cyclic, free, fixed
    real(dp), dimension(Nz)   :: wnet
    real(dp), dimension(0:Nz) :: c_face
    real(dp) :: ub_val                  ! value above the top level for a "fixed" upper boundary
    real(dp) :: conservation_error
    integer  :: ityp, ibin, ispg, ispw, ispd
    integer, parameter :: flux_check = 0   ! 1: print the conservation error on output steps

    if (first_call) then
      t_sed_update = time
      first_call   = .false.
    end if
    if (time>=t_sed_update) then
      call set_sed_velocity(Nz, Ntyp, Nbin, rad, rho_p, wsed)
      t_sed_update = time + itv_sed_update
    end if

    upper_bc_type = "free"
    ub_val = 0.0_dp

    !!########## gas number density: carried by the air velocity ##########
    call set_face_velocity(Nz, wair, c_face)
    do ispg=1,Nspg
      call advect_column(Nz, dtime, dz, c_face, lb_type_Cgas(ispg), upper_bc_type,          &
      &                  lb_Cgas(ispg), ub_val, Cgas(ispg,:), conservation_error)
      if (OFLAG==1 .and. flux_check==1) then
        print*, "ispg:", ispg
        print*, "Conservation Error:      ", conservation_error
      endif
    enddo

    !!########## aerosol: sedimentation + air velocity ##########
    !! number and every component of a bin move with the same velocity
    do ityp=1,Ntyp
      do ibin=1,Nbin
        wnet(:) = wsed(ibin,ityp,:) + wair(:)
        call set_face_velocity(Nz, wnet, c_face)

        !! number density
        call advect_column(Nz, dtime, dz, c_face, lb_type_Caer(ibin,ityp), upper_bc_type,   &
        &                  lb_Caer(ibin,ityp), ub_val, Caer(ibin,ityp,:), conservation_error)
        if (OFLAG==1 .and. flux_check==1) then
          print*, "ityp, ibin:", ityp, ibin
          print*, "Conservation Error:      ", conservation_error
        endif

        !! condensed components
        do ispw=1,Nspc
          call advect_column(Nz, dtime, dz, c_face, lb_type_Ccond(ispw,ibin,ityp), upper_bc_type,   &
          &                  lb_Ccond(ispw,ibin,ityp), ub_val, Ccond(ispw,ibin,ityp,:), conservation_error)
          if (OFLAG==1 .and. flux_check==1) then
            print*, "ityp, ibin, ispw:", ityp, ibin, ispw
            print*, "Conservation Error:      ", conservation_error
          endif
        enddo

        !! dry components
        do ispd=1,Nspd
          call advect_column(Nz, dtime, dz, c_face, lb_type_Cdry(ispd,ibin,ityp), upper_bc_type,   &
          &                  lb_Cdry(ispd,ibin,ityp), ub_val, Cdry(ispd,ibin,ityp,:), conservation_error)
          if (OFLAG==1 .and. flux_check==1) then
            print*, "ityp, ibin, ispd:", ityp, ibin, ispd
            print*, "Conservation Error:      ", conservation_error
          endif
        enddo
      enddo
    enddo

  end subroutine advection_exe

  !! Velocity at the cell faces (0:Nz) from the velocity at the levels.
  subroutine set_face_velocity(Nz, w, c_face)
    integer, intent(in)                    :: Nz
    real(dp), dimension(Nz), intent(in)    :: w
    real(dp), dimension(0:Nz), intent(out) :: c_face
    integer :: i

    do i=1,Nz-1
      c_face(i) = 0.5_dp * (w(i) + w(i+1))
    enddo
    c_face(0)  = w(1)
    c_face(Nz) = w(Nz)

  end subroutine set_face_velocity

  !! One implicit (backward Euler) first-order upwind advection step of one
  !! column quantity u with the face velocities c_face.
  !!   lower_bc_type/upper_bc_type : "free", "fixed" or "cyclic"
  !!   lb_val/ub_val               : value outside the domain for a "fixed" boundary
  !!   conservation_error          : relative mismatch between the change of the
  !!                                 column integral and the boundary fluxes
  subroutine advect_column(Nz, dtime, dz, c_face, lower_bc_type, upper_bc_type,      &
    &                      lb_val, ub_val, u, conservation_error)
    integer, intent(in)                     :: Nz
    real(dp), intent(in)                    :: dtime, dz
    real(dp), dimension(0:Nz), intent(in)   :: c_face
    character(len=*), intent(in)            :: lower_bc_type, upper_bc_type
    real(dp), intent(in)                    :: lb_val, ub_val
    real(dp), dimension(Nz), intent(inout)  :: u
    real(dp), intent(out)                   :: conservation_error
    real(dp), dimension(Nz) :: u_initial, u_final
    real(dp), dimension(Nz) :: sub, main, sup, rhs
    real(dp) :: c_iph, c_imh
    real(dp) :: c_plus_iph, c_minus_iph, c_plus_imh, c_minus_imh
    real(dp) :: sum_initial, sum_final
    real(dp) :: total_mass_change, net_flux_over_time
    real(dp) :: flux_lower, flux_upper
    integer  :: i

    u_initial(:) = u(:)
    u_final(:)   = u(:)

    ! --- Initial values for conservation check ---
    sum_initial = sum(u_initial) * dz
    net_flux_over_time = 0.0_dp

    ! Assemble the tridiagonal system
    do i = 1, Nz
        c_iph = c_face(i)
        c_imh = c_face(i-1)
        c_plus_iph  = max(c_iph, 0.0_dp); c_minus_iph = min(c_iph, 0.0_dp)
        c_plus_imh  = max(c_imh, 0.0_dp); c_minus_imh = min(c_imh, 0.0_dp)

        sub(i)  = -(dtime / dz) * c_plus_imh
        sup(i)  =  (dtime / dz) * c_minus_iph
        main(i) = 1.0_dp + (dtime / dz) * (c_plus_iph - c_minus_imh)
        rhs(i)  = u_final(i)
    end do

    ! --- Apply lower boundary condition ---
    select case (trim(lower_bc_type))
        case ("cyclic")
        case ("free")
          main(1) = main(1) + sub(1)
        case ("fixed")
          rhs(1) = rhs(1) - sub(1) * lb_val
          sub(1) = 0.0_dp
        case default
          write(6,*) "Error: Unknown lower BC"
          stop 1
    end select
    ! --- Apply upper boundary condition ---
    select case (trim(upper_bc_type))
        case ("cyclic")
        case ("free")
          sup(Nz) = 0.0_dp
        case ("fixed")
          rhs(Nz) = rhs(Nz) - sup(Nz) * ub_val
          sup(Nz) = 0.0_dp
        case default
          write(6,*) "Error: Unknown upper BC"
          stop 1
    end select

    ! --- Solve the linear system ---
    call solve_linear_system(Nz, sub, main, sup, rhs, u_final, trim(lower_bc_type))

    ! --- Boundary fluxes and conservation check ---
    call get_boundary_fluxes(Nz, u_final, c_face, lower_bc_type, upper_bc_type,              &
    &                        lb_val, ub_val, flux_lower, flux_upper)
    net_flux_over_time = net_flux_over_time + (flux_lower - flux_upper) * dtime
    sum_final = sum(u_final) * dz
    total_mass_change = sum_final - sum_initial
    if (sum_initial > 1.0e-12_dp) then
      conservation_error = abs(total_mass_change - net_flux_over_time) / abs(sum_initial)
    else
      conservation_error = 0.0_dp
    endif

    u(:) = u_final(:)

  end subroutine advect_column

  subroutine set_sed_velocity(Nz, Ntyp, Nbin, rad, rho_p, wsed)
    integer, intent(in)                               :: Nz, Ntyp, Nbin
    real(dp), dimension(Nbin), intent(in)             :: rad
    real(dp), dimension(Nbin,Ntyp,Nz), intent(in)     :: rho_p
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)  :: wsed
    !! local
    real(dp)  rho_a, v_a, lambda_a, Kn, G_i, w_sed_stokes, ita_air
    integer   iz, ityp, ibin

    do iz=1,Nz
      ita_air  = air_viscosity(Temp(iz))
      rho_a    = M_air * Cair(iz) / C_NA
      v_a      = (8.0_dp * C_kB * Temp(iz) / C_pi / M_air * C_NA)**(0.5_dp)
      lambda_a = 2.0_dp * ita_air / rho_a / v_a
      do ityp=1,Ntyp
        do ibin=1,Nbin
          Kn  = lambda_a / rad(ibin) 
          G_i = 1.0_dp + Kn * (1.249_dp + 0.42_dp * exp(-0.87_dp / Kn) )
          w_sed_stokes = 2.0_dp * rho_p(ibin,ityp,iz) * grav * rad(ibin)**2.0_dp    &
          &              / ita_air / 9.0_dp
          wsed(ibin,ityp,iz) = - w_sed_stokes * G_i
        enddo
      enddo
    enddo

  end subroutine set_sed_velocity

  subroutine do_allocate()
    allocate(wsed(Nbin,Ntyp,Nz))
  end subroutine do_allocate


  subroutine init_advection()
    !! the air velocity wair is owned by vars (zero unless fn_wair is given in &vars)
    call do_allocate()
    t_sed_update   = 0.0_dp
    first_call     = .true.
    itv_sed_update = 1.0e5_dp
  end subroutine init_advection

  subroutine end_advection()
    deallocate(wsed)
  end subroutine end_advection

    ! =========================================================================
    subroutine get_boundary_fluxes(n, u, c, lower_bc, upper_bc, u_ghost_lower, u_ghost_upper, flux_low, flux_up)
        integer, intent(in) :: n
        real(dp), intent(in) :: u(n), c(0:n), u_ghost_lower, u_ghost_upper
        character(len=*), intent(in) :: lower_bc, upper_bc
        real(dp), intent(out) :: flux_low, flux_up

        real(dp) :: u_ghost_low, u_ghost_up

        ! Determine ghost cell values based on BCs
        select case(trim(lower_bc))
            case("cyclic")
              u_ghost_low = u(n)
            case("free")
              u_ghost_low = u(1)
            case("fixed")
              u_ghost_low = u_ghost_lower
        end select
        select case(trim(upper_bc))
            case("cyclic")
              u_ghost_up = u(1)
            case("free")
              u_ghost_up = 0.0_dp !u(n)
            case("fixed")
              u_ghost_up = u_ghost_upper
        end select

        ! Flux at lower boundary (face 0)
        flux_low = max(c(0), 0.0_dp) * u_ghost_low + min(c(0), 0.0_dp) * u(1)
        ! Flux at upper boundary (face n)
        flux_up  = max(c(n), 0.0_dp) * u(n) + min(c(n), 0.0_dp) * u_ghost_up
    end subroutine get_boundary_fluxes

    ! =========================================================================
    subroutine solve_linear_system(n, a, b, c, r, x, bc_type)
        integer, intent(in) :: n
        real(dp), intent(inout) :: a(n), b(n), c(n), r(n)
        real(dp), intent(out) :: x(n)
        character(len=*), intent(in) :: bc_type

        if (bc_type == "cyclic") then
            call solve_cyclic_tridiagonal(n, a, b, c, r, x)
        else
            call thomas_algorithm(n, a, b, c, r, x)
        end if
    end subroutine solve_linear_system

    ! =========================================================================
    subroutine solve_cyclic_tridiagonal(n, a, b, c, r, x)
        integer, intent(in) :: n
        real(dp), intent(in) :: a(n), b(n), c(n), r(n)
        real(dp), intent(out) :: x(n)
        real(dp) :: alpha, beta, det_M
        real(dp), dimension(n) :: y, z1, zn, u1, un, a_T, b_T, c_T, r_T
        real(dp), dimension(2,2) :: M, M_inv
        real(dp), dimension(2) :: v_y, M_inv_v_y

        alpha = a(1); beta  = c(n)
        a_T = a; b_T = b; c_T = c; r_T = r
        a_T(1) = 0.0_dp; c_T(n) = 0.0_dp
        call thomas_algorithm(n, a_T, b_T, c_T, r_T, y)
        u1 = 0.0_dp; un = 0.0_dp; u1(1) = 1.0_dp; un(n) = 1.0_dp
        a_T = a; b_T = b; c_T = c; a_T(1) = 0.0_dp; c_T(n) = 0.0_dp
        call thomas_algorithm(n, a_T, b_T, c_T, u1, z1)
        a_T = a; b_T = b; c_T = c; a_T(1) = 0.0_dp; c_T(n) = 0.0_dp
        call thomas_algorithm(n, a_T, b_T, c_T, un, zn)
        M(1,1) = 1.0_dp + alpha * z1(n); M(1,2) = beta * zn(n)
        M(2,1) = alpha * z1(1); M(2,2) = 1.0_dp + beta * zn(1)
        det_M = M(1,1)*M(2,2) - M(1,2)*M(2,1)
        if (abs(det_M) < 1.0e-12_dp) then
          write(6,*) "ERROR: Cyclic TDMA 2x2 matrix is singular."
          stop 1
        end if
        M_inv(1,1) =  M(2,2) / det_M; M_inv(1,2) = -M(1,2) / det_M
        M_inv(2,1) = -M(2,1) / det_M; M_inv(2,2) =  M(1,1) / det_M
        v_y(1) = y(n); v_y(2) = y(1)
        M_inv_v_y = matmul(M_inv, v_y)
        x = y - alpha * z1 * M_inv_v_y(1) - beta * zn * M_inv_v_y(2)
    end subroutine solve_cyclic_tridiagonal

    ! =========================================================================
    subroutine thomas_algorithm(n, a, b, c, d, x)
        integer, intent(in) :: n
        real(dp), intent(inout) :: a(n), b(n), c(n), d(n)
        real(dp), intent(out) :: x(n)
        integer :: i
        real(dp) :: m
        do i = 2, n
          m = a(i) / b(i-1)
          b(i) = b(i) - m * c(i-1)
          d(i) = d(i) - m * d(i-1)
        end do
        x(n) = d(n) / b(n)
        do i = n - 1, 1, -1
          x(i) = (d(i) - c(i) * x(i+1)) / b(i)
        end do
    end subroutine thomas_algorithm

end module advection