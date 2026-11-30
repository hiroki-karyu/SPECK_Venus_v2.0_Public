module params

  use constants
  implicit none

  private :: do_allocate, set_planet_params, count_columns
  public  :: init_params, end_params, air_viscosity, air_thermal_cond, read_profile, set_bins
  integer(sp), public  :: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd
  integer(sp), public  :: OFLAG, SCENARIO
  real(dp), public     :: dz, zmin, rmin, Vrat
  real(dp), public     :: dtime, sim_time, intv
  !! planet / background atmosphere (&planet)
  real(dp), public     :: grav        !! gravitational acceleration (m s-2)
  real(dp), public     :: M_air       !! mean molar mass of the atmosphere (kg mol-1)
  real(dp), public     :: ita_air     !! dynamic viscosity (Pa s); reference value at ita_T0 if ita_model = 1
  integer(sp), public  :: ita_model   !! 0: constant viscosity, 1: Sutherland's law
  real(dp), public     :: ita_T0      !! reference temperature of Sutherland's law (K)
  real(dp), public     :: ita_S       !! Sutherland constant (K)
  real(dp), public     :: kappa_air   !! thermal conductivity (W m-1 K-1); reference value at kappa_T0 if kappa_model = 1
  integer(sp), public  :: kappa_model !! 0: constant thermal conductivity, 1: power law in temperature
  real(dp), public     :: kappa_T0    !! reference temperature of the power law (K)
  real(dp), public     :: kappa_n     !! exponent of the power law
  real(dp), public     :: cp_air      !! specific heat at constant pressure (J kg-1 K-1)
  real(dp), allocatable, public  :: alt(:), rad(:)
  real(dp), allocatable, public  :: vol_l(:), vol_h(:)
  character(512), public :: out_dir

contains
  
  subroutine init_params()
    implicit none
    real(dp)  vmin
    integer   iz
    integer   iu_nml
    namelist /params/ Nz, Ntyp, Nbin, Nspg, Nspc, Nspd,         &
    &                 dz, zmin, rmin, Vrat,               &
    &                 dtime, sim_time, intv, out_dir,     &
    &                 SCENARIO

    open(newunit=iu_nml, file = "config.nml", status='old')
    !! default
    Nz = 61
    Ntyp = 1
    Nbin = 45
    Nspg = 2
    Nspc = 2
    Nspd = 1
    dz   = 1.0e3_dp
    zmin = 40.0e3_dp
    Vrat = 2.0_dp
    dtime = 10.0_dp
    sim_time = 1.0e3_dp
    intv = 10.0_dp
    out_dir = './output/'
    SCENARIO = 1
    OFLAG = 0
    read(iu_nml, nml=params)
    close(iu_nml)

    call set_planet_params()
    call do_allocate()

    alt(1)=zmin
    do iz=2,Nz
      alt(iz) = alt(iz-1) + dz
    enddo

    vmin=4.0_dp/3.0_dp*C_pi*rmin**3.0_dp
    call set_bins(Nbin, vmin, Vrat, vol_l, vol_h, rad)
      

  end subroutine init_params


  subroutine set_bins(Nbin, vmin, Vrat, vol_l, vol_h, rad)
    integer, intent(in)                    :: Nbin
    real(dp), intent(in)                   :: vmin, Vrat
    real(dp), dimension(Nbin), intent(out) :: vol_l, vol_h, rad
    !! internal
    integer   ibin 

    do ibin=1,Nbin
      if (ibin==1) then
        vol_l(ibin) = vmin
      else
        vol_l(ibin) = vol_h(ibin-1)
      end if
      vol_h(ibin) = Vrat*vol_l(ibin)
      rad(ibin) = (3.0_dp*0.5_dp*(vol_l(ibin)+vol_h(ibin))/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
    enddo
    return

  end subroutine set_bins


  !! Planet and background-atmosphere constants from the optional &planet group.
  !! Without the group the Venus values are used.
  subroutine set_planet_params()
    integer  ios
    integer   iu_nml
    namelist /planet/ grav, M_air, ita_air, ita_model, ita_T0, ita_S,      &
    &                 kappa_air, kappa_model, kappa_T0, kappa_n, cp_air

    !! default: Venus, CO2 atmosphere, constant viscosity
    grav      = C_grav_Venus
    M_air     = 43.44e-3_dp   !! Seiff (1985)
    ita_air   = C_ita_CO2
    ita_model = 0
    ita_T0    = 273.0_dp      !! Sutherland parameters for CO2; with them use ita_air = 1.37e-5
    ita_S     = 222.0_dp
    !! CO2 near 300 K. Only used when latent_heat_flag = 1 (&microphysics).
    kappa_air   = 1.68e-2_dp
    kappa_model = 0
    kappa_T0    = 300.0_dp
    kappa_n     = 1.4_dp
    cp_air      = 850.0_dp

    open(newunit=iu_nml, file = "config.nml", status='old')
    read(iu_nml, nml=planet, iostat=ios)
    close(iu_nml)
    if (ios /= 0 .and. .not. is_iostat_end(ios)) then
      write(6,*) "Error: cannot read the &planet group in config.nml"
      stop 1
    end if
    if (ita_model /= 0 .and. ita_model /= 1) then
      write(6,*) "Error: ita_model must be 0 (constant) or 1 (Sutherland)"
      stop 1
    end if
    if (kappa_model /= 0 .and. kappa_model /= 1) then
      write(6,*) "Error: kappa_model must be 0 (constant) or 1 (power law)"
      stop 1
    end if
    if (kappa_air <= 0.0_dp .or. cp_air <= 0.0_dp) then
      write(6,*) "Error: kappa_air and cp_air must be positive. kappa_air, cp_air =", kappa_air, cp_air
      stop 1
    end if

  end subroutine set_planet_params


  !! Dynamic viscosity of the atmosphere at temperature Temp (Pa s).
  function air_viscosity(Temp) result(ita)
    real(dp), intent(in) :: Temp
    real(dp)  ita

    if (ita_model == 1) then
      ita = ita_air*(Temp/ita_T0)**1.5_dp*(ita_T0 + ita_S)/(Temp + ita_S)
    else
      ita = ita_air
    end if

  end function air_viscosity


  !! Thermal conductivity of the atmosphere at temperature Temp (W m-1 K-1).
  function air_thermal_cond(Temp) result(kappa)
    real(dp), intent(in) :: Temp
    real(dp)  kappa

    if (kappa_model == 1) then
      kappa = kappa_air*(Temp/kappa_T0)**kappa_n
    else
      kappa = kappa_air
    end if

  end function air_thermal_cond


  !! Read a vertical profile onto the model levels.
  !!   one column  : values on the model levels, bottom to top (Nz lines)
  !!   two columns : altitude (km) and value, ascending in altitude; the profile is
  !!                 interpolated to the model levels (linear, or linear in log if
  !!                 logint is .true.), which must lie inside the range of the file
  !! Lines starting with '#' or '!' are skipped.
  subroutine read_profile(fn, Nz, alt, prof, logint)
    character(*), intent(in)              :: fn
    integer, intent(in)                   :: Nz
    real(dp), dimension(Nz), intent(in)   :: alt      !! model levels (m)
    real(dp), dimension(Nz), intent(out)  :: prof
    logical, intent(in), optional         :: logint
    integer, parameter  :: Nmax = 100000
    real(dp), allocatable :: z_in(:), v_in(:)
    character(512)  line
    real(dp)  z, v, t, tol
    integer   iu, ios, ncol, n, iz, k
    logical   uselog

    uselog = .false.
    if (present(logint)) uselog = logint

    if (len_trim(fn) == 0) then
      write(6,*) "Error: a profile file name is empty"
      stop 1
    end if
    open(newunit=iu, file=trim(fn), status='old', iostat=ios)
    if (ios /= 0) then
      write(6,*) "Error: cannot open profile file ", trim(fn)
      stop 1
    end if

    allocate(z_in(Nmax), v_in(Nmax))
    n = 0
    ncol = 0
    do
      read(iu,'(A)',iostat=ios) line
      if (ios /= 0) exit
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#' .or. line(1:1) == '!') cycle
      if (ncol == 0) ncol = count_columns(line)
      if (n == Nmax) then
        write(6,*) "Error: too many lines in ", trim(fn)
        stop 1
      end if
      n = n + 1
      if (ncol >= 2) then
        read(line,*,iostat=ios) z, v
        z_in(n) = z*1.0e3_dp
      else
        read(line,*,iostat=ios) v
      end if
      if (ios /= 0) then
        write(6,*) "Error: cannot read line", n, "of ", trim(fn)
        stop 1
      end if
      v_in(n) = v
    enddo
    close(iu)

    if (ncol < 2) then
      !! values given on the model levels
      if (n < Nz) then
        write(6,*) "Error: ", trim(fn), " has", n, "values but Nz =", Nz
        stop 1
      end if
      if (n > Nz) then
        write(6,*) "Warning: ", trim(fn), " has", n, "values but Nz =", Nz,      &
        &          "; only the first Nz are used (give altitude in a first column to interpolate)"
      end if
      prof(:) = v_in(1:Nz)
    else
      if (n < 2) then
        write(6,*) "Error: ", trim(fn), " needs at least two altitude levels"
        stop 1
      end if
      do k=2,n
        if (z_in(k) <= z_in(k-1)) then
          write(6,*) "Error: altitude must increase in ", trim(fn)
          stop 1
        end if
      enddo
      tol = 1.0e-6_dp*(z_in(n) - z_in(1))
      do iz=1,Nz
        if (alt(iz) < z_in(1) - tol .or. alt(iz) > z_in(n) + tol) then
          write(6,*) "Error: model level", alt(iz)*1.0e-3_dp, "km is outside the range of ", trim(fn)
          stop 1
        end if
        !! interval k..k+1 with z_in(k) <= alt < z_in(k+1); a level on a node gets the node value
        k = 1
        do while (k < n-1 .and. alt(iz) >= z_in(k+1))
          k = k + 1
        enddo
        if (alt(iz) >= z_in(n)) then
          prof(iz) = v_in(n)
        else if (alt(iz) <= z_in(k)) then
          prof(iz) = v_in(k)
        else
          t = (alt(iz) - z_in(k))/(z_in(k+1) - z_in(k))
          if (uselog .and. v_in(k) > 0.0_dp .and. v_in(k+1) > 0.0_dp) then
            prof(iz) = exp(log(v_in(k)) + t*(log(v_in(k+1)) - log(v_in(k))))
          else
            prof(iz) = v_in(k) + t*(v_in(k+1) - v_in(k))
          end if
        end if
      enddo
    end if
    deallocate(z_in, v_in)

  end subroutine read_profile


  !! number of blank/tab/comma separated items in a line
  function count_columns(line) result(ncol)
    character(*), intent(in) :: line
    integer  ncol, i
    logical  insep, sep

    ncol = 0
    insep = .true.
    do i=1,len_trim(line)
      sep = (line(i:i) == ' ' .or. line(i:i) == achar(9) .or. line(i:i) == ',')
      if (insep .and. .not. sep) ncol = ncol + 1
      insep = sep
    enddo

  end function count_columns


  subroutine do_allocate()

    allocate(alt(Nz), rad(Nbin))
    allocate(vol_l(Nbin), vol_h(Nbin))

  end subroutine do_allocate

  subroutine end_params()

    deallocate(alt, rad)
    deallocate(vol_l, vol_h)

  end subroutine end_params

end module params
