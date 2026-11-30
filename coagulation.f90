module coagulation

  use constants
  use params,     only: Nz, Ntyp, Nbin, vol_h, vol_l, dtime, M_air, grav, air_viscosity
  use species,    only: rhocond, ic_H2SO4, ic_S8, it_S8, it_SA, it_mix

  implicit none
  private :: do_allocate, coagulation_multi, calc_partition_fac
  public  :: init_coagulation, coagulation_exe, end_coagulation
  public  :: set_partition_table, f_tab, ii_lo, ii_hi, set_kernel   !! exposed for the unit tests
  !! Bulk density of each particle type used for the coagulation kernel (kg m-3):
  !! sulfur for it_S8, sulfuric acid for it_SA and it_mix.
  real(dp), allocatable, save     :: rho_coag(:)
  real(dp), allocatable, save     :: P_mtx(:,:), L_mtx(:,:)
  real(dp), allocatable, save     :: Q_AB(:,:)
  real(dp), save                  :: t_coagulation, dtime_coag   !! t_coagulation: model time up to which coagulation is done
  logical, save                   :: first_call
  !! Partition table: f_tab(ii,jj,kk) is the volume fraction of a particle made of
  !! bins ii and jj that goes to bin kk. It depends on the bin grid only and is
  !! non-zero for few (ii,jj): ii_lo(jj,kk)..ii_hi(jj,kk) is the range of ii with
  !! a non-zero value (empty range if ii_hi < ii_lo).
  real(dp), allocatable, save     :: f_tab(:,:,:)
  integer, allocatable, save      :: ii_lo(:,:), ii_hi(:,:)
  integer  CoagFlag
contains
  
  subroutine coagulation_exe(Nz, Ntyp, Nbin, Nspc, Nspd, time, dtime,                &
    &                        Temp, Pres, Caer, Ccond, Cdry)
    integer, intent(in)                                   :: Nz, Ntyp, Nbin, Nspc, Nspd
    real(dp), intent(in)                                  :: time, dtime
    real(dp), dimension(Nz), intent(in)                   :: Temp, Pres
    real(dp), dimension(Nbin,Ntyp,Nz), intent(inout)      :: Caer
    real(dp), dimension(Nspc,Nbin,Ntyp,Nz), intent(inout) :: Ccond
    real(dp), dimension(Nspd,Nbin,Ntyp,Nz), intent(inout) :: Cdry
    !! internal
    real(dp), dimension(Nbin,Nbin,Ntyp,Ntyp)         :: kernel
    real(dp), dimension(Nbin)                        :: vol
    real(dp)  dt_elapsed
    integer   iz

    !! the timer starts from the model time of the first call (non-zero when the
    !! time of a restart source is continued)
    if (first_call) then
      t_coagulation   = time
      first_call      = .false.
    end if

    !! representative volume of each bin (the partition table is built for it)
    vol(:) = 0.5_dp*(vol_h(:) + vol_l(:))

    !! coagulate over the time elapsed since the last coagulation step, so that the
    !! integrated time stays equal to the model time for any dtime
    dt_elapsed = time + dtime - t_coagulation
    if (dt_elapsed >= dtime_coag*(1.0_dp - 1.0e-10_dp)) then
      do iz=1,Nz
        !! The kernel is rebuilt from the current temperature and pressure every
        !! time, so that it follows a changing atmosphere (e.g. when coupled to
        !! a radiation model). It does not depend on the particle state.
        call set_kernel(Nbin, Ntyp, Temp(iz), Pres(iz), M_air, air_viscosity(Temp(iz)), grav,      &
        &               vol, rho_coag, kernel)
        call coagulation_multi(Ntyp, Nbin, Nspd, Nspc, dt_elapsed, vol,           &
        &                      kernel, Caer(:,:,iz), Cdry(:,:,:,iz), Ccond(:,:,:,iz))
      enddo
      t_coagulation = time + dtime
    end if

  end subroutine

  !! Semi-implicit coagulation of one level over dtime.
  !!   vol : representative (bin-centre) particle volume of each bin, common to all
  !!         types; the partition table f_tab is built for these volumes
  subroutine coagulation_multi(Ntyp, Nbin, Nspd, Nspc, dtime, vol, Kernel, Caer, Cdry, Ccond)
    integer, intent(in)                                 :: Ntyp, Nbin, Nspd, Nspc
    real(dp), intent(in)                                :: dtime
    real(dp), dimension(Nbin), intent(in)               :: vol
    real(dp), dimension(Nbin,Nbin,Ntyp,Ntyp), intent(in) :: Kernel   !! (bin, bin, type, type)
    real(dp), dimension(Nbin,Ntyp), intent(inout)       :: Caer
    real(dp), dimension(Nspd,Nbin,Ntyp), intent(inout)  :: Cdry
    real(dp), dimension(Nspc,Nbin,Ntyp), intent(inout)  :: Ccond
    !internal
    real(dp), dimension(Nbin,Ntyp)        :: N_old
    real(dp), dimension(Nspd)             :: Cdry_old
    real(dp), dimension(Nspc)             :: Ccond_old
    real(dp), dimension(Nspd)             :: sigma1dry, sigma2dry, sigma3dry
    real(dp), dimension(Nspd)             :: T1dry, T2dry
    real(dp), dimension(Nspc)             :: sigma1cond, sigma2cond, sigma3cond
    real(dp), dimension(Nspc)             :: T1cond, T2cond
    real(dp)  sigma1, sigma2, sigma3
    real(dp)  T1, T2, T3
    real(dp)  vol_sum_old, vol_sum_new
    real(dp)  f_part
    integer   ii, jj, kk, ll, mm, nn
  
    sigma1    = 0.0_dp
    sigma1dry = 0.0_dp
    sigma1cond = 0.0_dp
    N_old(:,:) = Caer(:,:)
  
    do nn=1,Ntyp
      do kk=1,Nbin
        T1 = 0.0_dp
        T2 = 0.0_dp
        T3 = 0.0_dp
        T1dry(:) = 0.0_dp
        T2dry(:) = 0.0_dp      
        T1cond(:) = 0.0_dp
        T2cond(:) = 0.0_dp

        vol_sum_old = vol(kk) * Caer(kk,nn)
        vol_sum_new = 0.0_dp
        Cdry_old(:) = Cdry(:,kk,nn)
        Ccond_old(:) = Ccond(:,kk,nn)
  
        do mm=1,Ntyp
          sigma2 = 0.0_dp
          sigma3 = 0.0_dp
          sigma2dry(:) = 0.0_dp
          sigma3dry(:) = 0.0_dp
          sigma2cond(:) = 0.0_dp
          sigma3cond(:) = 0.0_dp
      
          if (kk /= 1 .and. P_mtx(mm,nn) == 1.0_dp) then 
            do jj=1,kk
              !! only the pairs (ii,jj) whose sum falls next to bin kk contribute
              if (ii_lo(jj,kk) > min(ii_hi(jj,kk),kk-1)) cycle
              sigma1 = 0.0_dp
              sigma1dry(:) = 0.0_dp
              sigma1cond(:) = 0.0_dp
              do ii=ii_lo(jj,kk),min(ii_hi(jj,kk),kk-1)
                f_part = f_tab(ii,jj,kk)
                sigma1 = sigma1 + f_part * Kernel(ii,jj,nn,mm)   &
                &        * vol(ii) * Caer(ii,nn)
                sigma1dry(:) = sigma1dry(:) + f_part * Kernel(ii,jj,nn,mm)   &
                &            * Cdry(:,ii,nn)
                sigma1cond(:) = sigma1cond(:) + f_part * Kernel(ii,jj,nn,mm)   &
                &            * Ccond(:,ii,nn)
              enddo
              sigma2 = sigma2 + N_old(jj,mm)*sigma1
              sigma2dry(:) = sigma2dry(:) + N_old(jj,mm)*sigma1dry(:)
              sigma2cond(:) = sigma2cond(:) + N_old(jj,mm)*sigma1cond(:)
            enddo
          else
            sigma2 = 0.0_dp
            sigma2dry(:) = 0.0_dp
            sigma2cond(:) = 0.0_dp
          end if

          T1 = T1 + sigma2
          T1dry(:) = T1dry(:) + sigma2dry(:)
          T1cond(:) = T1cond(:) + sigma2cond(:)

          sigma2 = 0.0_dp
          sigma2dry(:) = 0.0_dp
          sigma2cond(:) = 0.0_dp
          if (nn==it_mix) then
            do ll=1,Ntyp
              if (Q_AB(ll,mm)==1.0_dp) then
                do jj=1,kk
                  if (ii_lo(jj,kk) > min(ii_hi(jj,kk),kk)) cycle
                  sigma1 = 0.0_dp
                  sigma1dry(:) = 0.0_dp
                  sigma1cond(:) = 0.0_dp
                  do ii=ii_lo(jj,kk),min(ii_hi(jj,kk),kk)
                    f_part = f_tab(ii,jj,kk)
                    sigma1 = sigma1 + f_part * Kernel(ii,jj,ll,mm)   &
                    &        * vol(ii) * Caer(ii,ll)
                    sigma1dry(:) = sigma1dry(:) + f_part * Kernel(ii,jj,ll,mm)   &
                    &        * Cdry(:,ii,ll)
                    sigma1cond(:) = sigma1cond(:) + f_part * Kernel(ii,jj,ll,mm)   &
                    &        * Ccond(:,ii,ll)
                  enddo
                  sigma2 = sigma2 + N_old(jj,mm)*sigma1
                  sigma2dry(:) = sigma2dry(:) + N_old(jj,mm)*sigma1dry(:)
                  sigma2cond(:) = sigma2cond(:) + N_old(jj,mm)*sigma1cond(:)
                enddo
              end if
            enddo
          end if

          T2 = T2 + sigma2
          T2dry(:) = T2dry(:) + sigma2dry(:)
          T2cond(:) = T2cond(:) + sigma2cond(:)
      
          !if (mm==nn) then
          if (L_mtx(mm,nn)>=0.0_dp) then
            do jj=1,Nbin
              f_part = f_tab(kk,jj,kk)
              sigma3 = sigma3 + ((1.0_dp - L_mtx(mm,nn))*(1.0_dp - f_part) + L_mtx(mm,nn))    &
              &        * Kernel(kk,jj,nn,mm) * N_old(jj,mm)
            enddo
          end if
          !end if

          T3 = T3 + sigma3

        enddo

        !print*, "type", nn, "bin:", kk
        !print*, T1, T2, T3
    
        vol_sum_new = (vol_sum_old + dtime * (T1 + T2))   &
        &          / (1.0_dp + T3 * dtime)
        Caer(kk,nn) = vol_sum_new / vol(kk)
        Cdry(:,kk,nn) = (Cdry_old(:) + dtime * (T1dry(:) + T2dry(:)))   &
        &          / (1.0_dp + T3 * dtime)
        Ccond(:,kk,nn) = (Ccond_old(:) + dtime * (T1cond(:) + T2cond(:)))   &
        &          / (1.0_dp + T3 * dtime)
    
      enddo
    enddo
  
  end subroutine coagulation_multi

  subroutine set_partition_table(Nbin, vol)
    integer, intent(in)                   :: Nbin
    real(dp), dimension(Nbin), intent(in) :: vol
    real(dp)  v1, v2, v3, V_ij
    integer   ii, jj, kk

    if (.not. allocated(f_tab)) allocate(f_tab(Nbin,Nbin,Nbin), ii_lo(Nbin,Nbin), ii_hi(Nbin,Nbin))

    do kk=1,Nbin
      v1 = 0.0_dp
      v3 = 0.0_dp
      if (kk > 1)    v1 = vol(kk-1)
      v2 = vol(kk)
      if (kk < Nbin) v3 = vol(kk+1)
      do jj=1,Nbin
        ii_lo(jj,kk) = 1
        ii_hi(jj,kk) = 0
        do ii=1,Nbin
          V_ij = vol(ii) + vol(jj)
          call calc_partition_fac(V_ij, v1, v2, v3, kk, Nbin, f_tab(ii,jj,kk))
          if (f_tab(ii,jj,kk) /= 0.0_dp) then
            if (ii_hi(jj,kk) == 0) ii_lo(jj,kk) = ii
            ii_hi(jj,kk) = ii
          end if
        enddo
      enddo
    enddo

  end subroutine set_partition_table

  subroutine calc_partition_fac(V_ij, v1, v2, v3, kk, Nbin, f_part)
    real(dp), intent(in)  :: V_ij, v1, v2, v3
    real(dp), intent(out) :: f_part
    integer, intent(in) :: kk, Nbin

    if (v2 <= V_ij .and. V_ij < v3 .and. kk < Nbin) then
        f_part = ((v3 - V_ij) / (v3 - v2)) * v2 / V_ij
    else if (v1 < V_ij .and. V_ij < v2 .and. kk > 1) then
        f_part = 1.0_dp - ((v2 - V_ij) / (v2 - v1)) * v1 / V_ij
    else if (v2 <= V_ij .and. kk == Nbin) then
        f_part = 1.0_dp
    else
        f_part = 0.0_dp
    end if

  end subroutine calc_partition_fac

  !! Coagulation kernel (m3 s-1) between a particle of bin i, type a and a
  !! particle of bin j, type b: kernel(i,j,a,b) = Brownian (Fuchs) + gravitational
  !! collection. Particles have the bin-centre volume vol(i) and the bulk density
  !! rho_typ of their type, so the kernel depends on temperature and pressure only.
  subroutine set_kernel(Nbin, Ntyp, Temp, Pres, m_a, ita_a, grav, vol, rho_typ, kernel)
    integer, intent(in)                                   :: Nbin, Ntyp
    real(dp), intent(in)                                  :: Temp, Pres
    real(dp), intent(in)                                  :: m_a      !! molar mass of air (kg mol-1)
    real(dp), intent(in)                                  :: ita_a    !! viscosity of air (Pa s)
    real(dp), intent(in)                                  :: grav     !! gravity (m s-2)
    real(dp), dimension(Nbin), intent(in)                 :: vol      !! particle volume of each bin (m3)
    real(dp), dimension(Ntyp), intent(in)                 :: rho_typ  !! particle density of each type (kg m-3)
    real(dp), dimension(Nbin,Nbin,Ntyp,Ntyp), intent(out) :: kernel
    ! internal
    real(dp), dimension(Nbin)       :: rad     !! particle radius
    real(dp), dimension(Nbin)       :: Dpar    !! particle diffusion coefficient
    real(dp), dimension(Nbin,Ntyp)  :: vp      !! thermal speed of a particle
    real(dp), dimension(Nbin,Ntyp)  :: delta   !! mean distance from the centre of a sphere reached by particles
    real(dp), dimension(Nbin,Ntyp)  :: Vf      !! fall speed
    real(dp)  lambda_a                  !! mean free path of air
    real(dp)  v_a                       !! thermal speed of an air molecule
    real(dp)  rho_a                     !! air density
    real(dp)  Kn, G                     !! Knudsen number, Cunningham slip-flow correction
    real(dp)  lambdap                   !! particle mean free path
    real(dp)  r_sum, D_sum, p, E_coll
    real(dp)  alpha, beta, gamma
    integer   i, j, a, b

    rho_a    = m_a * Pres / Temp / C_R
    v_a      = sqrt(8.0_dp * C_kB * Temp / C_pi / m_a * C_NA)
    lambda_a = 2.0_dp * ita_a / rho_a / v_a

    !! properties of a single particle
    do i=1,Nbin
      rad(i) = (3.0_dp*vol(i)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
      Kn     = lambda_a / rad(i)
      G      = 1.0_dp + Kn * (1.249_dp + 0.42_dp * exp(-0.87_dp / Kn))
      Dpar(i)  = C_kB * Temp * G / 6.0_dp / C_pi / rad(i) / ita_a
      do a=1,Ntyp
        vp(i,a)    = sqrt(8.0_dp * C_kB * Temp / C_pi / vol(i) / rho_typ(a))
        lambdap    = 8.0_dp * Dpar(i) / C_pi / vp(i,a)
        delta(i,a) = ( ( 2.0_dp*rad(i) + lambdap )**3 - ( 4.0_dp*rad(i)**2 + lambdap**2 )**1.5_dp )  &
        &          / (6.0_dp*rad(i)*lambdap) - 2.0_dp*rad(i)
        Vf(i,a)    = 2.0_dp * rho_typ(a) * grav * rad(i)**2 / ita_a / 9.0_dp * G
      enddo
    enddo

    !! pairs
    do b=1,Ntyp
      do a=1,Ntyp
        do j=1,Nbin
          do i=1,Nbin
            r_sum = rad(i) + rad(j)
            D_sum = Dpar(i) + Dpar(j)
            !! Brownian coagulation (Fuchs interpolation)
            alpha = 4.0_dp * C_pi * r_sum * D_sum
            beta  = r_sum / (r_sum + sqrt(delta(i,a)**2 + delta(j,b)**2))
            gamma = 4.0_dp * D_sum / (r_sum * sqrt(vp(i,a)**2 + vp(j,b)**2))
            !! gravitational collection, Pruppacher & Klett (11-85)
            p = min(rad(i), rad(j)) / max(rad(i), rad(j))
            E_coll = p**2 / (2.0_dp*(1.0_dp+p)**2)
            kernel(i,j,a,b) = alpha / (beta + gamma)      &
            &               + E_coll*C_pi*r_sum**2*ABS(Vf(i,a) - Vf(j,b))
          enddo
        enddo
      enddo
    enddo

  end subroutine set_kernel

  subroutine init_coagulation()
    !! dtime_coag: coagulation time step (s)
    integer   iu_nml
    namelist /coagulation/ CoagFlag, dtime_coag

    call do_allocate()
    call set_partition_table(Nbin, 0.5_dp*(vol_h(:) + vol_l(:)))
    !! particle density of each type for the kernel
    rho_coag(:)      = rhocond(ic_H2SO4)
    rho_coag(it_S8)  = rhocond(ic_S8)
    rho_coag(it_SA)  = rhocond(ic_H2SO4)
    rho_coag(it_mix) = rhocond(ic_H2SO4)
    t_coagulation     = 0.0_dp
    first_call        = .true.
    dtime_coag        = 1.0e3_dp

    open(newunit=iu_nml, file = "config.nml", status='old')
    CoagFlag = 1
    read(iu_nml, nml=coagulation)
    close(iu_nml)

    if (dtime_coag<dtime) dtime_coag = dtime
    print*, "coagulation time step", dtime_coag

    !! Rows/columns of the matrices follow the particle types of species.f90:
    !! 1 = it_S8, 2 = it_SA, 3 = it_mix (the matrices assume Ntyp = 3).
    !#### coagulation array example ####
    !     N   N
    ! M (   |   )
    ! M (   |   )
    !
    ! P_mtx: if M + N = N -> 1
    !        others -> 0
    ! L_mtx: if M + N = N -> 0
    !        others -> 1
    !        no heterocoagulation -> -1
    ! Q_mtx: if M + N = I -> 1
    !
    !###################################

    if (CoagFlag==1) then
      P_mtx(1,:) = (/ 1.0_dp, 0.0_dp, 1.0_dp /)
      P_mtx(2,:) = (/ 0.0_dp, 1.0_dp, 1.0_dp /)
      P_mtx(3,:) = (/ 0.0_dp, 0.0_dp, 1.0_dp /)
      
      L_mtx(1,:) = (/ 0.0_dp, 1.0_dp, 0.0_dp /)
      L_mtx(2,:) = (/ 1.0_dp, 0.0_dp, 0.0_dp /)
      L_mtx(3,:) = (/ 1.0_dp, 1.0_dp, 0.0_dp /)
      
      Q_AB(1,:) = (/ 0.0_dp, 1.0_dp, 1.0_dp /)
      Q_AB(2,:) = (/ 1.0_dp, 0.0_dp, 1.0_dp /)
      Q_AB(3,:) = (/ 0.0_dp, 0.0_dp, 0.0_dp /)
    else if (CoagFlag==0) then
    ! ### no heterocoagulation
      P_mtx(1,:) = (/ 1.0_dp, 0.0_dp, 0.0_dp /)
      P_mtx(2,:) = (/ 0.0_dp, 1.0_dp, 0.0_dp /)
      P_mtx(3,:) = (/ 0.0_dp, 0.0_dp, 1.0_dp /)
      
      L_mtx(1,:) = (/ 0.0_dp,  -1.0_dp, -1.0_dp /)
      L_mtx(2,:) = (/ -1.0_dp, 0.0_dp,  -1.0_dp /)
      L_mtx(3,:) = (/ -1.0_dp, -1.0_dp, 0.0_dp /)
      
      Q_AB(1,:) = (/ 0.0_dp, 0.0_dp, 0.0_dp /)
      Q_AB(2,:) = (/ 0.0_dp, 0.0_dp, 0.0_dp /)
      Q_AB(3,:) = (/ 0.0_dp, 0.0_dp, 0.0_dp /)
    else
      write(6,*) "Error: CoagFlag must be 0 (no heterocoagulation) or 1. CoagFlag =", CoagFlag
      stop 1
    end if

  end subroutine init_coagulation

  subroutine do_allocate()

    allocate(rho_coag(Ntyp))
    allocate(P_mtx(Ntyp,Ntyp),L_mtx(Ntyp,Ntyp))
    allocate(Q_AB(Ntyp,Ntyp))

  end subroutine do_allocate

  subroutine end_coagulation()

    deallocate(rho_coag)
    deallocate(P_mtx,L_mtx)
    deallocate(Q_AB)
    deallocate(f_tab, ii_lo, ii_hi)

  end subroutine end_coagulation

end module coagulation