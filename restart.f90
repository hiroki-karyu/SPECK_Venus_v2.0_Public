module restart

  use params,          only: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd
  use constants,       only: dp, C_pi
  use vars,            only: Cgas, Caer, Ccond, Cdry, vol_c, rho_p, Csat, sulf_frac, time
  implicit none
  public  :: init_restart

contains

  subroutine init_restart()
    integer        ityp, ibin, iz, ios
    real(dp)       dummy
    integer        rst_flag
    integer        rst_keep_time   !! 1: continue the model time of the restart source (default 0: start from 0)
    integer        ir_Cgas, ir_Caer, ir_Ccond, ir_Cdry, ir_Csat, ir_radc, ir_rhop, ir
    real(dp)       rad_c
    logical        ex_rad, ex_rho, ex
    character(512)  rst_dir
    integer   iu_nml
    namelist /restart/ rst_flag, rst_dir, rst_keep_time

    rst_flag = 0
    rst_keep_time = 0
    rst_dir  = "./data/rst/rst1E9s/"
    open(newunit=iu_nml, file = "config.nml", status='old')
    read(iu_nml, nml=restart)
    close(iu_nml)

    if (rst_flag==1) then
      open(newunit=ir_Cgas, file=trim(rst_dir)//'rst_Cgas.dat', status='old')
      open(newunit=ir_Caer, file=trim(rst_dir)//'rst_Caer.dat', status='old')
      !! condensed species: rst_Ccond.dat (rst_Cwet.dat in restart files of older versions)
      inquire(file=trim(rst_dir)//'rst_Ccond.dat', exist=ex)
      if (ex) then
        open(newunit=ir_Ccond, file=trim(rst_dir)//'rst_Ccond.dat', status='old')
      else
        open(newunit=ir_Ccond, file=trim(rst_dir)//'rst_Cwet.dat', status='old')
      end if
      open(newunit=ir_Cdry, file=trim(rst_dir)//'rst_Cdry.dat', status='old')
      open(newunit=ir_Csat, file=trim(rst_dir)//'rst_Csat.dat', status='old')
      do iz=1,Nz
        read(ir_Cgas,*) Cgas(:,iz)
        do ityp=1,Ntyp
          do ibin=1,Nbin
            read(ir_Caer,*) Caer(ibin,ityp,iz)
            read(ir_Ccond,*) Ccond(:,ibin,ityp,iz)
            read(ir_Cdry,*) Cdry(:,ibin,ityp,iz)
          enddo
        enddo
        read(ir_Csat,*) Csat(:,iz)
      enddo
      !! Nothing may be left: a longer file was written with another Nz, Ntyp or Nbin
      !! (a shorter one already stops at the reads above).
      read(ir_Caer,*,iostat=ios) dummy
      if (ios == 0) then
        write(6,*) "Error: rst_Caer.dat in ", trim(rst_dir), " has more than Nz*Ntyp*Nbin values;"
        write(6,*) "       Nz, Ntyp and Nbin must be those of the run that wrote the restart files"
        stop 1
      end if
      close(ir_Cgas)
      close(ir_Caer)
      close(ir_Ccond)
      close(ir_Cdry)
      close(ir_Csat)

      !! particle volume and density (absent in restart files written by older versions;
      !! condensation_exe re-diagnoses both at the first step anyway)
      inquire(file=trim(rst_dir)//'rst_rad_c.dat', exist=ex_rad)
      inquire(file=trim(rst_dir)//'rst_rho_p.dat', exist=ex_rho)
      if (ex_rad .and. ex_rho) then
        open(newunit=ir_radc, file=trim(rst_dir)//'rst_rad_c.dat', status='old')
        open(newunit=ir_rhop, file=trim(rst_dir)//'rst_rho_p.dat', status='old')
        do iz=1,Nz
          do ityp=1,Ntyp
            do ibin=1,Nbin
              read(ir_radc,*) rad_c
              read(ir_rhop,*) rho_p(ibin,ityp,iz)
              vol_c(ibin,ityp,iz) = 4.0_dp/3.0_dp*C_pi*rad_c**3
            enddo
          enddo
        enddo
        close(ir_radc)
        close(ir_rhop)
      end if

      !! H2SO4 mole fraction of the solution (absent in older restart files: stays at 1
      !! and is re-diagnosed during the first step)
      inquire(file=trim(rst_dir)//'rst_sulf_frac.dat', exist=ex)
      if (ex) then
        open(newunit=ir, file=trim(rst_dir)//'rst_sulf_frac.dat', status='old')
        do iz=1,Nz
          read(ir,*) sulf_frac(iz)
        enddo
        close(ir)
      end if

      !! model time
      if (rst_keep_time==1) then
        inquire(file=trim(rst_dir)//'rst_time.dat', exist=ex)
        if (.not. ex) then
          write(6,*) "Error: rst_keep_time = 1 but rst_time.dat is not in ", trim(rst_dir)
          stop 1
        end if
        open(newunit=ir, file=trim(rst_dir)//'rst_time.dat', status='old')
        read(ir,*) time
        close(ir)
      end if
    end if

  end subroutine init_restart

end module restart