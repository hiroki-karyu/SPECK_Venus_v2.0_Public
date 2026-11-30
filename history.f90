module history

  use constants
  use params,       only: Nz, Ntyp, Nbin, Nspg, Nspc, Nspd,               &
  &                       dz, alt, Vrat, vol_h, vol_l,              &
  &                       dtime, sim_time, intv, out_dir
  use vars,         only: Temp, Pres, Keddy, time, vol_c, rho_p, Cgas, Caer, Ccond, Cdry, Csat, sulf_frac

  implicit none

  private
  public  :: hist_in, hist_out, hist_end

  !! units of the history files kept open during the run
  integer, save :: iu_time, iu_Cgas, iu_Caer, iu_Ccond, iu_Cdry, iu_radc, iu_Csat

contains

  subroutine hist_in()
    real(dp)  rad_l(Nbin), rad_c(Nbin), rad_h(Nbin)
    integer   iz, ibin
    integer   iu, iu_T, iu_P, iu_K
    open(newunit=iu, file=trim(out_dir)//'params.dat', status='unknown')
    write(iu,*) Nz, "#Nz" 
    write(iu,*) Ntyp, "#Ntyp" 
    write(iu,*) Nbin, "#Nbin"
    write(iu,*) Nspg, "#Nspg"
    write(iu,*) Nspc, "#Nspc"
    write(iu,*) Nspd, "#Nspd"     
    write(iu,*) dz, "#dz"
    write(iu,*) Vrat, "#Vrat"
    write(iu,*) dtime, "#dtime"
    write(iu,*) sim_time, "#sim_time"
    write(iu,*) intv, "#intv"
    close(iu)

    open(newunit=iu, file=trim(out_dir)//'alt.dat', status='unknown')
    do iz=1,Nz
      write(iu,*) alt(iz)
    enddo
    close(iu)

    open(newunit=iu, file=trim(out_dir)//'rad.dat', status='unknown')
    rad_l(:) = (3.0_dp*vol_l(:)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
    rad_h(:) = (3.0_dp*vol_h(:)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
    rad_c(:) = (3.0_dp*0.5_dp*(vol_l(:)+vol_h(:))/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
    do ibin=1,Nbin
      write(iu,*) rad_l(ibin)*1.0e6_dp, rad_c(ibin)*1.0e6_dp, rad_h(ibin)*1.0e6_dp
    enddo
    close(iu)

    open(newunit=iu, file=trim(out_dir)//'Cair.dat', status='unknown')

    do iz=1,Nz
      write(iu,*) Pres(iz)/Temp(iz)/C_kB
    enddo
    close(iu)

    open(newunit=iu_T, file=trim(out_dir)//'Temp.dat', status='unknown')
    open(newunit=iu_P, file=trim(out_dir)//'Pres.dat', status='unknown')
    open(newunit=iu_K, file=trim(out_dir)//'Keddy.dat', status='unknown')
    open(newunit=iu_time, file=trim(out_dir)//'time.dat', status='unknown')
    open(newunit=iu_Cgas, file=trim(out_dir)//'Cgas.dat', status='unknown')
    open(newunit=iu_Caer, file=trim(out_dir)//'Caer.dat', status='unknown')
    open(newunit=iu_Ccond, file=trim(out_dir)//'Ccond.dat', status='unknown')
    open(newunit=iu_Cdry, file=trim(out_dir)//'Cdry.dat', status='unknown')
    open(newunit=iu_radc, file=trim(out_dir)//'rad_c.dat', status='unknown')
    open(newunit=iu_Csat, file=trim(out_dir)//'Csat.dat', status='unknown')

    do iz=1,Nz
      write(iu_T,*) Temp(iz)
      write(iu_P,*) Pres(iz)
      write(iu_K,*) Keddy(iz)
    enddo

    close(iu_T)
    close(iu_P)
    close(iu_K)

  end subroutine hist_in

  subroutine hist_out()
    !real(dp), intent(in)   :: time
    integer  iz, ityp, ibin
    integer  ir_Cgas, ir_Caer, ir_Ccond, ir_Cdry, ir_radc, ir_Csat, ir_rhop, ir

    write(iu_time,*) time

    do iz=1,Nz
      write(iu_Cgas,*) Cgas(:,iz)
      write(iu_Csat,*) Csat(:,iz)
      do ityp=1,Ntyp
        do ibin=1,Nbin
          write(iu_Caer,*) Caer(ibin,ityp,iz)
          write(iu_Ccond,*) Ccond(:,ibin,ityp,iz)
          write(iu_Cdry,*) Cdry(:,ibin,ityp,iz)
          write(iu_radc,*) (3.0_dp*vol_c(ibin,ityp,iz)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
        enddo
      enddo
    enddo

    !! Write the buffers out now, so that all history files hold the same output
    !! times while the model is running (they are read by the analysis tools).
    flush(iu_time)
    flush(iu_Cgas)
    flush(iu_Csat)
    flush(iu_Caer)
    flush(iu_Ccond)
    flush(iu_Cdry)
    flush(iu_radc)

    open(newunit=ir_Cgas, file=trim(out_dir)//'rst_Cgas.dat', status='unknown')
    open(newunit=ir_Caer, file=trim(out_dir)//'rst_Caer.dat', status='unknown')
    open(newunit=ir_Ccond, file=trim(out_dir)//'rst_Ccond.dat', status='unknown')
    open(newunit=ir_Cdry, file=trim(out_dir)//'rst_Cdry.dat', status='unknown')
    open(newunit=ir_radc, file=trim(out_dir)//'rst_rad_c.dat', status='unknown')
    open(newunit=ir_Csat, file=trim(out_dir)//'rst_Csat.dat', status='unknown')
    open(newunit=ir_rhop, file=trim(out_dir)//'rst_rho_p.dat', status='unknown')

    do iz=1,Nz
      write(ir_Cgas,*) Cgas(:,iz)
      write(ir_Csat,*) Csat(:,iz)
      do ityp=1,Ntyp
        do ibin=1,Nbin
          write(ir_Caer,*) Caer(ibin,ityp,iz)
          write(ir_Ccond,*) Ccond(:,ibin,ityp,iz)
          write(ir_Cdry,*) Cdry(:,ibin,ityp,iz)
          write(ir_radc,*) (3.0_dp*vol_c(ibin,ityp,iz)/4.0_dp/C_pi)**(1.0_dp/3.0_dp)
          write(ir_rhop,*) rho_p(ibin,ityp,iz)
        enddo
      enddo
    enddo

    close(ir_Cgas)
    close(ir_Caer)
    close(ir_Ccond)
    close(ir_Cdry)
    close(ir_radc)
    close(ir_Csat)
    close(ir_rhop)

    !! state needed for an exact continuation (read by restart if present)
    open(newunit=ir, file=trim(out_dir)//'rst_sulf_frac.dat', status='unknown')
    do iz=1,Nz
      write(ir,*) sulf_frac(iz)
    enddo
    close(ir)
    open(newunit=ir, file=trim(out_dir)//'rst_time.dat', status='unknown')
    write(ir,*) time
    close(ir)
    
  end subroutine hist_out

  subroutine hist_end()

    close(iu_time)
    close(iu_Cgas)
    close(iu_Caer)
    close(iu_Ccond)
    close(iu_Cdry)
    close(iu_radc)
    close(iu_Csat)

  end subroutine hist_end

end module history