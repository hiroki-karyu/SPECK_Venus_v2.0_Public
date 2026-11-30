module constants
  implicit none
  integer, parameter             :: sp = 4, dp = 8
  real(dp), parameter            :: C_eps         = 3.0e-60_dp
  real(dp), parameter            :: C_pi          = 2.0_dp * asin(1.0_dp)  
  real(dp), parameter            :: C_NA          = 6.0221408e23_dp         
  real(dp), parameter            :: C_kB          = 1.380649e-23_dp                     
  real(dp), parameter            :: C_R           = 8.31451_dp                
  real(dp), parameter            :: C_grav_Venus  = 8.7_dp 
  real(dp), parameter            :: C_m_CO2       = 44.0e-3_dp 
  real(dp), parameter            :: C_m_N2        = 28.0e-3_dp
  real(dp), parameter            :: C_m_H2O       = 18.0e-3_dp
  real(dp), parameter            :: C_m_H2SO4     = 98.0e-3_dp
  real(dp), parameter            :: C_m_S         = 32.0e-3_dp
  real(dp), parameter            :: C_m_FeCO3     = 115.9e-3_dp  
  real(dp), parameter            :: C_m_MgFeSiO4  = 140.693e-3_dp 
  real(dp), parameter            :: C_m_air       = 28.966e-3_dp
  real(dp), parameter            :: C_ita_CO2     = 1.5e-5_dp
  real(dp), parameter            :: C_ita_air     = 1.8e-5_dp
  real(dp), parameter            :: C_rho_H2O     = 1000.0_dp
  real(dp), parameter            :: C_rho_H2SO4   = 1800.0_dp
  real(dp), parameter            :: C_rho_S       = 2060.0_dp
  real(dp), parameter            :: C_rho_FeCO3   = 3900.0_dp
  real(dp), parameter            :: C_rho_MgFeSiO4_bulk   = 880.0_dp  !! Frankland (2017)
  real(dp), parameter            :: C_d_H2O       = 3.11e-10_dp
  real(dp), parameter            :: C_d_H2SO4     = 4.4e-10_dp
  real(dp), parameter            :: C_d_S8        = 7.6e-10_dp   !! Onischuk+ (2016)
  real(dp), parameter            :: C_d_CO2       = 3.3e-10_dp
  
end module constants