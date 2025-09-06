!	 ========================================================
!	 Constants for simulation setup
!	 ========================================================
MODULE simParam

  implicit none
  
    integer:: xDim, yDim, obstX, obstY, obstR, tMax, kPlot

    double precision:: uMax, visco, densi, diff_liq, leng_x, leng_y, omega_u
    
    double precision:: visc_ph, visc_lb, visc_ratio, leng_ratio, velo_ratio, time_ratio, &
                                  uMax_lb, delt_time, delt_cell, dtmax, dt
 
 CONTAINS
 
 subroutine ComputeParam 
 
   implicit none
   
 !*********Basic simulation parameters------------------*******************
    omega_u = 1.6
    leng_x = 0.010d0       !Size in x-direction (if rectangular mesh), m
    leng_y = 0.002d0       !Size in y-direction (if rectangular mesh), m
    uMax   = 0.2d0        !velocity at the left side, m/s
    visco  = 6.2e-3     !Viscosity, RMU, N*s/m2 or m**2/s
    densi  = 7200.0d0       !Density of liquid, RHOL, Kg/m**3
    diff_liq = 5.0e-9   !Solute diffusivities in liquid,  m**2/s
    
    xDim = 500          !Number of nodes in x-direction (if rectangular mesh)
    yDim = 100          !Number of nodes in y-direction (if rectangular mesh)
    obstX = xDim/5      !location of obstacle in x coordinate
    obstY = yDim/2      !location of obstacle in y coordinate
    obstR = yDim/10+1   !radius of obstacle 

    tMax = 30000         !number of time step
    kPlot = 50          !number of time step at which the results are output
    
 
 !*********compute the parameters needed in the simulation
    
   visc_ph = visco/densi
   visc_lb = (1.0d0/omega_u - 0.5d0)/3.0d0
   
   visc_ratio = visc_lb/visc_ph
   leng_ratio = xDim/leng_x
   velo_ratio = visc_ratio/leng_ratio
   time_ratio = leng_ratio/velo_ratio
   uMax_lb = velo_ratio*uMax
   delt_time = 1.0d0/time_ratio
   delt_cell = 1.0d0/leng_ratio
   dtmax = delt_cell*delt_cell/diff_liq/3.3d0
!   dt = (integer)(dtmax/delt_time)*delt_time
   
 
 end subroutine ComputeParam 
         
END MODULE simParam