!	 ========================================================
!	 Constants for simulation setup
!	 ========================================================
MODULE simParam

  implicit none
  
    integer:: xDim, yDim, obstX, obstY, obstR, tMax, kPlot
    
    integer:: tp_u, cl_u, tr_CA_to_LB

    double precision:: uMax, visco, densi, diff_liq, leng_x, leng_y, omega_u
    
    double precision:: visc_ph, visc_lb, visc_ratio, leng_ratio, velo_ratio, time_ratio, &
                                  uMax_lb, delt_time, delt_cell, dtmax, dt

    double precision:: Sch, omega_c, c0
    
    double precision:: tconduct, tspecif, prandt, omega_t, t0

 CONTAINS
 
 subroutine ComputeParam 
 
   implicit none
   
 !*********Basic simulation parameters------------------*******************
 
    tp_u = 0               ! (tp_u = 0)temperature calculation without considertion of fluid flow, 
                           ! (tp_u = 1)temperature calculation considering the fluid flow,
    cl_u = 1               ! (cl_u = 0)solute concentration calculation without considertion of fluid flow, 
                           ! (cl_u = 1)solute concentration calculation considering the fluid flow,
 
    omega_u = 1.0d0
    leng_x = 0.00009d0        !Size in x-direction (if rectangular mesh), m
    leng_y = 0.00009d0        !Size in y-direction (if rectangular mesh), m
    uMax   = 0.0023d0         !velocity at the left side, m/s !0.0023d0
    visco  = 0.00014d0     !Viscosity, RMU, N*s/m2 or m**2/s
    densi  = 2475.0d0      !Density of liquid, RHOL, Kg/m**3
    diff_liq = 3.0e-9      !Solute diffusivities in liquid,  m**2/s
    tconduct = 30.0d0      !Thermal conductivity of solid   J/(K*m*s)
    tspecif = 500.0d0      !Specific heat of liquid,  J/(Kg*K)
    c0 = 3.0d0             !Initial concentration wt%
    t0 = 921.2682d0        !Initial temperature   K    
    
    xDim = 300             !Number of nodes in x-direction (if rectangular mesh)
    yDim = 300             !Number of nodes in y-direction (if rectangular mesh)
    obstX = xDim/10        !location of obstacle in x coordinate
    obstY = yDim/2         !location of obstacle in y coordinate
    obstR = yDim/17        !radius of obstacle 

    tMax = 72000           !number of time step
    kPlot = 600           !number of time step at which the results are output

 
 !*********compute the parameters needed in the simulation
    
   visc_ph = visco/densi                       !viscosity in physics
   visc_lb = (1.0d0/omega_u - 0.5d0)/3.0d0     !viscosity in LB
   
   visc_ratio = visc_lb/visc_ph
   leng_ratio = xDim/leng_x
   velo_ratio = visc_ratio/leng_ratio
   time_ratio = leng_ratio/velo_ratio
   uMax_lb = velo_ratio*uMax
   delt_time = 1.0d0/time_ratio
   delt_cell = 1.0d0/leng_ratio
   dtmax = delt_cell*delt_cell/diff_liq/3.3d0
   tr_CA_to_LB = int(dtmax/delt_time)
   if(tr_CA_to_LB.lt.1) tr_CA_to_LB = 1
   dt = tr_CA_to_LB*delt_time
   
   Sch = visc_ph/diff_liq
   omega_c = 1.0d0/((1.0d0/omega_u-0.5d0)/Sch+0.5d0)
   
   prandt = visco*tspecif/tconduct
   omega_t = 1.0d0/((1.0d0/omega_u-0.5d0)/prandt+0.5d0)
   
 end subroutine ComputeParam 
         
END MODULE simParam