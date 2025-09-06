!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================
!MODULE veloc

! implicit none

! double precision, dimension(:,:,:), allocatable:: fu, fEqu, u
! double precision, dimension(:,:), allocatable:: rho, uSqr
    
!CONTAINS

!---------------------------------------------------------------------
Subroutine veloc_init
!---------------------------------------------------------------------
! initialize flow variables
! last modification: 03-Mar-2010
   USE m_veloc
   USE simParam, ONLY: xDim, yDim, omega_u
   
   allocate(fu(yDim,xDim,9))
   allocate(fu_t(yDim,xDim,9))
   allocate(fEqu(yDim,xDim,9))
   allocate(u(yDim,xDim,2))
   allocate(uSqr(yDim,xDim))
   allocate(rho(yDim,xDim))

   CALL initMacro(rho,u,uSqr)
   CALL computeFeq(fEqu,rho,u,uSqr)

   fu = fEqu
   fu_t = fu
   
END Subroutine veloc_init

!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================

Subroutine veloc_main

    USE m_veloc
    USE simParam, ONLY: xDim, yDim, omega_u
    USE ConstImage, ONLY: image
    
    implicit none

    CALL stream(fu,fu_t) 
    CALL bounceback(fu,fu_t,image)  
    CALL computeMacros(fu_t,rho,u,uSqr)  
    CALL computeFeq(fEqu,rho,u,uSqr)
    CALL collide(fu,fu_t,fEqu,omega_u,image)
     
    CALL boundariesU(fu,rho,u,image)
    
END Subroutine veloc_main


!	 ========================================================
!	 Initialize the simulation to Poiseuille profile at
!        an equilibrium distribution
!	 ========================================================
SUBROUTINE initMacro(rho,u,uSqr)
    USE simParam, ONLY: xDim, yDim, uMax_lb, densi

    implicit none

    double precision, INTENT(INOUT):: rho(yDim,xDim), u(yDim,xDim,0:1), uSqr(yDim,xDim)
    double precision:: uProf
    integer:: y

    do y = 1, yDim
        u(y,:,0) = uMax_lb
        u(y,:,1) = 0.0d0
    end do
    rho  = densi
    uSqr = u(:,:,0) * u(:,:,0) + u(:,:,1) * u(:,:,1)
END SUBROUTINE initMacro


!	 ========================================================
!	 Compute equilibrium distribution
!	 ========================================================
SUBROUTINE computeFeq(fEqu,rho,u,uSqr)
    USE D2Q9COnst, ONLY: t, v
    USE simParam, ONLY: xDim, yDim
    implicit none

    double precision, INTENT(IN):: rho(yDim,xDim), uSqr(yDim,xDim), u(yDim,xDim,0:1)
    double precision, INTENT(INOUT):: fEqu(yDim,xDim,0:8)
    integer:: i, x, y
    double precision:: uxy

    do i = 0, 8
        do x = 1, xDim
            do y = 1, yDim
                uxy = u(y,x,0) * v(i,0) + u(y,x,1) * v(i,1)
                fEqu(y,x,i) = t(i) * rho(y,x) * (1.0d0 + 3.0d0 * uxy + 4.5d0 * uxy * uxy - 1.5d0 * uSqr(y,x))
            end do
        end do
    end do
END SUBROUTINE computeFeq


!	 ========================================================
!	 Compute density and velocity from distribution functions
!	 ========================================================
SUBROUTINE computeMacros(fu_t,rho,u,uSqr)

    USE simParam, ONLY: xDIm, yDim, densi
    USE m_dengrowth, ONLY: fs
    
    implicit none

    double precision, INTENT(INOUT):: fu_t(yDim,xDim,0:8)
    double precision, INTENT(INOUT):: u(yDim,xDim,0:1), rho(yDim, xDim), uSqr(yDim, xDim)
    integer:: x,y

  !---------------------------- this is for liquid when fs<1.0. If fs>=1.0, u(),v() are zero and rho=densi?
    do y = 1, yDim
        do x = 1, xDim
           if(fs(y,x).lt.1.0)then 
              rho(y,x)  = fu_t(y,x,0) + fu_t(y,x,1) + fu_t(y,x,2) + fu_t(y,x,3) + fu_t(y,x,4) + fu_t(y,x,5) + fu_t(y,x,6) + fu_t(y,x,7) + fu_t(y,x,8)
              u(y,x,0)  = (fu_t(y,x,1) - fu_t(y,x,3) + fu_t(y,x,5) - fu_t(y,x,6) - fu_t(y,x,7) + fu_t(y,x,8)) / rho(y,x)
              u(y,x,1)  = (fu_t(y,x,2) - fu_t(y,x,4) + fu_t(y,x,5) + fu_t(y,x,6) - fu_t(y,x,7) - fu_t(y,x,8)) / rho(y,x)
              uSqr(y,x) = u(y,x,0) * u(y,x,0) + u(y,x,1) * u(y,x,1)
            else
              rho(y,x) = densi
              u(y,x,0) = 0.0d0
              u(y,x,1) = 0.0d0
              uSqr(y,x) = 0.0d0
            endif
        end do
        
        u(y,1,0) = 0.0  !----------------------------------------?????
        u(y,xDim,0) = 0.0
    end do
END SUBROUTINE computeMacros


!	 ========================================================
!	 Implement Bounce-back on upper/lower boundaries
!	 ========================================================
SUBROUTINE bounceback(fu,fu_t,image)
    USE D2Q9Const, ONLY: opposite
    USE simParam, ONLY: xDim, yDim
    USE m_dengrowth, ONLY: nlayer,fs
    
    implicit none

    integer, INTENT(IN):: image(yDim,xDim)
    double precision, INTENT(INOUT):: fu(yDim,xDim,0:8),fu_t(yDim,xDim,0:8)

    integer:: i, ii, jj, x, y, Interface_flag

    do x = 1 + nlayer, xDim - nlayer
        do y = 1 + nlayer, yDim - nlayer

	       if(fs(y,x).ge.1.0)then   ! begin to judge: 1st case: judge the cell is solid
	   
	          do ii = -nlayer, nlayer
	             do jj = -nlayer, nlayer
	                if(fs(y+jj,x+ii).lt.1.0)then
	                   Interface_flag = 1
	                   exit
	                endif
	             enddo
	          enddo
	      
	       else                     ! continue to judge: 2nd case: judge the cell is solid
	   
	         if(fs(y,x).gt.0.0.and.fs(y,x).lt.1.0)then
	            Interface_flag = 1
	         else
	            Interface_flag = 0
	         endif
	     
	       endif                    ! finish judging
	           
            if (Interface_flag == 1) then   !bounce back at solid-liquid interface
                do i = 0, 8
                    fu(y,x,i) = fu_t(y,x,opposite(i))
                end do
            end if
            
        end do
    end do

END SUBROUTINE bounceback


!	 ========================================================
!	 Use Zou/He boundary condition to implement Dirichlet
!        boundaries on inlet/outlet
!	 ========================================================
SUBROUTINE boundariesU(fu,rho,u,image)
    USE cellConst, ONLY: inlet, outlet
    USE simParam

    implicit none

    double precision, INTENT(INOUT):: fu(yDim,xDim,0:8), u(yDim,xDim,0:1), rho(yDim,xDim)
    integer, INTENT(IN):: image(yDim,xDim)

    double precision:: uProf
    integer:: x, y

    do x = 1, xDim
        do y = 1, yDim
            if (image(y,x) == inlet) then
                u(y,x,0) = uMax_lb
                u(y,x,1) = 0.0d0
                CALL inletZou(fu(y,x,:),u(y,x,:),rho(y,x))
            else if (image(y,x) == outlet) then
                 fu(y,x,:) = fu(y,x-1,:)
!                u(y,x,0) = uMax_lb
!                u(y,x,1) = 0.0d0
!                CALL outletZou(fu(y,x,:),u(y,x,:),rho(y,x))
            end if
        end do
    end do

CONTAINS


    !	 ========================================================
    !	 Zou/He boundary on inlet
    !	 ========================================================
    SUBROUTINE inletZou(fu,u,rho)
        implicit none

        double precision, INTENT(INOUT):: fu(0:8),rho
        double precision, INTENT(IN):: u(0:1)
        double precision:: fInt, fInt2

        fInt   = fu(0) + fu(2) + fu(4)
        fInt2  = fu(3) + fu(6) + fu(7)
        rho    = (fInt + 2.0d0 * fInt2) / (1.0d0 - u(0))
        CALL zouWestWall(fu,rho,u)
    END SUBROUTINE inletZou

    SUBROUTINE zouWestWall(fu,rho,u)
        implicit none

        double precision, INTENT(INOUT):: fu(0:8)
        double precision, INTENT(IN):: rho, u(0:1)
        double precision:: fDiff, rhoUx, rhoUy

        fDiff = 0.5d0 * (fu(2) - fu(4))
        rhoUx = rho * u(0) / 6.0d0
        rhoUy = 0.5d0 * rho * u(1)

        fu(1) = fu(3) + 4.0d0 * rhoUx
        fu(5) = fu(7) - fDiff + rhoUx + rhoUy
        fu(8) = fu(6) + fDiff + rhoUx - rhoUy
    END SUBROUTINE zouWestWall


    !	 ========================================================
    !	 Zou/He boundary on outlet
    !	 ========================================================
    SUBROUTINE outletZou(fu,u,rho)
        implicit none

        double precision, INTENT(INOUT):: fu(0:8),rho,u(0:1)
        double precision:: fInt, fInt2

        fInt  = fu(0) + fu(2) + fu(4)
        fInt2 = fu(1) + fu(8) + fu(5)
        rho   = (fInt + 2.0d0 * fInt2) / (1.0d0 + u(0))
        CALL zouEastWall(fu,rho,u)
    END SUBROUTINE outletZou

    SUBROUTINE zouEastWall(fu,rho,u)
        implicit none

        double precision, INTENT(INOUT):: fu(0:8)
        double precision, INTENT(IN):: rho, u(0:1)
        double precision:: fDiff, rhoUx, rhoUy

        fDiff = 0.5d0 * (fu(2) - fu(4))
        rhoUx = rho * u(0) / 6.0d0
        rhoUy = 0.5d0 * rho * u(1)

        fu(3) = fu(1) - 4.0d0 * rhoUx
        fu(7) = fu(5) + fDiff - rhoUx - rhoUy
        fu(6) = fu(8) - fDiff - rhoUx + rhoUy
    END SUBROUTINE zouEastWall

END SUBROUTINE boundariesU


!	 ========================================================
!	 Computation of Poiseuille profile for the inlet/outlet
!	 ========================================================
FUNCTION uProf(y)
    USE simParam, ONLY: yDIm, uMax_lb
    implicit none

    integer, INTENT(IN):: y
    double precision:: radius, uProf

    radius = dble(yDim-1) * 0.5d0
    uProf  = -uMax_lb * ((abs(1 - dble(y-1) / radius))**2 - 1.0d0)
END FUNCTION uProf


!	 ========================================================
!	 Streaming step: the population functions are shifted
!        one site along their corresponding lattice direction
!        (no temporary memory is needed)
!	 ========================================================
SUBROUTINE stream(fu,fu_t)
    USE simParam
    implicit none

    double precision, INTENT(INOUT):: fu(yDim,xDim,0:8), fu_t(yDim,xDim,0:8)

    integer :: x,y,y_n,x_e,y_s,x_w
  

    do x = 1, xDim
       do y = 1, yDim

          y_n = mod(y+1,yDim);  if(y_n.eq.0)y_n = yDim
          x_e = mod(x+1,xDim);  if(x_e.eq.0)x_e = xDim
          y_s = mod(y-1,yDim);  if(y_s.eq.0)y_s = yDim
          x_w = mod(x-1,xDim);  if(x_w.eq.0)x_w = xDim
    
		  fu_t(y,x,0) = fu(y,x,0)       !.........zero: just copy
		  fu_t(y,x_e,1) = fu(y,x,1)     !.........east
		  fu_t(y_n,x,2) = fu(y,x,2)     !.........north
		  fu_t(y,x_w,3) = fu(y,x,3)     !.........west
		  fu_t(y_s,x,4) = fu(y,x,4)     !.........south
		  fu_t(y_n,x_e,5) = fu(y,x,5)   !.........north-east
		  fu_t(y_n,x_w,6) = fu(y,x,6)   !.........north-west
		  fu_t(y_s,x_w,7) = fu(y,x,7)   !.........south-west
		  fu_t(y_s,x_e,8) = fu(y,x,8)   !.........south-east   
		   
       enddo
    enddo
    
END SUBROUTINE stream


!	 ========================================================
!	 LBGK collision step
!	 ========================================================
SUBROUTINE collide(fu,fu_t,fEqu,omega_u,image)

    USE simParam, ONLY: xDim, yDim, t0
    USE cellConst, ONLY: wall
    USE m_dengrowth, ONLY: fs

    implicit none

    integer, INTENT(IN):: image(yDim,xDim)
    double precision, INTENT(IN):: fEqu(yDim,xDim,0:8)
    double precision, INTENT(INOUT):: fu(yDim,xDim,0:8),fu_t(yDim,xDim,0:8)
    double precision :: omega_u
    integer:: x,y,i


    do x = 1, xDim
        do y = 1, yDim
            do i = 0, 8
               !if (image(y,x) /= wall) fu(y,x,i) = (1.0d0 - omega_u) * fu(y,x,i) + omega_u * fequ(y,x,i)
               if(fs(y,x).lt.1.0) fu(y,x,i) = (1.0d0 - omega_u) * fu_t(y,x,i) + omega_u * fequ(y,x,i)
            end do
        end do
    end do
    
END SUBROUTINE collide


!END MODULE veloc