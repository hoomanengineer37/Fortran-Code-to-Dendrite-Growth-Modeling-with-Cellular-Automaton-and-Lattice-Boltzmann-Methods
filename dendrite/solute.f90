!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================
!MODULE solute

! implicit none

! double precision, dimension(:,:,:), allocatable:: fu, fEqu, u
! double precision, dimension(:,:), allocatable:: rho, uSqr
    
!CONTAINS

!---------------------------------------------------------------------
Subroutine solute_init
!---------------------------------------------------------------------
! initialize flow variables
! last modification: 03-Mar-2010
   USE m_solute
   USE m_veloc, ONLY: u, uSqr
   USE simParam, ONLY: xDim, yDim, omega_u
   
   allocate(fc(yDim,xDim,9))
   allocate(fc_t(yDim,xDim,9))
   allocate(fEqc(yDim,xDim,9))
   allocate(cl(yDim,xDim))

   CALL initMacroC(cl)
   CALL computeFeqC(fEqc,cl,u,uSqr)

   fc = fEqc
   fc_t = fc
   
END Subroutine solute_init

!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================

Subroutine solute_main

    USE m_solute
    USE m_veloc, ONLY: u, uSqr
    USE simParam, ONLY: xDim, yDim, omega_c
    USE ConstImage, ONLY: image
    
    implicit none
    
    CALL streamC(fc,fc_t)
    CALL bouncebackC(fc,fc_t,image)
    CALL computeMacroC(fc_t,cl)
    CALL computeFeqC(fEqc,cl,u,uSqr)
    CALL collideC(fc,fc_t,fEqc,omega_c,image)    
    CALL boundariesC(fc,cl,image)    
    
END Subroutine solute_main


!	 ========================================================
!	 Initialize the simulation to Poiseuille profile at
!        an equilibrium distribution
!	 ========================================================
SUBROUTINE initMacroC(cl)
    USE simParam, ONLY: xDim, yDim, c0

    implicit none

    double precision, INTENT(INOUT):: cl(yDim,xDim)

    integer:: y

    do y = 1, yDim
        cl(y,:) = c0
    end do

END SUBROUTINE initMacroC


!	 ========================================================
!	 Compute equilibrium distribution
!	 ========================================================
SUBROUTINE computeFeqC(fEqc,cl,u,uSqr)
    USE D2Q9COnst, ONLY: t, v
    USE simParam, ONLY: xDim, yDim, cl_u
    implicit none

    double precision, INTENT(IN):: uSqr(yDim,xDim), u(yDim,xDim,0:1), cl(yDim,xDim)
    double precision, INTENT(INOUT):: fEqc(yDim,xDim,0:8)
    integer:: i, x, y
    double precision:: uxy, fff

    do i = 0, 8
        do x = 1, xDim
            do y = 1, yDim
                uxy = u(y,x,0) * v(i,0) + u(y,x,1) * v(i,1)
                if(cl_u.eq.1)then
                 fEqc(y,x,i) = t(i) * cl(y,x) * (1.0d0 + 3.0d0 * uxy + 4.5d0 * uxy * uxy - 1.5d0 * uSqr(y,x))
                else
                 fEqc(y,x,i) = t(i) * cl(y,x) * (1.0d0)
                endif
            end do
        end do
    end do
END SUBROUTINE computeFeqC


!	 ========================================================
!	 Compute density and velocity from distribution functions
!	 ========================================================
SUBROUTINE computeMacroC(fc_t,cl)
    USE simParam, ONLY: xDIm, yDim
    implicit none

    double precision, INTENT(INOUT):: cl(yDim,xDim),fc_t(yDim,xDim,0:8)
    integer:: x,y

    do x = 1, xDim
        do y = 1, yDim
            cl(y,x)  = fc_t(y,x,0) + fc_t(y,x,1) + fc_t(y,x,2) + fc_t(y,x,3) + fc_t(y,x,4) + fc_t(y,x,5) + fc_t(y,x,6) + fc_t(y,x,7) + fc_t(y,x,8)
        end do
    end do
END SUBROUTINE computeMacroC


!	 ========================================================
!	 Implement Bounce-back on upper/lower boundaries
!	 ========================================================
SUBROUTINE bouncebackC(fc,fc_t,image)
    USE D2Q9Const, ONLY: opposite
    USE simParam, ONLY: xDim, yDim
    USE m_dengrowth, ONLY: nlayer,fs
    
    implicit none

    integer, INTENT(IN):: image(yDim,xDim)
    double precision, INTENT(INOUT):: fc(yDim,xDim,0:8),fc_t(yDim,xDim,0:8)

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
                    fc(y,x,i) = fc_t(y,x,opposite(i))
                end do
            end if
            
        end do
    end do

     
END SUBROUTINE bouncebackC


!	 ========================================================
!	 Use Zou/He boundary condition to implement Dirichlet
!        boundaries on inlet/outlet
!	 ========================================================
SUBROUTINE boundariesC(fc,cl,image)
    USE cellConst, ONLY: inlet, outlet
    USE simParam

    implicit none

    double precision, INTENT(INOUT):: fc(yDim,xDim,0:8), cl(yDim,xDim)
    integer, INTENT(IN):: image(yDim,xDim)

    integer:: x, y, i

DO i = 0, 8
 do y = 1, yDim
   fc(y,1,i) = fc(y,2,i)
   fc(y,xDim,i) = fc(y,xDim-1,i)
 enddo
 do x = 2, xDim-1
   fc(1,x,i) = fc(2,x,i)
   fc(yDim,x,i) = fc(yDim-1,x,i) 
 enddo 
ENDDO

!    do x = 1, xDim
!        do y = 1, yDim
!            if (image(y,x) == inlet) then
!                cl(y,x) = c0
!                CALL inletWall(fc(y,x,:),cl(y,x))
!            else if (image(y,x) == outlet) then
!                cl(y,x) = c0
!                CALL outletWall(fc(y,x,:),cl(y,x))
!            end if
!        end do
!    end do

CONTAINS

    !	 ========================================================
    !	 Zou/He boundary on inlet
    !	 ========================================================
    SUBROUTINE inletWall(fc,cl)
        implicit none

        double precision, INTENT(INOUT):: fc(0:8)
        double precision, INTENT(IN):: cl(1)
        double precision:: c_bar

         c_bar = 6.0d0*(cl(1)-(fc(0)+fc(2)+fc(4)+fc(3)+fc(6)+fc(7)))
         fc(1) = (1.0d0/9.0d0)*c_bar
         fc(5) = (1.0d0/36.0d0)*c_bar
         fc(8) = (1.0d0/36.0d0)*c_bar
    END SUBROUTINE inletWall

    !	 ========================================================
    !	 Zou/He boundary on outlet
    !	 ========================================================
    SUBROUTINE outletWall(fc,cl)
        implicit none

        double precision, INTENT(INOUT):: fc(0:8)
        double precision, INTENT(IN):: cl(1)
        double precision:: c_bar

         c_bar = 6.0d0*(cl(1)-(fc(0)+fc(2)+fc(4)+fc(1)+fc(5)+fc(8)))
         fc(3) = (1.0d0/9.0d0)*c_bar
         fc(6) = (1.0d0/36.0d0)*c_bar
         fc(7) = (1.0d0/36.0d0)*c_bar
    END SUBROUTINE outletWall

END SUBROUTINE boundariesC


!	 ========================================================
!	 Streaming step: the population functions are shifted
!        one site along their corresponding lattice direction
!        (no temporary memory is needed)
!	 ========================================================
SUBROUTINE streamC(fc,fc_t)
    USE simParam
    implicit none

    double precision, INTENT(INOUT):: fc(yDim,xDim,0:8), fc_t(yDim,xDim,0:8)

    integer :: x,y,y_n,x_e,y_s,x_w

    
    do x = 1, xDim
       do y = 1, yDim
       
          y_n = mod(y+1,yDim);  if(y_n.eq.0)y_n = yDim
          x_e = mod(x+1,xDim);  if(x_e.eq.0)x_e = xDim
          y_s = mod(y-1,yDim);  if(y_s.eq.0)y_s = yDim
          x_w = mod(x-1,xDim);  if(x_w.eq.0)x_w = xDim
                 
		  fc_t(y,x,0) = fc(y,x,0)       !.........zero: just copy
		  fc_t(y,x_e,1) = fc(y,x,1)     !.........east
		  fc_t(y_n,x,2) = fc(y,x,2)     !.........north
		  fc_t(y,x_w,3) = fc(y,x,3)     !.........west
		  fc_t(y_s,x,4) = fc(y,x,4)     !.........south
		  fc_t(y_n,x_e,5) = fc(y,x,5)   !.........north-east
		  fc_t(y_n,x_w,6) = fc(y,x,6)   !.........north-west
		  fc_t(y_s,x_w,7) = fc(y,x,7)   !.........south-west
		  fc_t(y_s,x_e,8) = fc(y,x,8)   !.........south-east   
		   
       enddo
    enddo
    
END SUBROUTINE streamC


!	 ========================================================
!	 LBGK collision step
!	 ========================================================
SUBROUTINE collideC(fc,fc_t,fEqc,omega_c,image)
    USE simParam, ONLY: xDim, yDim
    USE cellConst, ONLY: wall
    USE m_dengrowth, ONLY: fs
    
    implicit none

    integer, INTENT(IN):: image(yDim,xDim)
    double precision, INTENT(IN):: fEqc(yDim,xDim,0:8)
    double precision, INTENT(INOUT):: fc(yDim,xDim,0:8),fc_t(yDim,xDim,0:8)
    double precision :: omega_c
    integer:: x,y,i

    do i = 0, 8
        do x = 1, xDim
            do y = 1, yDim
                !if (image(y,x) /= wall) fc(y,x,i) = (1.0d0 - omega_c) * fc(y,x,i) + omega_c * feqc(y,x,i)
                if(fs(y,x).lt.1.0) fc(y,x,i) = (1.0d0 - omega_c) * fc_t(y,x,i) + omega_c * feqc(y,x,i)
            end do
        end do
    end do
END SUBROUTINE collideC


!END MODULE veloc