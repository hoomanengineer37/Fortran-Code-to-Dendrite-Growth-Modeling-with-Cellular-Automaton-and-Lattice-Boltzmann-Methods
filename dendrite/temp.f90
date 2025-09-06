!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================
!MODULE solute

! implicit none

! double precision, dimension(:,:,:), allocatable:: fu, fEqu, u
! double precision, dimension(:,:), allocatable:: rho, uSqr
    
!CONTAINS

!---------------------------------------------------------------------
Subroutine temp_init
!---------------------------------------------------------------------
! initialize flow variables
! last modification: 03-Mar-2010
   USE m_temp
   USE m_veloc, ONLY: u, uSqr
   USE simParam, ONLY: xDim, yDim, omega_u
   
   allocate(ft(yDim,xDim,9))
   allocate(fEqt(yDim,xDim,9))
   allocate(tp(yDim,xDim))

   CALL initMacroT(tp)
   CALL computeFeqT(fEqt,tp,u,uSqr)

   ft = fEqt

END Subroutine temp_init

!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================

Subroutine temp_main

    USE m_temp
    USE m_veloc, ONLY: u, uSqr
    USE simParam, ONLY: xDim, yDim, omega_t
    USE ConstImage, ONLY: image
    
    implicit none

    CALL inletOutletT(ft,tp,image)
!    CALL boundariesT(ft,image)
    CALL computeMacroT(ft,tp)
    CALL computeFeqT(fEqt,tp,u,uSqr)
    CALL collideT(ft,fEqt,omega_t,image)
    CALL streamT(ft)
    
END Subroutine temp_main


!	 ========================================================
!	 Initialize the simulation to Poiseuille profile at
!        an equilibrium distribution
!	 ========================================================
SUBROUTINE initMacroT(tp)
    USE simParam, ONLY: xDim, yDim, t0

    implicit none

    double precision, INTENT(INOUT):: tp(yDim,xDim)

    integer:: y

    do y = 1, yDim
        tp(y,:) = t0
    end do

END SUBROUTINE initMacroT


!	 ========================================================
!	 Compute equilibrium distribution
!	 ========================================================
SUBROUTINE computeFeqT(fEqt,tp,u,uSqr)
    USE D2Q9COnst, ONLY: t, v
    USE simParam, ONLY: xDim, yDim, tp_u
    implicit none

    double precision, INTENT(IN):: uSqr(yDim,xDim), u(yDim,xDim,0:1), tp(yDim,xDim)
    double precision, INTENT(INOUT):: fEqt(yDim,xDim,0:8)
    integer:: i, x, y
    double precision:: uxy

    do i = 0, 8
        do x = 1, xDim
            do y = 1, yDim
                uxy = u(y,x,0) * v(i,0) + u(y,x,1) * v(i,1)
                if(tp_u.eq.1)then
                 fEqt(y,x,i) = t(i) * tp(y,x) * (1.0d0 + 3.0d0 * uxy + 4.5d0 * uxy * uxy - 1.5d0 * uSqr(y,x))
                else
                 fEqt(y,x,i) = t(i) * tp(y,x) * (1.0d0)
                endif
            end do
        end do
    end do
END SUBROUTINE computeFeqT


!	 ========================================================
!	 Compute density and velocity from distribution functions
!	 ========================================================
SUBROUTINE computeMacroT(ft,tp)
    USE simParam, ONLY: xDIm, yDim
    implicit none

    double precision, INTENT(IN):: ft(yDim,xDim,0:8)
    double precision, INTENT(INOUT):: tp(yDim,xDim)
    integer:: x,y

    do x = 1, xDim
        do y = 1, yDim
            tp(y,x)  = ft(y,x,0) + ft(y,x,1) + ft(y,x,2) + ft(y,x,3) + ft(y,x,4) + ft(y,x,5) + ft(y,x,6) + ft(y,x,7) + ft(y,x,8)
        end do
    end do
END SUBROUTINE computeMacroT


!	 ========================================================
!	 Implement Bounce-back on upper/lower boundaries
!	 ========================================================
SUBROUTINE boundariesT(ft,image)
    USE D2Q9Const, ONLY: opposite
    USE cellConst, ONLY: wall
    USE simParam, ONLY: xDim, yDim
    implicit none

    integer, INTENT(IN):: image(yDim,xDim)
    double precision, INTENT(INOUT):: ft(yDim,xDim,0:8)
    double precision:: fTmpT(0:8)
    integer:: i, x, y

    do x = 1, xDim
        do y = 1, yDim
            if (image(y,x) == wall) then
                do i = 0, 8
                    fTmpT(i) = ft(y,x,opposite(i))
                end do
                do i = 0, 8
                    ft(y,x,i) = fTmpT(i)
                end do
            end if
        end do
    end do
END SUBROUTINE boundariesT


!	 ========================================================
!	 Use Zou/He boundary condition to implement Dirichlet
!        boundaries on inlet/outlet
!	 ========================================================
SUBROUTINE inletOutletT(ft,tp,image)
    USE cellConst, ONLY: inlet, outlet
    USE simParam

    implicit none

    double precision, INTENT(INOUT):: ft(yDim,xDim,0:8), tp(yDim,xDim)
    integer, INTENT(IN):: image(yDim,xDim)

    integer:: x, y
    
    do x = 1, xDim
        do y = 1, yDim
            if (image(y,x) == inlet) then
                tp(y,x) = 2.0*t0
                CALL inletWall(ft(y,x,:),tp(y,x))
            else if (image(y,x) == outlet) then
                tp(y,x) = t0
                CALL outletWall(ft(y,x,:),tp(y,x))
            end if
        end do
    end do

CONTAINS

    !	 ========================================================
    !	 Zou/He boundary on inlet
    !	 ========================================================
    SUBROUTINE inletWall(ft,tp)
        implicit none

        double precision, INTENT(INOUT):: ft(0:8)
        double precision, INTENT(IN):: tp(1)
        double precision:: t_bar

         t_bar = 6.0d0*(tp(1)-(ft(0)+ft(2)+ft(4)+ft(3)+ft(6)+ft(7)))
         ft(1) = (1.0d0/9.0d0)*t_bar
         ft(5) = (1.0d0/36.0d0)*t_bar
         ft(8) = (1.0d0/36.0d0)*t_bar
    END SUBROUTINE inletWall

    !	 ========================================================
    !	 Zou/He boundary on outlet
    !	 ========================================================
    SUBROUTINE outletWall(ft,tp)
        implicit none

        double precision, INTENT(INOUT):: ft(0:8)
        double precision, INTENT(IN):: tp(1)
        double precision:: t_bar

         t_bar = 6.0d0*(tp(1)-(ft(0)+ft(2)+ft(4)+ft(1)+ft(5)+ft(8)))
         ft(3) = (1.0d0/9.0d0)*t_bar
         ft(6) = (1.0d0/36.0d0)*t_bar
         ft(7) = (1.0d0/36.0d0)*t_bar
    END SUBROUTINE outletWall

END SUBROUTINE inletOutletT


!	 ========================================================
!	 Streaming step: the population functions are shifted
!        one site along their corresponding lattice direction
!        (no temporary memory is needed)
!	 ========================================================
SUBROUTINE streamT(ft)
    USE simParam
    implicit none

    double precision, INTENT(INOUT):: ft(yDim,xDim,0:8)
    double precision:: periodicHorT(yDim), periodicVertT(xDim)

!	 -------------------------------------
!	 right direction
    periodicHorT   = ft(:,xDim,1)
    ft(:,2:xDim,1) = ft(:,1:xDim-1,1)
    ft(:,1,1)      = periodicHorT
!	 -------------------------------------
!	 up direction
    periodicVertT    = ft(1,:,2)
    ft(1:yDim-1,:,2) = ft(2:yDim,:,2)
    ft(yDim,:,2)     = periodicVertT
!	 -------------------------------------
!	 left direction
    periodicHorT     = ft(:,1,3)
    ft(:,1:xDim-1,3) = ft(:,2:xDim,3)
    ft(:,xDim,3)     = periodicHorT
!	 -------------------------------------
!	 down direction
    periodicVertT  = ft(yDim,:,4)
    ft(2:yDim,:,4) = ft(1:yDim-1,:,4)
    ft(1,:,4)      = periodicVertT
!	 -------------------------------------
!	 up-right direction
    periodicVertT = ft(1,:,5)
    periodicHorT  = ft(:,xDim,5)
    ft(1:yDim-1,2:xDim,5) = ft(2:yDim,1:xDim-1,5)
    ft(yDim,2:xDim,5)     = periodicVertT(1:xDim-1)
    ft(yDim,1,5)          = periodicVertT(xDim)
    ft(1:yDim-1,1,5)      = periodicHorT(2:yDim)
!	 -------------------------------------
!	 up-left direction
    periodicVertT = ft(1,:,6)
    periodicHorT  = ft(:,1,6)
    ft(1:yDim-1,1:xDim-1,6) = ft(2:yDim,2:xDim,6)
    ft(yDim,1:xDim-1,6)     = periodicVertT(2:xDim)
    ft(yDim,xDim,6)         = periodicVertT(1)
    ft(1:yDim-1,xDim,6)     = periodicHorT(2:yDim)
!	 -------------------------------------
!	 down-left direction
    periodicVertT = ft(yDim,:,7)
    periodicHorT  = ft(:,1,7)
    ft(2:yDim,1:xDim-1,7) = ft(1:yDim-1,2:xDim,7)
    ft(1,1:xDim-1,7)      = periodicVertT(2:xDim)
    ft(1,xDim,7)          = periodicVertT(1)
    ft(2:yDim,xDim,7)     = periodicHorT(1:yDim-1)
!	 -------------------------------------
!	 down-right direction
    periodicVertT = ft(yDim,:,8)
    periodicHorT  = ft(:,xDim,8)
    ft(2:yDim,2:xDim,8) = ft(1:yDim-1,1:xDim-1,8)
    ft(1,2:xDim,8)      = periodicVertT(1:xDim-1)
    ft(1,1,8)           = periodicVertT(xDim)
    ft(2:yDim,1,8)      = periodicHorT(1:yDim-1)
END SUBROUTINE streamT


!	 ========================================================
!	 LBGK collision step
!	 ========================================================
SUBROUTINE collideT(ft,fEqt,omega_t,image)
    USE simParam, ONLY: xDim, yDim
    USE cellConst, ONLY: wall
    implicit none

    integer, INTENT(IN):: image(yDim,xDim)
    double precision, INTENT(IN):: fEqt(yDim,xDim,0:8)
    double precision, INTENT(INOUT):: ft(yDim,xDim,0:8)
    double precision :: omega_t
    integer:: x,y,i

    do i = 0, 8
        do x = 1, xDim
            do y = 1, yDim
                !if (image(y,x) /= wall) ft(y,x,i) = (1.0d0 - omega_t) * ft(y,x,i) + omega_t * feqt(y,x,i)
                ft(y,x,i) = (1.0d0 - omega_t) * ft(y,x,i) + omega_t * feqt(y,x,i)
            end do
        end do
    end do
END SUBROUTINE collideT


!END MODULE veloc