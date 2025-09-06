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
   allocate(fEqu(yDim,xDim,9))
   allocate(u(yDim,xDim,2))
   allocate(uSqr(yDim,xDim))
   allocate(rho(yDim,xDim))

   CALL initMacro(rho,u,uSqr)
   CALL computeFeq(fEqu,rho,u,uSqr)

   fu = fEqu

END Subroutine veloc_init

!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================

Subroutine veloc_main

    USE m_veloc
    USE simParam, ONLY: xDim, yDim, omega_u
    USE ConstImage, ONLY: image
    
    implicit none

    CALL inletOutlet(fu,rho,u,image)
    CALL boundaries(fu,image)
    CALL computeMacros(fu,rho,u,uSqr)
    CALL computeFeq(fEqu,rho,u,uSqr)
    CALL collide(fu,fEqu,omega_u,image)
    CALL stream(fu)
    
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
        u(y,:,0) = uProf(y) !uMax_lb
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
SUBROUTINE computeMacros(fu,rho,u,uSqr)
    USE simParam, ONLY: xDIm, yDim
    implicit none

    double precision, INTENT(IN):: fu(yDim,xDim,0:8)
    double precision, INTENT(INOUT):: u(yDim,xDim,0:1), rho(yDim, xDim), uSqr(yDim, xDim)
    integer:: x,y

    do x = 1, xDim
        do y = 1, yDim
            rho(y,x)  = fu(y,x,0) + fu(y,x,1) + fu(y,x,2) + fu(y,x,3) + fu(y,x,4) + fu(y,x,5) + fu(y,x,6) + fu(y,x,7) + fu(y,x,8)
            u(y,x,0)  = (fu(y,x,1) - fu(y,x,3) + fu(y,x,5) - fu(y,x,6) - fu(y,x,7) + fu(y,x,8)) / rho(y,x)
            u(y,x,1)  = (fu(y,x,2) - fu(y,x,4) + fu(y,x,5) + fu(y,x,6) - fu(y,x,7) - fu(y,x,8)) / rho(y,x)
            uSqr(y,x) = u(y,x,0) * u(y,x,0) + u(y,x,1) * u(y,x,1)
        end do
    end do
END SUBROUTINE computeMacros


!	 ========================================================
!	 Implement Bounce-back on upper/lower boundaries
!	 ========================================================
SUBROUTINE boundaries(fu,image)
    USE D2Q9Const, ONLY: opposite
    USE cellConst, ONLY: wall
    USE simParam, ONLY: xDim, yDim
    implicit none

    integer, INTENT(IN):: image(yDim,xDim)
    double precision, INTENT(INOUT):: fu(yDim,xDim,0:8)
    double precision:: fTmp(0:8)
    integer:: i, x, y

    do x = 1, xDim
        do y = 1, yDim
            if (image(y,x) == wall) then
                do i = 0, 8
                    fTmp(i) = fu(y,x,opposite(i))
                end do
                do i = 0, 8
                    fu(y,x,i) = fTmp(i)
                end do
            end if
        end do
    end do
END SUBROUTINE boundaries


!	 ========================================================
!	 Use Zou/He boundary condition to implement Dirichlet
!        boundaries on inlet/outlet
!	 ========================================================
SUBROUTINE inletOutlet(fu,rho,u,image)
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
                u(y,x,0) = uProf(y) !uMax_lb
                u(y,x,1) = 0.0d0
                CALL inletZou(fu(y,x,:),u(y,x,:),rho(y,x))
            else if (image(y,x) == outlet) then
                u(y,x,0) = uProf(y) !uMax_lb
                u(y,x,1) = 0.0d0
                CALL outletZou(fu(y,x,:),u(y,x,:),rho(y,x))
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

END SUBROUTINE inletOutlet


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
SUBROUTINE stream(fu)
    USE simParam
    implicit none

    double precision, INTENT(INOUT):: fu(yDim,xDim,0:8)
    double precision:: periodicHor(yDim), periodicVert(xDim)

!	 -------------------------------------
!	 right direction
    periodicHor   = fu(:,xDim,1)
    fu(:,2:xDim,1) = fu(:,1:xDim-1,1)
    fu(:,1,1)      = periodicHor
!	 -------------------------------------
!	 up direction
    periodicVert    = fu(1,:,2)
    fu(1:yDim-1,:,2) = fu(2:yDim,:,2)
    fu(yDim,:,2)     = periodicVert
!	 -------------------------------------
!	 left direction
    periodicHor     = fu(:,1,3)
    fu(:,1:xDim-1,3) = fu(:,2:xDim,3)
    fu(:,xDim,3)     = periodicHor
!	 -------------------------------------
!	 down direction
    periodicVert  = fu(yDim,:,4)
    fu(2:yDim,:,4) = fu(1:yDim-1,:,4)
    fu(1,:,4)      = periodicVert
!	 -------------------------------------
!	 up-right direction
    periodicVert = fu(1,:,5)
    periodicHor  = fu(:,xDim,5)
    fu(1:yDim-1,2:xDim,5) = fu(2:yDim,1:xDim-1,5)
    fu(yDim,2:xDim,5)     = periodicVert(1:xDim-1)
    fu(yDim,1,5)          = periodicVert(xDim)
    fu(1:yDim-1,1,5)      = periodicHor(2:yDim)
!	 -------------------------------------
!	 up-left direction
    periodicVert = fu(1,:,6)
    periodicHor  = fu(:,1,6)
    fu(1:yDim-1,1:xDim-1,6) = fu(2:yDim,2:xDim,6)
    fu(yDim,1:xDim-1,6)     = periodicVert(2:xDim)
    fu(yDim,xDim,6)         = periodicVert(1)
    fu(1:yDim-1,xDim,6)     = periodicHor(2:yDim)
!	 -------------------------------------
!	 down-left direction
    periodicVert = fu(yDim,:,7)
    periodicHor  = fu(:,1,7)
    fu(2:yDim,1:xDim-1,7) = fu(1:yDim-1,2:xDim,7)
    fu(1,1:xDim-1,7)      = periodicVert(2:xDim)
    fu(1,xDim,7)          = periodicVert(1)
    fu(2:yDim,xDim,7)     = periodicHor(1:yDim-1)
!	 -------------------------------------
!	 down-right direction
    periodicVert = fu(yDim,:,8)
    periodicHor  = fu(:,xDim,8)
    fu(2:yDim,2:xDim,8) = fu(1:yDim-1,1:xDim-1,8)
    fu(1,2:xDim,8)      = periodicVert(1:xDim-1)
    fu(1,1,8)           = periodicVert(xDim)
    fu(2:yDim,1,8)      = periodicHor(1:yDim-1)
END SUBROUTINE stream


!	 ========================================================
!	 LBGK collision step
!	 ========================================================
SUBROUTINE collide(fu,fEqu,omega_u,image)
    USE simParam, ONLY: xDim, yDim
    USE cellConst, ONLY: wall
    implicit none

    integer, INTENT(IN):: image(yDim,xDim)
    double precision, INTENT(IN):: fEqu(yDim,xDim,0:8)
    double precision, INTENT(INOUT):: fu(yDim,xDim,0:8)
    double precision :: omega_u
    integer:: x,y,i

    do i = 0, 8
        do x = 1, xDim
            do y = 1, yDim
                if (image(y,x) /= wall) fu(y,x,i) = (1.0d0 - omega_u) * fu(y,x,i) + omega_u * fequ(y,x,i)
            end do
        end do
    end do
END SUBROUTINE collide


!END MODULE veloc