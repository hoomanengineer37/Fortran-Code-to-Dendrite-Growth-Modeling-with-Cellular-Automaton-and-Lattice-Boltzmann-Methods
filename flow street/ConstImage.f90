!	 ========================================================
!	 Construct an array the defines the flow geometry
!	 ========================================================
MODULE ConstImage

 implicit none

 integer, allocatable:: image(:,:)
 integer:: x,y
    
CONTAINS

subroutine constructImage
    USE cellConst
    USE simParam, ONLY: xDim, yDim, obstX, obstY, obstR
    USE D2Q9Const, ONLY: v

    implicit none

    allocate(image(yDim,xDim))

    image          = fluid
    image(:,1)     = inlet
    image(:,xDim)  = outlet
    image(1,:)     = wall
    image(yDim,:)  = wall
    do x = 1, xDim
        do y = 1, yDim
            if (((x-obstX+obstR)**2 + (y-obstY)**2) <= (obstR**2) ) image(y,x) = wall
        end do
    end do

end subroutine constructImage

END MODULE ConstImage