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
    image(1,:)     = wall
    image(yDim,:)  = wall
    image(:,1)     = inlet
    image(:,xDim)  = outlet
    do x = 1, xDim
        do y = 1, yDim
        
!            if (((x-1*obstX)**2 + (y-0.2*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-1*obstX)**2 + (y-0.6*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-1*obstX)**2 + (y-1.0*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-1*obstX)**2 + (y-1.4*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-1*obstX)**2 + (y-1.8*obstY)**2) <= (obstR**2) ) image(y,x) = wall
                       
!            if (((x-2*obstX)**2 + (y-0.4*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-2*obstX)**2 + (y-0.8*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-2*obstX)**2 + (y-1.2*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-2*obstX)**2 + (y-1.6*obstY)**2) <= (obstR**2) ) image(y,x) = wall                        

!            if (((x-3*obstX)**2 + (y-0.2*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-3*obstX)**2 + (y-0.6*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-3*obstX)**2 + (y-1.0*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-3*obstX)**2 + (y-1.4*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-3*obstX)**2 + (y-1.8*obstY)**2) <= (obstR**2) ) image(y,x) = wall

!            if (((x-4*obstX)**2 + (y-0.4*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-4*obstX)**2 + (y-0.8*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-4*obstX)**2 + (y-1.2*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-4*obstX)**2 + (y-1.6*obstY)**2) <= (obstR**2) ) image(y,x) = wall  

!            if (((x-5*obstX)**2 + (y-0.2*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-5*obstX)**2 + (y-0.6*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-5*obstX)**2 + (y-1.0*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-5*obstX)**2 + (y-1.4*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-5*obstX)**2 + (y-1.8*obstY)**2) <= (obstR**2) ) image(y,x) = wall
            
!            if (((x-6*obstX)**2 + (y-0.4*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-6*obstX)**2 + (y-0.8*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-6*obstX)**2 + (y-1.2*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-6*obstX)**2 + (y-1.6*obstY)**2) <= (obstR**2) ) image(y,x) = wall  

!            if (((x-7*obstX)**2 + (y-0.2*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-7*obstX)**2 + (y-0.6*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-7*obstX)**2 + (y-1.0*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-7*obstX)**2 + (y-1.4*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-7*obstX)**2 + (y-1.8*obstY)**2) <= (obstR**2) ) image(y,x) = wall

!            if (((x-8*obstX)**2 + (y-0.4*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-8*obstX)**2 + (y-0.8*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-8*obstX)**2 + (y-1.2*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-8*obstX)**2 + (y-1.6*obstY)**2) <= (obstR**2) ) image(y,x) = wall  

!            if (((x-9*obstX)**2 + (y-0.2*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-9*obstX)**2 + (y-0.6*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-9*obstX)**2 + (y-1.0*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-9*obstX)**2 + (y-1.4*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!            if (((x-9*obstX)**2 + (y-1.8*obstY)**2) <= (obstR**2) ) image(y,x) = wall
                                                        
!!            if (((x-1*obstX)**2 + (y-0.75*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!!            if (((x-1*obstX)**2 + (y-1.25*obstY)**2) <= (obstR**2) ) image(y,x) = wall
            
!!            if (((x-2*obstX)**2 + (y-0.5*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!!            if (((x-2*obstX)**2 + (y-1.0*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!!            if (((x-2*obstX)**2 + (y-1.5*obstY)**2) <= (obstR**2) ) image(y,x) = wall

!!            if (((x-3*obstX)**2 + (y-0.75*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!!            if (((x-3*obstX)**2 + (y-1.25*obstY)**2) <= (obstR**2) ) image(y,x) = wall    

!!            if (((x-4*obstX)**2 + (y-0.5*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!!            if (((x-4*obstX)**2 + (y-1.0*obstY)**2) <= (obstR**2) ) image(y,x) = wall
!!            if (((x-4*obstX)**2 + (y-1.5*obstY)**2) <= (obstR**2) ) image(y,x) = wall                    
            
        end do
    end do

end subroutine constructImage

END MODULE ConstImage