!	 ========================================================
!	 Write the components of the velocity,component, temperature to a text file, 
!        with indices (x,y)
!	 ========================================================
SUBROUTINE writeOutput(tp,cbar,u,tStep, kp)
    USE simParam, ONLY: xDim, yDim, tMax, velo_ratio
    implicit none

    integer, INTENT(IN):: tStep
    double precision, INTENT(IN):: u(yDim,xDim,0:1)
    double precision, INTENT(IN):: cbar(yDim,xDim), tp(yDim,xDim)

    integer:: x,y, tDim, i, kprint, kp
    integer:: px(xDim*yDim), py(xDim*yDim)
    double precision:: pu(xDim*yDim), pv(xDim*yDim), pc(xDim*yDim), pt(xDim*yDim)
    

!	 ========================================================
!	 Write the components of the velocity to a Tecplot file 
!	 ========================================================
!   Tecplot header 

!    open(kp,file='output.dat')
    write(kp,1021)tMax       
    write(kp,1022)xDim,yDim
 1021    format( 'TITLE = "Time = ',I10,'"',/, &
              'VARIABLES = "X", "Y", "U Vel", "V Vel", "Solution", "Temperature"') 
 1022    format( 'ZONE I=',i6,', J=',i6,', F=BLOCK')          
         
!   Tecplot data
    tDim=xDim*yDim
    do y=1, yDim
        do x=1, xDim
            i=x+(y-1)*xDim
            px(i)=x
            py(i)=y
            pu(i)=u(y,x,0)/velo_ratio
            pv(i)=u(y,x,1)/velo_ratio
            pc(i)=cbar(y,x)
            pt(i)=tp(y,x)
        end do
    end do

    write(kp,310)(px(i),i=1,tDim)
    write(kp,310)(py(i),i=1,tDim)     
    write(kp,320)(pu(i),i=1,tDim)     
    write(kp,320)(pv(i),i=1,tDim) 
    write(kp,320)(pc(i),i=1,tDim)
    write(kp,320)(pt(i),i=1,tDim)
    
 310    format(5I10)
 320    format(5f20.10)
     close(kp)
      
END SUBROUTINE writeOutput