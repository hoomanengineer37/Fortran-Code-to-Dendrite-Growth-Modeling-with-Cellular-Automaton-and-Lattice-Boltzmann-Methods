!	 ========================================================
       program LBLENS
!	 ========================================================

use cellConst
use D2Q9Const
use simParam
use ConstImage
use m_veloc

implicit none

integer:: tStep, iPlot

call ComputeParam 
call constructImage
call veloc_init


iPlot = 1000
do tStep = 1, tMax

  call veloc_main

  if(mod(tStep,kPlot).eq.0)then
   iPlot = iPlot + 1
   CALL writeOutput(u,tStep,iPlot)
  endif

 write(*,2000)tStep
 2000 format('Iteration Step =',I8)  
        
end do


end program LBLENS