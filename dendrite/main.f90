!	 ========================================================
       program LBLENS
!	 ========================================================

use cellConst
use D2Q9Const
use simParam
use ConstImage
use m_veloc
use m_solute
use m_temp
use m_dengrowth

implicit none

integer:: tStep, iPlot

call ComputeParam 
call constructImage
call veloc_init
call solute_init
call temp_init
call dendgrowth_init

iPlot = 1000
do tStep = 1, tMax

  call veloc_main
  call solute_main
!  call temp_main
  if(mod(tStep,tr_CA_to_LB).eq.0)call dendgrowth_main
  
  if(mod(tStep,kPlot).eq.0)then
   iPlot = iPlot + 1
   CALL writeOutput(tp,cbar,u,tStep,iPlot)
  endif
 
 write(*,2000)tStep
 2000 format('Iteration Step =',I8)
        
end do


end program LBLENS