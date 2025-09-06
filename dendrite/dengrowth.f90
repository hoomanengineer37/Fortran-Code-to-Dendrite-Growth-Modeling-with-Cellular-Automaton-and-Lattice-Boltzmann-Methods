!	 =============================================================
!	 This part code implementing dendrite growth with CA technique
!	 =============================================================


!---------------------------------------------------------------------
Subroutine dendgrowth_init
!---------------------------------------------------------------------
! initialize dendrite growth variables
! last modification: 13-Mar-2010
  
  USE m_dengrowth
  USE SimParam, ONLY: xDim, yDim, c0

  
  IMPLICIT NONE
  INTEGER :: ns, x, y, ii, jj
   
  allocate(fs_int(yDim,xDim))
  allocate(sum_fs_int(yDim,xDim))
  allocate(fs(yDim,xDim))
  allocate(cs(yDim,xDim))
  allocate(cbar(yDim,xDim))
  allocate(CLeq(yDim,xDim))
  allocate(spin(yDim,xDim))
  allocate(spin0(yDim,xDim))
  allocate(dTr(yDim,xDim))
  allocate(dfst(yDim,xDim))


  nlayer = 1   ! integrate for calculating the properties of all neighbor cells of current cell
  PI = 4.0d0*atan(1.0d0)
  prefOrientation = 0.25d0*PI       ! Initial preferential direction of nuclei
  ml = -2.6d0                       ! ml is slope of liquidus
  kp = 0.17d0
  TLpure = 933.6d0                     ! Tlpure is the melting temperature of pure metal
  Tunder = 4.5318d0                       ! Tunder is under cooling
  aiss = 0.4d0
  GT = 0.00000024d0 

  
  TLequi = TLpure + ml*c0           ! TLequi is the temperature at equalibrium at solute c0,                                       
  TInit = TLequi - Tunder           ! TInit is the initial temperature (make t0 at temp.f90 is the same)

  nuclei_x = xDim/2                ! x-coordinate of nuclei, nuclei_x is integrate
  nuclei_y = yDim/2                ! y-coordinate of nuclei, nuclei_y is integrate


  do x = 1, xDim
    do y = 1, yDim
	 fs_int(y,x) = 0                       ! integrating the solid fraction
	 sum_fs_int(y,x) = 0
	 fs(y,x) = 0.0d0
	 cs(y,x) = 0.0d0                         ! solid concentration
	 cbar(y,x) = c0 
	 CLeq(y,x) = c0 + (TInit-TLequi)/ml
	 spin(y,x) = 50                        ! initial prefer direction of nuclei
	 spin0(y,x) = 50
	 dTr(y,x) = 0.0d0
	 dfst(y,x) = 0.0d0
 	enddo
  enddo


! initializating the nuclus

 fs(nuclei_y,nuclei_x) = 1.0d0
 cs(nuclei_y,nuclei_x) = fs(nuclei_y,nuclei_x)*c0*kp

 
 spin(nuclei_y,nuclei_x) = 0*48/90
 spin0(nuclei_y,nuclei_x) = 0*48/90


 do x = 1+nlayer, xDim-nlayer
    do y = 1+nlayer, yDim-nlayer

       if(fs(y,x).le.0.)then
	      ns = 0                   !ns is integrate
		  do ii = -nlayer, nlayer
		     do jj = -nlayer, nlayer
			    if(fs(y+jj,x+ii).ge.1.0) ns = ns + 1
			 enddo
		  enddo
		  if(ns.gt.0) fs(y,x) = 0.1d0
	   endif
	   
    enddo 
 enddo

 
END Subroutine dendgrowth_init




!=========================================================================================================
!!----------calculate the dendrite growth, the interface solute distribution, marking the interface
!=========================================================================================================
Subroutine dendgrowth_main

 USE m_dengrowth
 USE m_solute, ONLY: fc, cl
 USE SimParam, ONLY: xDim, yDim


 IMPLICIT NONE
 INTEGER :: x, y

 call dendgrowth_CA
 call growInterface(fc,fs,dfst)


!!-----------
 do x = 1+nlayer, xDim-nlayer
    do y = 1+nlayer, yDim-nlayer
      
       cbar(y,x) = fs(y,x)*cl(y,x)*kp + (1.0-fs(y,x))*cl(y,x)	
          
	enddo
 enddo
    
END Subroutine dendgrowth_main


!	 ========================================================
!	 Calculation the dendrite growth
!	 ========================================================
SUBROUTINE dendgrowth_CA

 USE m_dengrowth
 USE SimParam, ONLY: xDim, yDim, delt_time, c0, leng_ratio, dt
 USE m_temp, ONLY: tp
 USE m_solute, ONLY: cl
 
 
 IMPLICIT NONE
 INTEGER :: x, y, ii, jj, Solidcell
 double precision :: dfsx, dfsy, dfsn, dfs1, dfs2, dfs, psi

 do x = 1+nlayer, xDim-nlayer
    do y = 1+nlayer, yDim-nlayer
	   fs_int(y,x) = floor(fs(y,x))
	enddo
 enddo
 do x = 1+nlayer, xDim-nlayer
    do y = 1+nlayer, yDim-nlayer
	   dfst(y,x) = 0.0d0
	enddo
 enddo

 do x = 1+nlayer, xDim-nlayer
    do y = 1+nlayer, yDim-nlayer

       sum_fs_int(y,x) = 0
	   do ii = -nlayer, nlayer     ! count the number of the neighboring cells which are solid
	      do jj = -nlayer, nlayer
		     sum_fs_int(y,x) = sum_fs_int(y,x) + fs_int(y+jj,x+ii)
		  enddo
	   enddo
       sum_fs_int(y,x) = sum_fs_int(y,x) - fs_int(y,x)


       if(sum_fs_int(y,x).gt.0.5.and.fs(y,x).lt.1.)then  !* begin

	     do ii = -nlayer, nlayer
	        do jj = -nlayer, nlayer
		       if(fs(y+jj,x+ii).ge.1.0)then
			      spin0(y,x) = spin(y+jj,x+ii)
				  prefOrientation = spin0(y,x)*PI/96.0d0 
			   endif
		    enddo
	     enddo

	     dfsx = (fs(y,x+1) - fs(y,x-1)) / 2.0d0 * leng_ratio
	     dfsy = (fs(y+1,x) - fs(y-1,x)) / 2.0d0 * leng_ratio
	     dfsn = sqrt(dfsx*dfsx+dfsy*dfsy)
		 if(dfsn == 0.0)then
		   psi = prefOrientation
		 else
		   psi = acos(dfsx/dfsn)  ! growth direction in the interface of normal vector
		 endif
         if(dfsy.lt.0.0) psi = -psi

         dTr(y,x) = GT*dendgrowth_Curv(y,x)*(1.0d0-aiss*cos(4.0d0*(psi-prefOrientation)))

	   endif                !* end

	enddo
 enddo



 do x = 1+nlayer, xDim-nlayer
    do y = 1+nlayer, yDim-nlayer

       if(sum_fs_int(y,x).gt.0.5.and.fs(y,x).lt.1.)then  !* begin

         CLeq(y,x) = c0 + (tp(y,x)-TLequi)/ml + dTr(y,x)/ml

		 if(CLeq(y,x).gt.cl(y,x))then
			dfs1= (CLeq(y,x)-cl(y,x))/(CLeq(y,x)*(1.0d0-kp))
			dfs2= 1.0d0 - fs(y,x)
			dfs = min(dfs1,dfs2)
			dfst(y,x) = dfs/dt    !????????????? dt 	
		 else
		    dfst(y,x) = 0.0d0
		 endif

	   else                 !*middle
	     dfst(y,x) = 0.0d0
	   endif                !* end

	enddo
 enddo


!	tim += dt
!	itera++
!	tfs = 0.


 do x = 1+nlayer, xDim-nlayer
    do y = 1+nlayer, yDim-nlayer

       fs(y,x) = fs(y,x) + dt*dfst(y,x)

	   if(dfst(y,x).ne.0.0) cs(y,x) = cs(y,x) + dt*dfst(y,x)*cl(y,x)*kp

	   if(fs(y,x).lt.1.0)then   !------begin 1
	      Solidcell = 0
		  do ii = -nlayer, nlayer
		     do jj = -nlayer, nlayer
			    if(fs(y+jj,x+ii).ge.1.0) Solidcell = Solidcell + 1
				if(Solidcell.ge.6)then
				   fs(y,x) = 1.0d0
				   spin(y,x) = spin0(y,x)
				endif
			 enddo
		  enddo
	   endif                    !------end 1

       if(fs(y,x).ge.1.0)then   !------begin 2
	      dfst(y,x) = dfst(y,x) - (fs(y,x) - 1.0d0)/dt
		  fs(y,x) = 1.0d0
		  spin(y,x) = spin0(y,x)
 	   endif                    !------end 2
       
	   if(fs(y,x).lt.0.0) fs(y,x) = 0.0d0

!	   tfs = tfs + fs(i,j)   !????? tfs??

	enddo
 enddo
          
 !      tfs = tfs/(double precision) tnxy !??????tnxy 


CONTAINS


!	 Calculate the cureture at the solid-liquid interface

double precision function dendgrowth_Curv(y,x)

USE simParam, ONLY: leng_ratio

  IMPLICIT NONE
  INTEGER, INTENT(IN) :: y, x
  double precision :: dfsx, dfsy, dfsxx, dfsyy, dfsxy,cur1,cur2,cur3,cur4,dfsn
	
	dfsxx=0.
	dfsyy=0. 
	dfsxy=0.
	
	dfsyy = (fs(y+1,x)+fs(y-1,x)-2.0d0*fs(y,x))*leng_ratio*leng_ratio
	
	dfsxx = (fs(y,x+1)+fs(y,x-1)-2.0d0*fs(y,x))*leng_ratio*leng_ratio
		 
	dfsxy = (fs(y+1,x+1)-fs(y+1,x-1)-fs(y-1,x+1)+fs(y-1,x-1))/4.0d0*leng_ratio*leng_ratio
	 
	dfsx = (fs(y,x+1) - fs(y,x-1)) / 2.0d0 * leng_ratio
	dfsy = (fs(y+1,x) - fs(y-1,x)) / 2.0d0 * leng_ratio
	dfsn = sqrt(dfsx*dfsx+dfsy*dfsy)

	if(dfsn==0)then
	   dendgrowth_Curv = 0.0d0
	else 
	   cur1 = 1.0d0/(dfsn*dfsn*dfsn)
	   cur2 = 2.0d0*(dfsx)*(dfsy)*dfsxy
	   cur3 = dfsx*dfsx*dfsyy
	   cur4 = dfsy*dfsy*dfsxx
	   dendgrowth_Curv = cur1*(cur2-cur3-cur4)	
	endif	

end function dendgrowth_Curv

END SUBROUTINE dendgrowth_CA


!==============================================================================
 ! solute redistribution at the solid-liquid interface when solidification 
!==============================================================================
 
SUBROUTINE  growInterface(fc,fs,dfst)

USE m_dengrowth, ONLY: nlayer, kp
USE D2Q9COnst, ONLY: t
USE m_solute, ONLY: cl
USE SimParam, ONLY: xDim, yDim, dt

IMPLICIT NONE

double precision, INTENT(INOUT):: fc(yDim,xDim,0:8)
double precision, INTENT(IN):: fs(xDim,yDim), dfst(xDim,yDim)
 
INTEGER :: y,x,i,n,ii,jj
double precision :: delta


DO x = 1 + nlayer, xDim - nlayer
   DO y = 1 + nlayer, yDim - nlayer
   
      n = 0
      if(dfst(y,x).ne.0.0)then  !----1
      
         if (fs(y,x).lt.1.0)then  !------------------------------------2
         
            delta = (1.0d0-kp)*cl(y,x)*dfst(y,x)*dt

            do i = 0, 8
              fc(y,x,i) = fc(y,x,i) + t(i)*delta
            enddo            
			        
         else    !-----------------------------------------------------2
         
            do ii = -nlayer, nlayer
               do jj = -nlayer, nlayer
                  if(fs(y+jj,x+ii).lt.1.0) n = n + 1
               enddo
            enddo
            
            if(n.gt.0)then  !-------------------------3
              do ii = -nlayer, nlayer
                 do jj = -nlayer, nlayer
                 
                    if(fs(y+jj,x+ii).lt.1.0)then  !-------------------------3
                    
                       delta = (1.0-kp)*cl(y,x)*dfst(y,x)*dt/n

                       do i = 0, 8
                          fc(y+jj,x+ii,i) = fc(y+jj,x+ii,i) + t(i)*delta
                       enddo                          
										                     
                    endif  !-------------------------3
                    
                 enddo
              enddo
            endif !-------------------------3
            
         endif  !------------------------------------------------------2
         
      endif ! ---1
      
   ENDDO
ENDDO

END SUBROUTINE growInterface