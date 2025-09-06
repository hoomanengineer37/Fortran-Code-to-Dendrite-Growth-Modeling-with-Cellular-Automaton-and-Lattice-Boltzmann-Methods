!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================
MODULE m_veloc

 implicit none

 double precision, allocatable:: fu(:,:,:), fEqu(:,:,:), u(:,:,:)
 double precision, allocatable:: rho(:,:), uSqr(:,:)
    
END MODULE m_veloc