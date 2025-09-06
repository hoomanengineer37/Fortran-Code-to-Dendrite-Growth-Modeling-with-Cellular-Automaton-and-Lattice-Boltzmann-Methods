!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================
MODULE m_veloc

 implicit none

 double precision, allocatable:: fu(:,:,:), fu_t(:,:,:), fEqu(:,:,:), u(:,:,:)
 double precision, allocatable:: rho(:,:), uSqr(:,:)
    
END MODULE m_veloc