!	 ========================================================
!	 This part code implementing a flow past a cylinder
!	 ========================================================
MODULE m_dengrowth

 implicit none

 double precision, allocatable:: fs(:,:), cs(:,:), cl_new(:,:), cl_old(:,:), CLeq(:,:), dTr(:,:), dfst(:,:), cbar(:,:)
 integer, allocatable:: fs_int(:,:), sum_fs_int(:,:), spin(:,:), spin0(:,:)

 integer :: nlayer, nuclei_x, nuclei_y
 double precision :: prefOrientation, ml, TLpure, Tunder, TLequi, TInit, kp, aiss, PI, GT
    
 
END MODULE m_dengrowth