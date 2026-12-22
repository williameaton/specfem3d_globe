!=====================================================================
!
!                       S p e c f e m 3 D  G l o b e
!                       ----------------------------
!
!     Main historical authors: Dimitri Komatitsch and Jeroen Tromp
!                        Princeton University, USA
!                and CNRS / University of Marseille, France
!                 (there are currently many more authors!)
! (c) Princeton University and CNRS / University of Marseille, April 2014
!
! This program is free software; you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation; either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License along
! with this program; if not, write to the Free Software Foundation, Inc.,
! 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
!
!=====================================================================

module siem_hyperbolic
  use siem_solver_mpi, only: scatter_and_assemble3, interpolate3to5
  use siem_gll_library, only:  kdble

  use constants, only: myrank, CUSTOM_REAL, NDIM, GAUSSALPHA, GAUSSBETA, &
                       ADD_TRINF, IMAIN, HYPERBOLIC_CFL, HYPERBOLIC_MIN_FREQ_HZ

  use constants, only: NGLLX,NGLLY,NGLLZ,NGLLCUBE ! SEM elmts
  use constants, only: NGLLX_INF,NGLLY_INF, &     ! Inf elmts
                       NGLLZ_INF,NGLLCUBE_INF


  use specfem_par
  use specfem_par_crustmantle
  use specfem_par_innercore
  use specfem_par_outercore
  use specfem_par_trinfinite
  use specfem_par_full_gravity

  implicit none 

  ! Public routines used in following: 
  public :: hyperbolic_prepare    ! siem_prepare_iteration
  public :: hyperbolic_solve      ! siem_solve

  ! Time derivatives of grav pot
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: pgrav1_vel, pgrav1_acc

  ! Global inverse mass matrix (dont need M only M^{-1})
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: hyp_minv1
  logical, dimension(:), allocatable :: is_finite_node

  ! Regional mass/attenuation matrices 
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: hyp_minv_ic, & 
                                hyp_minv_oc, hyp_minv_cm, hyp_minv_trinf

  ! store old RHS for ramping: 
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: stored_RHS1

  ! Vector that is K \cdot phi from local assembly for each region
  real(kind=CUSTOM_REAL), dimension(:),allocatable :: Kphi_ic, & 
        Kphi_oc, Kphi_cm, Kphi_trinf,  Kphi_inf

  ! Global K phi vector 
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: Kphi, pgrav1_assembled

  ! 
  real(kind=CUSTOM_REAL), dimension(:,:,:,:,:), allocatable :: XiFac_ic,&
      XiFac_oc, XiFac_cm, XiFac_trinf

  !
  real(kind=kdble) ::  hprime(NGLLX_INF,NGLLX_INF)

  ! Timestepping stuff: 
  integer                :: nhypiters   ! number of sub-iterations
  real(kind=CUSTOM_REAL) :: hyp_dt       ! dt 
  real(kind=CUSTOM_REAL) :: hyp_half_dt  ! dt/2
  real(kind=CUSTOM_REAL) :: hyp_half_dt2 ! dt^2 / 2
  real(kind=CUSTOM_REAL) :: cg2          ! speed c_g squared
  real(kind=CUSTOM_REAL) :: chi          ! damping factor

contains 


subroutine hyperbolic_solve_gpu()
  ! Main Driver subroutine
  ! Moved here because we need MPI calls so keep the iteration 
  ! to F90
  implicit none 

  integer :: iter 

  ! Calls C code 
  call hyp_gpu_compute_load(Mesh_pointer)

  do iter = 1, nhypiters ! use C index

    call hyp_gpu_step(iter, pgrav1)

    call scatter_and_assemble3(neq1, pgrav1, pgrav1_assembled)

    call hyp_gpu_corrector(pgrav1_assembled)
  enddo 

  call hyp_gpu_postloop()
end 






subroutine hyperbolic_prepare()
    ! Prepare the hyperbolic SIEM routine
    use specfem_par, only: SIMULATION_TYPE

    implicit none 

    ! local params: 
    integer :: ier

    real(kind=CUSTOM_REAL) :: cg, eigen_max, vp_max, lambda_min_sqrt

    ! Hyperbolic form is damped/attenuating so we will need a 
    ! Komatitsch 2016 style treatment if doing adjoint simulations
    ! for now -- dont allow this. 
    if (SIMULATION_TYPE == 3) then 
      call exit_MPI(myrank,'POISSON_SOLVER = 2 (hyperbolic) does not support SIMULATION_TYPE = 3 yet')
    endif 

    ! user output
    if (myrank == 0) then
      write(IMAIN,*) '    initializing HYPERBOLIC solver'
      call flush_IMAIN()
    endif

    ! As well as pgrav1 we will need its two time derivatives: 
    ! allocate and initialise
    allocate(pgrav1_vel(0:neq1), pgrav1_acc(0:neq1),stat=ier)
    if (ier /= 0)then
       stop 'Error allocating hyperbolic solver arrays pgrav1_vel/pgrav1_acc'
    endif 
    pgrav1_vel  = 0.0_CUSTOM_REAL
    pgrav1_acc  = 0.0_CUSTOM_REAL

    ! Initialise the old load (RHS) 
    allocate(stored_RHS1(0:neq1), stat=ier)
      if (ier /= 0)then
       stop 'Error allocating stored_RHS1 in hyperbolic_prepare' 
    endif 
    stored_RHS1 = 0.0_CUSTOM_REAL


    allocate(Kphi_cm(nnode_cm1), Kphi_ic(nnode_ic1), Kphi_oc(nnode_oc1), & 
           Kphi_trinf(nnode_trinf1), Kphi_inf(nnode_inf1), stat=ier)
    if (ier /= 0)then
       stop 'Error allocating hyperbolic solver arrays Kphi_regionals'
    endif 

    ! Construct mass matrices
    ! This must be done first because it gets used in get_extrema_MinvK_eigen
    call construct_hyp_mass_matrix()
    call prepare_Kphi_routine()


    ! Use lambda_max to determine stable CFL 
    ! NOTE: the true eigen_max should be scaled by cg^2 because
    ! our Kmatrix is computed with that factored out
    call get_extrema_MinvK_eigen(eigen_max)


    ! Max p wave speed x something 
    ! we could find this absolutely but for now approximate (with some buffer)
    vp_max = 15000.0d0 /scale_veloc
    cg = HYPERBOLIC_Vg_FAC * vp_max
    cg2 = cg*cg

    ! We can write the stable dt < 2 /omega_max (Hughes FEM book)
    ! and we found lambda = \omega^2 + i omega xi/mu 
    ! hence omega_max = \sqrt{lambda_max} but we need to add the cg^2 
    ! since it was excluded from K when computing lambda_max
    ! omega_max = cg * \sqrt{eigen_max}
    ! x 1.1 to be conservative in case we underestimated eigenmax
    ! could be absorbed into the CFL
    hyp_dt = HYPERBOLIC_CFL * 2.d0 / (cg * dsqrt(1.1d0 * eigen_max))

    ! Determine the hyperbolic material parameters:
    ! estimate lambda_min and get chi for critical damping at lambda_min 
    lambda_min_sqrt = cg * (TWO_PI * HYPERBOLIC_MIN_FREQ_HZ * scale_t / vp_max )
    chi = two * lambda_min_sqrt

    ! Check the stability bounds and estimate error: 
    ! nhypiters might not exactly hit the DT 
    ! once we have nhypiters we should recalc
    ! the hyp_dt so it lines up exactly 
    nhypiters = ceiling(deltat /hyp_dt)
    if (nhypiters.eq.0) nhypiters = 1
    if (nhypiters.lt.0)then 
      write(*,*)"nhypiters = ", nhypiters
      stop 'ERROR in nhypiters '
    endif 
    hyp_dt = deltat/nhypiters ! fix to match elastic timestep

    if(myrank.eq.0)then 
      write(*,*)"number of hyperbolic timesteps: ", nhypiters
      write(*,*)"hyperbolic dt                 : ", hyp_dt * scale_t
    endif

    hyp_half_dt = hyp_dt / 2.0_CUSTOM_REAL
    hyp_half_dt2 = hyp_dt * hyp_half_dt


    ! Prepare GPU setup  
    if(GPU_MODE)then 
      call hyperbolic_prepare_gpu()
    endif 


end subroutine 




subroutine hyperbolic_prepare_gpu()
  implicit none 
  real(kind=CUSTOM_REAL) :: dummy_rhojw(1)
  integer, allocatable :: ibool3_inf(:,:)
  integer :: i_elmt, ier

  ! Global stuff
  call hyp_gpu_prepare_global(neq1, hyp_minv1)

  ! Simulation params like chi, cg, dt
  call hyp_gpu_set_scalars(real(chi, kind=CUSTOM_REAL), cg2, hyp_dt, nhypiters)

  ! Setup the regional arrays
  call hyp_gpu_prepare_region(IREGION_INNER_CORE, nnode_ic1, NSPEC_INNER_CORE,   &
          xifac_ic, storerhojw_ic1)
  call hyp_gpu_prepare_region(IREGION_OUTER_CORE, nnode_oc1, NSPEC_OUTER_CORE,   &
          xifac_oc, storerhojw_oc1)
  call hyp_gpu_prepare_region(IREGION_CRUST_MANTLE, nnode_cm1, NSPEC_CRUST_MANTLE, &
          xifac_cm, storerhojw_cm1)
  if(ADD_TRINF)then 
    call hyp_gpu_prepare_region(IREGION_TRINFINITE, nnode_trinf1, NSPEC_TRINFINITE, & 
        xifac_trinf, dummy_rhojw)
  endif

  ! RHS stuff 
  ! Inner core
  call prepare_RHS_gpu(IREGION_INNER_CORE, NSPEC_INNER_CORE, NGLOB_INNER_CORE, ibool_inner_core, &
                        xstore_inner_core, ystore_inner_core, zstore_inner_core, &
                        nnode_ic1, inode_elmt_ic1, gdof_ic1)
  ! Outer core
  call prepare_RHS_gpu(IREGION_OUTER_CORE, NSPEC_OUTER_CORE, NGLOB_OUTER_CORE, ibool_outer_core, &
                        xstore_outer_core, ystore_outer_core, zstore_outer_core, &
                        nnode_oc1, inode_elmt_oc1, gdof_oc1)
  ! Crust mantle
  call prepare_RHS_gpu(IREGION_CRUST_MANTLE, NSPEC_CRUST_MANTLE, NGLOB_CRUST_MANTLE, ibool_crust_mantle, &
                        xstore_crust_mantle, ystore_crust_mantle, zstore_crust_mantle, &
                        nnode_cm1, inode_elmt_cm1, gdof_cm1)
  ! Trinfinite 
  if (ADD_TRINF)then 
    call prepare_RHS_gpu(IREGION_TRINFINITE, NSPEC_TRINFINITE, NGLOB_TRINFINITE, ibool_trinfinite, &
                        xstore_trinfinite, ystore_trinfinite, zstore_trinfinite, &
                        nnode_trinf1, inode_elmt_trinf1, gdof_trinf1)
  endif 

  ! Infinite elements: - send the infinite Kmat 
  ! Create the ibool3 and then send the kmat 
  allocate(ibool3_inf(NGLLCUBE_INF, NSPEC_INFINITE), stat=ier)
  if (ier /= 0) stop 'Error allocating ibool3_inf in hyperbolic_prepare_gpu'
  do i_elmt = 1, NSPEC_INFINITE
    ibool3_inf(:,i_elmt) = gdof_inf1(inode_elmt_inf1(:,i_elmt))
  enddo
  call hyp_gpu_prepare_inf(nnode_inf1, NSPEC_INFINITE, ibool3_inf, storekmat_infinite1)
  deallocate(ibool3_inf)

  allocate(pgrav1_assembled(0:neq1))

end subroutine



subroutine prepare_RHS_gpu(ireg, nelem, nglob, ibool, xstore, ystore, zstore, &
                            nnode1, inode_elmt1, gdof1)
  ! for the load, we need some extra arrays which store: 
  ! (1) ibool5 -- this is the the ibool value of the GLL5 arrays for the 
  !               27 level-1 nodes. E.g. we store (27, nelemts) where each
  !               has the global dof value from the 5gll 
  ! (2) ibool3  -- this holds the ibool in the level1 arrays 
  ! (3) BigXi   -- this is the del Xi_i / del x_j (inv jacobian) at each
  !               gll point (igll, j, i, elemtn)
  use constants, only: IFLAG_IN_FICTITIOUS_CUBE
  use siem_gll_library, only: NGNOD_INF, zwgljd, dshape_function_hex8
  use siem_math_library, only: invert

  implicit none

  integer, intent(in) :: ireg, nelem, nglob, nnode1
  integer, intent(in) :: ibool(NGLLX,NGLLY,NGLLZ,nelem)
  integer, intent(in) :: inode_elmt1(NGLLCUBE_INF,nelem), gdof1(nnode1)
  real(kind=CUSTOM_REAL), intent(in) :: xstore(nglob), ystore(nglob), zstore(nglob)

  integer, allocatable :: ibool5(:,:), ibool3(:,:)
  real(kind=CUSTOM_REAL), allocatable :: Bigxi(:,:,:,:)

  real(kind=kdble), parameter :: jalpha = 0.0_kdble, jbeta = 0.0_kdble
  real(kind=kdble) :: xigll(NGLLX_INF), wxgll(NGLLX_INF), etagll(NGLLY_INF), wygll(NGLLY_INF), &
                      zetagll(NGLLZ_INF), wzgll(NGLLZ_INF)
  real(kind=kdble) :: dshape_hex8(NDIM,NGNOD_INF,NGLLCUBE_INF)
  real(kind=CUSTOM_REAL) :: coord(NGNOD_INF,NDIM), jac(NDIM,NDIM)
  integer :: ignod(NGNOD_INF)
  integer :: i, i_elmt, ier

  allocate(ibool5(NGLLCUBE_INF,nelem), ibool3(NGLLCUBE_INF,nelem), &
           BigXi(NGLLCUBE_INF,NDIM,NDIM,nelem), stat=ier)
  if (ier /= 0) stop 'Error allocating arrays in prepare_load_gpu'
  BigXi(:,:,:,:) = 0.0_CUSTOM_REAL

  ! The usual GLL stuff 
  call zwgljd(xigll,   wxgll, NGLLX_INF, jalpha, jbeta)
  call zwgljd(etagll,  wygll, NGLLY_INF, jalpha, jbeta)
  call zwgljd(zetagll, wzgll, NGLLZ_INF, jalpha, jbeta)
  call dshape_function_hex8(NDIM, NGNOD_INF, NGLLX_INF, NGLLY_INF, NGLLZ_INF, NGLLCUBE_INF, &
                            xigll, etagll, zetagll, dshape_hex8)

  do i_elmt = 1, nelem
    ibool5(:,i_elmt) = reshape(ibool(1:NGLLX:2,1:NGLLY:2,1:NGLLZ:2,i_elmt), (/NGLLCUBE_INF/)) - 1
    ibool3(:,i_elmt)  = gdof1(inode_elmt1(:,i_elmt))

    ! fictitious central-cube elements: leave dxidx = 0 (their rhojw is 0 too)
    if (ireg == IREGION_INNER_CORE) then
      if (idoubling_inner_core(i_elmt) == IFLAG_IN_FICTITIOUS_CUBE) cycle
    endif

    ! EXODUS corner order, as in SIEM_prepare_solver_preintegrate3
    ignod(1)   = ibool(1,1,1,i_elmt);             ignod(2) = ibool(NGLLX,1,1,i_elmt)
    ignod(3)   = ibool(NGLLX,NGLLY,1,i_elmt);     ignod(4) = ibool(1,NGLLY,1,i_elmt)
    ignod(5)   = ibool(1,1,NGLLZ,i_elmt);         ignod(6) = ibool(NGLLX,1,NGLLZ,i_elmt)
    ignod(7)   = ibool(NGLLX,NGLLY,NGLLZ,i_elmt); ignod(8) = ibool(1,NGLLY,NGLLZ,i_elmt)
    coord(:,1) = xstore(ignod(:))
    coord(:,2) = ystore(ignod(:))
    coord(:,3) = zstore(ignod(:))

    do i = 1, NGLLCUBE_INF
      ! jac(k,d) = dx_d/dxi_k; after inversion jac(d,k) = dxi_k/dx_d
      jac(:,:) = real(matmul(dshape_hex8(:,:,i), coord), kind=CUSTOM_REAL)
      call invert(jac)
      BigXi(i,:,:,i_elmt) = jac(:,:)
    enddo
  enddo

  if(ireg == IREGION_TRINFINITE)then 
    call hyp_gpu_prepare_trinf(ireg, nelem, ibool3)
  else 
    call hyp_gpu_prepare_rhs(ireg, nelem, ibool5, ibool3, BigXi)
  endif 
  
  deallocate(ibool5, ibool3, BigXi)

end subroutine




subroutine prepare_Kphi_routine()
  ! Some parts of the Kphi calculation can be pre-calculated 
  ! in my notation this matrix (symmetric) is capital Xi 
  implicit none 
  allocate(XiFac_ic(6, NGLLX_INF, NGLLY_INF, NGLLZ_INF, NSPEC_INNER_CORE), &
           XiFac_oc(6, NGLLX_INF, NGLLY_INF, NGLLZ_INF, NSPEC_OUTER_CORE), &
           XiFac_cm(6, NGLLX_INF, NGLLY_INF, NGLLZ_INF, NSPEC_CRUST_MANTLE))  

  call regional_XiFac(xifac_ic, ibool_inner_core, xstore_inner_core, &
                      ystore_inner_core, zstore_inner_core, & 
                      NSPEC_INNER_CORE, NGLOB_INNER_CORE, .true.)
  call regional_XiFac(xifac_oc, ibool_outer_core, xstore_outer_core, &
                      ystore_outer_core, zstore_outer_core, & 
                      NSPEC_OUTER_CORE, NGLOB_OUTER_CORE, .false.)
  call regional_XiFac(XiFac_cm, ibool_crust_mantle, xstore_crust_mantle, &
                      ystore_crust_mantle, zstore_crust_mantle, & 
                      NSPEC_CRUST_MANTLE, NGLOB_CRUST_MANTLE, .false.)

  if (ADD_TRINF)then 
      allocate(XiFac_trinf(6, NGLLX_INF, NGLLY_INF, NGLLZ_INF, NSPEC_TRINFINITE)) 
      call regional_XiFac(XiFac_trinf, ibool_trinfinite, xstore_trinfinite,&
                          ystore_trinfinite, zstore_trinfinite, NSPEC_TRINFINITE,& 
                          NGLOB_TRINFINITE, .false.)
  endif 

end subroutine


subroutine regional_XiFac(xifac_reg, ibool, xstore, ystore, zstore, nelem, nglob, isIC)
  use siem_gll_library, only: NGNOD_INF, zwgljd, dshape_function_hex8, gll_quadrature, kdble
  use siem_math_library, only: determinant,invert
  use specfem_par_innercore, only: idoubling_inner_core

  implicit none 
  logical :: isIC
  integer :: nelem, nglob
  integer,intent(in)     :: ibool(NGLLX,NGLLY,NGLLZ,nelem)
  real(kind=CUSTOM_REAL),intent(in) :: xstore(nglob), ystore(nglob), zstore(nglob)
  real(kind=CUSTOM_REAL) :: xifac_reg(6, NGLLX_INF, NGLLY_INF, NGLLZ_INF, nelem)
  real(kind=CUSTOM_REAL) :: coord(NGNOD_INF,NDIM), jac(NDIM,NDIM)
  real(kind=kdble) :: dshape_hex8(NDIM,NGNOD_INF,NGLLCUBE_INF)
  real(kind=kdble) :: xigll1(NGLLX_INF),wxgll1(NGLLX_INF)
  real(kind=kdble) :: etagll1(NGLLY_INF),wygll1(NGLLY_INF)
  real(kind=kdble) :: zetagll1(NGLLZ_INF),wzgll1(NGLLZ_INF)

  integer :: comp, i,j,k, i_elmt, igll 
  real(kind=CUSTOM_REAL) ::  xifac_tmp(6)
  real(kind=kdble) :: gllw(NGLLCUBE_INF), detjac, gll_points(NDIM,NGLLCUBE_INF)
  integer :: ignod(NGNOD_INF)
  real(kind=kdble) :: lagrange_gll(NGLLCUBE_INF,NGLLCUBE_INF)
  real(kind=kdble) :: dlagrange_gll(NDIM,NGLLCUBE_INF,NGLLCUBE_INF)



  ! Get the lagrange in each direction at GLLs 
  call zwgljd(xigll1,   wxgll1, NGLLX_INF, real(GAUSSALPHA, 8), real(GAUSSBETA,8))
  call zwgljd(etagll1,  wygll1, NGLLY_INF, real(GAUSSALPHA, 8), real(GAUSSBETA,8))
  call zwgljd(zetagll1, wzgll1, NGLLZ_INF, real(GAUSSALPHA, 8), real(GAUSSBETA,8))
  ! get derivatives of shape functions for 8-noded hex
  call dshape_function_hex8(NDIM,NGNOD_INF,NGLLX_INF,NGLLY_INF,NGLLZ_INF,NGLLCUBE_INF, &
                            xigll1,etagll1,zetagll1,dshape_hex8)

   call gll_quadrature(NDIM, NGLLX_INF, NGLLY_INF, NGLLZ_INF, NGLLCUBE_INF, &
                       gll_points, gllw, lagrange_gll, dlagrange_gll)

  xifac_reg = zero 

  do i_elmt = 1, nelem


    ! Get coords of the element corners
    ignod(1) = ibool(1,1,1,i_elmt);             ignod(2) = ibool(NGLLX,1,1,i_elmt)
    ignod(3) = ibool(NGLLX,NGLLY,1,i_elmt);     ignod(4) = ibool(1,NGLLY,1,i_elmt)
    ignod(5) = ibool(1,1,NGLLZ,i_elmt);         ignod(6) = ibool(NGLLX,1,NGLLZ,i_elmt)
    ignod(7) = ibool(NGLLX,NGLLY,NGLLZ,i_elmt); ignod(8) = ibool(1,NGLLY,NGLLZ,i_elmt)
    coord(:,1) = xstore(ignod)
    coord(:,2) = ystore(ignod)
    coord(:,3) = zstore(ignod)

    ! Compute jacobian for each gll in the element: 
    do k = 1,NGLLZ_INF
      do j = 1,NGLLY_INF
        do i = 1,NGLLX_INF
          igll = NGLLX_INF*NGLLY_INF*(k-1) + NGLLX_INF*(j-1) + i
          jac = real(matmul(dshape_hex8(:,:,igll), coord), kind=CUSTOM_REAL)
          detjac  = determinant(jac)
          call invert(jac)
       
          xifac_tmp = zero 
          do comp = 1, 3
            xifac_tmp(1) = xifac_tmp(1) +  jac(comp,1)*jac(comp,1) !11
            xifac_tmp(2) = xifac_tmp(2) +  jac(comp,2)*jac(comp,2) !22
            xifac_tmp(3) = xifac_tmp(3) +  jac(comp,3)*jac(comp,3) !33
            xifac_tmp(4) = xifac_tmp(4) +  jac(comp,1)*jac(comp,2) !12
            xifac_tmp(5) = xifac_tmp(5) +  jac(comp,1)*jac(comp,3) !13
            xifac_tmp(6) = xifac_tmp(6) +  jac(comp,2)*jac(comp,3) !23
          enddo 
      
          ! The GPU mode uses these arays but doesn't cycle out the
          ! ficticious IC elements so here set them to be 0 so they 
          ! multiply to nothing 
          xifac_reg(:,i,j,k,i_elmt) = xifac_tmp * detjac * gllw(igll)
          if (isIC .and. &
             idoubling_inner_core(i_elmt) == IFLAG_IN_FICTITIOUS_CUBE)&
             xifac_reg(:,i,j,k,i_elmt) = zero

        enddo
      enddo 
    enddo 
  enddo 



end subroutine


subroutine get_extrema_MinvK_eigen(lambda_max)
  ! The timestepping stability depends on the maximum eigenvalue of M^{-1}K 
  ! Which we can find using a power method: 
  ! https://interactivetextbooks.tudelft.nl/linear-algebra/Chapter9/PowerMethod.html
  ! Goal is to A^k v ≈ λ^k 
  ! To do this we do the following: 
  ! (1) Create a vector, x, of size neq and initialise with some values 
  ! (2) Loop iterations: 
  !     i.    Solve (M^{-1}K)x = y 
  !     ii.   set x_new = y/max(abs(y))
  !     iii.  Repeat
  ! TO DO - add reliable lambda min
    use siem_math_library_mpi, only: maxvec,minvec

  implicit none 

  integer :: i 
  real(kind=CUSTOM_REAL) :: xvec(0:neq1), Kpotass(0:neq1)
  real(kind=CUSTOM_REAL) :: mu, xmax, lambda_max, sigma
  

  ! (1) Initialise the xvec as 1, -1, 1 etc
  ! We will assemble this xvec across ranks. To avoid an extra array
  ! lets put it into Kpotass and then assemble it into xvec (use Kpotass)
  ! as a tmp array
  do i = 1, neq1 
    Kpotass(i) = real(1 - 2*mod(i,2), kind=CUSTOM_REAL)
  enddo 
  Kpotass(0) = zero 
  call scatter_and_assemble3(neq1, Kpotass, xvec)
  Kpotass = zero

  ! (2) Loop until converged: 
  do i = 1, HYPERBOLIC_NPITERS

    xmax = maxvec(abs(xvec))

    ! Compute action of K on xvec - answer stored in Kpot 
    call compute_Kphi(xvec)

    ! Create the global Kpot 
    call scatter_and_assemble3(neq1, Kphi, Kpotass)


    ! Divide by mass matrix 
    Kpotass    = hyp_minv1 * Kpotass
    Kpotass(0) = 0.0_CUSTOM_REAL

    ! Find maximum value of y 
    mu = maxvec(abs(Kpotass))

    ! at converge, x is the eigenvector and so 
    ! in general we should be more careful here because really what we need is 
    ! the division of the values that are maximum in the abs sense, but with 
    ! their correct sign (in case lambda is -ve) but in our case all lambda
    ! should be positive so find to do this
    lambda_max = dble(mu) / dble(xmax)

    ! new x that isnt assembled 
    xvec = Kpotass/mu
  enddo ! HYPERBOLIC_NPITERS


  ! -- Minimum eigenvalue - shifted system -- 
  ! Use sigma larger than lambda_max and then 
  ! Look for eigen of sigma I - M^{-1}K

  sigma = lambda_max*1.1d0

  ! (1) Initialise the xvec as 1, -1, 1 etc
  ! Here we use a smooth starting value since we are looking for the 
  ! smoothest mode - dont need to assemble across ranks, already consistent
  ! since all 1s
  do i = 1, neq1 
    xvec(i) = 1.0d0
  enddo 

  ! ! (2) Loop until converged: 
  ! do i = 1, HYPERBOLIC_NPITERS

  !   xmax = maxvec(abs(xvec))

  !   ! Compute action of K on xvec - answer stored in Kpot 
  !   call compute_Kphi(xvec)

  !   ! Create the global Kpot 
  !   call scatter_and_assemble3(neq1, Kphi, Kpotass)


  !   ! Divide by mass matrix 
  !   Kpotass    = sigma * xvec  -  hyp_minv1 * Kpotass
  !   Kpotass(0) = 0.0_CUSTOM_REAL

  !   ! Find maximum value of y 
  !   mu = maxvec(abs(Kpotass))

  !   ! store in lambda_min so not to overwrite lambda_max above
  !   ! this is lambda max of this shifted system 
  !   ! we then perform 
  !   lambda_min = dble(mu) / dble(xmax)

  !   ! new x that isnt assembled 
  !   xvec = Kpotass/mu

  !   if(myrank.eq.0)then 
  !     write(*,*)"iter = ", i, lambda_min
  !   endif 
  ! enddo ! HYPERBOLIC_NPITERS
  !lambda_min = sigma - lambda_min

  if(myrank.eq.0)then
    write(*,*)"Hyperbolic max lambda: ", lambda_max
  endif 
end subroutine



subroutine construct_hyp_mass_matrix()
  ! Creates the mass matrix
  ! for the hyperbolic SIEM system for all regions of domain

  use constants, only: IREGION_INNER_CORE, IREGION_OUTER_CORE, & 
                       IREGION_CRUST_MANTLE, IREGION_TRINFINITE
  
  implicit none 
  integer :: i 
  real(kind=CUSTOM_REAL) :: infinite_mass, Ksum, Msum, Ksum_all, Msum_all

  ! Allocate relevant arrays
  call allocate_mass_matrices()

  ! ------------  Build mass for each region: ------------
  ! For each finite region, assemble the mass/attenuation matrices
  ! These are regional and would require assembly to a global array
  ! (inc MPI comms at slice boundaries)
  ! -- inner core 
  call regional_hyp_mass_att(IREGION_INNER_CORE, NSPEC_INNER_CORE, NGLLCUBE, & 
                             NGLOB_INNER_CORE, hyp_minv_ic,                  & 
                             ibool_inner_core, inode_elmt_ic1,               & 
                             xstore_inner_core, ystore_inner_core,           &
                             zstore_inner_core, nnode_ic1)

  ! -- outer core 
  call regional_hyp_mass_att(IREGION_OUTER_CORE, NSPEC_OUTER_CORE, NGLLCUBE, & 
                             NGLOB_OUTER_CORE, hyp_minv_oc,                  & 
                             ibool_outer_core, inode_elmt_oc1,               & 
                             xstore_outer_core, ystore_outer_core,           &
                             zstore_outer_core, nnode_oc1)
  ! -- crust mantle
  call regional_hyp_mass_att(IREGION_CRUST_MANTLE, NSPEC_CRUST_MANTLE, NGLLCUBE, & 
                             NGLOB_CRUST_MANTLE, hyp_minv_cm,                    & 
                             ibool_crust_mantle, inode_elmt_cm1,                 & 
                             xstore_crust_mantle, ystore_crust_mantle,           &
                             zstore_crust_mantle, nnode_cm1)
  ! -- trinf
  if(ADD_TRINF)then 
    call regional_hyp_mass_att(IREGION_TRINFINITE, NSPEC_TRINFINITE, NGLLCUBE,  & 
                               NGLOB_TRINFINITE, hyp_minv_trinf,              & 
                               ibool_trinfinite, inode_elmt_trinf1,        & 
                               xstore_trinfinite, ystore_trinfinite,            &
                               zstore_trinfinite, nnode_trinf1)
  endif 

  ! ------------  Assemble mass over the MPI slices: ------------
  ! -- inner core
  call assemble_MPI_scalar(NPROCTOT_VAL, nnode_ic1, &
                          hyp_minv_ic, &
                          num_interfaces_inner_core1, max_nibool_interfaces_inner_core1, &
                          nibool_interfaces_inner_core1, ibool_interfaces_inner_core1, &
                          my_neighbors_inner_core1)

  ! -- outer core
  call assemble_MPI_scalar(NPROCTOT_VAL, nnode_oc1, &
                          hyp_minv_oc, &
                          num_interfaces_outer_core1, max_nibool_interfaces_outer_core1, &
                          nibool_interfaces_outer_core1, ibool_interfaces_outer_core1, &
                          my_neighbors_outer_core1)

  ! -- crust mantle
  call assemble_MPI_scalar(NPROCTOT_VAL, nnode_cm1, &
                          hyp_minv_cm, &
                          num_interfaces_crust_mantle1, max_nibool_interfaces_crust_mantle1, &
                          nibool_interfaces_crust_mantle1, ibool_interfaces_crust_mantle1, &
                          my_neighbors_crust_mantle1)
  ! -- trinf layer 
  if (ADD_TRINF) then
    call assemble_MPI_scalar(NPROCTOT_VAL, nnode_trinf1, & 
                             hyp_minv_trinf, num_interfaces_trinfinite1, & 
                             max_nibool_interfaces_trinfinite1, &
                             nibool_interfaces_trinfinite1, &
                             ibool_interfaces_trinfinite1, &
                             my_neighbors_trinfinite1)
  endif 



  ! ------------  Assemble global mass matrix : ------------
  ! initialise 
  hyp_minv1 = 0.0_CUSTOM_REAL
  
  ! Monitor which nodes are from these regions 
  is_finite_node(:) = .false.

  ! -- inner core contribution 
  do i = 1, nnode_ic1
    hyp_minv1(gdof_ic1(i)) = hyp_minv1(gdof_ic1(i)) + hyp_minv_ic(i)
    is_finite_node(gdof_ic1(i)) = .true.
  enddo 

  ! -- outer core contribution 
  do i = 1, nnode_oc1
    hyp_minv1(gdof_oc1(i)) = hyp_minv1(gdof_oc1(i)) + hyp_minv_oc(i)
    is_finite_node(gdof_oc1(i)) = .true.
  enddo 

  ! -- crust mantle contribution 
  do i = 1, nnode_cm1
    hyp_minv1(gdof_cm1(i)) = hyp_minv1(gdof_cm1(i)) + hyp_minv_cm(i)
    is_finite_node(gdof_cm1(i)) = .true.
  enddo 

  ! -- trinf contribution 
  if (ADD_TRINF)then 
    do i = 1, nnode_trinf1
      hyp_minv1(gdof_trinf1(i)) = hyp_minv1(gdof_trinf1(i)) + hyp_minv_trinf(i)
      is_finite_node(gdof_trinf1(i)) = .true.
    enddo 
  endif 

  ! --------- Infinite elements mass contribution ---------
  ! The infinite elements need some kind of "mass" attached to them also
  ! The issue here is that we have an integral of the form 
  ! \sum_a \sum_b \int \mu \tilde{\phi}_a L_a \ddot{\phi}_b L_b dV
  ! where the tilde is for a test function and ddot{phi} is the acc. of 
  ! phi and L is the Lagrange poly. Becuase we force phi to be 0 at infty
  ! this is essentially a sum over the GLLs excluding the GLLs for \xi = +1
  ! meaning we can write the lagrangian as a finite polynomail of \xi
  ! multiplied by (1 - \xi) and from the shape functions that define
  ! the geometry xi \propto 1/r meaning the Lagrange are \propto 1/r
  ! -- the jacobian dr/dxi \propto r^2 so in the end we get an integrand
  ! that is a function of r^2 -- i.e. it blows up as r--> infty
  ! I dont think this is an issue for the stiffness matrix since we take
  ! gradients of the Lagrange polys. 
  !infinite_mass  = 2.0d0
  ! use average M/K diagonal value in the region nearby 
  Ksum = zero
  Msum = zero 
  if(ADD_TRINF)then 
    ! use top of trinf
    do i = 1, nnode_trinf1
      Ksum = Ksum + dprecon1(gdof_trinf1(i))
      Msum = Msum + hyp_minv1(gdof_trinf1(i))
    enddo 
    ! reduce all over all ranks: 
    call sum_all_all_cr(Ksum, Ksum_all)
    call sum_all_all_cr(Msum, Msum_all)
    infinite_mass = Ksum_all/Msum_all
  else 
    ! use top of Crust mantle
    do i = 1, nnode_cm1
      Ksum = Ksum + dprecon1(gdof_cm1(i))
      Msum = Msum + hyp_minv1(gdof_cm1(i))
    enddo 
    ! reduce all over all ranks: 
    call sum_all_all_cr(Ksum, Ksum_all)
    call sum_all_all_cr(Msum, Msum_all)
    infinite_mass = Msum_all/Ksum_all
  endif 


  ! --------- Compute global mass inverse ---------
  do i = 1, neq1
    if (.not.is_finite_node(i))then 
      ! infinite element node 
      hyp_minv1(i) = infinite_mass * dprecon1(i) ! scaled version of Klocal
    endif

    if (hyp_minv1(i) <= 0.0_CUSTOM_REAL) then 
      call exit_MPI(myrank,'Error: hyp_mass matrix has 0 mass (so infinite inverse)')
    endif 

    hyp_minv1(i) = 1.0_CUSTOM_REAL / hyp_minv1(i)
  enddo

  ! ------------------ Cleanup ------------------
  call cleanup_local_massatt_arrays()

  write(*,*)"Finished constructing hyperbolic mass on ", myrank
end 


subroutine regional_hyp_mass_att(iregion, nelem, ngll, nglob, reg_minv, & 
          ibool_reg, inode_elmt1, xcoords, ycoords, zcoords, nnode1)
  ! Creates the regional mass matrix
  ! only mass_inv is only assembled globally

  use constants, only: IFLAG_IN_FICTITIOUS_CUBE
  use specfem_par_innercore, only: idoubling_inner_core
  use siem_gll_library, only: NGNOD_INF, zwgljd, dshape_function_hex8, &
                              gll_quadrature, kdble
  use siem_math_library, only: determinant


  implicit none 
  integer, intent(in) :: iregion , nnode1    ! region of interest
  integer, intent(in) :: nelem, ngll, nglob ! number of elements & gll pts 
  integer, intent(in) :: ibool_reg(NGLLX,NGLLY,NGLLZ,NELEM)  ! ibool for region
  integer, intent(in) :: inode_elmt1(NGLLCUBE_INF, NELEM)  ! ibool as (igll, elmt)
  real(kind=CUSTOM_REAL), intent(in) :: xcoords(nglob), ycoords(nglob), zcoords(nglob)
  real(kind=CUSTOM_REAL),intent(out) :: reg_minv(nnode1)


  ! local params: 
  integer :: igll, i_elmt
  integer :: ignod(NGNOD_INF)
  real(kind=CUSTOM_REAL) :: detjac
  real(kind=CUSTOM_REAL) :: coord(NGNOD_INF, NDIM)
  real(kind=CUSTOM_REAL) :: jac(NDIM, NDIM)
  real(kind=kdble) :: xigll1(NGLLX_INF), etagll1(NGLLY_INF), zetagll1(NGLLZ_INF), & 
                      wxgll1(NGLLX_INF),  wygll1(NGLLY_INF),   wzgll1(NGLLZ_INF)
  real(kind=kdble) :: gll_weights(NGLLCUBE_INF), gll_points(NDIM, NGLLCUBE_INF)
  real(kind=kdble) :: dshape_hex8(NDIM,NGNOD_INF,NGLLCUBE_INF)


  real(kind=kdble) :: lagrange_gll(NGLLCUBE_INF,NGLLCUBE_INF)
  real(kind=kdble) :: dlagrange_gll(NDIM,NGLLCUBE_INF,NGLLCUBE_INF)

  reg_minv(:) = 0.0_CUSTOM_REAL

  ! Get the lagrange in each direction at GLLs 
  call zwgljd(xigll1,   wxgll1, NGLLX_INF, GAUSSALPHA, GAUSSBETA)
  call zwgljd(etagll1,  wygll1, NGLLY_INF, GAUSSALPHA, GAUSSBETA)
  call zwgljd(zetagll1, wzgll1, NGLLZ_INF, GAUSSALPHA, GAUSSBETA)

  ! get derivatives of shape functions for 8-noded hex
  call dshape_function_hex8(NDIM, NGNOD_INF, NGLLX_INF, NGLLY_INF, NGLLZ_INF, & 
                            NGLLCUBE_INF, xigll1, etagll1, zetagll1, dshape_hex8)

  ! compute gauss-lobatto-legendre quadrature information
  call gll_quadrature(NDIM, NGLLX_INF, NGLLY_INF, NGLLZ_INF, NGLLCUBE_INF, &
   gll_points, gll_weights, lagrange_gll, dlagrange_gll)

  hprime(:,:) = real(dlagrange_gll(1,1:NGLLX_INF,1:NGLLX_INF), kind=CUSTOM_REAL)


  ! Loop over elements: 
  do i_elmt = 1, nelem 

  ! skip the duplicated/fictional IC elements
    if (iregion == IREGION_INNER_CORE) then
      if (idoubling_inner_core(i_elmt) == IFLAG_IN_FICTITIOUS_CUBE) cycle
    endif

    ! Required for computing jacobian/att matrix
    ! logic copied from poisson_stiffness
    ignod(1) = ibool_reg(1,1,1,i_elmt)
    ignod(2) = ibool_reg(NGLLX,1,1,i_elmt)
    ignod(3) = ibool_reg(NGLLX,NGLLY,1,i_elmt)
    ignod(4) = ibool_reg(1,NGLLY,1,i_elmt)
    ! second-last corner nodes
    ignod(5) = ibool_reg(1,1,NGLLZ,i_elmt)
    ignod(6) = ibool_reg(NGLLX,1,NGLLZ,i_elmt)
    ignod(7) = ibool_reg(NGLLX,NGLLY,NGLLZ,i_elmt)
    ignod(8) = ibool_reg(1,NGLLY,NGLLZ,i_elmt)

    ! Coordinates of corner nodes
    coord(:,1) = xcoords(ignod(:))
    coord(:,2) = ycoords(ignod(:))
    coord(:,3) = zcoords(ignod(:))

    do igll = 1, NGLLCUBE_INF

      ! Compute jacobian for this gll point 
      jac = real(matmul(dshape_hex8(:,:,igll),coord),kind=CUSTOM_REAL)
      detjac = determinant(jac)

      ! Contribution to mass for this region 
      reg_minv(inode_elmt1(igll, i_elmt)) =            & 
              reg_minv(inode_elmt1(igll, i_elmt))     &
            + (detjac * real(gll_weights(igll), kind=CUSTOM_REAL))

    enddo ! ngll
  enddo ! nelem 

end subroutine


subroutine allocate_mass_matrices()
  ! allocates relevant arrays for mass matrices 
  implicit none 
  integer :: ier 

  ! Allocate the mass matrices/Kphi for finite regions
  allocate(hyp_minv_ic(nnode_ic1), &
           hyp_minv_oc(nnode_oc1), & 
           hyp_minv_cm(nnode_cm1), &
           hyp_minv1(0:neq1),      & ! global matrix (array) 
           Kphi(0:neq1),           & ! global Kphi  (array) 
           is_finite_node(0:neq1), & ! maps the inf nodes
           stat=ier)

  if (ier /= 0)then 
     stop "Error alloc hypmass_finite arrays in allocate_mass_matrices "
  endif 

  ! Allocate mass for trinf layer if exists
  if(ADD_TRINF) then 
    allocate(hyp_minv_trinf(nnode_trinf1), stat=ier)
    if (ier /= 0)then 
      stop "Error alloc hyp_mass_trinf arrays in allocate_mass_matrices"
    endif 
  endif 
end subroutine





subroutine cleanup_local_massatt_arrays()
  ! deallocates regional arrays no longer required
    implicit none 
    deallocate(hyp_minv_ic, hyp_minv_oc, hyp_minv_cm)
    if(ADD_TRINF)deallocate(hyp_minv_trinf)
end subroutine





subroutine hyperbolic_solve()
  ! Solve the damped gravity hyperbolic equation of N timesteps within
  ! this single elastic timestep 
  use siem_poisson, only: compute_poisson_load3
  use specfem_par_full_gravity, only: gravload1

  implicit none 

  real(kind=CUSTOM_REAL) :: real_nhypiters, iter_frac
  integer :: iter 
  ! ------------- DETERMINE THE RHS -------------
  ! The RHS is a function of the displacement. We know it at the current
  ! timestep and have already calculated (from the elastic predictor step)
  ! the displacement at the new timestep. So now we want to 
  ! ramp between these two values over the nhyp iterations (that is, at
  ! iter = 1 we have the RHS from s(t) and by nhypiters we have the RHS
  ! due to s(t+dt)
  call compute_poisson_load3()


  real_nhypiters = real(nhypiters, kind=CUSTOM_REAL)

  do iter = 1, nhypiters 

    iter_frac = real(iter, kind=CUSTOM_REAL)/real_nhypiters

    ! Predictor step for displacement
    pgrav1 = pgrav1 + pgrav1_vel * hyp_dt + pgrav1_acc * hyp_half_dt2

    ! Reuse vel array for predictor vel since we just add dt/2 acc
    pgrav1_vel = pgrav1_vel + hyp_half_dt * pgrav1_acc

    ! Calculation of acceleration
    ! Overall:  we have M acc + C vel + cg^2 K disp = cg^2 F
    ! and we want acc = M^{-1} (cg^2 F - cg^2 K disp - C vel) 
    !             acc = cg^2 M^{-1} (F - K disp) - M^{-1} C vel)
    ! the M and C matrix have the same form because we are assuming they 
    ! have constant mass/damping values µ and χ. 
    !   M = µ ∫ ∂^2_t \phi \test dV  =  µ A \pgrav_acc
    !   C = χ ∫ ∂_t \phi \test   dV  =  χ A \pgrav_vel
    ! where A is the same matrix, hence we could 
    !   acc = cg^2 M^{-1} (F - K disp) - χ/µ vel)
    ! ------------------------------------------------------------------
    ! Current RHS is combo of old and new load depending on timestep
    ! force = iter_frac*gravload1 + (1.0d0-iter_frac) * stored_RHS1
    call compute_Kphi(pgrav1)

    ! Compute the force (RHS)
    ! cg^2 x (F - Kphi ) -- store it in Kphi for ease of use 
    Kphi(:) = cg2 * ( ((1.0_CUSTOM_REAL - iter_frac) * stored_RHS1(:) + & 
                        iter_frac * gravload1(:))                       & 
                      - Kphi(:) )

    ! This thing has not been assembled over MPI
    ! Scatter this 'global' thing regionally, then assemble over MPI, then 
    ! gather globally
    ! We will use the gathered global array to get acceleration by dividing
    ! by mass matrix, hence use pgrav1_acc as the global array for RHS 
    call scatter_and_assemble3(neq1, Kphi, pgrav1_acc)

    ! Now multiply pgrav1_acc by inverse mass matrix to get the true acc 
    pgrav1_acc = ((pgrav1_acc * hyp_minv1) - chi * pgrav1_vel)/(1 + chi*hyp_half_dt)

    ! corrector step: 
    pgrav1_vel = pgrav1_vel + hyp_half_dt * pgrav1_acc

    ! Enfore BC: phi(r=infty) = 0 (and derivs)
    pgrav1(0)      = 0.0_CUSTOM_REAL
    pgrav1_vel(0)  = 0.0_CUSTOM_REAL
    pgrav1_acc(0)  = 0.0_CUSTOM_REAL
  enddo ! end of substeps

  ! Store the load for the next time: 
  stored_RHS1(:) = gravload1(:)

  ! We now have the updated pgrav, we need to pass it back to the regional
  ! arrays for coupling to the elastic system. We also require it at 5 GLL 
  ! instead of 3 so need to interpolate upwards 
  pgrav_ic1(:) = pgrav1(gdof_ic1(:))
  pgrav_oc1(:) = pgrav1(gdof_oc1(:))
  pgrav_cm1(:) = pgrav1(gdof_cm1(:))
  if (ADD_TRINF)then 
     pgrav_trinf1(:) = pgrav1(gdof_trinf1(:))
  endif 
  pgrav_inf1(:) = pgrav1(gdof_inf1(:))

  call interpolate3to5(NSPEC_INNER_CORE,NGLOB_INNER_CORE,nnode_ic1, &
                       inode_elmt_ic,nmir_ic,inode_map_ic,is_active_gll,&
                       igll_active_on,pgrav_ic1,pgrav_ic)

  call interpolate3to5(NSPEC_OUTER_CORE,NGLOB_OUTER_CORE,nnode_oc1, &
                       inode_elmt_oc,nmir_oc,inode_map_oc,is_active_gll,&
                       igll_active_on,pgrav_oc1,pgrav_oc)

  call interpolate3to5(NSPEC_CRUST_MANTLE,NGLOB_CRUST_MANTLE,nnode_cm1, &
                       inode_elmt_cm,nmir_cm,inode_map_cm,is_active_gll,&
                       igll_active_on,pgrav_cm1,pgrav_cm)

  if (ADD_TRINF) then
    call interpolate3to5(NSPEC_TRINFINITE,NGLOB_TRINFINITE,nnode_trinf1, &
                         inode_elmt_trinf,nmir_trinf,inode_map_trinf,&
                         is_active_gll,igll_active_on,pgrav_trinf1,pgrav_trinf)
  endif

  call interpolate3to5(NSPEC_INFINITE,NGLOB_INFINITE,nnode_inf1, &
                       inode_elmt_inf,nmir_inf,inode_map_inf,is_active_gll,&
                       igll_active_on,pgrav_inf1,pgrav_inf)


end subroutine 



subroutine compute_Kphi(phi)
  ! Computes the local matrix vector product K\phi for all regions 
  ! and assembles globally the resulting vector (kphi)
  ! Because this gets re-used in the power iters, we will also 
  ! pass phi which is pgrav1 for the actual timestepping but is a different
  ! vector for get_max_MinvK_eigen
  implicit none 

  real(kind=CUSTOM_REAL) :: phi(0:neq1)

  ! local
  integer :: i_elmt
  integer :: inode_inf(NGLLCUBE_INF), igdof_inf(NGLLCUBE_INF)

  ! For each region, we compute the stiffness * phi vectot 
  ! Inner core
  call compute_Kphi_region(phi, xifac_ic, NSPEC_INNER_CORE, nnode_ic1, gdof_ic1, inode_elmt_ic1, & 
                           Kphi_ic, .true.)

  ! Outer core
  call compute_Kphi_region(phi, xifac_oc, NSPEC_OUTER_CORE, nnode_oc1, gdof_oc1, inode_elmt_oc1, & 
                          Kphi_oc, .false.)

  ! Crust mantle 
  call compute_Kphi_region(phi, XiFac_cm, NSPEC_CRUST_MANTLE, nnode_cm1, gdof_cm1, inode_elmt_cm1, & 
                           Kphi_cm, .false.)

  if (ADD_TRINF) then
    call compute_Kphi_region(phi, XiFac_trinf,  NSPEC_TRINFINITE, nnode_trinf1, gdof_trinf1, inode_elmt_trinf1, & 
                            Kphi_trinf, .false.)
  endif 

  ! Infinite elements 
  ! Need to build the matrix and compute the action 
  ! This is already built in the normal PETSC case so we can reuse it 
  Kphi_inf(:) = zero
  do i_elmt = 1, NSPEC_INFINITE
    inode_inf(:) = inode_elmt_inf1(:,i_elmt)
    igdof_inf(:) = gdof_inf1(inode_inf(:))
    Kphi_inf(inode_inf(:)) = Kphi_inf(inode_inf(:)) + matmul(storekmat_infinite1(:,:,i_elmt), phi(igdof_inf))
  enddo

  
  ! Assemble the vector over regions but not over MPI procs 
  Kphi(:) = zero 
  call assemble_over_region(nnode_ic1, Kphi, Kphi_ic, gdof_ic1)
  call assemble_over_region(nnode_oc1, Kphi, Kphi_oc, gdof_oc1)
  call assemble_over_region(nnode_cm1, Kphi, Kphi_cm, gdof_cm1)
  call assemble_over_region(nnode_trinf1, Kphi, Kphi_trinf, gdof_trinf1)
  call assemble_over_region(nnode_inf1, Kphi, Kphi_inf, gdof_inf1)

  Kphi(0) = zero ! points at infinity since phi is 0
end subroutine



subroutine assemble_over_region(nnodes, global, regional, gdof)
  ! Assembles regional vector into the global one by mapping gdof
  implicit none 
  
  integer                :: nnodes 
  integer                :: gdof(nnodes)
  real(kind=CUSTOM_REAL) :: regional(nnodes)
  real(kind=CUSTOM_REAL) :: global(0:neq1)
  integer :: i 

  do i = 1, nnodes
    global(gdof(i)) = global(gdof(i)) + regional(i)
  enddo 
  return
end subroutine



subroutine compute_Kphi_region(phi, xireg, nelem, nnode1, reg_gdof1, inode_elmt1, Kphi_reg, & 
                               isInnerCore)
  ! Computes the local matrix vector product K\phi for given region

  use specfem_par_innercore, only: idoubling_inner_core
  use constants, only: IFLAG_IN_FICTITIOUS_CUBE

  implicit none 

  integer, intent(in)    :: nelem, nnode1
  integer, intent(in)    :: inode_elmt1(NGLLCUBE_INF, nelem) 
  integer, intent(in)    :: reg_gdof1(nnode1) 
  real(kind=CUSTOM_REAL) :: Kphi_reg(nnode1)
  logical :: isInnerCore
  real(kind=CUSTOM_REAL) :: phi(0:neq1)
  real(kind=CUSTOM_REAL) :: Xireg(6, NGLLX_INF, NGLLY_INF, NGLLZ_INF, nelem)

  ! local 
  integer :: i,j,k,p,q,i_elmt,igll
  integer :: inode(NGLLCUBE_INF)
  real(kind=CUSTOM_REAL) :: philoc(NGLLX_INF,NGLLY_INF,NGLLZ_INF)
  real(kind=CUSTOM_REAL) :: local_val(NGLLX_INF,NGLLY_INF,NGLLZ_INF)
  real(kind=CUSTOM_REAL) :: Pijk(NDIM, NGLLX_INF, NGLLY_INF, NGLLZ_INF)
  real(kind=CUSTOM_REAL) :: tmp(3)

  ! TODO: This only works for NGLLZ_INF = NGLLX_INF = NGLLY_INF

  Kphi_reg(:) = zero 

  do i_elmt = 1, nelem

    ! skip the duplicated/fictional IC elements
    if (isInnerCore) then
      if (idoubling_inner_core(i_elmt) == IFLAG_IN_FICTITIOUS_CUBE) cycle
    endif

    !-------- Scatter the global phi to the elemental level ------------
    inode(:) = inode_elmt1(:,i_elmt)
    do k = 1,NGLLZ_INF
      do j = 1,NGLLY_INF
        do i = 1,NGLLX_INF
          philoc(i,j,k) = phi(reg_gdof1(inode(NGLLX_INF*NGLLY_INF*(k-1) + & 
                                       NGLLX_INF*(j-1) + i)))
        enddo
      enddo
    enddo

    !------------ now compute the matrix vector product  ------------
    ! reinitialise for each element
    local_val = 0.0_CUSTOM_REAL
    ! Loop sum over p 
    do k = 1,NGLLZ_INF
      do j = 1,NGLLY_INF
        do i = 1,NGLLX_INF          
          tmp = zero
          do p = 1, NGLLX_INF
              tmp(1) =  tmp(1) + philoc(p,j,k)*hprime(i,p)
              tmp(2) =  tmp(2) + philoc(i,p,k)*hprime(j,p)
              tmp(3) =  tmp(3) + philoc(i,j,p)*hprime(k,p)
          enddo 
          Pijk(1,i,j,k) = Xireg(1,i,j,k,i_elmt)*tmp(1) + & 
                          Xireg(4,i,j,k,i_elmt)*tmp(2) + & 
                          Xireg(5,i,j,k,i_elmt)*tmp(3)
          Pijk(2,i,j,k) = Xireg(4,i,j,k,i_elmt)*tmp(1) + & 
                          Xireg(2,i,j,k,i_elmt)*tmp(2) + & 
                          Xireg(6,i,j,k,i_elmt)*tmp(3)
          Pijk(3,i,j,k) = Xireg(5,i,j,k,i_elmt)*tmp(1) + & 
                          Xireg(6,i,j,k,i_elmt)*tmp(2) + & 
                          Xireg(3,i,j,k,i_elmt)*tmp(3)
        enddo 
      enddo 
    enddo 

    ! Now combine to make local values Kphi: 
    do k = 1,NGLLZ_INF
      do j = 1,NGLLY_INF
        do i = 1,NGLLX_INF
          do q=1,NGLLX_INF
            local_val(i,j,k) = local_val(i,j,k)           + & 
                               Pijk(1,q,j,k)*hprime(q,i)  + & 
                               Pijk(2,i,q,k)*hprime(q,j)  + & 
                               Pijk(3,i,j,q)*hprime(q,k)  
          enddo
        enddo 
      enddo 
    enddo 

    !------------ gather (assemble elements for the region) ------------
    do k = 1,NGLLZ_INF
      do j = 1,NGLLY_INF
        do i = 1,NGLLX_INF
          igll = inode(NGLLX_INF*NGLLY_INF*(k-1) + NGLLX_INF*(j-1) + i)
          Kphi_reg(igll) = Kphi_reg(igll) + local_val(i,j,k)
        enddo
      enddo
    enddo
  enddo !nelem

end subroutine






end module siem_hyperbolic
