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

  use constants, only: myrank, CUSTOM_REAL, NDIM, GAUSSALPHA, GAUSSBETA, &
                       ADD_TRINF, IMAIN, HYPERBOLIC_CFL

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
  real(kind=CUSTOM_REAL), dimension(:), allocatable :: Kphi

  ! Timestepping stuff: 
  integer                :: nhypiters   ! number of sub-iterations
  real(kind=CUSTOM_REAL) :: hyp_dt       ! dt 
  real(kind=CUSTOM_REAL) :: hyp_half_dt  ! dt/2
  real(kind=CUSTOM_REAL) :: hyp_half_dt2 ! dt^2 / 2
  real(kind=CUSTOM_REAL) :: cg2          ! speed c_g squared
  real(kind=CUSTOM_REAL) :: chi          ! damping factor

contains 

subroutine hyperbolic_prepare()
    ! Prepare the hyperbolic SIEM routine
    use specfem_par, only: SIMULATION_TYPE

    implicit none 

    ! local params: 
    integer :: ier

    real(kind=CUSTOM_REAL) :: dx_max, cg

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

    

    ! Determine the hyperbolic material parameters:
    ! cg  = velocity of the pgrav waves
    ! chi = gravity damping factor 
    ! Compute stable timestep 
    dx_max = 1.0d0 ! non dimensional
    cg  = 100.0d0    ! non dimensional
    chi = HYPERBOLIC_CHI 

    ! non dim dt 
    hyp_dt = HYPERBOLIC_CFL * dx_max / cg 

    ! nhypiters might not exactly hit the DT 
    ! once we have nhypiters we should recalc
    ! the hyp_dt so it lines up exactly 
    nhypiters = deltat /hyp_dt ! closest integer
    if (nhypiters.eq.0) nhypiters = 1
    if (nhypiters.lt.0)then 
      write(*,*)"nhypiters = ", nhypiters
      stop 'ERROR in nhypiters '
    endif 
    hyp_dt = deltat/nhypiters ! fix to match elastic timestep


    hyp_half_dt = hyp_dt / 2.0_CUSTOM_REAL
    hyp_half_dt2 = hyp_dt * hyp_half_dt

    cg2 = cg*cg


    ! Construct mass/attenuation matrices
    call construct_hyp_mass_attenuation_matrices()
end subroutine 



subroutine construct_hyp_mass_attenuation_matrices()
  ! Creates the mass and attenuation matrices
  ! for the hyperbolic SIEM system for all regions of domain

  use constants, only: IREGION_INNER_CORE, IREGION_OUTER_CORE, & 
                       IREGION_CRUST_MANTLE, IREGION_TRINFINITE
  
  implicit none 
  integer :: i 
  real(kind=CUSTOM_REAL) :: infinite_mass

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
  infinite_mass  = 2.0d0

  ! --------- Compute global mass inverse ---------
  do i = 1, neq1
    if (.not.is_finite_node(i))then 
      ! infinite element node 
      hyp_minv1(i) = infinite_mass 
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
  use siem_solver_mpi, only: scatter_and_assemble3, interpolate3to5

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
    call compute_Kphi()

    ! Compute the force (RHS)
    ! cg^2 x (F - Kphi ) -- store it in Kphi for ease of use 
    Kphi(:) = cg2 * ( ((1.0_CUSTOM_REAL - iter_frac) * stored_RHS1(:) + & 
                        iter_frac * gravload1(:))                       & 
                      - Kphi(:) )

    ! This thing has not been assembled over MPI
    ! Scatter this 'global' thing regionally, then assemble over MPI, then 
    ! gather globally
    ! We will use the gathered global array to get acceleration by diviidng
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



subroutine compute_Kphi()
  ! Computes the local matrix vector product K\phi for all regions 
  ! and assembles globally the resulting vector (kphi)

  implicit none 

  integer :: i_elmt
  integer :: inode_inf(NGLLCUBE_INF), igdof_inf(NGLLCUBE_INF)

  ! For each region, we compute the stiffness * phi vectot 
  ! Inner core
  call compute_Kphi_region(NGLOB_INNER_CORE, NSPEC_INNER_CORE, nnode_ic1, gdof_ic1, inode_elmt_ic1, & 
                           Kphi_ic, ibool_inner_core,  xstore_inner_core, ystore_inner_core, zstore_inner_core, .true.)

  ! Outer core
  call compute_Kphi_region(NGLOB_OUTER_CORE, NSPEC_OUTER_CORE, nnode_oc1, gdof_oc1, inode_elmt_oc1, & 
                          Kphi_oc, ibool_outer_core, & 
                               xstore_outer_core, ystore_outer_core, zstore_outer_core, .false.)

  ! Crust mantle 
  call compute_Kphi_region(NGLOB_CRUST_MANTLE, NSPEC_CRUST_MANTLE, nnode_cm1, gdof_cm1, inode_elmt_cm1, & 
                           Kphi_cm, ibool_crust_mantle, & 
                               xstore_crust_mantle, ystore_crust_mantle, zstore_crust_mantle, .false.)

  if (ADD_TRINF) then
    call compute_Kphi_region(NGLOB_TRINFINITE, NSPEC_TRINFINITE, nnode_trinf1, gdof_trinf1, inode_elmt_trinf1, & 
                            Kphi_trinf, ibool_trinfinite, & 
                               xstore_trinfinite, ystore_trinfinite, zstore_trinfinite, .false.)
  endif 

  ! Infinite elements 
  ! Need to build the matrix and compute the action 
  ! This is already built in the normal PETSC case so we can reuse it 
  Kphi_inf(:) = zero
  do i_elmt = 1, NSPEC_INFINITE
    inode_inf(:) = inode_elmt_inf1(:,i_elmt)
    igdof_inf(:) = gdof_inf1(inode_inf(:))
    Kphi_inf(inode_inf(:)) = Kphi_inf(inode_inf(:)) + matmul(storekmat_infinite1(:,:,i_elmt), pgrav1(igdof_inf))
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



subroutine compute_Kphi_region(nglob, nelem, nnode1, reg_gdof1, inode_elmt1, Kphi_reg, ibool, & 
                               xstore, ystore, zstore, isInnerCore)
  ! Computes the local matrix vector product K\phi for given region

  use siem_gll_library, only: NGNOD_INF, zwgljd, dshape_function_hex8, gll_quadrature, kdble
  use siem_math_library, only: determinant,invert
  use specfem_par_innercore, only: idoubling_inner_core
  use constants, only: IFLAG_IN_FICTITIOUS_CUBE

  implicit none 

  integer, intent(in)    :: nelem, nnode1, nglob
  integer, intent(in)    :: inode_elmt1(NGLLCUBE_INF, nelem) 
  integer, intent(in)    :: reg_gdof1(nnode1) 
  integer,intent(in)     :: ibool(NGLLX,NGLLY,NGLLZ,nelem)
    real(kind=CUSTOM_REAL),intent(in) :: xstore(nglob), ystore(nglob), zstore(nglob)
  real(kind=CUSTOM_REAL) :: Kphi_reg(nnode1)
  logical :: isInnerCore

  ! local 
  integer :: i,j,k,l,p,q,i_elmt, igll, comp, sig, tau, nu
  integer :: inode(NGLLCUBE_INF)
  real(kind=CUSTOM_REAL) :: jacloc(NDIM, NDIM)
  real(kind=CUSTOM_REAL) :: philoc(NGLLX_INF,NGLLY_INF,NGLLZ_INF)
  real(kind=CUSTOM_REAL) :: local_val(NGLLX_INF,NGLLY_INF,NGLLZ_INF)
  real(kind=CUSTOM_REAL) :: detjac(NGLLX_INF, NGLLY_INF, NGLLZ_INF)
  real(kind=kdble) :: gll_weights(NGLLCUBE_INF), gll_points(NDIM,NGLLCUBE_INF)
  real(kind=kdble) :: xigll1(NGLLX_INF),wxgll1(NGLLX_INF)
  real(kind=kdble) :: Pikl(NDIM, NGLLX_INF, NGLLY_INF, NGLLZ_INF)
  real(kind=kdble) :: etagll1(NGLLY_INF),wygll1(NGLLY_INF)
  real(kind=kdble) :: zetagll1(NGLLZ_INF),wzgll1(NGLLZ_INF)
  real(kind=kdble) :: dshape_hex8(NDIM,NGNOD_INF,NGLLCUBE_INF)
  real(kind=kdble) :: dlagrange_gll(NDIM,NGLLCUBE_INF,NGLLCUBE_INF), hprime(NGLLX_INF,NGLLX_INF)
  real(kind=kdble) :: lagrange_gll(NGLLCUBE_INF,NGLLCUBE_INF)
  integer :: ignod(NGNOD_INF)


  real(kind=CUSTOM_REAL) :: coord(NGNOD_INF,NDIM),jac(NDIM,NDIM, NGLLX_INF, NGLLY_INF, NGLLZ_INF)

  ! TODO: This only works for NGLLZ_INF = NGLLX_INF = NGLLY_INF


  ! Get the lagrange in each direction at GLLs 
  call zwgljd(xigll1,   wxgll1, NGLLX_INF, real(GAUSSALPHA, 8), real(GAUSSBETA,8))
  call zwgljd(etagll1,  wygll1, NGLLY_INF, real(GAUSSALPHA, 8), real(GAUSSBETA,8))
  call zwgljd(zetagll1, wzgll1, NGLLZ_INF, real(GAUSSALPHA, 8), real(GAUSSBETA,8))


  ! get derivatives of shape functions for 8-noded hex
 call dshape_function_hex8(NDIM,NGNOD_INF,NGLLX_INF,NGLLY_INF,NGLLZ_INF,NGLLCUBE_INF, &
                            xigll1,etagll1,zetagll1,dshape_hex8)

  ! Get the weights
  call gll_quadrature(NDIM,NGLLX_INF,NGLLY_INF,NGLLZ_INF,NGLLCUBE_INF,gll_points,gll_weights, &
                      lagrange_gll,dlagrange_gll)

  hprime(:,:) = real(dlagrange_gll(1,1:NGLLX_INF,1:NGLLX_INF), kind=CUSTOM_REAL)


  Kphi_reg(:) = zero 

  do i_elmt = 1, nelem


    ! skip the duplicated/fictional IC elements
    if (isInnerCore) then
      if (idoubling_inner_core(i_elmt) == IFLAG_IN_FICTITIOUS_CUBE) cycle
    endif


    inode(:) = inode_elmt1(:,i_elmt)


    ! Scatter the global phi to the elemental level 
    do k = 1,NGLLZ_INF
      do j = 1,NGLLY_INF
        do i = 1,NGLLX_INF
          philoc(i,j,k) = pgrav1(reg_gdof1(inode(NGLLX_INF*NGLLY_INF*(k-1) + & 
                                       NGLLX_INF*(j-1) + i)))
        enddo
      enddo
    enddo

    ! now compute the matrix vector product 

    ! Get coords of the element corners
    ignod(1) = ibool(1,1,1,i_elmt);             ignod(2) = ibool(NGLLX,1,1,i_elmt)
    ignod(3) = ibool(NGLLX,NGLLY,1,i_elmt);     ignod(4) = ibool(1,NGLLY,1,i_elmt)
    ignod(5) = ibool(1,1,NGLLZ,i_elmt);         ignod(6) = ibool(NGLLX,1,NGLLZ,i_elmt)
    ignod(7) = ibool(NGLLX,NGLLY,NGLLZ,i_elmt); ignod(8) = ibool(1,NGLLY,NGLLZ,i_elmt)
    coord(:,1) = xstore(ignod)
    coord(:,2) = ystore(ignod)
    coord(:,3) = zstore(ignod)

    ! Compute jacobian for each gll in the element: 
    do l = 1,NGLLZ_INF
      do k = 1,NGLLY_INF
        do i = 1,NGLLX_INF
          igll = NGLLX_INF*NGLLY_INF*(l-1) + NGLLX_INF*(k-1) + i
          jacloc = real(matmul(dshape_hex8(:,:,igll), coord), kind=CUSTOM_REAL)
          detjac(i,k,l) = determinant(jacloc)
          call invert(jacloc)
          jac(:,:, i,k,l) = jacloc 
        enddo
      enddo 
    enddo 

    ! reinitialise for each element
    local_val = 0.0_CUSTOM_REAL

    ! Compute intermediate values 
    Pikl = zero 
    do comp = 1, NDIM
      do l = 1,NGLLZ_INF
        do k = 1,NGLLY_INF
          do i = 1,NGLLX_INF
            do p = 1, NGLLZ_INF
              Pikl(comp, i, k, l) = Pikl(comp,i, k, l)  + philoc(p,k,l) * jac(comp, 1, i,k,l) * hprime(i,p) &
                                                        + philoc(i,p,l) * jac(comp, 2, i,k,l) * hprime(k,p) & 
                                                        + philoc(i,k,p) * jac(comp, 3, i,k,l) * hprime(l,p)
            enddo ! p
          enddo ! i
        enddo !k
      enddo! l
    enddo !icomp

    ! Now compute actual element contributions
    local_val = zero 
    do nu = 1,NGLLZ_INF
      do tau = 1,NGLLY_INF
        do sig = 1,NGLLX_INF
          do comp = 1, NDIM
          do q = 1, NGLLX_INF
          local_val(sig,tau,nu) = local_val(sig,tau,nu) +  & 
            (Pikl(comp, q, tau, nu)*hprime(q,sig)*jac(comp, 1, q, tau, nu) *                    & 
              detjac(q,tau,nu)*gll_weights(NGLLX_INF*NGLLY_INF*(nu-1) + NGLLX_INF*(tau-1) + q)) & 
          + (Pikl(comp, sig, q, nu)*hprime(q,tau)*jac(comp, 2, sig, q, nu) *                    &
              detjac(sig,q,nu)*gll_weights(NGLLX_INF*NGLLY_INF*(nu-1) + NGLLX_INF*(q-1) + sig)) &  
          + (Pikl(comp, sig, tau, q)*hprime(q,nu)*jac(comp, 3, sig, tau, q) *                   &
              detjac(sig,tau,q)*gll_weights(NGLLX_INF*NGLLY_INF*(q-1) + NGLLX_INF*(tau-1) + sig))
          enddo 
          enddo ! comp
        enddo !sig
      enddo ! tau
    enddo ! nu
  
    ! gather (assemble back over elements for the region)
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
