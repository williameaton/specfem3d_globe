/*
!=====================================================================
!
!                       S p e c f e m 3 D  G l o b e
!                       ----------------------------
!=====================================================================
*/

// NOTES: 
// -- The mesh pointer should contain pgrav at all GLL points but we can 
//    keep the pgrav1 (3GLL) on the Sglob separately, since we will have to 
//    Upsample/downsample every timestep as we did for PETSC anyway! 

#include "mesh_constants_gpu.h"

#define NGLL_INF   3
#define NGLL_INF3  27
#define NREG 5          /* TODO We will need a check on this if trinf missing */

#define IREG_IC    3
#define IREG_OC    2
#define IREG_CM    1
#define IREG_TRINF 4
#define IREG_INF   5

// POISSON LOAD PARAMS 
// We can fit 27 * 8 into 256 threads 
#define NELEM_IN_BLOCK 8                         
#define LOAD_NTHREADS    (NELEM_IN_BLOCK * NGLL_INF3)

// We only need the derivs at the 3 GLL 
// l'_p(xi_a) for the 3-point GLL nodes xi = -1, 0, 1, stored [p][a]
__constant__ realw dlag3[NGLL_INF * NGLL_INF] = {
    -1.5f, -0.5f,  0.5f,     // l'_0(xi) = xi - 1/2
     2.0f,  0.0f, -2.0f,     // l'_1(xi) = -2 xi
    -0.5f,  0.5f,  1.5f      // l'_2(xi) = xi + 1/2
};



// Static GLL weights and lagrange derivatives
realw d_wgll[NGLL_INF];
realw d_hprime[NGLL_INF * NGLL_INF];

/* Regional structs to hold info */
typedef struct {
    /* basic integers */
    int nnode1;
    int nelem;

    /* arrays */
    gpu_int_mem   d_inode_elmt;  
    gpu_realw_mem XiFac;
    gpu_realw_mem RhoJW;    // rho detJ w at the level-1 points (27, nelem)

    // Poisson load (solid regions), from hyp_gpu_prepare_load
    int           has_load;
    gpu_int_mem   d_load_ibool5;   // (27, nelem) 0-based iglob of the NGLL=5 node
    gpu_int_mem   d_load_ibool3;   // (27, nelem) global level-1 equation
    gpu_realw_mem d_load_BigXi;    // (27, 3 d, 3 k, nelem) dxi_k/dx_d

    // Made for Infinite elements only: stored stiffness storekmat_infinite1
    gpu_realw_mem d_KmatINF;  // (27 i, 27 j, nelem) column-major


    // For cuda: 
    int nblocks;
} siem_region;


/* Global variables */
typedef struct {
    /* basic scalars */
    int neq1;
    int neq1p1; // + 1 

    // Newmark stuff 
    gpu_realw_mem d_stored_RHS1;
    gpu_realw_mem d_current_RHS1;
    // potential and its time derivs
    gpu_realw_mem d_pgrav;
    gpu_realw_mem d_pgrav_vel;
    gpu_realw_mem d_pgrav_acc;

    gpu_realw_mem d_Kphi;

    // Matrix stuff
    gpu_realw_mem d_minv;

    // SPECFEM mesh, for the device displacement
    Mesh *mp;

    // The 5 regions
    siem_region IC; 
    siem_region OC; 
    siem_region CM; 
    siem_region TRINF; 
    siem_region INF; 
} siem_global; 


/* Scalar information */
typedef struct {
    realw chi; 
    realw cg2; 
    realw dt; 
    realw half_dt; 
    realw half_dt2; 
    realw r_nhypiters;  // real version for weighting
    realw chi_half_dt; //
    int nhypiters; 
} siem_scalars; 


/*Kernel launches */
typedef struct {
    int threads; 
    int blocks; 
} siem_kernels; 


// Initialise the structs
static siem_global  Sglob = {0};
static siem_scalars Sscal = {0};
static siem_kernels Sknls = {0};


// Needs to be below initialised sglob
// region ids, same numbers on the Fortran side

static siem_region *region_from_id(int id) {
    switch (id) {
        case IREG_IC:    return &Sglob.IC;
        case IREG_OC:    return &Sglob.OC;
        case IREG_CM:    return &Sglob.CM;
        case IREG_TRINF: return &Sglob.TRINF;
        case IREG_INF:   return &Sglob.INF;
    }
    exit_on_error("region_from_id: unknown region id");
    return NULL;
}

static void compute_Kphi(void);
static void compute_force(realw fraction);







/* --------------- PREPARE ROUTINES --------------- */
// SETUP GLOBAL
extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_prepare_global, HYP_GPU_PREPARE_GLOBAL)(
    int *neq1, realw *h_minv1)
    {

    TRACE("hyp_gpu_prepare_global");

    Sglob.neq1   = *neq1; 
    Sglob.neq1p1 = Sglob.neq1 + 1; 

    /* Allocate the arrays we need for hyperbolic march */ 
    /* Gravity potential and time derivatives */
    gpuMalloc_realw(&Sglob.d_pgrav,     Sglob.neq1p1);
    gpuMalloc_realw(&Sglob.d_pgrav_vel, Sglob.neq1p1);
    gpuMalloc_realw(&Sglob.d_pgrav_acc, Sglob.neq1p1);
    gpuMalloc_realw(&Sglob.d_Kphi,      Sglob.neq1p1);

    /* Mass Matrix */
    gpuCreateCopy_todevice_realw(&Sglob.d_minv, h_minv1, Sglob.neq1p1);

    // /* Stored load from past timestep & current */
    gpuMalloc_realw(&Sglob.d_stored_RHS1,  Sglob.neq1p1);
    gpuMalloc_realw(&Sglob.d_current_RHS1, Sglob.neq1p1);


    // Initialise arrays
    gpuMemset_realw(&Sglob.d_pgrav,        Sglob.neq1p1, 0);
    gpuMemset_realw(&Sglob.d_pgrav_vel,    Sglob.neq1p1, 0);
    gpuMemset_realw(&Sglob.d_pgrav_acc,    Sglob.neq1p1, 0);
    gpuMemset_realw(&Sglob.d_stored_RHS1,  Sglob.neq1p1, 0);
    gpuMemset_realw(&Sglob.d_current_RHS1, Sglob.neq1p1, 0);
    gpuMemset_realw(&Sglob.d_Kphi,         Sglob.neq1p1, 0);

    // Setup some kernel stuff 
    Sknls.threads = 256;
    Sknls.blocks  = (Sglob.neq1p1 + Sknls.threads - 1) / Sknls.threads;
    
    GPU_ERROR_CHECKING ("hyp_gpu_prepare_global");
}

// SETUP REGIONAL 
extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_prepare_region, HYP_GPU_PREPARE_REGION)
    (int *ireg, 
     int *nnode1, 
     int *nelem, 
     realw *h_xifac,
     realw *h_storerhojw
    ){
    
    TRACE("hyp_gpu_prepare_region");

    // Get wrhich region it is
    siem_region *reg = region_from_id(*ireg);

    // Sets up a region based on the F90 inputs 
    reg->nnode1 = *nnode1;
    reg->nelem  = *nelem;

    // Copy over relevant arrays for this region
    gpuCreateCopy_todevice_realw(&reg->XiFac, h_xifac, 
                                (size_t)6 * NGLL_INF3 * reg->nelem);
    // rho J w is (27, nelem), and only IC, OC and CM pass it (not TRINF)
    if (*ireg == IREG_IC || *ireg == IREG_OC || *ireg == IREG_CM){
        gpuCreateCopy_todevice_realw(&reg->RhoJW, h_storerhojw,
                                    (size_t)NGLL_INF3 * reg->nelem);
    }

    reg->nblocks = (reg->nelem + NELEM_IN_BLOCK - 1) / NELEM_IN_BLOCK;
    GPU_ERROR_CHECKING ("hyp_gpu_prepare_region");
}


// SETUP POISSON LOAD (solid regions)
// Call after hyp_gpu_prepare_region for the same region, which sends RhoJW.
extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_prepare_rhs, HYP_GPU_PREPARE_RHS)
    (int   *ireg,
     int   *nelem,
     int   *h_ibool5,     // (27, nelem) 0-based iglob of the NGLL=5 node
     int   *h_ibool3,     // (27, nelem) gdof1(inode_elmt1)
     realw *h_BigXi       // (27, 3, 3, nelem) dxi_k/dx_d
    ){

    TRACE("hyp_gpu_prepare_rhs");

    siem_region *reg = region_from_id(*ireg);
    if (*nelem != reg->nelem)
        exit_on_error("hyp_gpu_prepare_load: nelem differs from hyp_gpu_prepare_region");
    if (reg->nelem == 0) return;

    const size_t npts = (size_t)NGLL_INF3 * reg->nelem;
    gpuCreateCopy_todevice_int  (&reg->d_load_ibool5,  h_ibool5,     npts);
    gpuCreateCopy_todevice_int  (&reg->d_load_ibool3,  h_ibool3,     npts);
    gpuCreateCopy_todevice_realw(&reg->d_load_BigXi,   h_BigXi,  9 * npts);
    reg->has_load = 1;

    GPU_ERROR_CHECKING ("hyp_gpu_prepare_RHS");
}


extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_prepare_trinf, HYP_GPU_PREPARE_TRINF)
    (int   *ireg,
     int   *nelem,
     int   *h_ibool3){
    // hyp_gpu_prepare_trinf uploads ibool3 but we dont need BigXi or 
    // ibool5 hence we dont call hyp_gpu_prepare_rhs
    TRACE("hyp_gpu_prepare_trinf");
    siem_region *reg = region_from_id(*ireg);
    if (*nelem != reg->nelem)
        exit_on_error("hyp_gpu_prepare_trinf: nelem differs from hyp_gpu_prepare_region");
    if (reg->nelem == 0) return;
    const size_t npts = (size_t)NGLL_INF3 * reg->nelem;
    gpuCreateCopy_todevice_int  (&reg->d_load_ibool3,  h_ibool3,     npts);
    GPU_ERROR_CHECKING ("hyp_gpu_prepare_trinf");
}


// SETUP INFINITE ELEMENTS
// Stiffness is already built on CPU as matrix (storekmat_infinite1) 
// so, as on the CPU, K phi is a dense 27x27 matvec per element.
extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_prepare_inf, HYP_GPU_PREPARE_INF)
    (int   *nnode1,
     int   *nelem,
     int   *h_ibool3,     // (27, nelem) gdof_inf1(inode_elmt_inf1)
     realw *h_kmat        // (27, 27, nelem) storekmat_infinite1
    ){
    TRACE("hyp_gpu_prepare_inf");
    siem_region *reg = &Sglob.INF;
    reg->nnode1 = *nnode1;
    reg->nelem  = *nelem;
    if (reg->nelem == 0) return;

    // Doesnt get set for infinite region otherwise
    reg->nblocks = (reg->nelem + NELEM_IN_BLOCK - 1) / NELEM_IN_BLOCK;


    const size_t npts = (size_t)NGLL_INF3 * reg->nelem;
    gpuCreateCopy_todevice_int  (&reg->d_load_ibool3, h_ibool3, npts);
    gpuCreateCopy_todevice_realw(&reg->d_KmatINF, h_kmat,NGLL_INF3 * npts);
    GPU_ERROR_CHECKING ("hyp_gpu_prepare_inf");
}





// Setup scalars 
extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_set_scalars, HYP_GPU_SET_SCALARS)
    (realw *chi, 
     realw *cg2, 
     realw *dt, 
     int   *nhypiters
    ){
    TRACE("hyp_gpu_set_scalars");
    Sscal.chi         = *chi;
    Sscal.cg2         = *cg2;
    Sscal.dt          = *dt;
    Sscal.half_dt     = Sscal.dt/2.f;
    Sscal.half_dt2    = Sscal.dt*Sscal.half_dt;
    Sscal.nhypiters   = *nhypiters;
    Sscal.r_nhypiters = (realw)(*nhypiters);
    Sscal.chi_half_dt = 1.f + Sscal.chi*Sscal.half_dt;
}



/* --------------- SOLVER --------------- */






// NEWMARK PREDICTOR KERNEL (CUDA)
__global__ void kernel_hyp_predictor(
    const int neq1p1, 
    const realw dt, 
    const realw dthalf, 
    const realw dtsqhalf, 
    realw *pgrav, 
    realw *pgrav_vel, 
    realw *pgrav_acc
    ){
    // thread index
    const int i = threadIdx.x + blockDim.x * (blockIdx.x + gridDim.x * blockIdx.y);
    if (i >= neq1p1) return; // escape if not a valid id 

    // i = 0 is the nodes at infinity - set to 0 
    if (i == 0){ 
        pgrav[i]     = 0.0f;
        pgrav_vel[i] = 0.0f;
        pgrav_acc[i] = 0.0f;
        return;
    }

    // Standard elements of array 
    pgrav[i]     += pgrav_vel[i]  * dt  + pgrav_acc[i] * dtsqhalf;
    pgrav_vel[i] += pgrav_acc[i]  * dthalf;
}



// NEWMARK CORRECTOR KERNEL (CUDA)
__global__ void kernel_hyp_corrector(
    const int neq1p1, 
    const realw dthalf, 
    const realw chi,  // (1.f + chi*hyp_half_dt)
    const realw chi_half_dt,  // (1.f + chi*hyp_half_dt)
    realw *pgrav, 
    realw *pgrav_vel, 
    realw *pgrav_acc,
    realw *pgrav_force,
    realw *inv_mass
    ){
    // thread index
    const int i = threadIdx.x + blockDim.x * (blockIdx.x + gridDim.x * blockIdx.y);
    if (i >= neq1p1) return; // escape if not a valid id 

    // i = 0 is the nodes at infinity - set to 0 
    if (i == 0){ 
        pgrav[i]     = 0.0f;
        pgrav_vel[i] = 0.0f;
        pgrav_acc[i] = 0.0f;
        return;
    }

    // Standard elements of array 
    realw tmp = ((pgrav_force[i] * inv_mass[i]) - chi * pgrav_vel[i])/chi_half_dt;
    pgrav_acc[i]  =  tmp;
    pgrav_vel[i] +=  dthalf * tmp;

}







void newmark_predictor(){
        kernel_hyp_predictor<<<Sknls.blocks, Sknls.threads>>>(
        Sglob.neq1p1, Sscal.dt, 
        Sscal.half_dt, Sscal.half_dt2, Sglob.d_pgrav.cuda, 
        Sglob.d_pgrav_vel.cuda, Sglob.d_pgrav_acc.cuda);
}

void newmark_corrector(){
        kernel_hyp_corrector<<<Sknls.blocks, Sknls.threads>>>(
            Sglob.neq1p1,
            Sscal.half_dt,
            Sscal.chi,  
            Sscal.chi_half_dt,  
            Sglob.d_pgrav.cuda,
            Sglob.d_pgrav_vel.cuda, 
            Sglob.d_pgrav_acc.cuda,
            Sglob.d_Kphi.cuda,
            Sglob.d_minv.cuda);
}


extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_step, HYP_GPU_STEP)(int *iter, realw *h_globvec){
    // Solves for a elastic single timestep by iterating
    // for hyperbolic system 

    // Weighting for the RHS 
    realw iter_frac = (realw)(*iter)/Sscal.r_nhypiters;

    // Newmark predictor 
    newmark_predictor();

    // Get the forces
    compute_Kphi();
    compute_force(iter_frac);

    gpuCopy_from_device_realw(&Sglob.d_Kphi, h_globvec, Sglob.neq1p1);

    GPU_ERROR_CHECKING("hyp_gpu_step");
}




extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_corrector, HYP_GPU_CORRECTOR)(
        realw *h_globvec){

    // Send the MPI-assembled global force back to the device before 
    // computing the acceleration and correction -- 
    gpuCopy_todevice_realw(&Sglob.d_pgrav_acc, h_globvec, Sglob.neq1p1);

    newmark_corrector();
    GPU_ERROR_CHECKING("hyp_gpu_corrector");
}


extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_postloop, HYP_GPU_POSTLOOP)(){
    // After all iterations we run these steps 
    // (1) Store the RHS from for next step 
    {
        gpu_realw_mem tmp    = Sglob.d_stored_RHS1;
        Sglob.d_stored_RHS1  = Sglob.d_current_RHS1;
        Sglob.d_current_RHS1 = tmp;
    }
    
    // (2) Scatter it regionally and then interpolate 3 to 5 for global
       allregions_3to5()


    GPU_ERROR_CHECKING("hyp_gpu_postloop");
}



void allregions_3to5(){


    
}







/* --------------- RHS LOADING --------------- */

__global__ void kernel_solid_poisson_load(
        const int    nelem,                 // elements in the region
        const int   *__restrict__ ibool5,   // (27, nelem) the ibool in 5gll ararys for the 3 node
        const int   *__restrict__ ibool3,   // (27, nelem) ibool in 3gll 
        const realw *__restrict__ rhojw,    // (27, nelem) rho detJ w
        const realw *__restrict__ BigXi,    // (27, 3 d, 3 k, nelem) dxi_k/dx_d
        const realw *__restrict__ displ,    // (3, nglob) elastic displacement
        realw       *load                   // (0:neq1) global load, added into
        ){

    // Shared memory for the total threads in this block 
    // 8 * 27 = 216 -- each point has 3 components (x,y,z)
    __shared__ realw F[3][NELEM_IN_BLOCK][NGLL_INF3];

    // Each block has 8 (ish) elements
    const int  ielem8     = threadIdx.x / NGLL_INF3;              // elem_id out of 8
    const int  igll       = threadIdx.x - ielem8 * NGLL_INF3;     // gll point 
    const int  globelem   = blockIdx.x * NELEM_IN_BLOCK + ielem8; // global elem id

    // Check thread is valid GLL 
    const bool active = (globelem < nelem);

    // Look for point in 27 x nelems array
    const size_t ptin27Nelem = (size_t)globelem * NGLL_INF3 + igll;

    // STEP 1: each thread computes a single abg 
    // F_k^{abg} = (ρJw)^{abg} Σ_k (s_j^{abg}(∂Ξ_k/∂x_j)^{abg})
    // stored in F[k][loc_element][abg]

    // ---- Step 2: Each thread computes 
    // load_(stn)  = 
    // Σ_p  ℓ'_s(ξ_p)  F_1^{ptn} + ℓ'_t(η_p)  F_2^{spn} + ℓ'_n(ζ_p)  F_3^{stp} 
    // Where p is a sum over NGLL_1D 
    if (active){
        // ρωJ at abg
        const realw  pwJ     = rhojw[ptin27Nelem];

        // point to start of BigXi in memory + 
        // Each element stores 9 dxi_i/dx_j at 27 points so 
        // point in memroy is start + ielmt*27*9 + igll
        const realw *Xijac = BigXi + (size_t)globelem * 9 * NGLL_INF3 + igll;

        // Load global displacement for this node using 5GLL ibool
        const int    iglob = ibool5[ptin27Nelem];
        const realw  sx    = displ[3*iglob    ];
        const realw  sy    = displ[3*iglob + 1];
        const realw  sz    = displ[3*iglob + 2];

        #pragma unroll
        // Get values for k = 1, 2, 3 
        for (int k = 0; k < 3; k++){
            F[k][ielem8][igll] = pwJ * (Xijac[(3*k    ) * NGLL_INF3] * sx
                                      + Xijac[(3*k + 1) * NGLL_INF3] * sy
                                      + Xijac[(3*k + 2) * NGLL_INF3] * sz );
        }
    }

    __syncthreads();
    if (!active) return;

    // At this point we have computed 
    // F_k^{abg} = (ρJw)^{abg} Σ_k (s_j^{abg}(∂Ξ_k/∂x_j)^{abg})
    // Now compute load at stn
    // Σ_p  ℓ'_s(ξ_p)  F_1^{ptn} + ℓ'_t(η_p)  F_2^{spn} + ℓ'_n(ζ_p)  F_3^{stp} 
    // ---- Phase 2: load at this thread's node (stn) = ijk
    const int s =  igll % NGLL_INF;
    const int t = (igll / NGLL_INF) % NGLL_INF;
    const int n =  igll / (NGLL_INF * NGLL_INF);

    realw load_stn = 0.f;
    #pragma unroll
    for (int p = 0; p < NGLL_INF; p++){
        load_stn += dlag3[s*NGLL_INF + p] * F[0][ielem8][p + NGLL_INF*t + NGLL_INF*NGLL_INF*n]
                 +  dlag3[t*NGLL_INF + p] * F[1][ielem8][s + NGLL_INF*p + NGLL_INF*NGLL_INF*n]
                 +  dlag3[n*NGLL_INF + p] * F[2][ielem8][s + NGLL_INF*t + NGLL_INF*NGLL_INF*p];
    }

    // gdof 0 is the node at infinity, which the CPU zeroes after assembly
    const int ieq = ibool3[ptin27Nelem];
    // -4 from -4piG non dim
    if (ieq > 0) atomicAdd(&load[ieq], -4.f * load_stn);
}


__global__ void kernel_fluid_poisson_load(
    // NOTE - this could be done by treating it the same as Kphi 
    // but not doing this in case we ever want to add in rotation 
    // In this case, we basically do the solid kernel but first compute 
    // the displacement from the scalar potential

    const int    nelem,                 // elements in the region
    const int   *__restrict__ ibool5,   // (27, nelem) the ibool in 5gll ararys for the 3 node
    const int   *__restrict__ ibool3,   // (27, nelem) ibool in 3gll 
    const realw *__restrict__ rhojw,    // (27, nelem) rho detJ w
    const realw *__restrict__ BigXi,    // (27, 3 d, 3 k, nelem) dxi_k/dx_d
    const realw *__restrict__ scapot,   // (nglob) scalar potential
    realw       *load                   // (0:neq1) global load, added into
    ){

    // Shared memory for the total threads in this block 
    // 8 * 27 = 216 -- each point has 3 components (x,y,z)
    __shared__ realw F[3][NELEM_IN_BLOCK][NGLL_INF3];

    // Each block has 8 (ish) elements
    const int  ielem8     = threadIdx.x / NGLL_INF3;              // elem_id out of 8
    const int  igll       = threadIdx.x - ielem8 * NGLL_INF3;     // gll point 
    const int  globelem   = blockIdx.x * NELEM_IN_BLOCK + ielem8; // global elem id

    // ngll x ngll x ngll indexes
    const int a =  igll % NGLL_INF;
    const int b = (igll / NGLL_INF) % NGLL_INF;
    const int g =  igll / (NGLL_INF * NGLL_INF);

    // Check thread is valid GLL 
    const bool active = (globelem < nelem);

    // Look for point in 27 x nelems array
    const size_t ptin27Nelem = (size_t)globelem * NGLL_INF3 + igll;


    // ----------- STEP 0:  -----------
    // Put the potential into shared memory as we are about to compute 
    // its gradient 
    __shared__ realw SP[NELEM_IN_BLOCK][NGLL_INF3];
    if (active){
        // Add my igll points scalar pot to shared memory 
        SP[ielem8][igll] = scapot[ibool5[ptin27Nelem]];
    } 

    // Sync Needs to sit outside as we havent returned the inactive yet 
    __syncthreads();

    if (active){
        realw grad_SP[3];

        // The inv jac for this element start memorypoint 
        const realw *Xijac = BigXi + (size_t)globelem * 9 * NGLL_INF3 + igll;

        // deriv_lagrange * potential at point 
        realw thissum[3] = {0.f, 0.f, 0.f};
        #pragma unroll
        for (int p = 0; p < NGLL_INF; p++){
            thissum[0] +=  dlag3[p*NGLL_INF + a] * SP[ielem8][p +  b* NGLL_INF + g*NGLL_INF*NGLL_INF];
            thissum[1] +=  dlag3[p*NGLL_INF + b] * SP[ielem8][a +  p* NGLL_INF + g*NGLL_INF*NGLL_INF];
            thissum[2] +=  dlag3[p*NGLL_INF + g] * SP[ielem8][a +  b* NGLL_INF + p*NGLL_INF*NGLL_INF];
        }

        // gradient of kth component 
        #pragma unroll
        for (int k = 0; k < 3; k++){
            grad_SP[k] = thissum[0]*Xijac[(k  ) * NGLL_INF3]+ 
                         thissum[1]*Xijac[(k+3) * NGLL_INF3]+
                         thissum[2]*Xijac[(k+6) * NGLL_INF3];
        }

        // ----------- STEP 1 from solid kernel:  -----------
        const realw  pwJ     = rhojw[ptin27Nelem];
        #pragma unroll
        for (int k = 0; k < 3; k++){
            F[k][ielem8][igll] = pwJ * (Xijac[(3*k    ) * NGLL_INF3] * grad_SP[0]
                                      + Xijac[(3*k + 1) * NGLL_INF3] * grad_SP[1]
                                      + Xijac[(3*k + 2) * NGLL_INF3] * grad_SP[2] );
        }
    }

    // no more syncs after this so we can return threads not doing stuff
    __syncthreads();
    if (!active) return;

    // ----------- STEP 2 from the solid kernel  -----------
    realw load_stn = 0.f;
    #pragma unroll
    for (int p = 0; p < NGLL_INF; p++){
        load_stn += dlag3[a*NGLL_INF + p] * F[0][ielem8][p + NGLL_INF*b + NGLL_INF*NGLL_INF*g]
                 +  dlag3[b*NGLL_INF + p] * F[1][ielem8][a + NGLL_INF*p + NGLL_INF*NGLL_INF*g]
                 +  dlag3[g*NGLL_INF + p] * F[2][ielem8][a + NGLL_INF*b + NGLL_INF*NGLL_INF*p];
    }
    // gdof 0 is the node at infinity, which the CPU zeroes after assembly
    const int ieq = ibool3[ptin27Nelem];
    // -4 from -4piG non dim
    if (ieq > 0) atomicAdd(&load[ieq], -4.f * load_stn);
}



// Wrapper for IC and CM 
static void launch_solid_poisson_load(const siem_region *reg, const realw *displ){
    if (!reg->has_load || reg->nelem == 0) return;
    kernel_solid_poisson_load<<<reg->nblocks, LOAD_NTHREADS>>>(
        reg->nelem,
        reg->d_load_ibool5.cuda, reg->d_load_ibool3.cuda,
        reg->RhoJW.cuda, reg->d_load_BigXi.cuda,
        displ, Sglob.d_current_RHS1.cuda);
}

static void launch_fluid_poisson_load(const siem_region *reg, const realw *displ){
    if (!reg->has_load || reg->nelem == 0) return;
    kernel_fluid_poisson_load<<<reg->nblocks, LOAD_NTHREADS>>>(
        reg->nelem,
        reg->d_load_ibool5.cuda, reg->d_load_ibool3.cuda,
        reg->RhoJW.cuda, reg->d_load_BigXi.cuda,
        displ, Sglob.d_current_RHS1.cuda);
}


extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_compute_load, HYP_GPU_COMPUTE_LOAD)(long *Mesh_pointer_f){
    // Global level-1 load from all regions, as compute_poisson_load3 builds
    // gravload1 (before MPI assembly). Uses the device displacement, which is
    // at the predicted t+dt when SIEM_solve_poisson is called.
    
    
    // SPECFEM mesh (device displacements); only set by prepare_GPU, which
    // runs after hyperbolic_prepare, so it is taken here rather than at setup
    Sglob.mp = (Mesh *) *Mesh_pointer_f;
    
    
    gpuMemset_realw(&Sglob.d_current_RHS1, Sglob.neq1p1, 0);

    // -- Inner core (fictitious cube elements carry rhoJw = 0)
    launch_solid_poisson_load(&Sglob.IC, Sglob.mp->d_displ_inner_core.cuda);

    // -- Outer core
    // TODO: allow rotation -- needs edits here 
    launch_fluid_poisson_load(&Sglob.OC, Sglob.mp->d_displ_outer_core.cuda);

    // -- Crust mantle
    launch_solid_poisson_load(&Sglob.CM, Sglob.mp->d_displ_crust_mantle.cuda);

    GPU_ERROR_CHECKING("compute_poisson_load");
}



/// ------------------ - K phi action  ----------------------------

__global__ void kernel_Kphi_region(
    const int                 nelem, 
    const int   *__restrict__ ibool3,
    const realw *__restrict__ XiFac,
    const realw *__restrict__ scapot,
    realw       *Kphi 
    ){
    // Executes subroutine compute_Kphi_region from CPU code
    // and puts it straight into the global d_Kphi 

    // Determine my global index/igll etc 
    const int  ielem8     = threadIdx.x / NGLL_INF3;              // elem_id out of 8
    const int  igll       = threadIdx.x - ielem8 * NGLL_INF3;     // gll point 
    const int  globelem   = blockIdx.x * NELEM_IN_BLOCK + ielem8; // global elem id

    // ngll x ngll x ngll indexes
    const int a =  igll % NGLL_INF;
    const int b = (igll / NGLL_INF) % NGLL_INF;
    const int g =  igll / (NGLL_INF * NGLL_INF);

    // Check thread is valid GLL 
    const bool active = (globelem < nelem);

    // Look for point in 27 x nelems array
    const size_t ptin27Nelem = (size_t)globelem * NGLL_INF3 + igll;


    // ----------- STEP 0:  -----------
    // Put the potential into shared memory
    __shared__ realw s_phi[NELEM_IN_BLOCK][NGLL_INF3];
    if (active){
        // Add my igll points scalar pot to shared memory 
        s_phi[ielem8][igll] = scapot[ibool3[ptin27Nelem]];
    } 
    __syncthreads();

    __shared__ realw Pijk[3][NELEM_IN_BLOCK][NGLL_INF3];
    // ----------- STEP 1: -----------
    // Compute for each GLL do p = 1, NGLLX
    if (active){
        // Matrix vector for this thread
        realw  tmp[3] = {0.f, 0.f, 0.f};

        #pragma unroll
        for (int p = 0; p < NGLL_INF; p++){ 
            tmp[0] += s_phi[ielem8][p+b*NGLL_INF+g*NGLL_INF*NGLL_INF]*
                                    dlag3[p*NGLL_INF + a];
            tmp[1] += s_phi[ielem8][a+p*NGLL_INF+g*NGLL_INF*NGLL_INF]*
                                    dlag3[p*NGLL_INF + b];
            tmp[2] += s_phi[ielem8][a+b*NGLL_INF+p*NGLL_INF*NGLL_INF]*
                                    dlag3[p*NGLL_INF + g];
        } // p

        const realw *X = XiFac + ((size_t)globelem*NGLL_INF3 + igll)*6;
        // Contribute to the shared Pijk
        Pijk[0][ielem8][igll] =  tmp[0]*X[0] + 
                                 tmp[1]*X[3] + 
                                 tmp[2]*X[4];
        Pijk[1][ielem8][igll] =  tmp[0]*X[3] + 
                                 tmp[1]*X[1] + 
                                 tmp[2]*X[5];
        Pijk[2][ielem8][igll] =  tmp[0]*X[4] + 
                                 tmp[1]*X[5] + 
                                 tmp[2]*X[2];
    }

    __syncthreads();
    if (!active) return;

    realw Kphisum = 0.f;
    #pragma unroll
    for (int q = 0; q < NGLL_INF; q++){
        Kphisum += dlag3[a*NGLL_INF + q] * Pijk[0][ielem8][q + NGLL_INF*b + NGLL_INF*NGLL_INF*g]
                +  dlag3[b*NGLL_INF + q] * Pijk[1][ielem8][a + NGLL_INF*q + NGLL_INF*NGLL_INF*g]
                +  dlag3[g*NGLL_INF + q] * Pijk[2][ielem8][a + NGLL_INF*b + NGLL_INF*NGLL_INF*q];
    }


    // Compute my gll's local Kphi using Pijk and assemble to global
    int ieq = ibool3[ptin27Nelem];
    if (ieq > 0) atomicAdd(&Kphi[ieq], Kphisum);


}




__global__ void kernel_Kphi_inf(
    const int                 nelem,
    const int   *__restrict__ ibool3,   // (27, nelem) global level-1 equation
    const realw *__restrict__ Kmat,     // (27 i, 27 j, nelem) column-major
    const realw *__restrict__ scapot,   // (0:neq1) potential
    realw       *Kphi                   // (0:neq1) global, added into
    ){
    // Infinite elements: Kphi_i += sum_j K_ij phi_j, one thread per
    // (element, row i), 8 elements per block as in the other kernels
    const int  ielem8   = threadIdx.x / NGLL_INF3;              // elem_id out of 8
    const int  irow     = threadIdx.x - ielem8 * NGLL_INF3;     // row i of K
    const int  globelem = blockIdx.x * NELEM_IN_BLOCK + ielem8; // global elem id
    const bool active   = (globelem < nelem);
    const size_t ptin27Nelem = (size_t)globelem * NGLL_INF3 + irow;

    // Element's phi into shared memory (thread irow loads node irow)
    __shared__ realw s_phi[NELEM_IN_BLOCK][NGLL_INF3];
    if (active) s_phi[ielem8][irow] = scapot[ibool3[ptin27Nelem]];
    __syncthreads();
    if (!active) return;

    // K(i,j,e) sits at e*27*27 + j*27 + i, so for each j the 27 row
    // threads of an element read 27 contiguous values
    const realw *Ke = Kmat + (size_t)globelem * NGLL_INF3 * NGLL_INF3 + irow;
    realw Kphisum = 0.f;
    #pragma unroll
    for (int j = 0; j < NGLL_INF3; j++){
        Kphisum += Ke[j * NGLL_INF3] * s_phi[ielem8][j];
    }

    // gdof 0 is the node at infinity: the CPU sets Kphi(0) = 0
    const int ieq = ibool3[ptin27Nelem];
    if (ieq > 0) atomicAdd(&Kphi[ieq], Kphisum);
}


static void compute_Kphi_inf(const siem_region *reg, const realw *pgrav){
    // Launches the infinite-element K phi kernel
    if (reg->nelem == 0) return;
    kernel_Kphi_inf<<<reg->nblocks, LOAD_NTHREADS>>>(
        reg->nelem,
        reg->d_load_ibool3.cuda,
        reg->d_KmatINF.cuda, pgrav,
        Sglob.d_Kphi.cuda);
}


static void compute_Kphi_region(const siem_region *reg, const realw *pgrav){
    // Launches CUDA kernel for one Kphi region 
    if (reg->nelem == 0) return;
    kernel_Kphi_region<<<reg->nblocks, LOAD_NTHREADS>>>(
        reg->nelem, 
        reg->d_load_ibool3.cuda,
        reg->XiFac.cuda, pgrav, 
        Sglob.d_Kphi.cuda);
}


 static void compute_Kphi(){
    // Driver for the 5 regional kernels equivalent to compute_Kphi
    TRACE("compute_Kphi");

    // Reset to 0
    gpuMemset_realw(&Sglob.d_Kphi, Sglob.neq1p1, 0);
    // Run for each region 
    compute_Kphi_region(&Sglob.IC, Sglob.d_pgrav.cuda);
    compute_Kphi_region(&Sglob.OC, Sglob.d_pgrav.cuda);
    compute_Kphi_region(&Sglob.CM, Sglob.d_pgrav.cuda);
    compute_Kphi_region(&Sglob.TRINF, Sglob.d_pgrav.cuda);

    GPU_ERROR_CHECKING ("hyp_gpu_prepare_region");

    // Run the infinite Kmat explicitly
    compute_Kphi_inf(&Sglob.INF,   Sglob.d_pgrav.cuda);

    GPU_ERROR_CHECKING("compute_Kphi")
}


// --------------- COMPUTING ACCELERATION FROM RHS --------------------

__global__ void kernel_compute_force(
    const realw *__restrict__  rhs_old, 
    const realw *__restrict__  rhs_new,
          realw *  pgrav_acc,           // we use kpot to store this 
          realw frac,
    const realw cg2,
    const int neq1p1
    ){
 
     // thread index
    const int i = threadIdx.x + blockDim.x * (blockIdx.x + gridDim.x * blockIdx.y);
    if (i >= neq1p1) return; // escape if not a valid id 
    // i = 0 is the nodes at infinity - set to 0 
    if (i == 0){ 
        pgrav_acc[i] = 0.0f;
        return;
    }
    // We are using pgrav_acc array which is actually Kphi like in CPU 
    pgrav_acc[i] = cg2 * ((1.f - frac)*rhs_old[i] + frac*rhs_new[i] - 
                    pgrav_acc[i]);
}


static void compute_force(realw fraction){
    // Launches the computation of the acceleration
    kernel_compute_force<<<Sknls.blocks, Sknls.threads>>>(
        Sglob.d_stored_RHS1.cuda, 
        Sglob.d_current_RHS1.cuda, 
        Sglob.d_Kphi.cuda, 
        fraction, 
        Sscal.cg2,
        Sglob.neq1p1);
}


