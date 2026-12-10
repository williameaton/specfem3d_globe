/*
!=====================================================================
!
!                       S p e c f e m 3 D  G l o b e
!                       ----------------------------
!=====================================================================
*/

#include "mesh_constants_gpu.h"

#define NGLL_INF   3
#define NGLL_INF3  27
#define NREG 5          /* TODO We will need a check on this if trinf missing */

#define IREG_IC    1
#define IREG_OC    2
#define IREG_CM    3
#define IREG_TRINF 4
#define IREG_INF   5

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
    gpu_realw_mem Kphi;
} siem_region; 


/* Global variables */
typedef struct {
    /* basic scalars */
    int neq1;
    int neq1p1; // + 1 

    // Newmark stuff 
    gpu_realw_mem d_stored_RHS1;
    // potential and its time derivs
    gpu_realw_mem d_pgrav;
    gpu_realw_mem d_pgrav_vel;
    gpu_realw_mem d_pgrav_acc;

    // Matrix stuff 
    gpu_realw_mem d_minv;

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
    int nhypiters; 
} siem_scalars; 


// Initialise the structs
static siem_global  Sglob = {0};
static siem_scalars Sscal = {0};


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

    /* Mass Matrix */
    gpuCreateCopy_todevice_realw(&Sglob.d_minv, h_minv1, Sglob.neq1p1);

    // /* Stored load from past timestep */
    gpuMalloc_realw(&Sglob.d_stored_RHS1, Sglob.neq1p1);


    // Initialise arrays
    gpuMemset_realw(&Sglob.d_pgrav,       Sglob.neq1p1, 0);
    gpuMemset_realw(&Sglob.d_pgrav_vel,   Sglob.neq1p1, 0);
    gpuMemset_realw(&Sglob.d_pgrav_acc,   Sglob.neq1p1, 0);
    gpuMemset_realw(&Sglob.d_stored_RHS1, Sglob.neq1p1, 0);

    GPU_ERROR_CHECKING ("hyp_gpu_prepare_global");
}

// SETUP REGIONAL 
extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_prepare_region, HYP_GPU_PREPARE_REGION)
    (int *ireg, 
     int *nnode1, 
     int *nelem, 
     realw *h_xifac){
    
    TRACE("hyp_gpu_prepare_region");

    // Get wrhich region it is
    siem_region *reg = region_from_id(*ireg);

    // Sets up a region based on the F90 inputs 
    reg->nnode1 = *nnode1;
    reg->nelem  = *nelem;

    // Copy over Xifac for this region
    gpuCreateCopy_todevice_realw(&reg->XiFac, h_xifac, 
                                (size_t)6 * NGLL_INF3 * reg->nelem);
        
    // Regional Kphi that we will write to each step
    gpuMalloc_realw(&reg->Kphi, reg->nnode1);
    gpuMemset_realw(&reg->Kphi, reg->nnode1, 0);

    GPU_ERROR_CHECKING ("hyp_gpu_prepare_region");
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
}



/* --------------- SOLVER --------------- */



// NEWMARK PREDICTOR KERNEL (CUDA)
__global__ void hyp_predictor_kernel(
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


extern EXTERN_LANG
void FC_FUNC_(hyp_gpu_solve, HYP_GPU_SOLVE)(){
    // Solves for a elastic single timestep by iterating
    // for hyperbolic system 
    realw iter_frac;
    int   iter;
    const int threads = 256;
    const int blocks  = (Sglob.neq1p1 + threads - 1) / threads;

    TRACE("hyp_gpu_solve");

    // Compute the RHS load 
    //compute_RHS_load();

    // Iterate the kernel 
    for (iter = 0; iter < Sscal.nhypiters; iter++){
        
        // Weighting for the RHS 
        iter_frac = (realw)(iter + 1)/Sscal.r_nhypiters;

        // Newmark predictor 
        hyp_predictor_kernel<<<blocks, threads>>>(
            Sglob.neq1p1, Sscal.dt, 
            Sscal.half_dt, Sscal.half_dt2, Sglob.d_pgrav.cuda, 
            Sglob.d_pgrav_vel.cuda, Sglob.d_pgrav_acc.cuda);
    }

    GPU_ERROR_CHECKING("hyp_gpu_solve");
}







/* --------------- RHS LOADING --------------- */

void compute_poisson_load(){
    // Compute RHS for each region then assemble 
    // over regions


}

