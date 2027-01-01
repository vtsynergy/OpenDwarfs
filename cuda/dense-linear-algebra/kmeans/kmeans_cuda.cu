#include "dwarf_launch.h"  /* [FIX-OCL-34] */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <malloc.h>
#include <assert.h>
#include "dwarf_cuda.h"
#include "kmeans_kernel.cuh"

/* [OPT-1], [OPT-2]: CUDA libraries for the per-iteration work (branch cuda-optimized, see cuda/OPTIMIZED.md). CUDAOPT_KMEANS selects the path at run time:
 *   0  the common design (unchanged code below): kernel for the distances, membership copied to the host, the new centers summed on the host
 *   1  [OPT-1] membership stays on the device; the change count is a Thrust reduction; the per-cluster sums are one cuBLAS GEMM with a
 *      one-hot membership matrix, and the counts one cuBLAS GEMV. Only the K x F sums and K counts return to the host.
 *   2  [OPT-2] as 1, with the point-to-center distances computed by a cuBLAS GEMM (|x-c|^2 = |x|^2 - 2 x.c + |c|^2; |x|^2 does not change the arg-min). */
#include <cublas_v2.h>
#include <thrust/device_ptr.h>
#include <thrust/inner_product.h>
#include <thrust/functional.h>
#include <thrust/fill.h>

#include <omp.h>

#define THREADS_PER_DIM 16
#define BLOCKS_PER_DIM 16
#define AOCL_ALIGNMENT 64

//#define BLOCK_DELTA_REDUCE
//#define BLOCK_CENTER_REDUCE

#define CPU_DELTA_REDUCE
#define CPU_CENTER_REDUCE

extern "C"
int setup(int argc, char** argv);									/* function prototype */
// GLOBAL!!!!!
unsigned int num_threads_perdim = THREADS_PER_DIM;					/* sqrt(256) -- see references for this choice */
unsigned int num_blocks_perdim = BLOCKS_PER_DIM;					/* temporary */
unsigned int num_threads = num_threads_perdim*num_threads_perdim;	/* number of threads */
unsigned int num_blocks = num_blocks_perdim*num_blocks_perdim;		/* number of blocks */

/* [OPT-1/2] state of the library paths */
static int cudaopt_level = -1;
static cublasHandle_t cublas_handle;
static int cublas_ready = 0;
static int *membership_prev_d = NULL;                                   /* membership of the previous iteration (device) */
static float *onehot_d = NULL, *ones_d = NULL, *sums_d = NULL, *counts_d = NULL, *dist_d = NULL, *cnorm_d = NULL;
static float *sums_h = NULL, *counts_h = NULL;
static int opt_level() { if (cudaopt_level < 0) { const char *e = getenv("CUDAOPT_KMEANS"); cudaopt_level = e ? atoi(e) : 0; if (cudaopt_level > 2) cudaopt_level = 2; } return cudaopt_level; }
#define CUBLAS_CHECK(call) do { cublasStatus_t s_ = (call); if (s_ != CUBLAS_STATUS_SUCCESS) { fprintf(stdout, "cuBLAS error %d at %s:%d: %s\n", (int)s_, __FILE__, __LINE__, #call); exit(1); } } while (0)

/* one-hot membership matrix, column-major N x K: M[n + k*N] = 1 if point n is in cluster k */
__global__ void onehot_kernel(const int *m, float *M, int npoints, int nclusters) {
	int n = blockIdx.x * blockDim.x + threadIdx.x;
	if (n < npoints) { int c = m[n]; for (int k = 0; k < nclusters; k++) M[n + (size_t)k * npoints] = (c == k) ? 1.0f : 0.0f; }
}
/* |c_k|^2 for every cluster center (one thread per center) */
__global__ void cnorm_kernel(const float *C, float *cn, int nclusters, int nfeatures) {
	int k = blockIdx.x * blockDim.x + threadIdx.x;
	if (k < nclusters) { float a = 0.0f; for (int j = 0; j < nfeatures; j++) a += C[k * nfeatures + j] * C[k * nfeatures + j]; cn[k] = a; }
}
/* arg-min over k of |c_k|^2 - 2 S[n,k]; S is the column-major N x K product X C^T. Ties resolve to the lowest k, as in the original kernel. */
__global__ void argmin_kernel(const float *S, const float *cn, int *m, int npoints, int nclusters) {
	int n = blockIdx.x * blockDim.x + threadIdx.x;
	if (n < npoints) { int best = 0; float bd = cn[0] - 2.0f * S[n]; for (int k = 1; k < nclusters; k++) { float d = cn[k] - 2.0f * S[n + (size_t)k * npoints]; if (d < bd) { bd = d; best = k; } } m[n] = best; }
}

/* _d denotes it resides on the device */
int    *membership_new;												/* newly assignment membership */
float *feature_d;													/* inverted data array */
float *feature_flipped_d;											/* original (not inverted) data array */
int   *membership_d;												/* membership on the device */
float  *block_new_centers;											/* sum of points in a cluster (per block) */
float *clusters_d;													/* cluster centers on the device */

/* image memory */
/*cl_mem t_features;
  cl_mem t_features_flipped;
  cl_mem t_clusters;*/


/* -------------- initCL() -------------- */
/* kept under this name because kmeans.c calls it; the device was selected in main() and kernels are compiled in */
	extern "C"
void initCL()
{
	num_threads = num_threads_perdim*num_threads_perdim;
}
/* -------------- initCL() end -------------- */

/* -------------- allocateMemory() ------------------- */
/* allocate device memory, calculate number of blocks and threads, and invert the data array */
	extern "C"
void allocateMemory(int npoints, int nfeatures, int nclusters, float **features)
{	

	num_blocks = npoints / num_threads;
	if (npoints % num_threads > 0)		/* defeat truncation */
		num_blocks++;

	num_blocks_perdim = sqrt((double) num_blocks);
	while (num_blocks_perdim * num_blocks_perdim < num_blocks)	// defeat truncation (should run once)
		num_blocks_perdim++;

	num_blocks = num_blocks_perdim*num_blocks_perdim;

	/* allocate memory for memory_new[] and initialize to -1 (host) */
	membership_new = (int*) memalign ( AOCL_ALIGNMENT, npoints * sizeof(int));
	//membership_new = (int*) malloc(npoints * sizeof(int));
	for(int i=0;i<npoints;i++) {
		membership_new[i] = -1;
	}

	/* allocate memory for block_new_centers[] (host) */
	block_new_centers = (float *) memalign ( AOCL_ALIGNMENT, nclusters*nfeatures*sizeof(float));
        //block_new_centers = (float *) malloc(nclusters*nfeatures*sizeof(float));

	/* allocate memory for feature_flipped_d[][], feature_d[][] (device) */
	CUDA_CHECK(cudaMalloc((void**)&feature_flipped_d, npoints*nfeatures*sizeof(float)));
	CUDA_CHECK(cudaMemcpy(feature_flipped_d, features[0], npoints*nfeatures*sizeof(float), cudaMemcpyHostToDevice));
	CUDA_CHECK(cudaDeviceSynchronize());
	CUDA_CHECK(cudaMalloc((void**)&feature_d, npoints*nfeatures*sizeof(float)));

	/* invert the data array (kernel execution): one point per thread, DWARF_LS threads per block */
	invert_mapping<<<DWARF_NBLOCKS(npoints), DWARF_LS>>>(feature_flipped_d, feature_d, npoints, nfeatures);
	CUDA_SYNC_LAUNCH();

	/* allocate memory for membership_d[] and clusters_d[][] (device) */
	CUDA_CHECK(cudaMalloc((void**)&membership_d, npoints*sizeof(int)));
	CUDA_CHECK(cudaMalloc((void**)&clusters_d, nclusters*nfeatures*sizeof(float)));

	if (opt_level() >= 1) {	/* [OPT-1/2] buffers of the library paths; the cuBLAS handle is created once (first repetition) and reused */
		if (!cublas_ready) { CUBLAS_CHECK(cublasCreate(&cublas_handle)); cublas_ready = 1; }
		CUDA_CHECK(cudaMalloc((void**)&membership_prev_d, npoints*sizeof(int)));
		CUDA_CHECK(cudaMalloc((void**)&onehot_d, (size_t)npoints*nclusters*sizeof(float)));
		CUDA_CHECK(cudaMalloc((void**)&ones_d, npoints*sizeof(float)));
		thrust::fill(thrust::device_pointer_cast(ones_d), thrust::device_pointer_cast(ones_d) + npoints, 1.0f);
		CUDA_CHECK(cudaMalloc((void**)&sums_d, nclusters*nfeatures*sizeof(float)));
		CUDA_CHECK(cudaMalloc((void**)&counts_d, nclusters*sizeof(float)));
		sums_h = (float*) malloc(nclusters*nfeatures*sizeof(float));
		counts_h = (float*) malloc(nclusters*sizeof(float));
		if (opt_level() >= 2) {
			CUDA_CHECK(cudaMalloc((void**)&dist_d, (size_t)npoints*nclusters*sizeof(float)));
			CUDA_CHECK(cudaMalloc((void**)&cnorm_d, nclusters*sizeof(float)));
		}
	}
}
/* -------------- allocateMemory() end ------------------- */

/* -------------- deallocateMemory() ------------------- */
/* free host and device memory */
	extern "C"
void deallocateMemory()
{
	free(membership_new);
	free(block_new_centers);
	CUDA_CHECK(cudaFree(feature_d));
	CUDA_CHECK(cudaFree(feature_flipped_d));
	CUDA_CHECK(cudaFree(membership_d));
	CUDA_CHECK(cudaFree(clusters_d));
	if (opt_level() >= 1) {	/* [OPT-1/2] */
		CUDA_CHECK(cudaFree(membership_prev_d)); CUDA_CHECK(cudaFree(onehot_d)); CUDA_CHECK(cudaFree(ones_d)); CUDA_CHECK(cudaFree(sums_d)); CUDA_CHECK(cudaFree(counts_d));
		free(sums_h); free(counts_h);
		if (opt_level() >= 2) { CUDA_CHECK(cudaFree(dist_d)); CUDA_CHECK(cudaFree(cnorm_d)); }
	}
}
/* -------------- deallocateMemory() end ------------------- */

/* counterpart of releaseCL() [FIX-OCL-33]: nothing to release in CUDA */
	extern "C"
void releaseCL()
{
}



////////////////////////////////////////////////////////////////////////////////
// Program main																  //

	int
main( int argc, char** argv) 
{
	// as done in the CUDA start/help document provided
	dwarf_cuda_init(&argc, &argv);
	setup(argc, argv);   
    printf("Setup done\n");
}

//																			  //
////////////////////////////////////////////////////////////////////////////////


/* ------------------- kmeansCudaLib() [OPT-1/2] ------------------------ */
/* Same interface and result as kmeansCuda() below: returns the number of points that changed cluster and adds the per-cluster sums and counts
 * to new_centers and new_centers_len. The host membership array is not updated (nothing on the host reads it afterwards); membership[0] is used only as
 * the "first iteration" marker, because kmeans_clustering() resets the array to -1 before every clustering run. */
static int kmeansCudaLib(float **feature, int nfeatures, int npoints, int nclusters, int *membership, float **clusters, int *new_centers_len, float **new_centers)
{
	const float one = 1.0f, zero = 0.0f;
	const int N = npoints, K = nclusters, F = nfeatures;
	if (membership[0] == -1) CUDA_CHECK(cudaMemset(membership_prev_d, 0xFF, (size_t)N * sizeof(int)));		/* all -1, as the host array */
	CUDA_CHECK(cudaMemcpy(clusters_d, clusters[0], (size_t)K * F * sizeof(float), cudaMemcpyHostToDevice));
	if (opt_level() == 1) {
		kmeansPoint<<<DWARF_NBLOCKS(N), DWARF_LS>>>(feature_d, feature_flipped_d, F, N, K, membership_d, clusters_d);
	} else {	/* [OPT-2] S = X C^T as one GEMM: X is the row-major N x F array, i.e. F x N column-major; C is F x K column-major */
		cnorm_kernel<<<1, 64>>>(clusters_d, cnorm_d, K, F);
		CUBLAS_CHECK(cublasSgemm(cublas_handle, CUBLAS_OP_T, CUBLAS_OP_N, N, K, F, &one, feature_flipped_d, F, clusters_d, F, &zero, dist_d, N));
		argmin_kernel<<<DWARF_NBLOCKS(N), DWARF_LS>>>(dist_d, cnorm_d, membership_d, N, K);
	}
	CUDA_CHECK(cudaGetLastError());
	/* number of points whose cluster changed: Thrust reduction on the device */
	int delta = thrust::inner_product(thrust::device_pointer_cast(membership_prev_d), thrust::device_pointer_cast(membership_prev_d) + N,
	                                  thrust::device_pointer_cast(membership_d), 0, thrust::plus<int>(), thrust::not_equal_to<int>());
	CUDA_CHECK(cudaMemcpy(membership_prev_d, membership_d, (size_t)N * sizeof(int), cudaMemcpyDeviceToDevice));
	/* per-cluster sums R (F x K column-major = K x F row-major) = X^T M with the one-hot membership matrix M (N x K), and counts = M^T 1 */
	onehot_kernel<<<DWARF_NBLOCKS(N), DWARF_LS>>>(membership_d, onehot_d, N, K);
	CUBLAS_CHECK(cublasSgemm(cublas_handle, CUBLAS_OP_N, CUBLAS_OP_N, F, K, N, &one, feature_flipped_d, F, onehot_d, N, &zero, sums_d, F));
	CUBLAS_CHECK(cublasSgemv(cublas_handle, CUBLAS_OP_T, N, K, &one, onehot_d, N, ones_d, 1, &zero, counts_d, 1));
	CUDA_CHECK(cudaMemcpy(sums_h, sums_d, (size_t)K * F * sizeof(float), cudaMemcpyDeviceToHost));
	CUDA_CHECK(cudaMemcpy(counts_h, counts_d, (size_t)K * sizeof(float), cudaMemcpyDeviceToHost));
	for (int k = 0; k < K; k++) {
		new_centers_len[k] += (int)(counts_h[k] + 0.5f);
		for (int j = 0; j < F; j++) new_centers[k][j] += sums_h[k * F + j];
	}
	membership[0] = 0;	/* not -1 any more: the next call is not the first of this clustering run */
	return delta;
}
/* ------------------- kmeansCuda() ------------------------ */    
extern "C"
	int	// delta -- had problems when return value was of float type
kmeansCuda(float  **feature,				/* in: [npoints][nfeatures] */
		int      nfeatures,				/* number of attributes for each point */
		int      npoints,				/* number of data points */
		int      nclusters,				/* number of clusters */
		int     *membership,				/* which cluster the point belongs to */
		float  **clusters,				/* coordinates of cluster centers */
		int     *new_centers_len,		/* number of elements in each cluster */
		float  **new_centers				/* sum of elements in each cluster */
	  )
{
	int delta = 0;			/* if point has moved */
	int i,j;				/* counters */

	if (opt_level() >= 1) return kmeansCudaLib(feature, nfeatures, npoints, nclusters, membership, clusters, new_centers_len, new_centers);	/* [OPT-1/2] */


	/* copy membership (host to device) */
	CUDA_CHECK(cudaMemcpy(membership_d, membership_new, npoints*sizeof(int), cudaMemcpyHostToDevice));
	CUDA_CHECK(cudaDeviceSynchronize());

	/* copy clusters (host to device) */
	CUDA_CHECK(cudaMemcpy(clusters_d, clusters[0], nclusters*nfeatures*sizeof(float), cudaMemcpyHostToDevice));
	CUDA_CHECK(cudaDeviceSynchronize());

	/* one point per thread: DWARF_LS threads per block, ceil(npoints/DWARF_LS) blocks */
	kmeansPoint<<<DWARF_NBLOCKS(npoints), DWARF_LS>>>(feature_d, feature_flipped_d, nfeatures, npoints, nclusters, membership_d, clusters_d);
	CUDA_SYNC_LAUNCH();

	/* copy back membership (device to host) */
	CUDA_CHECK(cudaMemcpy(membership_new, membership_d, npoints*sizeof(int), cudaMemcpyDeviceToHost));
	CUDA_CHECK(cudaDeviceSynchronize());


	/* for each point, sum data points in each cluster
	   and see if membership has changed:
	   if so, increase delta and change old membership, and update new_centers;
	   otherwise, update new_centers */
	delta = 0;
	for (i = 0; i < npoints; i++)
	{		
		int cluster_id = membership_new[i];
		new_centers_len[cluster_id]++;
		if (membership_new[i] != membership[i])
		{
#ifdef CPU_DELTA_REDUCE
			delta++;
#endif
			membership[i] = membership_new[i];
		}
#ifdef CPU_CENTER_REDUCE
		for (j = 0; j < nfeatures; j++)
		{			
			new_centers[cluster_id][j] += feature[i][j];
		}
#endif
	}


#ifdef BLOCK_DELTA_REDUCE	
	/*** calculate global sums from per block sums for delta and the new centers ***/    

	//debug
	//printf("\t \t reducing %d block sums to global sum \n",num_blocks_perdim * num_blocks_perdim);
	for(i = 0; i < num_blocks_perdim * num_blocks_perdim; i++) {
		//printf("block %d delta is %d \n",i,block_deltas_h[i]);
		delta += block_deltas_h[i];
	}

#endif
#ifdef BLOCK_CENTER_REDUCE	

	for(int j = 0; j < nclusters;j++) {
		for(int k = 0; k < nfeatures;k++) {
			block_new_centers[j*nfeatures + k] = 0.f;
		}
	}

	for(i = 0; i < num_blocks_perdim * num_blocks_perdim; i++) {
		for(int j = 0; j < nclusters;j++) {
			for(int k = 0; k < nfeatures;k++) {
				block_new_centers[j*nfeatures + k] += block_clusters_h[i * nclusters*nfeatures + j * nfeatures + k];
			}
		}
	}


#ifdef CPU_CENTER_REDUCE
	//debug
	/*for(int j = 0; j < nclusters;j++) {
	  for(int k = 0; k < nfeatures;k++) {
	  if(new_centers[j][k] >	1.001 * block_new_centers[j*nfeatures + k] || new_centers[j][k] <	0.999 * block_new_centers[j*nfeatures + k]) {
	  printf("\t \t for %d:%d, normal value is %e and gpu reduced value id %e \n",j,k,new_centers[j][k],block_new_centers[j*nfeatures + k]);
	  }
	  }
	  }*/
#endif

#ifdef BLOCK_CENTER_REDUCE
	for(int j = 0; j < nclusters;j++) {
		for(int k = 0; k < nfeatures;k++)
			new_centers[j][k]= block_new_centers[j*nfeatures + k];		
	}
#endif

#endif

	return delta;

}
/* ------------------- kmeansCuda() end ------------------------ */    

