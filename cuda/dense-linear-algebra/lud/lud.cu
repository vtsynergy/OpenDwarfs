#include <stdio.h>
#include <unistd.h>
#include <getopt.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
#include "dwarf_cuda.h"
#include "lud_kernel.cuh"
#include "common.h"
#include "dwarf_timer.h"
static int lud_valid = 1;
/* [OPT] CUDAOPT_LUD (branch cuda-optimized): 1 = no wait after each of the 382 launches (results bitwise identical); 2 = cuSOLVER LU without pivoting instead of the three kernels (factors differ in rounding; the
 * application's own residual check decides).  cuSOLVER is column-major and the matrix here is row-major, so the matrix is transposed into a scratch before and after the factorization (cuBLAS geam). 0 = common design. */
static int cudaopt_lud() { static int l = -1; if (l < 0) { const char* e = getenv("CUDAOPT_LUD"); l = e ? atoi(e) : 0; } return l; }
#define OPT_LAUNCH() do { if (cudaopt_lud() >= 1) { CUDA_CHECK_LAUNCH(); } else { CUDA_SYNC_LAUNCH(); } } while (0)
#define LUD_CUBLAS(call) do { cublasStatus_t s_ = (call); if (s_ != CUBLAS_STATUS_SUCCESS) { fprintf(stdout, "cuBLAS error %d at %s:%d\n", (int)s_, __FILE__, __LINE__); exit(1); } } while (0)
#define LUD_CUSOLVER(call) do { cusolverStatus_t s_ = (call); if (s_ != CUSOLVER_STATUS_SUCCESS) { fprintf(stdout, "cuSOLVER error %d at %s:%d\n", (int)s_, __FILE__, __LINE__); exit(1); } } while (0)
static void lud_library(float* d_m, int n)
{
	static cublasHandle_t hb; static cusolverDnHandle_t hs; static float *d_t = 0, *work = 0; static int* info = 0; static int ready = 0;
	if (!ready) {   /* first call is a warm-up repetition: handles, scratch and workspace are created once */
		int lwork = 0; LUD_CUBLAS(cublasCreate(&hb)); LUD_CUSOLVER(cusolverDnCreate(&hs));
		CUDA_CHECK(cudaMalloc((void**)&d_t, (size_t)n * n * sizeof(float))); CUDA_CHECK(cudaMalloc((void**)&info, sizeof(int)));
		LUD_CUSOLVER(cusolverDnSgetrf_bufferSize(hs, n, n, d_t, n, &lwork)); CUDA_CHECK(cudaMalloc((void**)&work, (size_t)lwork * sizeof(float))); ready = 1;
	}
	const float one = 1.0f, zero = 0.0f;
	LUD_CUBLAS(cublasSgeam(hb, CUBLAS_OP_T, CUBLAS_OP_N, n, n, &one, d_m, n, &zero, d_m, n, d_t, n));   /* d_t = A in column-major order */
	LUD_CUSOLVER(cusolverDnSgetrf(hs, n, n, d_t, n, work, NULL, info));                                   /* NULL pivots: no pivoting, as the kernels */
	LUD_CUBLAS(cublasSgeam(hb, CUBLAS_OP_T, CUBLAS_OP_N, n, n, &one, d_t, n, &zero, d_t, n, d_m, n));   /* back to row-major: L below the diagonal, U on and above it */
}

//#define USEGPU 1
int BLOCK_SIZE = BLOCK_SIZE_K; /* OpenCL halves this only if the device max work-item size is < 256 */
static int do_verify = 0;


static struct option long_options[] = {
	/* name, has_arg, flag, val */
	{"input", 1, NULL, 'i'},
	{"platform", 1, NULL, 'p'},
	{"device", 1, NULL, 'd'},
	{"size", 1, NULL, 's'},
	{"verify", 0, NULL, 'v'},
	{0,0,0,0}
};

	int
main ( int argc, char *argv[] )
{
	int matrix_dim = 32; /* default matrix_dim */
	int opt, option_index=0;
	func_ret_t ret;
	const char *input_file = NULL;
	float *m, *mm;
	stopwatch sw;

	float *d_m;

	dwarf_cuda_init(&argc, &argv);

	while ((opt = getopt_long(argc, argv, "::vs:i:", 
					long_options, &option_index)) != -1 ) {
		switch(opt){
			case 'i':
				input_file = optarg;
				break;
			case 'v':
				do_verify = 1;
				break;
			case 's':
				matrix_dim = atoi(optarg);
				fprintf(stderr, "Currently not supported, use -i instead\n");
				fprintf(stderr, "Usage: %s [-v] [-s matrix_size|-i input_file]\n", argv[0]);
				exit(EXIT_FAILURE);
			case '?':
				fprintf(stderr, "invalid option\n");
				break;
			case ':':
				fprintf(stderr, "missing argument\n");
				//break;
			default:
				fprintf(stderr, "Usage: %s [-v] [-s matrix_size|-i input_file]\n",
						argv[0]);
				exit(EXIT_FAILURE);
		}
	}

	if ( (optind < argc) || (optind == 1)) {
		fprintf(stderr, "Usage: %s [-v] [-s matrix_size|-i input_file]\n", argv[0]);
		exit(EXIT_FAILURE);
	}

	if (input_file) {
		printf("Reading matrix from file %s\n", input_file);
		ret = create_matrix_from_file(&m, input_file, &matrix_dim);
		if (ret != RET_SUCCESS) {
			m = NULL;
			fprintf(stderr, "error create matrix from file %s\n", input_file);
			exit(EXIT_FAILURE);
		}
	} else {
		printf("No input file specified!\n");
		exit(EXIT_FAILURE);
	}

	if (do_verify){
		printf("Before LUD\n");
		print_matrix(m, matrix_dim);
		matrix_duplicate(m, &mm, matrix_dim);
	}

	CUDA_CHECK(cudaMalloc((void**)&d_m, (size_t)matrix_dim*matrix_dim*sizeof(float)));

	/* Common timer API (common/dwarf_timer.h): the timed region is the same span as the original
	 * stopwatch -- H2D write, all kernels, D2H read; build/JIT happened above and is excluded. */
	float *m_orig = NULL; int rep; int i;
	matrix_duplicate(m, &m_orig, matrix_dim);
	dwarf_init("lud", "dense-linear-algebra", "cuda");
	dwarf_set_size(matrix_dim, 0);
	for (rep = dwarf_first_rep(); rep < dwarf_reps(); ++rep) {
	memcpy(m, m_orig, (size_t)matrix_dim*matrix_dim*sizeof(float));
	stopwatch_start(&sw);
	dwarf_region_begin();

	CUDA_CHECK(cudaMemcpy(d_m, m, (size_t)matrix_dim*matrix_dim*sizeof(float), cudaMemcpyHostToDevice));
	CUDA_CHECK(cudaDeviceSynchronize());

	i=0;
	if (cudaopt_lud() >= 2) { lud_library(d_m, matrix_dim); } else {
#ifdef START_POWER
	for( int iter = 0; iter < 1000; iter++)
#endif
		for (i=0; i < matrix_dim-BLOCK_SIZE; i += BLOCK_SIZE) {
			lud_diagonal<<<1, BLOCK_SIZE>>>(d_m, matrix_dim, i);
			OPT_LAUNCH();
			unsigned int nb = (matrix_dim-i)/BLOCK_SIZE-1;
			lud_perimeter<<<nb, BLOCK_SIZE*2>>>(d_m, matrix_dim, i);
			OPT_LAUNCH();
			lud_internal<<<dim3(nb, nb), dim3(BLOCK_SIZE, BLOCK_SIZE)>>>(d_m, matrix_dim, i);
			OPT_LAUNCH();
		}
	lud_diagonal<<<1, BLOCK_SIZE>>>(d_m, matrix_dim, i);
	OPT_LAUNCH();
	}   /* [OPT-2] */

	CUDA_CHECK(cudaMemcpy(m, d_m, (size_t)matrix_dim*matrix_dim*sizeof(float), cudaMemcpyDeviceToHost));
	CUDA_CHECK(cudaDeviceSynchronize());
		/* end of timing point */
		stopwatch_stop(&sw);
	dwarf_region_end(rep);
	printf("Time consumed(ms): %lf\n", 1000*get_interval_by_sec(&sw));
	}

	CUDA_CHECK(cudaFree(d_m));

	if (do_verify){
		printf("After LUD\n");
		print_matrix(m, matrix_dim);
		printf(">>>Verify<<<<\n");
		printf("matrix_dim: %d\n",matrix_dim);
		lud_verify(mm, m, matrix_dim); 
		free(mm);
	}

	/* [FIX-OCL-32] validity check on every run (previously only with -v, which also prints the whole matrices): quiet L*U check */
	{
		int mism = lud_check(m_orig, m, matrix_dim);
		printf("%s: %d differences beyond the size-scaled tolerance\n", mism ? "FAILURE" : "SUCCESS", mism);
		lud_valid = (mism == 0);
	}
	free(m);
	free(m_orig);
	return dwarf_report(lud_valid) == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}				/* ----------  end of function main  ---------- */
