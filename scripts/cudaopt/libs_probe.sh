#!/bin/bash
# What CUDA libraries and APIs does the node provide, and do they work on the H100? Builds and runs one tiny program per library. Run inside a Slurm job on hudson
# (scripts/slurm/cudaopt_probe.sbatch). Results: $1 (default results-cudaopt/probe-<date>).
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source /home/nabayanc/SOURCES/OpenDwarfs2.0/toolchains/env.sh >/dev/null 2>&1
OUT="${1:-$HERE/results-cudaopt/probe-$(date +%Y%m%d-%H%M%S)}"; mkdir -p "$OUT"; exec > >(tee "$OUT/probe.txt") 2>&1
NVCC="$NVHPC_CUDA_ROOT/bin/nvcc"; ARCH="-gencode arch=compute_$GPU_ARCH_SM,code=sm_$GPU_ARCH_SM"
echo "host $(hostname) $(date)"; "$NVCC" --version | tail -2; nvidia-smi --query-gpu=name,driver_version --format=csv,noheader | head -1
ML=$(dirname "$(dirname "$(find "$NVHPC_ROOT" -name 'cublas_v2.h' 2>/dev/null | head -1)")" 2>/dev/null); echo "math libs include root: ${ML:-NOT FOUND}"
INC=(-I"$NVHPC_CUDA_ROOT/include"); LIB=()
for d in $(find "$NVHPC_ROOT" -name 'cublas_v2.h' -o -name 'cufft.h' -o -name 'cusparse.h' -o -name 'cusolverDn.h' 2>/dev/null | xargs -n1 dirname | sort -u); do INC+=(-I"$d"); done
for d in $(find "$NVHPC_ROOT" \( -name 'libcublas.so' -o -name 'libcufft.so' -o -name 'libcusparse.so' -o -name 'libcusolver.so' \) 2>/dev/null | xargs -n1 dirname | sort -u); do LIB+=(-L"$d" -Xlinker -rpath -Xlinker "$d"); done
echo "include dirs: ${INC[*]}"; echo "library dirs: ${LIB[*]}"
W="$OUT/work"; mkdir -p "$W"; cd "$W"
cat > cublas.cu <<'X'
#include <cublas_v2.h>
#include <cstdio>
int main(){ cublasHandle_t h; if(cublasCreate(&h)) return 1; float a[4]={1,2,3,4},b[4]={1,0,0,1},c[4]={0},*da,*db,*dc; cudaMalloc(&da,16);cudaMalloc(&db,16);cudaMalloc(&dc,16);
 cudaMemcpy(da,a,16,cudaMemcpyHostToDevice);cudaMemcpy(db,b,16,cudaMemcpyHostToDevice); float one=1,zero=0; cublasSgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,2,2,2,&one,da,2,db,2,&zero,dc,2);
 cudaMemcpy(c,dc,16,cudaMemcpyDeviceToHost); int v; cublasGetVersion(h,&v); printf("cublas %d sgemm %s\n",v,(c[0]==1&&c[3]==4)?"ok":"WRONG"); return c[0]==1&&c[3]==4?0:2; }
X
cat > cufft.cu <<'X'
#include <cufft.h>
#include <cstdio>
int main(){ cufftHandle p; if(cufftPlan1d(&p,8,CUFFT_C2C,1)) return 1; cufftComplex h[8]={},*d; h[0].x=1; cudaMalloc(&d,sizeof h); cudaMemcpy(d,h,sizeof h,cudaMemcpyHostToDevice);
 cufftExecC2C(p,d,d,CUFFT_FORWARD); cudaMemcpy(h,d,sizeof h,cudaMemcpyDeviceToHost); int ok=1; for(int i=0;i<8;i++) if(h[i].x<0.999||h[i].x>1.001) ok=0; printf("cufft impulse %s\n",ok?"ok":"WRONG"); return ok?0:2; }
X
cat > cusparse.cu <<'X'
#include <cusparse.h>
#include <cstdio>
int main(){ cusparseHandle_t h; if(cusparseCreate(&h)) return 1; int v; cusparseGetVersion(h,&v);
 int ia[3]={0,1,2}, ja[2]={0,1}; float va[2]={2,3}, x[2]={1,1}, y[2]={0,0}; int *dia,*dja; float *dva,*dx,*dy; cudaMalloc(&dia,12);cudaMalloc(&dja,8);cudaMalloc(&dva,8);cudaMalloc(&dx,8);cudaMalloc(&dy,8);
 cudaMemcpy(dia,ia,12,cudaMemcpyHostToDevice);cudaMemcpy(dja,ja,8,cudaMemcpyHostToDevice);cudaMemcpy(dva,va,8,cudaMemcpyHostToDevice);cudaMemcpy(dx,x,8,cudaMemcpyHostToDevice);cudaMemcpy(dy,y,8,cudaMemcpyHostToDevice);
 cusparseSpMatDescr_t A; cusparseDnVecDescr_t X,Y; cusparseCreateCsr(&A,2,2,2,dia,dja,dva,CUSPARSE_INDEX_32I,CUSPARSE_INDEX_32I,CUSPARSE_INDEX_BASE_ZERO,CUDA_R_32F);
 cusparseCreateDnVec(&X,2,dx,CUDA_R_32F);cusparseCreateDnVec(&Y,2,dy,CUDA_R_32F); float one=1,zero=0; size_t sz=0; void* buf;
 cusparseSpMV_bufferSize(h,CUSPARSE_OPERATION_NON_TRANSPOSE,&one,A,X,&zero,Y,CUDA_R_32F,CUSPARSE_SPMV_ALG_DEFAULT,&sz); cudaMalloc(&buf,sz+1);
 cusparseSpMV(h,CUSPARSE_OPERATION_NON_TRANSPOSE,&one,A,X,&zero,Y,CUDA_R_32F,CUSPARSE_SPMV_ALG_DEFAULT,buf); cudaMemcpy(y,dy,8,cudaMemcpyDeviceToHost);
 printf("cusparse %d spmv %s\n",v,(y[0]==2&&y[1]==3)?"ok":"WRONG"); return (y[0]==2&&y[1]==3)?0:2; }
X
cat > cusolver.cu <<'X'
#include <cusolverDn.h>
#include <cstdio>
int main(){ cusolverDnHandle_t h; if(cusolverDnCreate(&h)) return 1; int a,b,c; cusolverGetProperty(MAJOR_VERSION,&a);cusolverGetProperty(MINOR_VERSION,&b);cusolverGetProperty(PATCH_LEVEL,&c);
 float A[4]={4,2,2,3},*dA,*ws; int *info; cudaMalloc(&dA,16);cudaMalloc(&info,4);cudaMemcpy(dA,A,16,cudaMemcpyHostToDevice); int lw=0; cusolverDnSgetrf_bufferSize(h,2,2,dA,2,&lw); cudaMalloc(&ws,lw*4+4);
 cusolverDnSgetrf(h,2,2,dA,2,ws,NULL,info); int hi=-1; cudaMemcpy(&hi,info,4,cudaMemcpyDeviceToHost); cudaMemcpy(A,dA,16,cudaMemcpyDeviceToHost);
 printf("cusolver %d.%d.%d getrf without pivoting: info=%d, L21=%g (expect 0.5)\n",a,b,c,hi,A[1]); return hi==0?0:2; }
X
cat > thrustcub.cu <<'X'
#include <thrust/device_vector.h>
#include <thrust/sort.h>
#include <thrust/reduce.h>
#include <cub/cub.cuh>
#include <cstdio>
int main(){ thrust::device_vector<int> v(1000); for(int i=0;i<1000;i++) v[i]=1000-i; thrust::sort(v.begin(),v.end()); int s=thrust::reduce(v.begin(),v.end(),0);
 int *d,*o; cudaMalloc(&d,4000);cudaMalloc(&o,4); cudaMemcpy(d,thrust::raw_pointer_cast(v.data()),4000,cudaMemcpyDeviceToDevice); size_t t=0; cub::DeviceReduce::Sum(NULL,t,d,o,1000); void*tmp; cudaMalloc(&tmp,t); cub::DeviceReduce::Sum(tmp,t,d,o,1000); int r; cudaMemcpy(&r,o,4,cudaMemcpyDeviceToHost);
 printf("thrust sort+reduce %d, cub reduce %d (expect 500500, both) %s\n",s,r,(s==500500&&r==500500&&v[0]==1)?"ok":"WRONG"); return (s==500500&&r==500500)?0:2; }
X
cat > graphs.cu <<'X'
#include <cstdio>
__global__ void inc(int*p){ atomicAdd(p,1); }
int main(){ int *d,h=0; cudaMalloc(&d,4); cudaMemset(d,0,4); cudaStream_t s; cudaStreamCreate(&s); cudaGraph_t g; cudaGraphExec_t ge;
 cudaStreamBeginCapture(s,cudaStreamCaptureModeGlobal); for(int i=0;i<10;i++) inc<<<1,1,0,s>>>(d); cudaStreamEndCapture(s,&g); cudaGraphInstantiate(&ge,g,0); for(int r=0;r<5;r++) cudaGraphLaunch(ge,s); cudaStreamSynchronize(s);
 cudaMemcpy(&h,d,4,cudaMemcpyDeviceToHost); int coop=0; cudaDeviceGetAttribute(&coop,cudaDevAttrCooperativeLaunch,0); int sms=0; cudaDeviceGetAttribute(&sms,cudaDevAttrMultiProcessorCount,0);
 printf("graph of 10 launches x5 = %d (expect 50) %s; cooperative launch %d, SMs %d\n",h,h==50?"ok":"WRONG",coop,sms); return h==50?0:2; }
X
for d in $(find "$NVHPC_ROOT" -name 'libnvJitLink.so' 2>/dev/null | xargs -n1 dirname | sort -u); do LIB+=(-L"$d" -Xlinker -rpath -Xlinker "$d"); done; echo "nvJitLink dirs: $(find "$NVHPC_ROOT" -name 'libnvJitLink.so' 2>/dev/null | xargs -n1 dirname | sort -u | tr '\n' ' ')"
NJ=$(find "$NVHPC_ROOT" -name 'libnvJitLink.so.12*' ! -path '*/stubs/*' 2>/dev/null | head -1); [ -z "$NJ" ] && NJ=$(find /opt /usr/lib /usr/local "$HOME/.local" -name 'libnvJitLink.so.12*' ! -path '*/stubs/*' 2>/dev/null | head -1)
[ -n "$NJ" ] && export LD_LIBRARY_PATH="$(dirname "$NJ"):$LD_LIBRARY_PATH"; echo "libnvJitLink runtime library: ${NJ:-NOT FOUND}"; find "$NVHPC_ROOT" -name 'libnvJitLink*' 2>/dev/null | head -6
for t in cublas cufft cusparse cusolver thrustcub graphs; do
  libs=""; case $t in cublas) libs="-lcublas";; cufft) libs="-lcufft";; cusparse) libs="-lcusparse -lnvJitLink";; cusolver) libs="-lcusolver -lcublas -lcusparse -lnvJitLink";; esac
  if "$NVCC" -O2 $ARCH -std=c++17 "${INC[@]}" "${LIB[@]}" $t.cu -o $t $libs > $t.build.log 2>&1; then echo "[$t] built"; CUDA_VISIBLE_DEVICES=0 timeout 120 ./$t || echo "[$t] RUN FAILED rc=$?"; else echo "[$t] BUILD FAILED: $(grep -m1 -i error $t.build.log | cut -c1-200)"; fi
done
echo "probe finished: $OUT/probe.txt"
grep -q "FAILED" "$OUT/probe.txt" || { mkdir -p "$HERE/results-cudaopt/state" && touch "$HERE/results-cudaopt/state/probe.done"; }
