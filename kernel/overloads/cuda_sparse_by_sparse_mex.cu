/*Low-level CUDA CSR-by-CSR product for MATLAB R2026b Update 4.
 *C=cuda_sparse_by_sparse_mex(A,B,tol),sparse double gpuArrays,real or complex.
 *Gustavson row-wise symbolic/numeric phases; no cuSPARSE or BLAS calls.
 *Shared-memory dense accumulators for narrow column ranges,bounded hash
 *accumulators otherwise. Overflowed symbolic tasks split their column range.
 *Inputs are read-only MATLAB CSR buffers. A fresh MATLAB-owned CSR structure
 *is allocated once from the symbolic pattern,or surviving counts when tol>0.
 *Entries with magnitude below tol are dropped before allocation; numeric
 *values are written directly to MATLAB storage without a numeric copy.
 *A native factory allocates CSR buffers with MATLAB ownership.
 *Only verified GPU library builds may use the private offsets. Input/output storage
 *uses MATLAB's int32 ABI; all offsets,task sizes,and host sums use int64.
 *Sources:Gustavson (1978),DOI 10.1145/355791.355796; Davis et al.,Sparse
 *Direct Methods,Algorithm 2.2; GraphBLAS GB_AxB_saxpy3.c; spECK HashSpGEMM.
 *
 *ilya.kuprov@weizmann.ac.il
 */

// Includes and platform interfaces
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <unistd.h>
#define __USE_GNU
#include <dlfcn.h>
#undef __USE_GNU
#endif
#include "mex.h"
#include "gpu/mxGPUArray.h"
#include <cuda.h>
#include <cuda_runtime.h>
#include <cub/device/device_scan.cuh>
#include <cub/block/block_scan.cuh>
#include <cub/block/block_reduce.cuh>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <climits>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>
#include <memory>

// RAII helpers and CUDA error translation
struct LayoutMismatch:std::runtime_error
{
    using std::runtime_error::runtime_error;
};

static void check_cuda(cudaError_t code,const char *stage)
{
    if (code!=cudaSuccess)
        throw std::runtime_error(std::string(stage)+": "+cudaGetErrorString(code));
}

struct Buffer
{
    void *ptr=nullptr;
    explicit Buffer(size_t bytes)
    {
        if (bytes)
            check_cuda(cudaMalloc(&ptr,bytes),"cudaMalloc");
    }
    ~Buffer()
    {
        if (ptr)
            cudaFree(ptr);
    }
    Buffer(const Buffer&)=delete;
    Buffer &operator=(const Buffer&)=delete;
    template<class T> T* as() const
    {
        return static_cast<T*>(ptr);
    }
};

class GpuInput
{
public:
    explicit GpuInput(const mxArray *array):ptr(mxGPUCreateFromMxArray(array))
    {
    }
    GpuInput(const GpuInput&)=delete;
    GpuInput &operator=(const GpuInput&)=delete;
    ~GpuInput()
    {
        mxGPUDestroyGPUArray(ptr);
    }
    const mxGPUArray *get() const
    {
        return ptr;
    }

private:
    const mxGPUArray *ptr;
};

// MATLAB private CSR readers
struct MatlabCsr
{
    int64_t rows,cols,nnz;
    const int32_t *offsets,*indices;
    const void *values;
    bool is_complex;
};

static bool host_readable(const void *ptr,size_t n_bytes)
{
    if ((ptr==nullptr)||(reinterpret_cast<uintptr_t>(ptr)%alignof(void*)!=0))
        return false;
#ifdef _WIN32
    std::vector<char> buffer(n_bytes);
    SIZE_T bytes_read=0;
    return ReadProcessMemory(GetCurrentProcess(),ptr,buffer.data(),n_bytes,&bytes_read)&&(bytes_read==n_bytes);
#else
    int fd[2];
    if (pipe(fd)!=0)
        return false;
    const bool readable=(write(fd[1],ptr,n_bytes)==static_cast<ssize_t>(n_bytes));
    close(fd[0]);
    close(fd[1]);
    return readable;
#endif
}

// Pointer must be a device allocation on this GPU spanning n_bytes
static void check_extent(const void *ptr,size_t n_bytes,int device,const char *name)
{
    cudaPointerAttributes attributes;
    if ((cudaPointerGetAttributes(&attributes,ptr)!=cudaSuccess)||(attributes.type!=cudaMemoryTypeDevice)||
        (attributes.device!=device))
    {
        cudaGetLastError();
        throw LayoutMismatch(std::string(name)+" pointer is not device memory on the current GPU.");
    }
    CUdeviceptr base=0;
    size_t size=0;
    const CUdeviceptr start=reinterpret_cast<CUdeviceptr>(ptr);
    if ((cuMemGetAddressRange(&base,&size,start)!=CUDA_SUCCESS)||(start+n_bytes>base+size))
        throw LayoutMismatch(std::string(name)+" allocation is smaller than the matrix requires.");
}

// Allocated entry capacity from nzmax() in MATLAB
static int64_t matlab_nzmax(const mxArray *array)
{
    mxArray *input=const_cast<mxArray*>(array),*count=nullptr;
    mexCallMATLAB(1,&count,1,&input,"nzmax");
    if (mxIsGPUArray(count))
    {
        mxArray *host=nullptr;
        mexCallMATLAB(1,&host,1,&count,"gather");
        mxDestroyArray(count);
        count=host;
    }
    const int64_t n=static_cast<int64_t>(mxGetScalar(count));
    mxDestroyArray(count);
    return n;
}

static MatlabCsr read_storage(const mxArray *array,const GpuInput &gpu,int device,const char *name)
{
    const mwSize *dims=mxGPUGetDimensions(gpu.get());
    MatlabCsr csr={static_cast<int64_t>(dims[0]),static_cast<int64_t>(dims[1]),matlab_nzmax(array),
                   nullptr,nullptr,nullptr,mxGPUGetComplexity(gpu.get())==mxCOMPLEX};
    mxFree(const_cast<mwSize*>(dims));
    if (csr.nnz==0)
        return csr;

    // Follow the two pointer hops to the storage block
    const void *handle=gpu.get();
    if (!host_readable(handle,sizeof(void*)))
        throw LayoutMismatch(std::string(name)+" handle is unreadable.");
    const void *object=*static_cast<void *const*>(handle);
    if (!host_readable(object,sizeof(void*)))
        throw LayoutMismatch(std::string(name)+" object is unreadable.");
    const char *storage=*static_cast<char *const*>(object);
    if (!host_readable(storage,168))
        throw LayoutMismatch(std::string(name)+" storage block is unreadable.");
    std::memcpy(&csr.values,storage+144,sizeof(void*));
    std::memcpy(&csr.indices,storage+152,sizeof(void*));
    std::memcpy(&csr.offsets,storage+160,sizeof(void*));

    // Validate the buffers against the matrix MATLAB reports
    const size_t value_size=csr.is_complex?sizeof(double2):sizeof(double);
    check_extent(csr.values,csr.nnz*value_size,device,name);
    check_extent(csr.indices,csr.nnz*sizeof(int32_t),device,name);
    check_extent(csr.offsets,(csr.rows+1)*sizeof(int32_t),device,name);
    int32_t first=-1,last=-1;
    check_cuda(cudaMemcpy(&first,csr.offsets,sizeof(int32_t),cudaMemcpyDeviceToHost),"cudaMemcpy");
    check_cuda(cudaMemcpy(&last,csr.offsets+csr.rows,sizeof(int32_t),cudaMemcpyDeviceToHost),"cudaMemcpy");
    if ((first!=0)||(last<0)||(last>csr.nnz))
        throw LayoutMismatch(std::string(name)+" row offsets exceed MATLAB nzmax capacity.");
    csr.nnz=last;
    return csr;
}

// Device helpers for disjoint row and column-range tasks
struct Task
{
    int64_t row,lo,hi,base;
    int32_t count,overflow;
};

__host__ __device__ int table_capacity(int64_t bound,int limit)
{
    int slots=1;
    while ((slots<limit)&&(slots<2*bound))
        slots*=2;
    return slots;
}

__device__ int64_t lower_bound_col(const int32_t *cols,int64_t first,int64_t last,int64_t key)
{
    while (first<last)
    {
        const int64_t mid=first+(last-first)/2;
        if (cols[mid]<key)
            first=mid+1;
        else
            last=mid;
    }
    return first;
}

__device__ int hash_slot(int col,int capacity)
{
    return (static_cast<uint32_t>(col)*2654435761u)&(capacity-1);
}

__device__ int insert_key(int *keys,int capacity,int col)
{
    int slot=hash_slot(col,capacity);
    for (int k=0; k<capacity; k++)
    {
        const int old=atomicCAS(keys+slot,-1,col);
        if ((old==-1)||(old==col))
            return slot;
        slot=(slot+1)&(capacity-1);
    }
    return -1;
}

__device__ void sort_keys(int *keys,int capacity)
{
    for (int k=threadIdx.x; k<capacity; k+=blockDim.x)
        if (keys[k]<0)
            keys[k]=INT_MAX;
    __syncthreads();
    for (int width=2; width<=capacity; width*=2)
        for (int gap=width/2; gap; gap/=2)
        {
            for (int k=threadIdx.x; k<capacity; k+=blockDim.x)
            {
                const int other=k^gap;
                if (other>k)
                {
                    const int a=keys[k],b=keys[other];
                    if (((k&width)==0)?(a>b):(a<b))
                    {
                        keys[k]=b;
                        keys[other]=a;
                    }
                }
            }
            __syncthreads();
        }
}

// Validate every CSR index and row boundary before launching arithmetic
__global__ void validate_csr(MatlabCsr a,int *invalid)
{
    if ((blockIdx.x==0)&&(threadIdx.x==0)&&((a.offsets[0]!=0)||(a.offsets[a.rows]!=a.nnz)))
        atomicExch(invalid,1);
    for (int64_t row=blockIdx.x*(int64_t)blockDim.x+threadIdx.x; row<a.rows; row+=(int64_t)blockDim.x*gridDim.x)
    {
        const int64_t first=a.offsets[row],last=a.offsets[row+1];
        if ((first<0)||(last<first)||(last>a.nnz))
        {
            atomicExch(invalid,1);
            continue;
        }
        for (int64_t p=first; p<last; p++)
            if ((a.indices[p]<0)||(a.indices[p]>=a.cols)||((p>first)&&(a.indices[p]<=a.indices[p-1])))
                atomicExch(invalid,1);
    }
}

__device__ bool nonzero(double v) {return v!=0;}
__device__ bool nonzero(double2 v) {return v.x!=0||v.y!=0;}

// Count or pack numerical nonzeros in CSR order, one warp per row.
template<class Value>
__global__ void compact_rows(MatlabCsr a,int32_t *offsets,int32_t *indices,Value *values)
{
    const int lane=threadIdx.x%32;
    for (int64_t row=(blockIdx.x*blockDim.x+threadIdx.x)/32;row<a.rows;row+=gridDim.x*blockDim.x/32)
    {
        int32_t dest=values?offsets[row]:0;
        const int64_t end=a.offsets[row+1];
        for (int64_t base=a.offsets[row];base<end;base+=32)
        {
            const int64_t p=base+lane;
            const Value v=p<end?static_cast<const Value*>(a.values)[p]:Value{};
            const bool keep=nonzero(v);
            const unsigned mask=__ballot_sync(0xffffffff,keep);
            if (values&&keep)
            {
                const int32_t pos=dest+__popc(mask&((1u<<lane)-1));
                indices[pos]=a.indices[p];
                values[pos]=v;
            }
            dest+=__popc(mask);
        }
        if (!values&&!lane)
            offsets[row+1]=dest;
    }
}

// Retain the MATLAB buffers when clean; otherwise own a temporary packed view.
struct PackedInput
{
    std::unique_ptr<Buffer> offsets,indices,values;

    template<class Value>
    void pack(MatlabCsr &a)
    {
        offsets=std::make_unique<Buffer>((a.rows+1)*sizeof(int32_t));
        int32_t *ptr=offsets->as<int32_t>();
        check_cuda(cudaMemset(ptr,0,sizeof(int32_t)),"compact first offset");
        compact_rows<Value><<<256,256>>>(a,ptr,nullptr,nullptr);
        check_cuda(cudaGetLastError(),"count nonzeros");
        size_t bytes=0;
        check_cuda(cub::DeviceScan::InclusiveSum(nullptr,bytes,ptr+1,ptr+1,a.rows),"scan workspace");
        Buffer temp(bytes);
        check_cuda(cub::DeviceScan::InclusiveSum(temp.ptr,bytes,ptr+1,ptr+1,a.rows),"scan row counts");
        int32_t count;
        check_cuda(cudaMemcpy(&count,ptr+a.rows,sizeof(count),cudaMemcpyDeviceToHost),"nonzero count");
        if (count==a.nnz) return;
        if (count)
        {
            indices=std::make_unique<Buffer>(count*sizeof(int32_t));
            values=std::make_unique<Buffer>(count*sizeof(Value));
            compact_rows<Value><<<256,256>>>(a,ptr,indices->as<int32_t>(),values->as<Value>());
            check_cuda(cudaGetLastError(),"compact nonzeros");
            a.indices=indices->as<int32_t>();
            a.values=values->ptr;
        }
        a.offsets=ptr;
        a.nnz=count;
    }

    void compact(MatlabCsr &a)
    {
        if (a.is_complex) pack<double2>(a);
        else pack<double>(a);
    }
};

// Symbolic kernel: exact pattern counts and sorted column emission
__global__ void symbolic(MatlabCsr a,MatlabCsr b,Task *tasks,int n_tasks,int dense_width,int capacity,int32_t *cols_c,
                         bool emit)
{
    extern __shared__ int keys[];
    __shared__ int overflow,local_capacity;
    __shared__ cub::BlockScan<int,256>::TempStorage scan;
    __shared__ cub::BlockReduce<int,256>::TempStorage reduce;
    const int thread_id=threadIdx.x,lane=thread_id&31,warp=thread_id/32;
    for (int task_id=blockIdx.x; task_id<n_tasks; task_id+=gridDim.x)
    {
        Task &task=tasks[task_id];
        if (!emit&&!task.overflow)
            continue;
        const bool dense=task.hi-task.lo<=dense_width;
        const int width=static_cast<int>(task.hi-task.lo);
        if (thread_id==0)
        {
            int64_t bound=emit?task.count:0;
            if (!emit&&!dense)
                for (int64_t p=a.offsets[task.row]; (p<a.offsets[task.row+1])&&(bound<capacity/2); p++)
                    bound+=static_cast<int64_t>(b.offsets[a.indices[p]+1])-b.offsets[a.indices[p]];
            local_capacity=table_capacity(bound,capacity);
        }
        __syncthreads();
        const int slots=dense?(width+31)/32:local_capacity;
        for (int k=thread_id; k<slots; k+=blockDim.x)
            keys[k]=dense?0:-1;
        if (thread_id==0)
            overflow=0;
        __syncthreads();

        const int64_t first_a=a.offsets[task.row],last_a=a.offsets[task.row+1];
        for (int64_t p=first_a+warp; p<last_a; p+=blockDim.x/32)
        {
            const int64_t row_b=a.indices[p];
            const int64_t first_b=b.offsets[row_b],last_b=b.offsets[row_b+1];
            const int64_t begin=(task.lo==0)?first_b:lower_bound_col(b.indices,first_b,last_b,task.lo);
            const int64_t end=(task.hi==b.cols)?last_b:lower_bound_col(b.indices,begin,last_b,task.hi);
            for (int64_t q=begin+lane; q<end; q+=32)
            {
                const int col=b.indices[q];
                if (dense)
                    atomicOr(reinterpret_cast<unsigned int*>(keys)+(col-task.lo)/32,1u<<((col-task.lo)%32));
                else if ((atomicAdd(&overflow,0)==0)&&(insert_key(keys,local_capacity,col)<0))
                    atomicExch(&overflow,1);
            }
        }
        __syncthreads();

        if (!emit)
        {
            int local_count=0;
            for (int k=thread_id; k<slots; k+=blockDim.x)
                local_count+=dense?__popc(keys[k]):(keys[k]!=-1);
            const int count=cub::BlockReduce<int,256>(reduce).Sum(local_count);
            if (thread_id==0)
            {
                task.count=count;
                task.overflow=overflow||(!dense&&(count>local_capacity/2));
            }
        }
        else if (dense)
        {
            int output=0;
            for (int start=0; start<width; start+=blockDim.x)
            {
                const int k=start+thread_id;
                const int present=(k<width)?((static_cast<uint32_t>(keys[k/32])>>(k%32))&1u):0;
                int prefix,total;
                cub::BlockScan<int,256>(scan).InclusiveSum(present,prefix,total);
                if (present)
                {
                    const int64_t output_pos=task.base+output+prefix-1;
                    cols_c[output_pos]=static_cast<int32_t>(task.lo+k);
                }
                output+=total;
                __syncthreads();
            }
        }
        else
        {
            sort_keys(keys,local_capacity);
            for (int k=thread_id; k<task.count; k+=blockDim.x)
            {
                cols_c[task.base+k]=keys[k];
            }
        }
        __syncthreads();
    }
}

// Real and interleaved-complex scalar arithmetic
__device__ double multiply(double a,double b)
{
    return a*b;
}

__device__ double2 multiply(double a,double2 b)
{
    return make_double2(a*b.x,a*b.y);
}

__device__ double2 multiply(double2 a,double b)
{
    return make_double2(a.x*b,a.y*b);
}

__device__ double2 multiply(double2 a,double2 b)
{
    return make_double2(a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x);
}

__device__ double sum_value(double a,double b)
{
    return a+b;
}

__device__ double2 sum_value(double2 a,double2 b)
{
    return make_double2(a.x+b.x,a.y+b.y);
}

__device__ void add_value(double *dest,double x)
{
    atomicAdd(dest,x);
}

__device__ void add_value(double2 *dest,double2 x)
{
    atomicAdd(&dest->x,x.x);
    atomicAdd(&dest->y,x.y);
}

// Magnitudes for strict tolerance dropping, retaining NaNs as ordinary comparisons do
__device__ double magnitude(double value)
{
    return fabs(value);
}

__device__ double magnitude(double2 value)
{
    return hypot(value.x,value.y);
}

// Numeric kernel: direct accumulation into MATLAB values
template<class AValue,class BValue,class CValue,bool Drop=false>
__global__ void numeric(MatlabCsr a,MatlabCsr b,Task *tasks,int n_tasks,int dense_width,int max_capacity,
                        int32_t *cols_c,CValue *values_c,double tol,bool emit)
{
    extern __shared__ double2 shared[];
    __shared__ cub::BlockScan<int,512>::TempStorage scan;
    CValue *accumulator=reinterpret_cast<CValue*>(shared);
    const int thread_id=threadIdx.x,lane=thread_id&31,warp=thread_id/32;
    for (int task_id=blockIdx.x; task_id<n_tasks; task_id+=gridDim.x)
    {
        const Task task=tasks[task_id];
        const bool dense=task.hi-task.lo<=dense_width;
        const int capacity=table_capacity(task.count,max_capacity);
        int *keys=reinterpret_cast<int*>(accumulator+capacity);
        const int width=dense?static_cast<int>(task.hi-task.lo):capacity;
        for (int k=thread_id; k<width; k+=blockDim.x)
        {
            accumulator[k]=CValue{};
            if (!dense)
                keys[k]=-1;
        }
        __syncthreads();
        if (!dense&&!Drop)
            for (int k=thread_id; k<task.count; k+=blockDim.x)
                insert_key(keys,capacity,cols_c[task.base+k]);
        __syncthreads();

        const int64_t first_a=a.offsets[task.row],last_a=a.offsets[task.row+1];
        const int n_warps=blockDim.x/32;
        const int64_t col_lo=(dense||Drop)?task.lo+(task.hi-task.lo)*warp/n_warps:task.lo;
        const int64_t col_hi=(dense||Drop)?task.lo+(task.hi-task.lo)*(warp+1)/n_warps:task.hi;
        for (int64_t p=first_a+((dense||Drop)?0:warp); p<last_a; p+=(dense||Drop)?1:n_warps)
        {
            const AValue value_a=static_cast<const AValue*>(a.values)[p];
            const int64_t row_b=a.indices[p];
            const int64_t first_b=b.offsets[row_b],last_b=b.offsets[row_b+1];
            const int64_t begin=(col_lo==0)?first_b:lower_bound_col(b.indices,first_b,last_b,col_lo);
            const int64_t end=(col_hi==b.cols)?last_b:lower_bound_col(b.indices,begin,last_b,col_hi);
            for (int64_t q=begin+lane; q<end; q+=32)
            {
                const int col=b.indices[q];
                int slot=static_cast<int>(col-task.lo);
                const CValue value=multiply(value_a,static_cast<const BValue*>(b.values)[q]);
                if (dense)
                    accumulator[slot]=sum_value(accumulator[slot],value);
                else
                {
                    if (Drop)
                    {
                        slot=insert_key(keys,capacity,col);
                        accumulator[slot]=sum_value(accumulator[slot],value);
                    }
                    else
                    {
                        slot=hash_slot(col,capacity);
                        while (keys[slot]!=col)
                            slot=(slot+1)&(capacity-1);
                        add_value(accumulator+slot,value);
                    }
                }
            }
            __syncwarp();
        }
        __syncthreads();

        // Count or emit survivors without storing the structural product globally
        if (Drop)
        {
            if (!dense&&emit)
            {
                for (int k=thread_id; k<capacity; k+=blockDim.x)
                    if (keys[k]<0)
                        keys[k]=INT_MAX;
                __syncthreads();
                for (int width=2; width<=capacity; width*=2)
                    for (int gap=width/2; gap; gap/=2)
                    {
                        for (int k=thread_id; k<capacity; k+=blockDim.x)
                        {
                            const int other=k^gap;
                            if ((other>k)&&(((k&width)==0)?(keys[k]>keys[other]):(keys[k]<keys[other])))
                            {
                                const int key=keys[k];
                                const CValue value=accumulator[k];
                                keys[k]=keys[other];
                                accumulator[k]=accumulator[other];
                                keys[other]=key;
                                accumulator[other]=value;
                            }
                        }
                        __syncthreads();
                    }
            }
            int output=0;
            for (int start=0; start<width; start+=blockDim.x)
            {
                const int k=start+thread_id;
                const int keep=(k<width)&&(dense||((keys[k]>=0)&&(keys[k]!=INT_MAX)))&&
                               !(magnitude(accumulator[k])<tol);
                int prefix,total;
                cub::BlockScan<int,512>(scan).InclusiveSum(keep,prefix,total);
                if (emit&&keep)
                {
                    cols_c[task.base+output+prefix-1]=dense?static_cast<int32_t>(task.lo+k):keys[k];
                    values_c[task.base+output+prefix-1]=accumulator[k];
                }
                output+=total;
                __syncthreads();
            }
            if (!emit&&(thread_id==0))
                tasks[task_id].overflow=output;
        }
        else for (int k=thread_id; k<task.count; k+=blockDim.x)
        {
            const int col=cols_c[task.base+k];
            int slot=static_cast<int>(col-task.lo);
            if (!dense)
            {
                slot=hash_slot(col,capacity);
                while (keys[slot]!=col)
                    slot=(slot+1)&(capacity-1);
            }
            values_c[task.base+k]=accumulator[slot];
        }
        __syncthreads();
    }
}

// Identify the loaded image before following private pointers or calling private functions
static const char *verified_library()
{
    // A library may be reused across patches, so check the running MATLAB build too
    mxArray *version=nullptr;
    if (mexCallMATLAB(1,&version,0,nullptr,"version")||!version)
        return nullptr;
    char text[64];
    const bool supported=!mxGetString(version,text,sizeof(text))&&
                         !std::strcmp(text,"26.2.0.3491903 (R2026b) Update 4");
    mxDestroyArray(version);
    if (!supported)
        return nullptr;

#ifdef _WIN32
    // R2026b Update 4 Windows: match the mapped CodeView signature, build GUID, and age
    const auto base=reinterpret_cast<const char*>(GetModuleHandleA("gpu.dll"));
    if (!base)
        return nullptr;
    const auto dos=reinterpret_cast<const IMAGE_DOS_HEADER*>(base);
    const auto pe=reinterpret_cast<const IMAGE_NT_HEADERS*>(base+dos->e_lfanew);
    if ((pe->FileHeader.TimeDateStamp!=0x12493b1e)||(pe->OptionalHeader.SizeOfImage!=0xdfe000))
        return nullptr;
    const unsigned char expected[]={'R','S','D','S',0xa2,0x26,0x5d,0x50,0xee,0x45,0x0d,0xb8,
                                    0x99,0xfe,0x66,0x5e,0x5e,0xab,0x7a,0xfe,1,0,0,0};
    unsigned char actual[sizeof(expected)];
    if (ReadProcessMemory(GetCurrentProcess(),base+0xaef2f8,actual,sizeof(actual),nullptr)&&
        !std::memcmp(actual,expected,sizeof(expected)))
        return base;
#else
    // R2026b Update 4 Linux: match the GNU build ID in the first mapped page
    Dl_info info;
    if (!dladdr(reinterpret_cast<void*>(mxGPUCreateGPUArray),&info))
        return nullptr;
    const auto base=static_cast<const char*>(info.dli_fbase);
    const unsigned char note[]={4,0,0,0,20,0,0,0,3,0,0,0,'G','N','U',0};
    const unsigned char expected[]={0x34,0x1f,0x94,0x27,0xd2,0x95,0xd0,0x7d,0x8b,0x17,
                                    0x2d,0x47,0x38,0xd4,0x0c,0x74,0x79,0xf4,0xdd,0xfd};
    if (base&&host_readable(base,0x334)&&!std::memcmp(base+0x310,note,sizeof(note))&&
        !std::memcmp(base+0x320,expected,sizeof(expected)))
        return base;
#endif
    return nullptr;
}

// Native factory allocation with MATLAB ownership and device registration
static mxArray *allocate_csr(const char *base,int64_t m,int64_t n,int64_t nnz,bool complex,MatlabCsr &c)
{
    using Owner=std::shared_ptr<void>;
    struct Impl
    {
        Owner storage;
        uint64_t sparse=1,readonly=0;
    };
    static_assert(sizeof(Impl)==32,"Unexpected sparse implementation ABI.");
#ifdef _WIN32
    const size_t env_offset=0x6a1c70,ctor_offset=0x666950;
#else
    const size_t env_offset=0xbe6ab0,ctor_offset=0xba34a0;
#endif
    const auto env=reinterpret_cast<Owner (*)()>(base+env_offset)();
#ifdef _WIN32
    struct Dims
    {
        size_t *data;
        size_t size,capacity,inline_data[5];
    };
    size_t shape[2]={static_cast<size_t>(m),static_cast<size_t>(n)};
    const Dims dims={shape,2,2,{0}};
    using Factory=Owner (*)(const Dims&,size_t,mxClassID,mxComplexity,const Owner&);
    auto storage=reinterpret_cast<Factory>(base+0x698be0)(dims,nnz,mxDOUBLE_CLASS,complex?mxCOMPLEX:mxREAL,env);
#else
    using Factory=Owner (*)(size_t,size_t,size_t,mxClassID,mxComplexity,const Owner&);
    auto storage=reinterpret_cast<Factory>(base+0xbd7180)(m,n,nnz,mxDOUBLE_CLASS,complex?mxCOMPLEX:mxREAL,env);
#endif

    // Check native metadata and borrow the allocated CSR buffers
    const char *data=static_cast<const char*>(storage.get());
    int32_t meta[4];
    int class_id,complexity;
    if (!host_readable(data,376))
        throw LayoutMismatch("Allocated sparse storage is unreadable.");
    std::memcpy(meta,data+128,sizeof(meta));
    std::memcpy(&class_id,data+72,sizeof(int));
    std::memcpy(&complexity,data+76,sizeof(int));
    if ((meta[0]!=nnz)||(meta[1]!=nnz)||(meta[2]!=m)||(meta[3]!=n)||(class_id!=mxDOUBLE_CLASS)||
        (complexity!=(complex?mxCOMPLEX:mxREAL)))
        throw LayoutMismatch("Allocated sparse metadata does not match the requested output.");
    int device;
    check_cuda(cudaGetDevice(&device),"cudaGetDevice");
    c={m,n,nnz,nullptr,nullptr,nullptr,complex};
    std::memcpy(&c.values,data+144,sizeof(void*));
    std::memcpy(&c.indices,data+152,sizeof(void*));
    std::memcpy(&c.offsets,data+160,sizeof(void*));
    if (nnz)
    {
        check_extent(c.values,nnz*(complex?sizeof(double2):sizeof(double)),device,"C");
        check_extent(c.indices,nnz*sizeof(int32_t),device,"C");
    }
    check_extent(c.offsets,(m+1)*sizeof(int32_t),device,"C");

    // Transfer storage ownership into the MATLAB GPU wrapper
    auto impl=std::make_unique<Impl>();
    impl->storage=std::move(storage);
    auto wrapper=static_cast<mxGPUArray*>(::operator new(32));
    try
    {
        reinterpret_cast<void (*)(mxGPUArray*,Impl*)>(base+ctor_offset)(wrapper,impl.get());
    }
    catch (...)
    {
        ::operator delete(wrapper);
        throw;
    }
    impl.release();
    std::unique_ptr<mxGPUArray,decltype(&mxGPUDestroyGPUArray)> owner(wrapper,mxGPUDestroyGPUArray);
    return mxGPUCreateMxArrayOnGPU(wrapper);
}

// Host driver: validate, count, allocate, and fill one native output
static void product(const char *base,const mxArray *array_a,const mxArray *array_b,double tol,mxArray **result)
{
    const GpuInput gpu_a(array_a),gpu_b(array_b);
    if ((!mxGPUIsSparse(gpu_a.get()))||(!mxGPUIsSparse(gpu_b.get()))||(mxGPUGetClassID(gpu_a.get())!=mxDOUBLE_CLASS)||
        (mxGPUGetClassID(gpu_b.get())!=mxDOUBLE_CLASS))
        throw std::invalid_argument("Inputs must be sparse double gpuArrays.");
    int device;
    check_cuda(cudaGetDevice(&device),"cudaGetDevice");
    MatlabCsr a=read_storage(array_a,gpu_a,device,"A"),b=read_storage(array_b,gpu_b,device,"B");
    if (a.cols!=b.rows)
        throw std::invalid_argument("Inner matrix dimensions must agree.");
    if ((a.rows>INT_MAX)||(b.cols>INT_MAX))
        throw std::invalid_argument("MATLAB gpuArray sparse storage uses 32-bit indices; dimensions exceed 2147483647.");
    const bool complex=a.is_complex||b.is_complex;
    MatlabCsr c;
    if ((!a.nnz)||(!b.nnz)||(!a.rows)||(!b.cols))
    {
        *result=allocate_csr(base,a.rows,b.cols,0,false,c);
        return;
    }

    // Validate input row boundaries and sorted columns before arithmetic
    const Buffer invalid(sizeof(int));
    check_cuda(cudaMemset(invalid.ptr,0,sizeof(int)),"cudaMemset");
    validate_csr<<<256,256>>>(a,invalid.as<int>());
    validate_csr<<<256,256>>>(b,invalid.as<int>());
    int invalid_csr=0;
    check_cuda(cudaMemcpy(&invalid_csr,invalid.ptr,sizeof(int),cudaMemcpyDeviceToHost),"validate_csr");
    if (invalid_csr)
        throw LayoutMismatch("CSR row offsets or sorted column indices are invalid.");

    // Remove stored zeros once before symbolic traversal, sharing the view for squares
    const bool square=a.offsets==b.offsets&&a.indices==b.indices&&a.values==b.values&&
                      a.is_complex==b.is_complex&&a.rows==b.rows&&a.cols==b.cols;
    PackedInput left,right;
    left.compact(a);
    if (square) b=a;
    else right.compact(b);
    if (!a.nnz||!b.nnz)
    {
        *result=allocate_csr(base,a.rows,b.cols,0,complex,c);
        return;
    }

    // Size shared accumulators within the existing device resource budget
    cudaDeviceProp device_props;
    check_cuda(cudaGetDeviceProperties(&device_props,device),"cudaGetDeviceProperties");
    const int value_size=complex?sizeof(double2):sizeof(double);
    const int budget=std::min(device_props.sharedMemPerBlockOptin,device_props.sharedMemPerMultiprocessor/2)-2048;
    int capacity=1;
    while (2*capacity*(value_size+sizeof(int))<=budget)
        capacity*=2;
    const int dense_cols=((budget-capacity*sizeof(int))/value_size/256)*256;
    std::vector<Task> tasks;
    tasks.reserve(a.rows);
    for (int64_t row=0; row<a.rows; row++)
        tasks.push_back({row,0,b.cols,0,0,1});
    const size_t symbolic_bytes=std::max(capacity,(dense_cols+31)/32)*sizeof(int);

    // Symbolic failures split only column ranges, without materialising products
    for (;;)
    {
        const Buffer device_tasks(tasks.size()*sizeof(Task));
        check_cuda(cudaMemcpy(device_tasks.ptr,tasks.data(),tasks.size()*sizeof(Task),cudaMemcpyHostToDevice),
                   "tasks upload");
        symbolic<<<std::min<size_t>(tasks.size(),device_props.multiProcessorCount*8),256,symbolic_bytes>>>(
            a,b,device_tasks.as<Task>(),tasks.size(),dense_cols,capacity,nullptr,false);
        check_cuda(cudaMemcpy(tasks.data(),device_tasks.ptr,tasks.size()*sizeof(Task),cudaMemcpyDeviceToHost),
                   "symbolic counts");
        std::vector<Task> next;
        bool split=false;
        for (const Task &task:tasks)
        {
            if (task.overflow)
            {
                const int64_t mid=task.lo+(task.hi-task.lo)/2;
                if ((mid==task.lo)||(mid==task.hi))
                    throw std::runtime_error("Symbolic task cannot be split.");
                next.push_back({task.row,task.lo,mid,0,0,1});
                next.push_back({task.row,mid,task.hi,0,0,1});
                split=true;
            }
            else if (task.count)
                next.push_back(task);
        }
        tasks.swap(next);
        if (!split)
            break;
    }

    // Prefix exact task counts and allocate the final MATLAB buffers once
    int64_t nnz=0;
    int max_hash_slots=0,max_dense_cols=0;
    for (Task &task:tasks)
    {
        task.base=nnz;
        nnz+=task.count;
        if (task.hi-task.lo<=dense_cols)
            max_dense_cols=std::max(max_dense_cols,static_cast<int>(task.hi-task.lo));
        else
            max_hash_slots=std::max(max_hash_slots,table_capacity(task.count,capacity));
    }
    const size_t shared_bytes=std::max<size_t>(max_dense_cols*value_size,max_hash_slots*(value_size+sizeof(int)));
    const Buffer device_tasks(tasks.size()*sizeof(Task));
    check_cuda(cudaMemcpy(device_tasks.ptr,tasks.data(),tasks.size()*sizeof(Task),cudaMemcpyHostToDevice),
               "tasks upload");
    const int grid=std::min<size_t>(tasks.size(),device_props.multiProcessorCount*8);

    // Recompute bounded accumulators to count, allocate, and emit only survivors
    if (tol>0&&nnz)
    {
        #define RUN_DROP(AV,BV,CV) \
            check_cuda(cudaFuncSetAttribute(numeric<AV,BV,CV,true>, \
                                           cudaFuncAttributeMaxDynamicSharedMemorySize,shared_bytes), \
                       "shared memory opt-in"); \
            numeric<AV,BV,CV,true><<<grid,512,shared_bytes>>> \
                (a,b,device_tasks.as<Task>(),tasks.size(),dense_cols,capacity, \
                 const_cast<int32_t*>(c.indices),const_cast<CV*>(static_cast<const CV*>(c.values)),tol,emit)
        c={a.rows,b.cols,0,nullptr,nullptr,nullptr,complex};
        for (int pass=0; pass<2; pass++)
        {
            const bool emit=(pass==1);
            if (a.is_complex&&b.is_complex)
            {
                RUN_DROP(double2,double2,double2);
            }
            else if (a.is_complex)
            {
                RUN_DROP(double2,double,double2);
            }
            else if (b.is_complex)
            {
                RUN_DROP(double,double2,double2);
            }
            else
            {
                RUN_DROP(double,double,double);
            }
            check_cuda(cudaDeviceSynchronize(),"threshold product");
            if (!emit)
            {
                check_cuda(cudaMemcpy(tasks.data(),device_tasks.ptr,tasks.size()*sizeof(Task),cudaMemcpyDeviceToHost),
                           "survivor counts");
                nnz=0;
                std::vector<int32_t> offsets(a.rows+1,0);
                for (Task &task:tasks)
                {
                    task.base=nnz;
                    nnz+=task.overflow;
                    if (nnz>INT_MAX)
                        throw std::runtime_error("Surviving product exceeds MATLAB's int32 sparse storage limit.");
                    offsets[task.row+1]+=task.overflow;
                }
                for (int64_t row=0; row<a.rows; row++)
                    offsets[row+1]+=offsets[row];
                *result=allocate_csr(base,a.rows,b.cols,nnz,complex,c);
                check_cuda(cudaMemcpy(const_cast<int32_t*>(c.offsets),offsets.data(),offsets.size()*sizeof(int32_t),
                                      cudaMemcpyHostToDevice),"output offsets");
                if (!nnz)
                    return;
                check_cuda(cudaMemcpy(device_tasks.ptr,tasks.data(),tasks.size()*sizeof(Task),cudaMemcpyHostToDevice),
                           "tasks upload");
            }
        }
        #undef RUN_DROP
        validate_csr<<<256,256>>>(c,invalid.as<int>());
        check_cuda(cudaMemcpy(&invalid_csr,invalid.ptr,sizeof(int),cudaMemcpyDeviceToHost),"validate output");
        if (invalid_csr)
            throw LayoutMismatch("Constructed output CSR indices are invalid.");
        return;
    }
    if (nnz>INT_MAX)
        throw std::runtime_error("MATLAB gpuArray sparse storage uses 32-bit indices; the product has "+
                                 std::to_string(nnz)+" structural nonzeros (limit 2147483647).");
    *result=allocate_csr(base,a.rows,b.cols,nnz,complex,c);
    if (!nnz)
        return;

    // Derive row offsets from the ordered task endpoints
    std::vector<int32_t> row_offsets(a.rows+1,0);
    size_t task_id=0;
    int64_t end=0;
    for (int64_t row=0; row<a.rows; row++)
    {
        while ((task_id<tasks.size())&&(tasks[task_id].row==row))
        {
            end=tasks[task_id].base+tasks[task_id].count;
            task_id++;
        }
        row_offsets[row+1]=static_cast<int32_t>(end);
    }
    check_cuda(cudaMemcpy(const_cast<int32_t*>(c.offsets),row_offsets.data(),row_offsets.size()*sizeof(int32_t),
                          cudaMemcpyHostToDevice),
               "output offsets");

    // Emit and validate the exact output pattern before numerical accumulation
    symbolic<<<grid,256,symbolic_bytes>>>(a,b,device_tasks.as<Task>(),tasks.size(),dense_cols,capacity,
                                        const_cast<int32_t*>(c.indices),true);
    check_cuda(cudaGetLastError(),"symbolic pattern");
    validate_csr<<<256,256>>>(c,invalid.as<int>());
    check_cuda(cudaMemcpy(&invalid_csr,invalid.ptr,sizeof(int),cudaMemcpyDeviceToHost),"validate output");
    if (invalid_csr)
        throw LayoutMismatch("Constructed output CSR indices are invalid.");

    // Write values in place with the matching real or complex specialisation
    #define RUN_NUMERIC(AV,BV,CV) \
        check_cuda(cudaFuncSetAttribute(numeric<AV,BV,CV>, \
                                       cudaFuncAttributeMaxDynamicSharedMemorySize,shared_bytes), \
                   "shared memory opt-in"); \
        numeric<AV,BV,CV><<<grid,512,shared_bytes>>> \
            (a,b,device_tasks.as<Task>(),tasks.size(),dense_cols,capacity,const_cast<int32_t*>(c.indices), \
             const_cast<CV*>(static_cast<const CV*>(c.values)),0,true)
    if (a.is_complex&&b.is_complex)
    {
        RUN_NUMERIC(double2,double2,double2);
    }
    else if (a.is_complex)
    {
        RUN_NUMERIC(double2,double,double2);
    }
    else if (b.is_complex)
    {
        RUN_NUMERIC(double,double2,double2);
    }
    else
    {
        RUN_NUMERIC(double,double,double);
    }
    #undef RUN_NUMERIC
    check_cuda(cudaDeviceSynchronize(),"numeric product");
}

// mexFunction: translate exceptions after native and temporary owners unwind
void mexFunction(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
    // Report unsupported builds directly, outside the native exception handler
    if (mxInitGPU()!=MX_GPU_SUCCESS)
        mexErrMsgIdAndTxt("Spinach:cuda_sparse_by_sparse_mex:runtime","GPU API initialisation failed.");
    static const auto base=verified_library();
    if (!base)
        mexErrMsgIdAndTxt("Spinach:cuda_sparse_by_sparse_mex:unsupportedBuild",
                          "Requires the verified R2026b Update 4 GPU library. Use cuda_sparse_by_sparse for native multiplication.");

    static char message[1024];
    const char *identifier=nullptr;
    try
    {
        if (nrhs!=3||nlhs!=1)
            throw std::invalid_argument("Three inputs and one output are required.");
        if (!mxIsDouble(prhs[2])||mxIsComplex(prhs[2])||(mxGetNumberOfElements(prhs[2])!=1)||
            !std::isfinite(mxGetScalar(prhs[2]))||(mxGetScalar(prhs[2])<0))
            throw std::invalid_argument("tol must be a finite non-negative real double scalar.");
        if (!mxIsGPUArray(prhs[0])||!mxIsGPUArray(prhs[1]))
            throw std::invalid_argument("Inputs must be gpuArrays.");
        product(base,prhs[0],prhs[1],mxGetScalar(prhs[2]),plhs);
    }
    catch (const LayoutMismatch &err)
    {
        identifier="Spinach:cuda_sparse_by_sparse_mex:layout";
        std::snprintf(message,sizeof(message),"%s",err.what());
    }
    catch (const std::exception &err)
    {
        identifier="Spinach:cuda_sparse_by_sparse_mex:runtime";
        std::snprintf(message,sizeof(message),"%s",err.what());
    }
    if (identifier)
    {
        if ((nlhs>0)&&plhs[0])
        {
            mxDestroyArray(plhs[0]);
            plhs[0]=nullptr;
        }
        mexErrMsgIdAndTxt(identifier,"%s",message);
    }
}
