# GPU Core Overview

This page contains documentation for all of the core GPU module classes/structs/functions/macros/wrappers. Relative to the root directory, all declarations can be found in files ./src/gpu/headers/*.cuh. All definitions can be found in files ./src/gpu/*.cu.

[<-- Back to home.](../wiki)

Jump to:
- [Utility](#Utility)
  - [__max](#__max)
  - [__base_to_bit](#__base_to_bit)
  - [__reverse_to_cigar](#__reverse_to_cigar)
- [Macros/Misc](#MacrosMisc)
  - [CU_TYPE_MACROS](#CU_TYPE_MACROS)
  - [FASTX_FILTER_MACROS](#FASTX_FILTER_MACROS)
  - [CU_KMER_MACROS](#CU_KMER_MACROS)
  - [CU_LOCAL_ALIGNMENT_MACROS](#CU_LOCAL_ALIGNMENT_MACROS)
  - [CU_CALL_CHECK](#CU_CALL_CHECK)
- [Classes/Structs](#ClassesStructs)
  - [cu_alignment](#cu_alignment)
  - [cu_fq_read](#cu_fq_read)
- [Functions](#Functions)
- [Wrappers](#Wrappers)



# Utility

## __max
```{cpp}
__device__ int __max(int a, int b);
```
Returns the max of `a` and `b`. A `__device__` version of `std::max` for `int` only.

## __base_to_bit
```{cpp}
__device__ char __base_to_bit(char base);
```
A `__device__` version of [base_to_bit](../wiki/cpu-core/#base_to_bit)

## __reverse_to_cigar
```{cpp}
__device__ int __reverse_to_cigar(char* str, int count, char op);
```
In this specific implementation of cigar string creation, cigar strings are created during local alignment traceback. This means that the cigar string needs to be reversed before being returned for it to be accurate. To maximize computations on the CPU, this function appends the operation `op` and the number of operations `count` to a `char*` buffer (`str`) backwards.
- Example: `4M` is appended to the end of `str` as `M4`.
- Example 2: `13X` is appended to the end of `str` as `X31`.
- Example reversing: `**X31***` becomes `***13X**`.



# Macros

## CU_TYPE_MACROS
```{cpp}
#define ULL unsigned long long int
```
Define `unsigned long long int` as `ULL` because who wants to type/read that LMAO.

## FASTX_FILTER_MACROS
```{cpp}
#define AVERAGE_DISCARD_WHOLE 1
#define SINGLE_DISCARD_WHOLE 2
#define SLIDING_WINDOW 3
#define PROPORTION_DISCARD_WHOLE 4
```
Same as the [CPU version](../wiki/cpu-core/#FASTX_FILTER_MACROS).

## CU_KMER_MACROS
```{cpp}
#define K_MAX 32
#define MAP_MAX_INDICES 128
#define EMPTY -1
#define EMPTY_OFFSET 1
```
- `K_MAX` is the same as the [CPU version](../wiki/cpu-core/#K_MAX).
- `MAP_MAX_INDICES` is a macro that defines the maximum length of array that can be used with [kh_pair](#kh_pair). A hashtable consisting of `kh_pair` is used instead of `C++ STL` containers in kmer counting/indexing/clustering.
- `EMPTY` is the default value used to fill in `kh_pair*`.
- `EMPTY_OFFSET` needs to be applied to `kh_pair.value[0]` during last index calculations. See [kh_pair](#kh_pair) for more information about the exact implementation.

## CU_LOCAL_ALIGNMENT_MACROS
```{cpp}
#define MAX_CIGAR_LEN 340
#define MAX_REF_LEN 200
#define MAX_READ_LEN 170
#define ROWS (MAX_REF_LEN + 1)
#define COLS (MAX_READ_LEN + 1)
#define DP(i, j) cache[(i) * COLS + (j)]
#define ALIGN_MATCH 2
#define ALIGN_MISMATCH -1
#define ALIGN_GAP -2
```
A collection of upper bounds and convenience macros used in the [cu_local_alignment](#cu_local_alignment) kernel. These are used to define maximum input and output buffer sizes. `DP(i, j)` specifically is used to clean up code and make it more readable. 

## CU_CALL_CHECK
```{cpp}
#define CUDA_CHECK(call) \
    do { \
        cudaError_t err = call; \
        if(err != cudaSuccess) { \
            fprintf(stderr, "CUDA Error: %s at %s:%d\n", \
                cudaGetErrorString(err), __FILE__, __LINE__); \
            exit(EXIT_FAILURE); \
        } \
    } while(0)
#endif
```
A wrapper for a CUDA call output checker. This is used around `cudaMalloc`, `cudaMemcpy`, `cudaMemset`, etc. If the CUDA call is not a success, it will output an error.




# Classes/Structs

## cu_alignment
```{cpp}
typedef struct {
public:
    std::string* cigar;
    int end_ref;
    int end_read;
    int score;

} cu_alignment;
```
Similar to [CPU version](../wiki/cpu-core/#alignment). To save space, only a cigar string is returned. 
- **NOTE**: if `alignment.cigar` points to a device-allocated `char*`, it **CANNOT** be accessed by host code.

## cu_fq_read
```{cpp}
typedef struct {
public:
    char* id;
    char* seq;
    char* qual;
    char* metadata;
    size_t size;

} cu_fq_read;
```
An 1:1 container for FASTQ reads. Similar to the [CPU version](../wiki/cpu-core/#fq_read), except it uses `char*` instead of `std::string` for string data.




# Functions

# Wrappers