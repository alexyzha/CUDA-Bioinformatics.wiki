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
  - [cu_union_find](#cu_union_find)
  - [kh_pair](#kh_pair)
- [Functions](#Functions)
  - [cu_filter_reads](#cu_filter_reads)
  - [cu_filter_reads_sw](#cu_filter_reads_sw)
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
A 1:1 container for FASTQ reads. Similar to the [CPU version](../wiki/cpu-core/#fq_read), except it uses `char*` instead of `std::string` for string data.

## cu_union_find
```{cpp}
typedef struct {
public:
    uint32_t* p;
    uint32_t* h;
    size_t LEN;

} cu_union_find;
```
A array-based container for union find data. A high level description of the specific implementation used is described below:
- Instead of traditional join-by-rank, join by total size of tree.
  - Example: let `px` = root of `x` and let `py` = root of `y`. If we want to join `x` and `y`, we will leave the root with the largest tree size as the super-root. If `tree_size[px] = 100` and `tree_size[py] = 50`, `px` stays at the root and `py`'s root becomes `px`. `tree_size[px]` then becomes `100 + 50 = 150`.
- An issue you can run into with concurrent finds/joins is re-adding tree sizes. This can be solved with `atomicExch`. 
  - Initialize all tree sizes as `1`.
  - In cases where rerooting happens and a tree rooted at `py` is joined to a tree rooted at `px` (or `px` to `py`, either way), before adding the tree sizes, `atomicExch` `0` with the non-super-root's size. Then, `atomicAdd` the size to the super-root's size.
  - Example: If `tree_size[px] = 100` and `tree_size[py] = 50`, `px` is the super-root. This means that we first `atomicExch` `0` with `tree_size[py]` so that `tree_size[py] = 0` and we have a temp variable = `50`. This way, if if any other thread tries to join `px` and `py`, there won't be any extraneous size additions. We can then `atomicAdd` `tree_size[px]` and our temp variable, which is `50`, to finish off the joining process. `tree_size[px]` ends up being `100 + 50 = 150`, as expected.
- To align with this joining scheme, the `find` function also has to be thread safe.
  - We want the `find` function to compress paths for speed.
  - We also want the `find` function to accumulate `tree_size[x]` as it walks down a path (from leaf to root).
  - We do **NOT** want to use recursion since this is `__device__` code.
  - **Function description**: As we walk down a path, use `atomicExch`, `0`, and a temp variable to keep track of the total `tree_size[x]` accumulated during the walk. When `x` == `px`, `atomicAdd` the accumulated value to `tree_size[px]`.

### cu_uf_construct
```{cpp}
cu_union_find* cu_uf_construct(int n);
```
Allocates `__device__` memory and returns a `__device__` pointer to a `cu_union_find` struct.

### cu_uf_destruct
```{cpp}
void cu_uf_destruct(cu_union_find* d_uf);
```
Frees data from a `__device__` memory pointer to a `cu_union_find` struct. `d_uf` expects a `__device__` pointer.

### __cu_uf_find
```{cpp}
__device__ int __cu_uf_find(cu_union_find* UF, int x);
```
Thread safe union find find. Internal implementation described [above](#cu_union_find). `UF` expects a `__device__` pointer.

### __cu_uf_join
```{cpp}
__device__ void __cu_uf_join(cu_union_find* UF, int x, int y);
```
Thread safe union find join. Internal implementation described [above](#cu_union_find). `UF` expects a `__device__` pointer.

### __cu_uf_con
```{cpp}
__device__ bool __cu_uf_con(cu_union_find* UF, int x, int y);
```
Checks if `x` and `y` have the same root. Internal implementation uses [__cu_uf_join](#__cu_uf_join). `UF` expects a `__device__` pointer.

## kh_pair
```{cpp}
template<typename T>
struct kh_pair {
    uint64_t key;
    T value;
};
```
`kh_pair*` is the format of the hashtable used in the internal implementations of kmer counting/indexing/clustering.
- `kh_pair<uint64_t>` is used for counting.
- `kh_pair<uint32_t[ARBITRARY LENGTH + 1]>` is used as a substitute for `unordered_set`.
  - The value for this pair is an array created out of `uint32_t` of length `ARBITRARY LENGTH + 1`.
  - `value[0]` holds a number that describes the last available index in the array `value`.
  - `value[0]` **NEEDS** to have [EMPTY_OFFSET](#CU_KMER_MACROS) added to it for it to be accurate. This is because `kh_pair<T>` is instantiated as an AOB with byte value `0xff`.

### __kh_hash
```{cpp}
__device__ uint64_t __kh_hash(uint64_t key);
```
Hash function for 64-bit keys. Used for map of `kh_pair`.

### kh_contruct
```{cpp}
template<typename T>
kh_pair<T>* kh_construct(int n) {
    // Malloc
    kh_pair<T>* map;
    CUDA_CHECK(cudaMalloc(&map, sizeof(kh_pair<T>) * n));

    // Init all as empty
    CUDA_CHECK(cudaMemset(map, EMPTY, sizeof(kh_pair<T>) * n));
    return map;
}
```
Constructor for kmer hashtable. Returns a device pointer to an array of `kh_pair<T>`, where `T` decides the value part of the key-value pair.

### kh_insert
```{cpp}
template<typename T>
__device__ void kh_insert(kh_pair<T>* map, const kh_pair<T>* pairs, size_t LEN, size_t MAP_SIZE);
```
A template function not used anywhere else in the code. This is meant to be a basic implementation of thread safe linear probing and hashtable insertion. I just used this as a template for other, more specific implementations in other functions.



# Functions

## cu_filter_reads
```{cpp}
__global__ void cu_filter_reads(
    char* ALL_SEQ,
    uint32_t* OFFSETS,
    size_t LEN,
    char FILTER_MODE,
    char THRESH,
    uint64_t* FILTER_MASK,
    double PROPORTION
);
```
Filters FASTQ reads in a similar fashion to the [CPU version](../wiki/cpu-core/#filter_fq). This specific function only allows filter modes that are **NOT** `SLIDING_WINDOW`. [See below](#cu_filter_reads_sw) for a function that specifically handles `SLIDING_WINDOW` filter mode.
- Expects flattened data in `ALL_SEQ`: concatenation of all sequences in order of appearance.
- `OFFSETS` describes the end indices of each individual read in `ALL_SEQ`.
- Example: given sequences `"ABC"` and `"DEF"`, `ALL_SEQ` should be `"ABC" + "DEF" = "ABCDEF"`. Because `"ABC"` is a substring that ranges from `[0, 2]` in `ALL_SEQ`, and `"DEF"` is a substring that ranges from `[3, 5]`, `OFFSETS` should be: `{2, 4}`.

## cu_filter_reads_sw
```{cpp}
__global__ void cu_filter_reads_sw(
    char* ALL_SEQ,
    uint32_t* OFFSETS,
    size_t LEN,
    size_t K,
    char THRESH,
    double PROPORTION
);
```
Trims FASTQ reads in a similar fashion to the [CPU version](../wiki/cpu-core/#filter_fq). However, this function is specifically for the `SLIDING_WINDOW` filter mode. 
- Expects flattened data in `ALL_SEQ`: concatenation of all sequences in order of appearance.
- `OFFSETS` describes the end indices of each individual read in `ALL_SEQ`.
- Example: given sequences `"ABC"` and `"DEF"`, `ALL_SEQ` should be `"ABC" + "DEF" = "ABCDEF"`. Because `"ABC"` is a substring that ranges from `[0, 2]` in `ALL_SEQ`, and `"DEF"` is a substring that ranges from `[3, 5]`, `OFFSETS` should be: `{2, 4}`.


# Wrappers