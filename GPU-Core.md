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
  - [CU_KERNEL_PARAMS](#CU_KERNEL_PARAMS)
- [Classes/Structs](#ClassesStructs)
  - [cu_alignment](#cu_alignment)
  - [cu_fq_read](#cu_fq_read)
  - [cu_union_find](#cu_union_find)
  - [kh_pair](#kh_pair)
- [Kernels](#Kernels)
  - [cu_filter_reads](#cu_filter_reads)
  - [cu_filter_reads_sw](#cu_filter_reads_sw)
  - [cu_kmer_count](#cu_kmer_count)
  - [cu_kmer_index](#cu_kmer_index)
  - [cu_get_kmer_overlaps](#cu_get_kmer_overlaps)
  - [cu_get_uf](#cu_get_uf)
  - [cu_get_clusters](#cu_get_clusters)
  - [cu_local_alignment](#cu_local_alignment)
  - [cu_fq_local_alignment](#cu_fq_local_alignment)
- [Wrappers](#Wrappers)
  - [cu_filter_fq](#cu_filter_fq)
  - [cu_count_kmers](#cu_count_kmers)
  - [cu_index_kmers](#cu_index_kmers)
  - [cu_cluster_by_kmer](#cu_cluster_by_kmer)
  - [cu_local_align](#cu_local_align)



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

## CU_KERNEL_PARAMS
```{cpp}
#define MAX_THREADS 256
#define MAX_BLOCKS 0
```
Parameters used for calculating kernel block/thread count.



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



# Kernels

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

## cu_kmer_count
```{cpp}
__global__ void cu_kmer_count(
    kh_pair<uint64_t>* MAP,
    char* ALL_SEQ,
    uint32_t* OFFSETS,
    size_t K,
    size_t LEN,
    size_t MAP_LEN
);
```
Counts kmers in a similar fashion as the [CPU version](../wiki/cpu-core/#count_kmer). `MAP` is the hashtable output.
- Expects flattened data in `ALL_SEQ`: concatenation of all sequences in order of appearance.
- `OFFSETS` describes the end indices of each individual read in `ALL_SEQ`.
- Example: given sequences `"ABC"` and `"DEF"`, `ALL_SEQ` should be `"ABC" + "DEF" = "ABCDEF"`. Because `"ABC"` is a substring that ranges from `[0, 2]` in `ALL_SEQ`, and `"DEF"` is a substring that ranges from `[3, 5]`, `OFFSETS` should be: `{2, 4}`.
- `MAP_LEN` should be `2x` the expected number of keys. For example, for counting kmers, there are `4^k` distinct kmers of length `k`. This means that there should be `2 * 4^k` indices in `MAP`.
- `LEN` on the other hand refers to the length of `OFFSETS`, or how many sequences are in `ALL_SEQ`.

## cu_kmer_index
```{cpp}
__global__ void cu_kmer_index(
    kh_pair<uint32_t[MAP_MAX_INDICES + 1]>* MAP,
    char* ALL_SEQ,
    uint32_t* OFFSETS,
    size_t K,
    size_t LEN,
    size_t MAP_LEN
);
```
Indexes kmers in a similar fashion as the [CPU version](../wiki/cpu-core/#index_kmer). `MAP` is the hashtable output. 
- **NOTE**: The maximum number of indices that can be associated with a kmer is `MAP_MAX_INDICES`, defined in [CU_KMER_MACROS](#CU_KMER_MACROS).
- Expects flattened data in `ALL_SEQ`: concatenation of all sequences in order of appearance.
- `OFFSETS` describes the end indices of each individual read in `ALL_SEQ`.
- Example: given sequences `"ABC"` and `"DEF"`, `ALL_SEQ` should be `"ABC" + "DEF" = "ABCDEF"`. Because `"ABC"` is a substring that ranges from `[0, 2]` in `ALL_SEQ`, and `"DEF"` is a substring that ranges from `[3, 5]`, `OFFSETS` should be: `{2, 4}`.
- `MAP_LEN` should be `2x` the expected number of keys. For example, for counting kmers, there are `4^k` distinct kmers of length `k`. This means that there should be `2 * 4^k` indices in `MAP`.
- `LEN` on the other hand refers to the length of `OFFSETS`, or how many sequences are in `ALL_SEQ`.

## cu_get_kmer_overlaps
```{cpp}
__global__ void cu_get_kmer_overlaps(
    kh_pair<uint32_t[MAP_MAX_INDICES + 1]>* MAP,
    size_t MAP_LEN,
    uint32_t* EDGE_LIST,
    uint32_t* EDGE_COUNT,
    uint32_t MAX_EDGES
);
```
Creates an edge list based on which kmers are indexed together. This is an intermediate function **ONLY** used in a `__host__` wrapper.
- **NOTE**: The maximum number of slots per key in `MAP` is `MAP_MAX_INDICES`, defined in [CU_KMER_MACROS](#CU_KMER_MACROS).
- `MAP_LEN` should be `2x` the expected number of keys. For example, for counting kmers, there are `4^k` distinct kmers of length `k`. This means that there should be `2 * 4^k` indices in `MAP`.
- `EDGE_LIST` contains edges in groups of 2. As in: `EDGE_LIST[i * 2]` = src, `EDGE_LIST[i * 2 + 1]` = dest.
- `EDGE_COUNT` is the total number of items in `EDGE_LIST`.

## cu_get_uf
```{cpp}
__global__ void cu_get_uf(
    cu_union_find* UF,
    size_t LEN,
    uint32_t* EDGE_LIST,
    uint32_t EDGE_COUNT
);
```
Populates a `cu_union_find` struct based on the results of [cu_get_kmer_overlaps](#cu_get_kmer_overlaps). This is an intermediate function **ONLY** used in a `__host__` wrapper.
- `EDGE_LIST` contains edges in groups of 2. As in: `EDGE_LIST[i * 2]` = src, `EDGE_LIST[i * 2 + 1]` = dest.
- `EDGE_COUNT` is the total number of items in `EDGE_LIST`.
- `LEN` refers to the total number of nodes in `UF`. `LEN` is also the total number of FASTQ reads being analyzed (in the current batch).
- `UF` expects a device pointer.

## cu_get_clusters
```{cpp}
__global__ void cu_get_clusters(
    cu_union_find* UF,
    kh_pair<uint32_t[MAP_MAX_INDICES + 1]>* MAP,
    size_t LEN,                         // Size of UF arrays = number of nodes
    size_t MAP_LEN,                     // = 2 * exp number of elements in MAP
    size_t THRESH
);
```
Clusters FASTQ reads based on kmer content similarity. Similar to the [CPU version](../wiki/cpu-core/#cluster_by_kmer). Internal implementation uses [cu_kmer_index](#cu_kmer_index), [cu_get_kmer_overlaps](#cu_get_kmer_overlaps), and [cu_get_uf](#cu_get_uf).
- **NOTE**: The maximum number of slots per key in `MAP` is `MAP_MAX_INDICES`, defined in [CU_KMER_MACROS](#CU_KMER_MACROS).
- `MAP_LEN` should be `2x` the expected number of keys.
- `LEN` refers to the total number of nodes in `UF`. `LEN` is also the total number of FASTQ reads being analyzed (in the current batch).
- `UF` expects a device pointer.

## cu_local_alignment
```{cpp}
__global__ void cu_local_alignment(
    char* ALL_SEQ,
    char* CIGAR_BUF,
    int* CACHE,
    uint32_t* OFFSETS,
    size_t LEN,
    int* RET
);
```
Smith-Waterman local alignment. Very similar to [CPU version](../wiki/cpu-core/#local_align). The logic is almost 1:1, aside from some return data formatting.
- **NOTE**: the [CPU version](../wiki/cpu-core/#local_align) returns both `aligned_ref` and `aligned_read`. However, in the interest of saving space, this kernel returns cigar strings in `CIGAR_BUF`. Each read is allocated a certain amount of buffer space in `CIGAR_BUF` for cigar string construction.
- **NOTE**: all cigar string builds in `CIGAR_BUF` should be null-terminated.
- Maximum individual `CIGAR_BUF` buffer size is defined in [CU_LOCAL_ALIGNMENT_MACROS](#CU_LOCAL_ALIGNMENT_MACROS).
- Maximum individual DP cache size is also defined in [CU_LOCAL_ALIGNMENT_MACROS](#CU_LOCAL_ALIGNMENT_MACROS).
- `RET` expects flattened [cu_alignment](#cu_alignment) data (excluding the cigar `char*`).
- Expects flattened data in `ALL_SEQ`: concatenation of all sequences in order of appearance. In this case, the reference sequence is expected to be first.
- `OFFSETS` describes the end indices of each individual read in `ALL_SEQ`.
- Example: given sequences `"ABC"` and `"DEF"`, where `"ABC"` is a reference sequence, `ALL_SEQ` should be `"ABC" + "DEF" = "ABCDEF"`. Because `"ABC"` is a substring that ranges from `[0, 2]` in `ALL_SEQ`, and `"DEF"` is a substring that ranges from `[3, 5]`, `OFFSETS` should be: `{2, 4}`.

## cu_fq_local_alignment
```{cpp}
__global__ void cu_fq_local_alignment(
    char* REF,
    cu_fq_read* READS,
    char* CIGAR_BUF,
    int* CACHE,
    size_t LEN,
    size_t REF_SIZE,
    int* RET
);
```
A version of [cu_local_alignment](#cu_local_alignment) that takes `cu_fq_read` structs instead of a flattened sequence string.
- `REF` and `REF_SIZE` are used since there is no `ALL_SEQ` here. These describe the reference read itself and its length.
- See [above](#cu_local_alignment) for variable descriptions.



# Wrappers

## cu_filter_fq
```{cpp}
std::vector<fq_read*> cu_filter_fq(
    const std::vector<fq_read*>& READS,
    char FILTER_MODE,
    char THRESH,
    size_t K,
    double PROPORTION
);
```
A wrapper that combines the [cu_filter_reads](#cu_filter_reads) and [cu_filter_reads_sw](#cu_filter_reads_sw) kernels. Returns filtered/trimmed reads in a friendly format. All data processing/CUDA-related tasks are taken care of inside the wrapper.
- `PROPORTION` only matters for filter modes that are based on proportion.
- `K` is sliding window size. It is only used when `FILTER_MODE` is `SLIDING_WINDOW`.
- Please refer to [FASTX_FILTER_MACROS](#FASTX_FILTER_MACROS) for a list of all supported filter modes.

## cu_count_kmers
```{cpp}
std::unordered_map<uint64_t, uint64_t> cu_count_kmers(
    const std::vector<fq_read*>& READS,
    size_t K
);
```
Returns results in the same format as the [CPU version](../wiki/cpu-core/#count_kmer). Functionally does the same thing. Internal implementation uses the [cu_kmer_count](#cu_kmer_count) kernel. 
- `K` can range from `1` to `32`. Unless you change [kh_pair](#kh_pair)'s key data type.
- Rough memory usage calculation: `16 bytes` per key-value pair * `4^k` kmers * `2` (for hashtable collision).
  - At `k = 13`, you will need `INT_MAX` bytes, or `~2.147` gigabytes, of memory allocated just for the hashtable.
  - **NOTE**: be careful with the choice of `K`.

## cu_index_kmers
```{cpp}
std::unordered_map<uint64_t, std::unordered_set<int>> cu_index_kmers(
    const std::vector<fq_read*>& READS,
    size_t K
);
```
Returns results in the same format as the [CPU version](../wiki/cpu-core/#index_kmer). Functionally does the same thing. However, there is a limit to the number of indexes that may be associated with each kmer. That limit is defined by `MAP_MAX_INDICES` under [CU_KMER_MACROS](#CU_KMER_MACROS). Internal implementation uses the [cu_kmer_index](#cu_kmer_index) kernel.
- `K` can range from `1` to `32`. Unless you change [kh_pair](#kh_pair)'s key data type.
- Default: `MAP_MAX_INDICES = 128`.
- Rough memory usage calculation: (`8 bytes` + `MAP_MAX_INDICES * 4 bytes` per key-value pair) * `4^k` kmers * `2` (for hashtable collision).
  - At `k = 11`, you will need `4,362,076,160` bytes, or `~4.362` gigabytes, of memory allocated just for the hashtable.
  - **NOTE**: be careful with the choice of `K`.

## cu_cluster_by_kmer
```{cpp}
std::vector<std::unordered_set<int>*> cu_cluster_by_kmer(
    const std::vector<fq_read*>& READS, 
    size_t K, 
    size_t THRESH
);
```
Returns results in the same format as the [CPU version](../wiki/cpu-core/#cluster_by_kmer). Functionally does the same thing. However, there is a limit to the number of indexes that may be associated with each kmer. That limit is defined by `MAP_MAX_INDICES` under [CU_KMER_MACROS](#CU_KMER_MACROS). Internal implementation uses the [cu_kmer_index](#cu_kmer_index), [cu_get_kmer_overlaps](#cu_get_kmer_overlaps), [cu_get_uf](#cu_get_uf), and [cu_get_clusters](#cu_get_clusters) kernels.
- The max hashtable memory usage is the same as [cu_index_kmers](#cu_index_kmers).
- `K` can range from `1` to `32`. Unless you change [kh_pair](#kh_pair)'s key data type.
- Default: `MAP_MAX_INDICES = 128`.
- Rough memory usage calculation: (`8 bytes` + `MAP_MAX_INDICES * 4 bytes` per key-value pair) * `4^k` kmers * `2` (for hashtable collision).
  - At `k = 11`, you will need `4,362,076,160` bytes, or `~4.362` gigabytes, of memory allocated just for the hashtable.
  - **NOTE**: be careful with the choice of `K`.

## cu_local_align
```{cpp}
std::vector<cu_alignment*> cu_local_align(
    const std::string& REF, 
    const std::vector<fq_read*>& READS
);
```
Returns the same results as the [CPU version](../wiki/cpu-core/#local_align), with the caveat that it returns a cigar string instead of both `aligned_ref` and `aligned_read`. The internal implementation of this wrapper uses the [cu_fq_local_alignment](#cu_fq_local_alignment) kernel.
- The maximum DP matrix dimensions (which are also reference and read max lengths) is defined in [CU_LOCAL_ALIGNMENT_MACROS](#CU_LOCAL_ALIGNMENT_MACROS). The maximum cigar string buffer length is also defined here.
- DP alignment isn't feasible for longer reads/references: at length = `1,000`, the DP matrix needs to be at least `1,000,000` cells per ref/read pairing. Using an `int` flattened DP array, that's `4` megabytes of memory that needs to be allocated per read. If you're going to align just `1,000` reads, that's at least `4` gigabytes of memory that you need in RAM and VRAM.
- Cigar string buffer isn't free space either. Be smart about your read/ref lengths and adjust the macros accordingly. 

[Back to top](#gpu-core-overview).


