# CPU Core Overview

This page contains documentation for all of the core CPU module classes/structs/functions/macros. Relative to the root directory, all declarations can be found in files `./src/cpu/headers/*.h`. All definitions can be found in files `./src/cpu/*.cpp`.

[<-- Back to home.](../wiki)

Jump to:
- [Utility](#Utility)
  - [split_by](#split_by)
  - [ltrim](#ltrim)
  - [rtrim](#rtrim)
  - [trim](#trim)
  - [sum](#sum)
  - [base_to_bit](#base_to_bit)
  - [meow](#meow) (bitstring of int)
- [Macros/Misc](#MacrosMisc)
  - [ANSI_ESC_COMMON](#ANSI_ESC_COMMON)
  - [PHRED_COMMON](#PHRED_COMMON)
  - [FASTX_FILTER_MACROS](#FASTX_FILTER_MACROS)
  - [FASTX_ALIGNMENT_MACROS](#FASTX_ALIGNMENT_MACROS)
  - [K_MAX](#K_MAX)
- [Classes/Structs](#ClassesStructs)
  - [fa_read](#fa_read)
  - [fq_read](#fq_read)
  - [sam_read](#sam_read)
  - [sam_container](#sam_container)
  - [alignment](#alignment)
  - [union_find](#union_find)
- [Functions](#Functions)
  - [read_fasta](#read_fasta)
  - [read_fastq](#read_fastq)
  - [fq_to_file](#fq_to_file)
  - [filter_fq](#filter_fq)
  - [gc_per_read](#gc_per_read)
  - [gc_global](#gc_global)
  - [count_kmer](#count_kmer)
  - [index_kmer](#index_kmer)
  - [local_align](#local_align)
  - [cluster_by_kmer](#cluster_by_kmer)
  - [read_sam](#read_sam)
  - [read_sam_headers](#read_sam_headers)
  - [sam_read_to_file](#sam_read_to_file)
  - [sam_to_file](#sam_to_file)
  - [make_cigar](#make_cigar)
  - [map_reads_to_ref](#map_reads_to_ref)
  - [sam_to_vcf](#sam_to_vcf)

# Utility

## split_by
```{cpp}
std::vector<std::string> split_by(const std::string& s, char c);
```
This function splits an input string by char `c`. For example, with `s = "example-string"` and `c = '-'`, `split-by` returns `{"example", "string"}`.

This function takes `string&` as an input because it rebuilds all split substrings without modifying the original string.

## ltrim
```{cpp}
void ltrim(std::string& s);
```
Removes all leading whitespace from a string in place. For example, with `s = "\t\tstr\n"`, `ltrim` modifies the original string to become `s = "str\n"`.

## rtrim
```{cpp}
void rtrim(std::string& s);
```
Removes all trailing whitespace from a string in place. For example, with `s = "\t\tstr\n"`, `rtrim` modifies the original string to become `s = "\t\tstr"`.

## trim
```{cpp}
void trim(std::string& s);
```
Removes all leading and trailing whitespace from a string in place. For example, with `s = "\t\tstr\n"`, `trim` modifies the original string to become `s = "str"`.

## sum
```{cpp}
int sum(const std::string& s, char offset = PHRED_BEGIN);
```
Returns the sum of all `char` in string `s`. Subtracts `offset` from each instance of addition. For example, the sum of `s = "ABC"` and `offset = [ANY]` is equal to: `(int)'A' - offset + (int)'B' - offset + (int)'C' - offset`. `offset`'s default value is `PHRED_BEGIN`, defined in [PHRED_COMMON](#PHRED_COMMON).

## base_to_bit
```{cpp}
char base_to_bit(char base);
```
If `base == 'A', 'C', 'G', or 'T'`, returns a 2-bit bitmask. Otherwise, returns `0x80`. Used to encode nucleotides in kmer hashing. Key: `{'A', 0b00}`, `{'C', 0b01}`, `{'G', 0b10}`, `{'T', 0b11}`, `{OTHER, 0x80}`.

## meow
```{cpp}
template<typename C>
std::string meow(C num);
```
Returns a string version of `num`'s bitwise representation, where `num` can be any type of `int`. Used in error outputs for unit/integration tests.



# Macros/Misc

## ANSI_ESC_COMMON
```{cpp}
#define BLACK "\x1B[30m"
#define LBLACK "\x1B[90m"
#define RED "\x1B[31m"
#define LRED "\x1B[91m"
#define GREEN "\x1B[32m"
#define LGREEN "\x1B[92m"
#define YELLOW "\x1B[33m"
#define LYELLOW "\x1B[93m"
#define BLUE "\x1B[34m"
#define LBLUE "\x1B[94m"
#define MAGENTA "\x1B[35m"
#define LMAGENTA "\x1B[95m"
#define CYAN "\x1B[36m"
#define LCYAN "\x1B[96m"
#define WHITE "\x1B[37m"
#define LWHITE "\x1B[97m"
#define RESET "\x1B[0m"
```
Convenience macro for changing color of text outputted to terminal. Mainly used in test error messages.

## PHRED_COMMON
```{cpp}
#define PHRED_BEGIN '!'
#define PHRED_BEGIN_INT 33
```
Convenience macro for lowest PHRED score. 

## FASTX_FILTER_MACROS
```{cpp}
#define AVERAGE_DISCARD_WHOLE 1
#define SINGLE_DISCARD_WHOLE 2
#define SLIDING_WINDOW 3
#define PROPORTION_DISCARD_WHOLE 4
```
Used for deciding filter mode in FASTQ read filtering.

## FASTX_ALIGNMENT_MACROS
```{cpp}
#define ALN_MATCH 2
#define ALN_MISMATCH -1
#define ALN_GAP -2
```
Decides scoring parameters for local sequence alignment.

## K_MAX
```{cpp}
#define K_MAX 32
```
Defines largest possible `k` for a kmer. When allocating 2 bits to every base and using a 64-bit `int` as the key, 32 is the largest possible `k`: `2 bits * 32 bases = 64 bits`.




# Classes/Structs

## fa_read
```{cpp}
class fa_read {
public:
    fa_read(std::string id, size_t len, std::string seq_, std::string meta = "");
    void to_file(std::ofstream& out);
    const size_t() const;
    const std::string& get_id() const;
    const std::string& get_seq() const;
    const std::string& get_metadata() const;
    char operator[](size_t index) const;

private:
    std::string read_id;
    std::string seq;
    std::string metadata;
    size_t length;

};
```
Container for a singular FASTA read.
### fa_read::constructor
```{cpp}
fa_read::fa_read(std::string id, size_t len, std::string seq_, std::string meta = "");
```
Constructor has default metadata as empty string `""`. All associated functions are described below:

### fa_read::to_file
```{cpp}
void fa_read::to_file(std::ofstream& out);
```
Prints FASTA read back to `.fasta` file in FASTA format.

### fa_read::size
```{cpp}
const size_t fa_read::size() const;
```
Returns the length of the FASTA read.

### fa_read::get_id
```{cpp}
const std::string& fa_read::get_id() const;
```
Returns the ID of the FASTA read.

### fa_read::get_seq
```{cpp}
const std::string& fa_read::get_seq() const;
```
Returns the FASTA read sequence.

### fa_read::get_metadata
```{cpp}
const std::string& fa_read::get_metadata() const;
```
Returns the metadata for the FASTA read.

### fa_read::operator[]
```{cpp}
char fa_read::operator[](size_t index) const;
```
Returns the `i^th` character in the FASTA read sequence. For example, if `seq = "ACGT"`, `read[0]` will return `'A'`, `read[1]` will return `'C'`, and so on.

## fq_read
```{cpp}
class fq_read : public fa_read {
public:
    fq_read(std::string id, size_t len, std::string seq_, std::string qual_, std::string meta = "");
    void to_file(std::ofstream&out);
    const std::string& get_quality() const;
    uint16_t operator[](size_t index) const;

private:
    std::string qual;

};
```
FASTQ read container.
### fq_read::constructor
```{cpp}
fq_read::fq_read(std::string id, size_t len, std::string seq_, std::string qual_, std::string meta = "");
```
Inherits from [fa_read](#fa_read). Metadata still has a default value of `""`. Description of overloaded functions and new functions below:

### fq_read::to_file
```{cpp}
void fq_read::to_file(std::ofstream&out);
```
FASTQ files have different formats than FASTA files. Therefore, streaming a FASTQ read to file requires a different function than streaming a FASTA read to file. Streams a FASTQ read to a `.fastq` file.

### fq_read::get_quality
```{cpp}
const std::string& fq_read::get_quality() const;
```
Returns the quality string for a FASTQ read.

### fq_read::operator[]
```{cpp}
uint16_t fq_read::operator[](size_t index) const;
```
Returns a 16-bit bitmask containing both the `i^th` nucleotide read and the `i^th` read's quality. Bits `0-7` contain `seq[i]`, while bits `8-15` contain `qual[i]`. For example, if at an arbitrary index `i`, the read is `'A'` and the quality is `'!'`, the returned `uint16_t` would be constructed in this manner:
```{cpp}
uint16_t lower = (uint16_t)seq[i];
uint16_t upper = (uint16_t)qual[i] << 8;
return lower | upper;
```
1. 0-extend `seq[i]` so that the value occupies the lower 8 bits of a `uint16_t`
2. 0-extend `qual[i]` and bitshift left by 8 so that the value occupies the upper 8 bits of a `uint16_t`
3. Bitwise or both results together for the final returned mask
The results may be separated from each other in this manner:
```{c}
uint16_t mask;                            // Imagine this has value
char lower = (char)mask;
char upper = (char)(mask >> 8);
```
1. `seq[i]` can be recovered by casting the returned `uint16_t` to a `char`
2. `qual[i]` can be recovered by bitshifting the returned `uint16_t` right by 8 bits, and then converting the result back to a `char`

## sam_read
```{cpp}
struct sam_read {
public:
    std::vector<std::string> tags;
    std::string qname;
    std::string rname;
    std::string cigar;
    std::string rnext;
    std::string seq;
    std::string qual;
    uint16_t flags;
    size_t pos;
    size_t posnext;
    size_t tlen;
    char mapq;

};
```
Container for a SAM read.
### sam_read::constructor
There is only a default constructor in this struct. There are no other assoc functions. It is meant to be a primitive container. Structured bindings are allowed (`C++ 17` and above). Example:
```{cpp}
auto [tags, qname, rname, cigar, rnext, seq, qual, flags, pos, posnext, tlen, mapq] = read;    // C++ 17 and above
```
This is the recommended way to use/access items in this struct. Instantiation should look something like this:
```{cpp}
sam_read read = {vec<str>, str, str, str, str, str, str, uint16_t, sizet, size_t, size_t, char};
```

## sam_container
```{cpp}
class sam_container {
public:
    sam_container(std::string file_path = "");
    const std::unordered_map<std::string, std::vector<std::string>>& get_headers() const;
    const std::vector<sam_read*>& get_reads() const;
    void set_headers(std::string file_path);
    void set_reads(std::string file_path);
    
    template<typename T>
    void sort(T comp);

private:
    std::vector<sam_read*> reads;
    std::unordered_map<std::string, std::vector<std::string>> headers;
    
};
```
This struct holds the headers and the reads extracted from a `.sam` file. Internal implementation uses [read_sam](#read_sam) and [read_sam_headers](#read_sam_headers).
### sam_container::constructor
```{cpp}
sam_container::sam_container(std::string file_path = "");
```
Constructs all sam_container contents using a `.sam` file. 

### sam_container::get_headers
```{cpp}
const sam_read::std::unordered_map<std::string, std::vector<std::string>>& get_headers() const;
```
Returns stored headers.

### sam_container::get_reads
```{cpp}
const sam_read::std::vector<sam_read*>& get_reads() const;
```
Returns stored reads.

### sam_container::set_headers
```{cpp}
void sam_container::set_headers(std::string file_path);
```
Sets headers from a `.sam` file.

### sam_container::set_reads
```{cpp}
void set_reads(std::string file_path);
```
Sets reads from a `.sam` file.

### sam_container::sort
```{cpp}
template<typename 
void sam_container::sort(T comp) {
    std::sort(reads.begin(), reads.end(), comp);
}
```
Sorts stored reads based on custom comparator. An example of how to declare a custom comparator is shown below:
```{cpp}
sam_container cont("some_file.sam");
cont.sort([&](sam_read* a, sam_read* b) {
    return a->qname < b->qname;
});
```
In the example above, the function will sort reads by smallest `qname`, otherwise known as sequence ID. SAM reads with a lexicographically smaller `qname` will appear before SAM reads with lexicographically larger `qname`.

## alignment
```{cpp}
struct alignment {
public:
    alignment();
    alignment(int s, int erf, int erd, std::string* arf, std::string* ard);

public:
    int score;
    int end_ref;
    int end_read;
    std::string* aligned_ref;
    std::string* aligned_read;

};
```
This struct holds the results of a local alignment.
### alignment::constructor
```{cpp}
alignment::alignment();
alignment::alignment(int s, int erf, int erd, std::string* arf, std::string* ard);
```
Key: `erf` = end index of ref sequence, `erd` = end index of query (or read) sequence, `arf` is a pointer to the aligned reference sequence, and `ard` is a pointer to the aligned read sequence.

## union_find
```{cpp}
class union_find {
public:
    int find(int x);
    void join(int x, int y);
    bool con(int x, int y);

private:
    std::unordered_map<int, int> p;
    std::unordered_map<int, int> h;
    
};
```
Union find.
### union_find::constructor
Typically, when using arrays to store the parent and height (rank) of nodes, memory allocation is required. However, since the tree generated for kmer clustering could be sparse, `unordered_map` is used as the internal implementation for both parent and height storage. Therefore, there is only a default undefined constructor. 

### union_find::find
```{cpp}
int union_find::find(int x);
```
`x` is the query node. `find` will return the root of `x` while compressing the search path used to find the root. This is done recursively.

### union_find::join
```{cpp}
void union_find::join(int x, int y); 
```
This function links the trees rooted at the `x's root` and `y's root` if they haven't been linked already. `x's root` is always favored as the `superroot` in the case that `x's root` and `y's root` have the same height.

### union_find::con(int x, int y);
```{cpp}
bool union_find::con(int x, int y);
```
Returns `true` if `x` and `y` are already connected in the same tree. Otherwise, returns `false`.



# Functions

## read_fasta
```{cpp}
std::vector<fa_read*> read_fasta(std::string file_path);
```
Reads a `.fasta` file at `file_path` and returns a vector of `fa_read*`. For memory handling, remember to delete al `fa_read*` items in the vector.

## read_fastq
```{cpp}
std::vector<fq_read*> read_fastq(std::string file_path);
```
Reads a `.fastq` file at `file_path` and returns a vector of `fq_read*`. For memory handling, remember to delete all `fq_read*` items in the vector.

## fq_to_file
```{cpp}
void fq_to_file(const std::vector<fq_read*>& reads, std::string file_path);
```
Convenience function for mass streaming `fq_read` contents to file.

## filter_fq
```{cpp}
std::vector<fq_read*> filter_fq(const std::vector<fq_read*>& reads, char FILTER_BY, char THRESH, double PERC = 0.0);
```
Filters `fq_read` based on `FILTER_BY`, which is expected to be a variable defined by [FASTX_FILTER_MACROS](#FASTX_FILTER_MACROS). 
- When `SLIDING_WINDOW` is chosen as the filter mode, `PERC` is casted to an `int` and treated as the sliding window size. 
- Sliding window trims at the first window where the average of all read qualities in the window is less than `THRESH.
- When `PROPORTION_DISCARD_WHOLE` is chosen as the filter mode, `PERC` is treated as is, and is expected to be `< 1.0`.

## gc_per_read
```{cpp}
std::vector<double> gc_per_read(const std::vector<fq_read*>& reads);
```
Returns a double for every single read in `reads`. This double is a decimal that represents the proportion of `'G'` and `'C'` bases that appear in the specific sequence.

## gc_global
```{cpp}
double gc_global(const std::vector<fq_read*>& reads);
```
Returns a single double that represents the overall proportion of `'G'` and '`C`' bases that appear across all reads in `reads`.

## count_kmer
```{cpp}
std::unordered_map<uint64_t, uint64_t> count_kmer(const std::vector<fq_read*>& reads, size_t k);
```
In linear time, counts all kmer of length `k` occurrences in all of `reads`. Converts each base using [base_to_bit](#base_to_bit) and bitshifts to create a unique key for each kmer.
- Key creation takes `O(1)` time.
- Key insertion/value increment takes `O(1)` time.
- Sliding hash takes `O(n)` time.
- Overall, takes `O(total sequence length)` time.

## index_kmer
```{cpp}
std::unordered_map<uint64_t, std::unordered_set<int>> index_kmer(const std::vector<fq_read*>& reads, size_t k);
```
In linear time, maps all indexes at which a kmer occurs to that kmer. Indexing is done in a similar fashion to counting ([see above](#count_kmer)). Insertion into an `unordered_set` is also `O(1)` time, so the "key insertion" step will take the same amount of time as `count_kmer`'s. Return value structure:
- The `unordered_map` is structured like this: <`key`, `value`> = ['kmer key', 'all indexes where kmer is found'], 
- The `unordered_set` holds all indexes where a kmer is found, where `indexes` refers to a read's index in `vector<fq_read*>& reads`.

## local_align
```{cpp}
alignment local_align(const std::string& ref, const std::string& read);
```
Takes `O(ref size * read size)` space and time to run modified DP subsequence alignment. Parameters for `match`, `mismatch`, and `gap` are defined in [FASTX_ALIGNMENT_MACROS](#FASTX_ALIGNMENT_MACROS). All `malloc` is taken care of in the function.

## cluster_by_kmer
```{cpp}
std::vector<std::unordered_set<int>*> cluster_by_kmer(std::unordered_map<uint64_t, std::unordered_set<int>>& kmer_map, int READS, int THRESH = 1);
```
Clusters reads together based on how many similar kmers they contain. `THRESH` decides the minimum number of reads in common, while `kmer_map` is the output of [index_kmer](#index_kmer). Internal implementation uses [union_find](#union_find). The return format is described below:
- To save space, the return vector fill be sparsely populated if there are very large clusters.
- Clusters are made in such a way that only the root will have a set attached to it. The root is arbitrarily decided, and depends on [union find join](#union_findjoin) order.
- If the returned `vector[i]` has a set attached to it (not `nullptr`), that means that it was the root of a tree. - If `vector[i]` is not `nullptr`, it also means that the read at `reads[i]` is clustered with all `reads[contents of set at vector[i]]`.

## read_sam
```{cpp}
std::vector<sam_read*> read_sam(std::string file_path);
```
Reads all SAM reads from a `.sam` file. **ONLY** parses reads, not SAM headers. See below ([read_sam_headers](#read_sam_headers)) for header parsing.

## read_sam_headers
```{cpp}
std::unordered_map<std::string, std::vector<std::string>> read_sam_headers(std::string file_path);
```
Parses and stores all SAM headers from a `.sam` file. Return format:
- Map: <`key`, `value`> = ['header prefix', 'set of header contents`].
- For example, if a header contains `@SQ ABC`, `@SQ DEF`, and `@MD GHI`, the returned map will contain the following key-value pairs:
  - `{"SQ", {"ABC", "DEF"}}`.
  - `{"MD", {"GHI"}}`.

## sam_read_to_file
```{cpp}
void sam_read_to_file(std::ofstream& out, sam_read& read);
```
Streams the contents of a single SAM read to file. Output is tab-separated on a single line. Multiple tags are allowed, and are tab-separated like all other parameters.

## sam_to_file
```{cpp}
void sam_to_file(sam_container& sam, std::string file_path);
```
Streams all the contents of a [sam_container](#sam_container) to file. Output is described below:
- <`headers`> (in arbitrary order, in this format: `@** *`).
- <`reads`> (in the format described [above](#sam_read_to_file)).

## make_cigar
```{cpp}
std::string make_cigar(alignment& align);
```
Creates a cigar string based on the contents of an [alignment](#alignment) struct. Key:
- `'M'` = match.
- `'X'` = mismatch.
- `'I'` = insertion.
- `'D'` = deletion.

## map_reads_to_ref
```{cpp}
std::vector<sam_read*> map_reads_to_ref(std::string& ref, std::string ref_id, std::vector<fq_read*>& reads, size_t k);
```
Maps FASTQ reads to indices of a reference sequence. Internal implementation uses [local_align](#local_align).

## sam_to_vcf
```{cpp}
void sam_to_vcf(std::string file_path, std::string& ref, std::string ref_id, std::vector<sam_read*>& reads, int CHROMO);
```
Given a reference sequence and a set of SAM reads, generates a `.vcf` file based on differences between reference and reads.

[Back to top](#cpu-core-overview).

