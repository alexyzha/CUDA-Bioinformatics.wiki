# GPU Core Overview

This page contains documentation for all of the core GPU module classes/structs/functions/macros/wrappers. Relative to the root directory, all declarations can be found in files ./src/gpu/headers/*.cuh. All definitions can be found in files ./src/gpu/*.cu.

[<-- Back to home.](../wiki)

Jump to:
- [Utility](#Utility)
  - [__max](#__max)
  - [__base_to_bit](#__base_to_bit)
  - [__reverse_to_cigar](#__reverse_to_cigar)
- [Macros/Misc](#MacrosMisc)
- [Classes/Structs](#ClassesStructs)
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

# Classes/Structs

# Functions

# Wrappers