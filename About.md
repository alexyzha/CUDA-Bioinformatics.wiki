# About This Project

## Why?

I decided to write a bioinformatics toolchain because even though I am a Quantitative/Computational Biology major, we don't get to work with that much code in class. The things I've done with code so far have mostly been statistics/data related, and I have a lot more fun coding from the ground up. Additionally, I wanted to get more experience coding in `CUDA`, and algorithms used in bioinformatics are 1. massively parallel and 2. somewhat familiar to me. Finally, I also wanted to gain more experience setting up things like unit/integration tests and CI/CD pipelines. 

## What's in it? 

The code in this repository is written to parse, format/package, and analyze `.fasta`, `.fastq`, and `.sam` files. The regular `C++` code supports all 3 of these files. However, the `CUDA` code only supports operations on `.fastq` file data. However, all of the `CUDA` code is neatly wrapped in `__host__` code wrappers: you don't actually have to process/format data to use the `CUDA` kernels I wrote.

## Misc

I'm especially proud of the solution I came up with for making union find thread safe. It's one of my favorite data structures aside from BIT and Segment trees, and the code for a default maxed-out union find is something that I can write in my sleep.

However, the regular union find join/find algorithms aren't thread-safe. Rerooting and joining by rank without atomics will completely mess up your tree, and path compression without atomics isn't much better. Even though the basic union find algorithms are fairly simple, coming up with a work around for multithreaded union find isn't.

### The solution for joining:
- Assert that the sum of all tree sizes must equal the number of distinct nodes at all times. As in, given the tree size array `h`, `sum(h[0:])` must equal `h.size()`.
  - This means that in a tree, only the root should have a non-zero value: **ONLY** `h[root]` for every disjoint set should be non-zero. All other children in the tree should have `0` size.
- When you join `2` disjoint sets, choose the super root like this:
  - Let `px` be the root of the first query. Let `py` be the root of the second query.
  - If `px == py`, both queries belong to the same tree. Nothing happens.
  - Let `hx` be the size of the tree rooted at `px`. Let `hy` be the size of the tree rooted at `py`.
  - If `px >= py`, make `px` the super root and set `py`'s root to `px`.
  - Otherwise, set `py` as the super root and set `px`'s root to `py`.
- This just sounds like a modified join-by-rank, and it is. You just join by tree size instead. However, in order to make this thread safe, you need to somehow make it so that the tree sizes for each tree don't undergo extraneous additions.
- In order to do this, once you decide the super root, steal the size of the smaller tree using `atomicExch` and hold it in a temp value. The smaller tree's root's size should now be `0`, making it such that other thread accesses won't add tree sizes more than once.
- The size of the smaller tree is then added to the size of the smaller tree's root's parent, which should be the super root (unless some other thread changes it).
  - This sounds confusing, but is essentially just: `h[super root] += h[other root]` and `h[other root] = 0`.
- In cases where the super root's root is updated before its tree size value is updated, the overall tree size will eventually be lazily summed together when a `find` is called.

### The solution for joining (specifically the find function):
- Recursion is very ill advised here, so the classic clean recursive path compression method will not work.
- Writing an iterative function for path compression isn't hard, but you do need to remember to steal all the tree sizes as you iterate down to the root.
- At each node along the path, in addition to performing path compression, you **MUST** `atomicExch` `0` with `h[node]` while keeping a sum of all the `h[nodes]` that have value.
- Once you reach root, add the sum to `h[root]`.

### Caveats:
- Union find does need to be run multiple times for all the trees to be fully formed.
- Suboptimal join order is unavoidable.
- Recommendation for iterations: ~5-10 depending on how sparse edges are.
