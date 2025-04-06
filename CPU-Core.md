# Documentation for CPU Core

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
- [Classes/Structs](#ClassesStructs)
- [Functions](#Functions)

## Utility

### split_by
```{cpp}
std::vector<std::string> split_by(const std::string& s, char c);
```
This function splits an input string by char `c`. For example, with `s = "example-string"` and `c = '-'`, `split-by` returns `{"example", "string"}`.

This function takes `string&` as an input because it rebuilds all split substrings without modifying the original string.

### ltrim
```{cpp}
void ltrim(std::string& s);
```
Removes all leading whitespace from a string in place. For example, with `s = "\t\tstr\n"`, `ltrim` modifies the original string to become `s = "str\n"`.

### rtrim
```{cpp}
void rtrim(std::string& s);
```
Removes all trailing whitespace from a string in place. For example, with `s = "\t\tstr\n"`, `rtrim` modifies the original string to become `s = "\t\tstr"`.

### trim
```{cpp}
void trim(std::string& s);
```
Removes all leading and trailing whitespace from a string in place. For example, with `s = "\t\tstr\n"`, `trim` modifies the original string to become `s = "str"`.

### sum
```{cpp}
int sum(const std::string& s, char offset = PHRED_BEGIN);
```
Returns the sum of all `char` in string `s`. Subtracts `offset` from each instance of addition. For example, the sum of `s = "ABC"` and `offset = [ANY]` is equal to: `(int)'A' - offset + (int)'B' - offset + (int)'C' - offset`. `offset`'s default value is `PHRED_BEGIN`, defined in [PHRED_COMMON](#PHRED_COMMON).

### base_to_bit
```{cpp}
char base_to_bit(char base);
```
If `base == 'A', 'C', 'G', or 'T'`, returns a 2-bit bitmask. Otherwise, returns `0x80`. Used to encode nucleotides in kmer hashing. Key: `{'A', 0b00}`, `{'C', 0b01}`, `{'G', 0b10}`, `{'T', 0b11}`, `{OTHER, 0x80}`.

### meow
```{cpp}
template<typename C>
std::string meow(C num);
```
Returns a string version of `num`'s bitwise representation, where `num` can be any type of `int`. Used in error outputs for unit/integration tests.

## Macros/Misc

### ANSI_ESC_COMMON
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

### PHRED_COMMON
```{cpp}
#define PHRED_BEGIN '!'
#define PHRED_BEGIN_INT 33
```

## Classes/Structs

## Functions