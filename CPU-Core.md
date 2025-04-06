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
Returns the sum of all `char` in string `s`. Subtracts `offset` from each instance of addition. For example, the sum of `s = "ABC"` and `offset = [ANY]` is equal to: `(int)'A' - offset + (int)'B' - offset + (int)'C' - offset`.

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

## Classes/Structs

## Functions