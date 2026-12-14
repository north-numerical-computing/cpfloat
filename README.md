[![Version](https://img.shields.io/github/v/tag/north-numerical-computing/cpfloat?label=version)](https://github.com/north-numerical-computing/cpfloat/tags)
[![C tests](https://img.shields.io/github/actions/workflow/status/north-numerical-computing/cpfloat/run_c_tests.yml?branch=main&label=c_tests)](https://github.com/north-numerical-computing/cpfloat/actions/workflows/run_c_tests.yml)
[![Octave tests](https://img.shields.io/github/actions/workflow/status/north-numerical-computing/cpfloat/run_octave_tests.yml?branch=main&label=octave_tests)](https://github.com/north-numerical-computing/cpfloat/actions/workflows/run_c_tests.yml)
[![GitHub](https://img.shields.io/github/license/north-numerical-computing/cpfloat)](LICENSE.md)

# CPFloat: Custom-Precision Floating-point numbers

CPFloat is a C library for simulating low-precision floating-point arithmetics. It provides efficient routines for rounding, performing arithmetic operations, evaluating  mathematical functions, and querying properties of the simulated low-precision format. Internally, numbers are stored in arrays of `float` or `double` values. The low-precision format (target format) follows an extension of the formats defined in the IEEE 754 standard [[5]](#ref5) and is specified by five parameters:
* a positive integer *p*, which represents the number of binary digits of precision;
* an integer *e*<sub>min</sub>, which represents the minimum supported exponent;
* an integer *e*<sub>max</sub>, which represents the maximum supported exponent;
* a Boolean variable σ, set to **true** if subnormal numbers are supported and to **false** otherwise; and
+ a positive real *x*<sub>max</sub>, which represents the largest representable finite number.

Valid choices of *p*, *e*<sub>min</sub>, *e*<sub>max</sub>, and *x*<sub>max</sub> depend on the format in which the converted numbers are to be stored (storage format). x<sub>max</sub> must be a finite number representable with *p* binary digits of precision and exponent e<sub>max</sub>, and the precision of the target format must be strictly smaller than that of the storage format. By default, x<sub>max</sub> = 2<sup>e<sub>max</sub></sup>(2 − 2<sup>1−p</sup>). A more extensive description of the characteristics of the low-precision formats that can be used, together with more details on admissible values for *p*, *e*<sub>min</sub>, *e*<sub>max</sub>, and *σ* can be found in [[1]](#ref1).

# Differences with MATLAB `chop`

The library was originally intended as a faster replacement for the MATLAB function `chop` [[2]](#ref2), which is [available on GitHub](https://github.com/higham/chop). Recent versions of the library have a variety of subtle differences compared with `chop`.
* Since [14 June 2022](https://github.com/higham/chop/commit/1d37238067042416a3554a1f5e6cdd248b613999), `chop` users can specify a function that generates the random numbers used in stochastic rounding. The MEX interface of CPFloat does not offer this capability, as the pseudo-random numbers used are generated in C and not in MATLAB.
* Since v0.6.0, CPFloat users can specify *e*<sub>min</sub> and *e*<sub>max</sub> independently. In earlier versions, users could only specify *e*<sub>max</sub>, while *e*<sub>min</sub> was set to 1 – *e*<sub>max</sub>.
* Since v0.7.0, CPFloat users can specify the largest finite number *x*<sub>max</sub> independently of the precision and exponent range. In earlier versions, *x*<sub>max</sub> was 2<sup>*e*<sub>max</sub></sup>(2 − 2<sup>1−*p*</sup>).
* For the default 8-bit format `E4M3`, *e*<sub>max</sub> = 8 and *e*<sub>min</sub> = –6 since v0.6.0, and *x*<sub>max</sub> = 448 since v0.7.0. This is consistent with the homonymous format in the OCP 8-bit Floating Point Specification (OFP8) [[3]](#ref3). In `chop`, *e*<sub>max</sub> = 7, *e*<sub>min</sub> = –6, and *x*<sub>max</sub> = 480.

The code to reproduce the results of the tests in [[1]](#ref1) is [available on GitHub](https://github.com/north-numerical-computing/cpfloat_experiments).

## Supported formats

The table below reports the default parameters of the predefined floating-point formats supported by CPFloat, together with some useful parameters: the unit roundoff *u* = 2<sup>−*p*</sup>, the smallest positive normal number *x*<sub>min</sub> = 2<sup>*e*<sub>min</sub></sup>, the smallest positive subnormal number *x*<sub>min</sub><sup>(s)</sup> = 2<sup>*e*<sub>min</sub>−*p*+1</sup> (where applicable), and whether infinities are supported by default.
Support for subnormal numbers and infinities can be enabled or disabled
independently for all predefined formats.

| Format | *p* | *e*<sub>min</sub> | *e*<sub>max</sub> | *σ* | *x*<sub>max</sub> | *u* | *x*<sub>min</sub> | *x*<sub>min</sub><sup>(s)</sup> | Infinities |
|:---|---:|---:|---:|:---:|---:|---:|---:|---:|:---:|
| `E4M3` | 4 | −6 | 8 | true | 448 | 2<sup>−4</sup> | 2<sup>−6</sup> | 2<sup>−9</sup> | No |
| `E5M2` | 3 | −14 | 15 | true | 57344 | 2<sup>−3</sup> | 2<sup>−14</sup> | 2<sup>−16</sup> | Yes |
| `binary16` | 11 | −14 | 15 | true | 65504 | 2<sup>−11</sup> | 2<sup>−14</sup> | 2<sup>−24</sup> | Yes |
| `bfloat16` | 8 | −126 | 127 | false | 2<sup>128</sup> − 2<sup>120</sup> | 2<sup>−8</sup> | 2<sup>−126</sup> | — | Yes |
| `TensorFloat-32` | 11 | −126 | 127 | true | 2<sup>128</sup> − 2<sup>117</sup> | 2<sup>−11</sup> | 2<sup>−126</sup> | 2<sup>−136</sup> | Yes |
| `binary32` | 24 | −126 | 127 | true | 2<sup>128</sup> − 2<sup>104</sup> | 2<sup>−24</sup> | 2<sup>−126</sup> | 2<sup>−149</sup> | Yes |
| `binary64` | 53 | −1022 | 1023 | true | 2<sup>1024</sup> − 2<sup>971</sup> | 2<sup>−53</sup> | 2<sup>−1022</sup> | 2<sup>−1074</sup> | Yes |


# Dependencies

The only (optional) dependency of CPFloat is the [C implementation](https://github.com/imneme/pcg-c) of the [PCG Library](https://www.pcg-random.org), which provides a variety of high-quality pseudo-random number generators. For an in-depth discussion of the algorithms underlying the PCG Library, we recommend the [preprint](https://www.pcg-random.org/paper.html) by [Melissa O'Neill](https://www.cs.hmc.edu/~oneill) [[4]](#ref4). If the header file `pcg_variants.h` in `include/pcg-c/include/pcg_variants.h` is not included at compile-time with the `--include` option, then CPFloat relies on the default C pseudo-random number generator.

The PCG Library is free software (see the [Licensing information](#licensing-information) below), and its generators are more efficient, reliable, and flexible than any combination of the functions `srand`, `rand`, and `rand_r` from the C standard library. A warning is issued at compile time if the location of `pcg_variant.h` is not specified correctly.

Compiling the MEX interface requires a reasonably recent version of MATLAB or Octave.

## Developer dependencies

Testing the MEX interface requires the function `float_params`, which is [available on GitHub](https://github.com/higham/float_params). The unit tests for the C implementation in `test/cpfloat_test.ts` require the [check unit testing framework for C](https://libcheck.github.io/check), including the [`checkmk`](https://github.com/libcheck/check/tree/master/checkmk) script, and the [subunit protocol](https://github.com/testing-cabal/subunit).

# Installation

No installation is needed in order to use CPFloat as a header-only library. The shared and static libraries can be built with
```console
make lib
```
If the compilation is successful, the header and library files of CPFloat will be located in the `build/include` and `build/lib` directories, respectively.
By default, `make lib` does not run autotuning.

To rebuild the libraries after running autotuning explicitly, use
```console
make lib-autotuned
```

The library can be installed in `<path>` with
```console
make install --prefix=<path>
```
which copies the header and library files in `<path>/include` and `<path>/lib`, respectively.
The default value of `<path>`, which is used if the `--prefix` option is not supplied, is `/usr/local`.

## MEX interface

The MEX interface can be compiled automatically with either
```console
make mexmat # Compile MEX interface for MATLAB.
```
or
```console
make mexoct # Compile MEX interface for Octave.

```
These two commands compile and autotune the MEX interface in MATLAB and Octave, respectively, by using the functions `mex/cpfloat_compile.m` and `mex/cpfloat_autotune.m`. To use the interface, the `bin/` directory must be in the MATLAB search path.

On a system where `make` is not available, we recommend building the MEX interface by running the script `mex/cpfloat_compile_nomake.m`. The script attempts to compile and autotune the MEX interface using the default C compiler. The following code will download the repository as a ZIP file, inflate it, and try to compile it:

```matlab
zip_url = 'https://codeload.github.com/north-numerical-computing/cpfloat/zip/refs/heads/main';
unzip(zip_url);
movefile('cpfloat-main', 'cpfloat')
cd('cpfloat/mex');
cpfloat_compile_nomake
```

A different compiler can be used by setting the value of the variable `compilerpath` appropriately.
If the chosen compiler does not support OpenMP, only the sequential version of the algorithm will be produced and no autotuning will take place.

On Windows, we have not been able to compile the PCG Library using the C compiler recommended by MATLAB. Therefore, the script uses the pseudo-random number generator in the C standard library by default.

## Autotuning

CPFloat provides a sequential and a parallel implementation of the rounding functions. OpenMP introduces some overhead, and using a single thread is typically faster for arrays with few elements. Therefore, the library provides a facility to switch between the single-threaded and the multi-threaded variants automatically, depending on the size of the input. The threshold is machine-dependent, and the best value for a given system can be found by invoking
```console
make autotune
```
which compiles the file `src/cpfloat_autotune.c`, runs it, and updates the files `src/cpfloat_threshold_binary32.h` and `src/cpfloat_threshold_binary64.h`.

## Documentation

The documentation of CPFloat can be generated with the command
```console
make docs
```
which relies on [Doxygen](https://www.doxygen.nl) to format the Javadoc-style comments in the source files, and on [Sphinx](https://www.sphinx-doc.org), with the [Breathe](https://breathe.readthedocs.io) and [Exhale](https://exhale.readthedocs.io) extensions, to generate the HTML version of the documentation that can be found in the `docs/html/` directory.

# Using CPFloat

CPFloat can be used as a header-only, shared, or static library. Examples for these three scenarios can be found in the `Makefile` (cf. targets `$(BINDIR)cpfloat_test`, `$(BINDIR)libcpfloat_shared_test`, and `$(BINDIR)libcpfloat_static_test`, respectively). Here we provide a brief summary.

* **Header-only library.** The only requirement is that the files in the `src/` directory be in the include path of the compiler. In order to use the PCG Library, one can either:
    - specify the path of the file `pcg_variants.h` using the preprocessor option `--include` (see the variable `CFLAGS` in the `Makefile` for an example); or
    - make sure that `pcg_variants.h` is in the include path and uncomment the preprocessor instruction on line 34 of `src/cpfloat_definitions.h`, that is, `/* #include "pcg_variants.h" */`. In either case, it is necessary link the executable against the `pcg-random` library, which can be obtained by passing the option `-lpcg-random` to the linker. The library `libpcg-random.a` must be in the load path.

* **Shared library.** The five header files in the `build/include` directory must be in the include path of the compiler. The options `-lcpfloat` and `-lm` must be passed to the linker, and the libraries `libcpfloat.so` and `m.so` must be in the load path.

* **Static library.** The static library uses the same five header files as the shared library, which are located in the `build/include` and must be in the include path of the compiler. Executable must be linked with the `-static` and `-lcpfloat` options, and the library file `libcpfloat.a` must be in the load path. Linking against the math library is not needed in this case.

# Code validation

The `test/` directory contains two sets of test, one for the C library and one for the MEX interface. The unit tests for the C implementation require the `check` library, and can be run with
```console
make ctest
```
for the header-only library or with
```console
make libtest
```
for the shared and static libraries. The two commands use the same batch of unit tests, which is generated from the file `test/cpfloat_test.ts` using the `checkmk` script.

The MEX interface can be tested by using either
```console
make mtest # Test MEX interface using MATLAB.
```
or
```console
make otest # Test MEX interface using Octave.
```
These two commands run, in MATLAB and Octave respectively, the function `test/cpfloat_test.m`. This set of tests is based on the MATLAB script `test_chop.m`, [available on GitHub](https://github.com/higham/chop/blob/master/test_chop.m): some changes were necessary in order to make it compatible with Octave.


# References

<a name="ref1">[1]</a> Massimiliano Fasi and Mantas Mikaitis. [CPFloat: A C library for simulating low-precision arithmetic](https://doi.org/10.1145/3585515). ACM Trans. Math. Softw., 49(2), Article No.: 18, June 2023.

<a name="ref2">[2]</a> Nicholas J. Higham and Srikara Pranesh, [Simulating low precision floating-point arithmetic](https://doi.org/10.1137/19M1251308), SIAM J. Sci. Comput., 41, C585-C602, 2019.

<a name="ref3">[3]</a> Stuart Oberman, Pradeep Dubey, Marius Cornea, Andres Rodriguez, Ian Bratt, Richard Grisenthwaite, Andreas Hansson, Norm Jouppi, Chiachen Chou, Gil Tabak, Amber Huffman, Michael Schulte, Ralph Wittig, Stuart Biles, Paulius Micikevicius, Dharmesh Jani, Summer Deng, Ron Diamant, and Wojciech Romaszkan. [OCP 8-bit Floating Point Specification (OFP8)](https://www.opencompute.org/documents/ocp-8-bit-floating-point-specification-ofp8-revision-1-1-final-pdf/), pp. 1–16, Revision 1.1, Open Compute Project, June 2026.

<a name="ref4">[4]</a> Melissa E. O'Neill, [PCG: A family of simple fast space-efficient statistically good algorithms for random number generation](https://www.pcg-random.org/paper.html), Technical report HMC-CS-2014-0905, Harvey Mudd College, Claremont, CA, September 2014.

<a name="ref5">[5]</a> [754-2019 IEEE Standard for Floating-Point Arithmetic](https://doi.org/10.1109/IEEESTD.2019.8766229), pp. 1–84, Institute of Electrical and Electronics Engineers, July 2019. Revision of IEEE Std 754-2008.

# Acknowledgements

The library was written by Massimiliano Fasi and Mantas Mikaitis. We thank Théo Beuzeville, Nicolas Louvet, Theo Mary, Ian McInerney, and Siegfried Rump for reporting bugs and suggesting improvements.

# Licensing information

CPFloat is distributed under the GNU Lesser General Public License, Version 2.1
or later (see [LICENSE.md](LICENSE.md)). Please contact us if you would like to use CPFloat in an open source project distributed under the terms of a license that is incompatible with the GNU LGPL. We might be able to relicense the software for you.

The PCG Library is distributed under the terms of either the [Apache License, Version 2.0](https://raw.githubusercontent.com/imneme/pcg-c/master/LICENSE-APACHE.txt) or the [Expat License](https://raw.githubusercontent.com/imneme/pcg-c/master/LICENSE-MIT.txt), at the option of the user.

The MATLAB function `float_params` is distributed under the terms of the [BSD 2-Clause "Simplified" License](https://raw.githubusercontent.com/higham/float_params/master/license.txt).

The MATLAB function `chop` is distributed under the terms of the [BSD 2-Clause "Simplified" License](https://raw.githubusercontent.com/higham/chop/master/license.txt).
