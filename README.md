# evo-framework

## Requirements
To build the C++ source code, you need the following software installed:
- A modern C++ compiler with C++20 support such as
    - GCC >=11
    - Clang >=13
- CMake >=3.20

## Building
To create a release build:
```bash
$ cmake -B build
$ cmake --build build
```
Or, alternatively:
```bash
$ mkdir build
$ cd build
$ cmake ..
$ make -j
```

Both options will build the binary `./build/evo`. This will build a release build,
which is the most optimised (use this when running on HPC cluster or measuring performance).
If you want to make a debug build with additional debug information, instead use
`cmake -B build -DCMAKE_BUILD_TYPE=Debug`.

You can aditionally specify a target, e.g. both
```bash
$ cd build
$ make evo
```
and
```bash
$ cmake --build build -t evo
```
will only compile the `evo` target, i.e. the main simulation (`build/evo`) binary.
Other targets include `test` for building tests, and `analyse` for building the
`build/analyse` binary. If no target is specified, it will build all targets
by default.  For more information on CMake flags and options, see
[the CMake manual](https://cmake.org/cmake/help/latest/manual/cmake.1.html).

## Run Tests
*Note:* tests are only built when doing a debug build, if you wish to do a release
build and also build the tests, run `cmake -B` with `-DBUILD_TEST=true`.

```bash
$ cd build
$ ctest --test-dir tests
```
