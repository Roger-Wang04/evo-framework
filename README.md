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
If you want to make a debug build with additional debug information, run
`cmake -B build -DCMAKE_BUILD_TYPE=Debug` instead.

You can aditionally specify a target, e.g. both
```bash
$ cmake --build build -t evo
```
and
```bash
$ cd build
$ make evo
```
will only build the `evo` target, i.e. the main simulation (`build/evo`) binary.
Other targets include `test` for building tests, and `analyse` for building the
`build/analyse` binary. If no target is specified, it will build all targets
by default.  For more information on CMake flags and options, see
[the CMake manual](https://cmake.org/cmake/help/latest/manual/cmake.1.html).

### HPC
If you're building on Cambridge HPC, you should ensure that you're compiling
for the right architecture.
- **icelake:** If you want to run on icelake nodes, either ensure
that you're compiling the code on an icelake login node (i.e. `login-icelake.hpc.cam.ac.uk`),
or pass the correct architecture when running `cmake` as follows:
`cmake -B build -DARCH=icelake-server`.
- **sapphire:** There are no sapphire login nodes yet (as far as I'm aware), so
you should log in to either type of login node and explicitely build with
`cmake -B build -DARCH=sapphirerapids`.

For more information on the Cambridge HPC partitions and the corresponding
CPU architectures, see the [Cambridge HPC docs](https://docs.hpc.cam.ac.uk/hpc/user-guide/performance-tips.html).

## Run Tests
*Note:* tests are only built when doing a debug build, if you wish to do a release
build and also build the tests, run `cmake -B` with `-DBUILD_TEST=true`.

```bash
$ cd build
$ ctest --test-dir tests
```
