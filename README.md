# evo-framework

## Building
To create a debug build:
```bash
$ mkdir build
$ cd build
$ cmake .. -DCMAKE_BUILD_TYPE=Debug
$ make -j
```
Or, alternatively:
```bash
$ cmake -B build -DCMAKE_BUILD_TYPE=Debug
$ cmake --build build
```

Both options will build the binary `./build/evo`.

For optimised release builds (use this when running on HPC cluster or measuring performance),
build with `-DCMAKE_BUILD_TYPE=Release` instead. Alternatively, omitting the
`CMAKE_BUILD_TYPE` flag will also do a release build.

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
by default.

*Note:* tests are only built when doing a debug build, if you wish to do a release
build and also build the tests, run `cmake` with `-DBUILD_TEST=true`.

## Run Tests
```bash
$ cd build
$ ctest --test-dir tests
```
