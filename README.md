# evo-framework

## Building
Debug build:
```bash
$ mkdir build
$ cd build
$ cmake .. -DCMAKE_BUILD_TYPE=Debug
$ make
```
Or, alternatively:
```bash
$ cmake -B build -DCMAKE_BUILD_TYPE=Debug
$ cmake --build build
```

Both options will build the binary `./build/evo`.
For optimised release builds, build with `-DCMAKE_BUILD_TYPE=Debug` instead.

## Run Tests
```bash
$ cd build
$ ctest --test-dir tests
```
