# evo-framework

## TODOs
- CLI arguments parsing
- Parameters file config
- 2D tissue phenotypes
- Data persistance (cereal?) (json/bson? https://json.nlohmann.me/features/binary_formats/bson/)
    - Support legacy formats
    - New format (binary or plain text? or both)
- Analysis binary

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
$ cmake --build build -j
```

Both options will build the binary `./build/evo`.

For optimised release builds (use this when running on HPC cluster or measuring performance),
build with `-DCMAKE_BUILD_TYPE=Release` instead. Alternatively, omitting the
`CMAKE_BUILD_TYPE` flag will also do a release build.

*Note:* tests are only built when doing a debug build, if you wish to do a release
build and also build the tests, run `cmake` with `-DBUILD_TEST=true`.

## Run Tests
```bash
$ cd build
$ ctest --test-dir tests
```
