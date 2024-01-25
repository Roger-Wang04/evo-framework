# evo-framework

## Building
```bash
$ mkdir build
$ cd build
$ cmake ..
$ make
```
Or, alternatively:
```bash
$ cmake -S . -B build
$ cmake --build build
```

## Run Tests
```bash
$ cd build
$ ctest --test-dir tests
```
