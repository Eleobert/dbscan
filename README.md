# Density-based spatial clustering of applications with noise (DBSCAN)

This is a fast C++ implementation of dbscan clustering algorithm.

Compiling and running the example:

```bash
g++ example.cpp dbscan.cpp -I vendor/ -std=c++20 -o example
./example sample2d.csv 0.2 10 > output.csv
```

<p align="center">
  <img src="plot2.png" />
</p>

Or run with three dimensional data:
```
./example sample3d.csv 1 10 > output.csv
```

<p align="center">
  <img src="plot3.png" />
</p>

## CMake

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Once installed, or when included via `add_subdirectory()` / `FetchContent`:

```cmake
find_package(eleobert-dbscan REQUIRED)
target_link_libraries(my_target PRIVATE eleobert::dbscan)
```

```cpp
#include <eleobert/dbscan.hpp>
```

The package, target and header are all prefixed so that this library can sit
alongside other DBSCAN implementations in the same build tree.
`ELEOBERT_DBSCAN_BUILD_EXAMPLE` and `ELEOBERT_DBSCAN_INSTALL` default to `ON`
only when this is the top-level project.
