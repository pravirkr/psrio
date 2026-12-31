# Installation & Building

`psrio` is a header-only C++20 library with an optional `psrio` command-line tool.

## Requirements

- **C++ Standard:** C++20 (`-std=c++20`)
- **Compilers:** GCC 11+ or Clang 15+
- **Build System:** CMake 3.21+
- **Core Dependency:** [fmt](https://github.com/fmtlib/fmt) 12.1+ (header-only), POSIX APIs (`pread`, `<sys/mman.h>`), and POSIX threads (`Threads::Threads`).
  - During a CMake build, `psrio` automatically fetches `fmt 12.1.0` via CPM if `fmt::fmt-header-only` is not already defined.
  - An installed `psrio` package does not ship `fmt` (except when installed alongside the CLI) and looks it up with `find_package(fmt 12.1 CONFIG)`.
- **Optional Dependencies:**
  - **FBH5 (`.h5`):** HDF5 (`-DPSRIO_WITH_HDF5=ON`, fetches HighFive 3.3.0 if needed)
  - **PSRDADA ring reader:** `libpsrdada` + `dada_hdu.h` (`-DPSRIO_WITH_PSRDADA=ON`; fetched from SourceForge when not installed, Linux only)
  - **CLI `dedisperse` command:** OpenMP, FFTW, and `dmt` (fetched automatically unless `-DPSRIO_CLI_WITH_DMT=OFF`)

---

## Using `psrio` in a CMake Project

`psrio` exports the interface target `psrio::psrio`, which propagates include paths, C++20 requirements, and thread flags to your target.

> [!NOTE]
> `PSRIO_BUILD_TESTS`, `PSRIO_BUILD_APPLICATIONS`, and `PSRIO_INSTALL` all default to `OFF` automatically when `psrio` is consumed as a dependency via CPM, `FetchContent`, or `add_subdirectory`.

### Method 1: `CPM.cmake` (Recommended)

```cmake
CPMAddPackage(
  NAME psrio
  GITHUB_REPOSITORY pravirkr/psrio
  GIT_TAG v0.8.0  # Or a specific tag/branch/commit
)

target_link_libraries(my_target PRIVATE psrio::psrio)
```

Define `fmt::fmt-header-only` before adding `psrio` if your project already builds `fmt 12.1+`; otherwise `psrio` fetches its own copy.

### Method 2: CMake `FetchContent`

```cmake
include(FetchContent)

FetchContent_Declare(
  psrio
  GIT_REPOSITORY https://github.com/pravirkr/psrio.git
  GIT_TAG v0.8.0  # Or a specific tag/branch/commit
)

FetchContent_MakeAvailable(psrio)

target_link_libraries(my_target PRIVATE psrio::psrio)
```

### Method 3: `find_package` (Pre-installed)

Install `fmt 12.1+` first, then install `psrio` into the same prefix or any prefix CMake searches:

```bash
cmake -S . -B build \
  -DPSRIO_BUILD_TESTS=OFF \
  -DPSRIO_BUILD_APPLICATIONS=OFF \
  -DCMAKE_INSTALL_PREFIX=/usr/local
sudo cmake --install build
```

Then in your project's `CMakeLists.txt`:

```cmake
find_package(psrio CONFIG REQUIRED)

target_link_libraries(my_target PRIVATE psrio::psrio)
```

### Optional Reader Targets

FBH5 and PSRDADA stay out of `<psrio/psrio.hpp>` unless explicitly enabled:

- `-DPSRIO_WITH_HDF5=ON` — provides target `psrio::fbh5` (`#include <psrio/formats/fbh5.hpp>`).
- `-DPSRIO_WITH_PSRDADA=ON` — provides target `psrio::psrdada` (`#include <psrio/formats/psrdada.hpp>`). See [psrdada.md](psrdada.md).

---

## Installing the `psrio` CLI

Build and install an optimised Release binary (`-march=native` by default):

```bash
git clone https://github.com/pravirkr/psrio.git
cd psrio
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DPSRIO_BUILD_APPLICATIONS=ON \
  -DPSRIO_BUILD_TESTS=OFF \
  -DCMAKE_INSTALL_PREFIX="$HOME/.local"
cmake --build build -j
cmake --install build
```

Ensure `$HOME/.local/bin` is on your `PATH`, then verify with `psrio --help`.

### CMake Options Reference

| Option | Default | Description |
|---|---|---|
| `PSRIO_BUILD_APPLICATIONS` | `ON` (top-level) | Build the `psrio` CLI executable. |
| `PSRIO_BUILD_TESTS` | `ON` (top-level) | Build the Catch2 v3 test suite. |
| `PSRIO_INSTALL` | `ON` (top-level) | Generate CMake install and package export rules. |
| `PSRIO_CLI_CPU_ARCH` | `native` | `-march` target for the CLI. On heterogeneous HPC clusters, set a portable target (e.g. `x86-64-v3` for AVX2) or `""` to avoid illegal-instruction crashes on older nodes. |
| `PSRIO_CLI_WITH_DMT` | `ON` | Build `psrio dedisperse` (fetches `dmt` and requires FFTW). Set `OFF` for a faster, FFTW-free build if you only need `inspect`, `digifil`, `cutout`, `clean`, etc. |
| `PSRIO_DMT_GPU` | `AUTO` | GPU backend for `psrio dedisperse --device` (`AUTO`, `CUDA`, `HIP`, or `OFF`). |
| `DMT_CUDA_ARCHITECTURES` | `native` | Target CUDA compute capability when building on a CPU-only node without a visible GPU (e.g. `89` for L40; `native` falls back to `sm_52`). |
| `PSRIO_WITH_HDF5` | `OFF` | Enable reading `.h5` (FBH5) filterbanks in the library and CLI. |
| `PSRIO_WITH_PSRDADA` | `OFF` | Enable the PSRDADA ring-buffer reader target (`psrio::psrdada`). |
| `CPM_SOURCE_CACHE` | *(env)* | Directory to cache downloaded CPM dependencies for offline/repeated HPC builds. |

---

## Building and Running Tests Locally

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPSRIO_BUILD_TESTS=ON
cmake --build build -j
ctest --test-dir build --output-on-failure
```

To avoid OpenMP oversubscription when running tests in parallel:

```bash
OMP_NUM_THREADS=1 ctest --test-dir build --parallel 4 --output-on-failure
```
