# Reading a PSRDADA ring

`<psrio/formats/psrdada.hpp>` reads live observations from a PSRDADA ring. It is not part of `<psrio/psrio.hpp>` and needs `libpsrdada`, on Linux only.

| Class | Use it when |
|---|---|
| `RingReader` | You want one observation as a normal `BlockSource`, copied into your buffers. |
| `RingStream` | You stay attached over many observations and want each page in place, without a copy. |

## Example

Prints every observation of ring `dada` until Ctrl-C.

```cpp
#include <atomic>
#include <csignal>
#include <cstddef>
#include <cstdio>
#include <optional>
#include <psrio/formats/psrdada.hpp>

namespace {
std::atomic<bool> stop{false};
} // namespace

int main() {
    using namespace psrio::formats::psrdada;
    std::signal(SIGINT, [](int) { stop = true; });

    RingStream ring(0xdada);
    PageLease page;
    while (!stop) {
        // Waits without a timeout; returns kInterrupted on Ctrl-C.
        if (ring.next_observation(std::nullopt, &stop) != WaitStatus::kReady) {
            continue;
        }
        const RingHeader& header = ring.header();
        std::size_t nbytes       = 0;
        while (ring.next_page(page, std::nullopt, &stop) ==
               WaitStatus::kReady) {
            // page.bytes() is ring memory. The writer gets the slot back at
            // the next next_page() or at page.release().
            nbytes += page.bytes().size();
        }
        std::printf("beam %d: %zu bytes\n", header.beam(), nbytes);
    }
}
```

Leave through a stop flag, as above, so that the page in use goes back to the writer. A reader killed while it holds a page (`SIGKILL`, or Ctrl-C without a handler) leaves that ring slot unusable, and the next reader of the same ring can get data that does not belong to its header. Recreate the ring in that case.

## Building

Inside your own CMake project (CPM or `FetchContent`), set `PSRIO_WITH_PSRDADA=ON` before adding `psrio`, then:

```cmake
target_link_libraries(my_target PRIVATE psrio::psrdada)
```

`psrio` uses an installed PSRDADA if it finds one and builds its own copy otherwise.

An installed `psrio` does not carry PSRDADA. `find_package(psrio)` looks for `dada_hdu.h` and `libpsrdada` again, and says so if they are missing. Point it at them with `CMAKE_PREFIX_PATH`, or with `PSRDADA_INCLUDE_DIR` and `PSRDADA_LIBRARY`.
