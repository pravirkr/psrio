# psrio

A high-performance, header-only C++20 library for reading, parsing, and streaming time-domain radio astronomy data (pulsar baseband, filterbank, and single-channel time series), paired with an optional `psrio` CLI.

`psrio` supports SIGPROC (`.fil`, `.tim`), search-mode PSRFITS (`.sf`, `.fits`), PRESTO (`.dat`, `.inf`), GUPPI RAW (`.raw`), DADA (`.dada`), plus opt-in FBH5 (`.h5`) and PSRDADA ring readers. Intensity formats share one block-streaming front (`BlockSource`); baseband formats share another (`BasebandSource`).

**Documentation:** [Installation & Build Options](docs/installation.md) · [Burst Cutouts (`psrio cutout`)](docs/cutout.md) · [Changelog](CHANGELOG.md)

---

## Key Features

- **Header-Only C++20 (`psrio::psrio`)**: Zero compiled library binaries; `#include <psrio/psrio.hpp>`. Requires GCC 11+ / Clang 15+, CMake 3.21+, pthreads, and header-only [fmt](https://github.com/fmtlib/fmt) 12.1+ (auto-fetched via CPM when absent).
- **Parallel-Filesystem Streaming**: `pread` with background aligned read-ahead keeps memory flat and saturates BeeGFS (~1.1–1.4 GB/s) on large SIGPROC, PSRFITS, and GUPPI sets. Unpacks directly into caller-owned buffers (`std::span<float>`, pinned CUDA host memory, etc.), with OpenMP acceleration when enabled by the consumer.
- **Unified Metadata & Streaming Fronts**: One flat [`psrio::Header`](include/psrio/header.hpp) struct, plus type-erased `BlockSource` (intensity) and `BasebandSource` (voltages) with `seek`, `rewind`, `skip`, and raw/GPU-friendly PSRFITS fast paths (`SearchStream::read_raw()`).
- **In-Memory Processing**: Composable `digifil::Source` and `clean::Source` (`stats`, double-MAD/IQRM RFI masking) stream as `BlockReader`s without writing intermediate filterbanks.
- **Built-In CLI (`psrio`)**: Single binary for `inspect`, `slice`, `splice`, `decimate`, `convert`, `digifil`, `cutout`, `stats`, `bandpass`, `clean`, and `dedisperse`.

---

## Quick Start

### CMake Library (`CPM.cmake`)

```cmake
CPMAddPackage(
  NAME psrio
  GITHUB_REPOSITORY pravirkr/psrio
  GIT_TAG v0.7.5
)

target_link_libraries(my_target PRIVATE psrio::psrio)
```

### Build & Install the CLI

```bash
git clone https://github.com/pravirkr/psrio.git && cd psrio
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPSRIO_BUILD_TESTS=OFF -DCMAKE_INSTALL_PREFIX="$HOME/.local"
cmake --build build -j && cmake --install build
```

See [docs/installation.md](docs/installation.md) for `FetchContent`, `find_package`, optional FBH5/PSRDADA targets, HPC CMake flags (`PSRIO_CLI_CPU_ARCH`, `PSRIO_CLI_WITH_DMT`, `PSRIO_DMT_GPU`), and running the Catch2 test suite.

---

## Library Usage

### Time Series (`TimeSeriesReader` & `TimeSeries`)

```cpp
#include <psrio/timeseries.hpp>
#include <vector>

// Zero-allocation streaming (.tim or .dat/.inf)
psrio::TimeSeriesReader reader("observation.tim");
std::vector<float> chunk(1024);
while (reader.tell() < reader.nsamples()) {
    const auto n = reader.read_samples(1024, chunk);
    // process chunk[0..n)
}

// Or load into memory and export
auto ts = psrio::TimeSeries::from_file("observation.dat");
const auto tim = ts.to_tim("processed.tim");  // returns the written path
const auto dat = ts.to_dat("processed");      // writes processed.dat + processed.inf
```

### Intensity Streaming, RFI Cleaning & In-Memory `digifil`

`open_block_source` opens single or time-contiguous multi-file `.fil` / search-mode PSRFITS inputs as a `BlockSource`. `clean::Source` and `digifil::Source` wrap any `BlockSource` with zero intermediate files:

```cpp
#include <psrio/psrio.hpp>
#include <filesystem>
#include <utility>
#include <vector>

const std::vector<std::filesystem::path> files{"obs_0001.sf", "obs_0002.sf"};
auto input = psrio::open_block_source(files);

// Per-channel stats and double-MAD RFI mask from the first 2^18 samples
const auto stats = psrio::stats::compute(
    input, psrio::stats::ComputeOptions{.nsamps = std::uint64_t{1} << 18U});
auto mask       = psrio::clean::channel_mask(stats, psrio::clean::Method::kMad, 3.0);
const auto fill = static_cast<float>(psrio::clean::fill_value(stats, mask));

input.rewind();
psrio::clean::Source cleaned(
    input, psrio::clean::Steps{.mask = std::move(mask), .fill = fill});
psrio::digifil::Source stream(
    psrio::BlockSource(std::move(cleaned)), psrio::digifil::Config{});

std::vector<std::uint8_t> block(4096 * stream.nchans());
while (stream.read_samples(4096, std::span<std::uint8_t>(block)) > 0) {
    // 8-bit redigitised spectra, descending in frequency; stream.refdm() keeps CHAN_DM
}
```

### Baseband Streaming (`GuppiSet`, `DadaReader`, `BasebandSource`)

`GuppiReader::open` joins time sequences, stitches multi-band sets aligned on `PKTIDX` (trimmed to their common span), supports channel slicing on disk (`freq_range_mhz`), concurrent band reads (`nthreads`), and native-order `FTPRI` group reads (`read_groups`):

```cpp
#include <psrio/psrio.hpp>
#include <complex>
#include <filesystem>
#include <vector>

const std::filesystem::path files[] = {
    "blc00_guppi_obs.0000.raw",
    "blc01_guppi_obs.0000.raw",
};
psrio::GuppiSet guppi = psrio::GuppiReader::open(files);

std::vector<std::complex<float>> spectra(guppi.nchan() * guppi.npol());
guppi.read_samples(1, spectra);

// FTPRI coherent voltages (channel 0 at low frequency edge)
std::vector<std::byte> coherent(guppi.bytes_per_sample() * 1024);
guppi.seek(0);
guppi.read_voltages(1024, {}, coherent);

// Type-erased baseband front (also accepts DadaReader)
psrio::BasebandSource source(psrio::DadaReader("observation.dada"));
auto volts = source.read_samples<std::complex<float>>(1024);
```

---

## The `psrio` CLI

Commands take one or more input paths (shell globs work); multi-file streams join them in chronological order. `digifil` also expands quoted globs (`"/data/obs/*.sf"`), `@filelist.txt`, and `--file-list`. Every command except `inspect` takes `-j` threads.

| Command | Equivalent |
|---|---|
| `inspect` (alias `header`), `header FILE --set k=v` | `spp_header print/get/update` |
| `slice`, `splice`, `decimate`, `convert` | `spp_io extract/splice`, `spp_decimate` |
| `digifil` (`--scloffs`, `-P`, `-U`, `--rescale-clip`, `--progress`, `--io-buffer-mb`) | `spp_digifil`, dspsr `digifil` |
| `cutout` (`--toa`/`-S`, `-T`, `-b`, `-D`, `-K`, `--scloffs`, `--max-memory`) | dspsr `-s -c T -T T -b -D [-K] -scloffs` + multi-band `psradd -R` |
| `stats`, `bandpass` | `spp_stats`, `spp_bandpass` |
| `clean rfi\|zap-channels\|zap-times\|zerodm` | `spp_clean` |
| `dedisperse` (`--device cpu\|cuda[:N]`, requires `dmt`) | `spp_dedisperse` |

### Common CLI Examples

```bash
# Multi-band burst cutout (7 Effelsberg UBB sub-bands -> one PSRCHIVE .ar archive)
psrio -v cutout search{1..7}/obs/*.fits \
  -D 348.82 -K --scloffs -T 1.0 -b 4096 \
  --toa 61264.955979712686 --toa-freq 2976.196289 -j 4 -O burst.ar

# Convert 500+ search-mode PSRFITS files into one filterbank on an HPC node
psrio -v digifil "/data/obs/*.sf" \
  -o /scratch/output.fil -b 8 -t 4 -f 2 -I 10 \
  -j 8 --io-buffer-mb 256 --drop-cache
```

- See **[docs/cutout.md](docs/cutout.md)** for full `cutout` options, `--toa-freq` conventions, multi-band stitching, and PSRCHIVE workflows.
- HPC flags: `--progress auto|bar|log|none` (`auto` is log-friendly when redirected), `--io-buffer-mb` (read-ahead budget, default `128` MiB/file), `--cont` (lazy contiguous multi-file mode), `--drop-cache` (Linux page-cache eviction).

---

## License

`psrio` is licensed under the [MIT License](LICENSE).
