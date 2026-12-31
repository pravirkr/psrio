# Changelog

All notable changes to this project will be documented in this file.

## [0.8.0] - Unreleased

- **PSRDADA `RingStream`**: a reader that stays attached to a ring over many observations and leases its pages without copying.
  - `next_observation()`, `next_page()`, and `finish_observation()` take an optional timeout and stop flag, return on signals, and can be repeated after an interruption.
  - `PageLease` returns a slot to the writer when released or destroyed. `data_slots()` gives the slot addresses for GPU registration and `occupancy()` the ring counters.
  - Works with writers that lock the ring once or for each observation, and with rings that have several readers.
- **PSRDADA `RingHeader`**: parses multi-beam, multi-polarisation headers in `TF`, `TFBP`, `BPFT`, and `BPTF` order. `HeaderDialect` selects standard or CRAFT keyword units.
- **PSRDADA `RingReader`**:
  - `tstart()`, `raj()`, and `dej()` report `MJD_START` (advanced by `OBS_OFFSET`), `RA`, and `DEC` when present.
  - Fixed a new reader getting an old header when the writer had stayed attached. It now continues where the previous reader stopped and skips the rest of a partly read observation.
- **Infinite and NaN header values**:
  - Checks for them now also work when a consumer compiles with `-ffast-math`, which disables `std::isfinite` and `std::isnan`. This includes Clang 23, which also folds plain bit tests.
  - SIGPROC, PRESTO, GUPPI, and DADA headers with an infinite or NaN time, frequency, or DM are now rejected, as PSRFITS and FBH5 already were.
- **Wrong samples or metadata, fixed**:
  - A lazy `FilterbankStream` read from the wrong file after `seek()` to a file boundary, and could loop forever. `skip()` on a lazy `FilterbankStream` or `SearchStream` now reaches files that are not open yet.
  - A lazy `FilterbankStream` returns to its position after a failed read, and `SearchFile` no longer reuses a row that failed to load.
  - `read_bytes()` on a lazy `FilterbankStream` crosses into files that are not open yet; it threw. Seeking a lazy stream closes the files it leaves.
  - A copied `MemoryBlock` pointed into the samples of the original.
  - `foff` of a PSRFITS file with a 32-bit `DAT_FREQ` comes from the whole table, so wide bands with narrow channels are no longer called irregular or given a slightly wrong width. 64-bit tables are read as before.
  - PSRFITS 16-bit samples in a byte column with a transposed `TDIM` are rejected; they were decoded wrongly.
  - Signed 8-bit samples from a `MemoryBlock` keep the signed flag in a SIGPROC header.
  - `Header::nbeams` is filled from a SIGPROC header.
- **SIGPROC read-ahead** starts at the sample asked for. Reading a few samples near the end of a large file, or of a stream, read the whole file first. `FilterbankReader::prefetch_start()` takes a start sample, as `SearchFile` does.
- **SIGPROC file joining** allows for the rounding of `tstart`, about 1 us, so that contiguous files with 1 to 2 us sampling are no longer rejected.
- **`digifil::Source::read_bytes()`** works on a stream of unknown length; it always threw.
- **Damaged files** that crashed, hung, or threw something other than `psrio::Error` now throw `FormatError` or `ValidationError`:
  - DADA files cut short below `FILE_SIZE`, GUPPI and DADA geometry that overflows 64 bits, and numbers outside the range of an integer.
  - SIGPROC time series without `nbits` or with an unsupported one; `Header::from_file` still reads such a header.
  - HDF5 files with damaged internal structures.
  - DADA numbers must be whole words: `NBIT 8.9junk` and `TSAMP 64us` are errors, `NBIT 8.0` and `TSAMP 64 us` are not.
- **Sample time**: `.tim`, `.dat`/`.inf`, GUPPI and DADA readers now throw `FormatError`, and `MemoryBlock` and `MemoryBaseband` throw `ValidationError`, unless the sample time is positive, as the other readers already did. `presto::TimeSeriesReader` throws `IoError` for a `.dat` without its `.inf`. An open reader always has `tsamp() > 0`. The header parsers still return what the file says, and `psrio inspect` shows such a file with a warning.
- **Unknown pointing or period**: a NaN or infinite RA, Dec, azimuth, zenith angle or period counts as missing. `FilterbankHeader` keeps the value.
- **Coordinates and dates** too large to convert give zero or are clamped, instead of undefined results.
- **PRESTO `view_samples()`** rejects a count too large to add to the current sample; it returned a view past the end of the file.
- **Asynchronous writes**: after a failed background write, every later write to that file fails; the writer could hang or end the program.
- **Background reads**: after a failed read-ahead, the next read goes back to the file instead of repeating the old error.

## [0.7.7] - 2026-12-29

- **PSRFITS packed raw reads**:
  - `SearchFile`/`SearchStream::raw_supported()`, `read_raw()`, `raw_layout()`, and `decode_raw()` now support contiguous time-major 1-, 2-, and 4-bit search-mode PSRFITS, with either `TDIM` form: `(NCHAN*NBITS/8, NPOL, NSBLK)` or `(NCHAN, NPOL, NSBLK*NBITS/8)` (e.g. CryoPAF).
  - `RawLayout::zero` carries `|ZERO_OFF|` for calibrated 1- and 4-bit data and `0` for 2-bit data.
  - Exposed `psrio::formats::psrfits::kTwoBit` publicly so downstream decoders share the 2-bit lookup table.
  - Fixed `read_samples()` mixing polarisations and time samples of packed multi-polarisation data with `TDIM = (NCHAN, NPOL, NSBLK*NBITS/8)`; it now reads `[time][pol][chan]` like `read_products()` and `dspsr`.

## [0.7.6] - 2026-12-28

- **CUDA**: the headers compile with nvcc 12.4, which rejects `std::to_array` of a type holding a `std::string_view` and template lambdas without a parameter list.

## [0.7.5] - 2026-12-07

- **PSRFITS raw reads**:
  - `SearchFile`/`SearchStream::read_raw()` copy stored time-major 8 and 16-bit samples, undecoded, into a caller buffer (pinned memory works), with per-row calibration in `RawCalibration`.
  - `raw_supported()` and `raw_layout()` (`RawLayout`) say whether and how a block decodes; other layouts fall back to `read_samples()`.
  - `decode_raw()` is the CPU reference decoder, sharing the per-sample code of `read_samples()`.
  - `SearchStream` checks every file's layout up front (eager) or when `read_raw()` reaches it (lazy), and rolls back on error.
- **PSRFITS I/O**: forward reads take each row's `DAT_WTS`/`DAT_OFFS`/`DAT_SCL` from the read-ahead stream instead of a separate read. Calibrated EDD reads on BeeGFS go from 0.61–0.63 to 0.93–0.95 GB/s on four cores, byte-identical. Fixes `prefetch_start()` discarding read-ahead mid-row.
- **BlockSource**: `target<R>()` returns the wrapped reader (as `std::function::target`) to reach format fast paths such as `SearchStream::read_raw()`.
- **Docs**: `docs/cutout.md` and `docs/installation.md`; shorter `README.md`.

## [0.7.0] - 2026-12-03

- **CLI**: `cutout` writes one burst-centred PSRCHIVE fold-mode archive from search-mode PSRFITS, replacing `dspsr -s -c T -T T -b -D [-K] -scloffs`. Stored data and headers match dspsr byte for byte on Parkes UWL, with and without `-K`. Reads 1, 2, 4, 8, and 16-bit data, stitches frequency sub-bands into one archive, and adds `--cont` and `--max-memory`.
- **digifil and multi-file streams** (HPC scaling):
  - Inputs from globs, `--file-list`, or `@filelist`; `--cont` joins files in the given order and opens them lazily, as dspsr `-cont`.
  - Multi-file streams sort chronologically, open PSRFITS in O(1) per file, and prefetch several files at once; `--io-buffer-mb` sets the I/O budget.
  - `--progress`, atomic `.psrio.part` output, and `--drop-cache` (replaces `PSRIO_DROP_CACHE`).
- **Baseband** (GUPPI RAW streaming):
  - `GuppiReader` streams via `pread` with lazy end-header indexing (at most two open files per band, `drop_cache` on by default, cursor rollback on read error; `view_native()` returns a copy), parses quoted numeric cards (e.g. `DIRECTIO = '1'`), and derives `tstart` from the effective `PKTIDX` packet width (fixing dual-pol VDIF and 2-bit 1SFA).
  - `FrequencyStitch` aligns bands on `PKTIDX` or `tstart`, trims them to their common span, enforces contiguous frequency joins unless `require_contiguous` is off, and supports concurrent band reads via `BasebandOpenOptions::nthreads`.
  - `read_groups(n, VoltageRead, groups)` supports recorded order (`frequency_ascending = false`), preserves the `n`-sample channel stride with a zeroed tail on short reads, and joins `concepts::BasebandReader` alongside `group_nchans()`, `native_block_nsamps()`, `select_channels()`, and `gap_spans()`.
  - `select_channels()` and `BasebandOpenOptions::freq_range_mhz` skip dropped channels and out-of-range bands on disk (DADA slicing not yet supported); `gap_spans()` and stitched `dropped_samples()` report lost-packet gaps clipped to the common span.
- **Library**:
  - `SearchFile`/`SearchStream::read_products()` unpack every stored product as dspsr does.
  - `psrfits/fits_writer.hpp`, `psrfits/archive.hpp` (`write_fold_archive`), `psrfits/extract.hpp` (`fold_window`, `fold_multiband_window`), and `detail/mjd.hpp`.
  - PSRFITS read-ahead starts at the seeked sample instead of the file start.

## [0.6.0] - 2026-11-16

- **Behaviour changes**:
  - `psrio digifil` on PSRFITS applies `DAT_SCL`/`DAT_OFFS`/`ZERO_OFF` only with `--scloffs` and never `DAT_WTS`, as dspsr and `spp_digifil`. Library readers still decode calibrated, weighted Stokes I.
  - `ftop()`/`fbottom()` (SIGPROC and `psrio::Header`) return the band top and bottom whichever way `foff` points; they were swapped for `foff > 0`.
- **I/O**:
  - `FilterbankReader` and `SearchFile` read with `pread` instead of `mmap`, with a 16 MiB-aligned read-ahead thread once reads run forward. A full 3-file Parkes UWL `digifil` goes from 258 s to 31 s and 15.5 GB to 0.6 GB peak RSS, byte-identical to 0.5.0.
  - Internal buffers are bounded (16 MiB staging, 64 MiB read-ahead) and freed when a stream moves past a file. `set_prefetch()`, `release_buffers()`, and `PSRIO_DROP_CACHE=1` / `set_drop_cache()`.
  - `psrio::psrio` links `Threads::Threads`.
- **CLI**:
  - `stats`, `bandpass`, and `clean rfi|zap-channels|zap-times|zerodm`, matching `spp_stats`, `spp_bandpass`, and `spp_clean`. Every `clean` subcommand writes a new file.
  - `header --set key=value [--dry-run]` edits a `.fil` header in place, as `spp_header update`: all or nothing, same header size, values checked as sigpyproc.
  - `digifil`: `--scloffs`, `-P` stored product, `-U`, `-B`, `-d 1`, `--rescale-clip`, optional `-o`. Matches `spp_digifil` byte for byte in a native build.
  - `dedisperse --device cpu|cuda[:N]|hip[:N]` through dmt (`PSRIO_DMT_GPU`; untested on a GPU). `PSRIO_CLI_WITH_DMT=OFF` builds without dmt.
  - `-j,--threads` follows `OMP_NUM_THREADS`; `psrio` runs OpenMP threads with a passive wait policy.

## [0.5.0] - 2026-11-11

- **Search-mode PSRFITS reader (`psrio::formats::psrfits`)**:
  - Header-only `SearchFile` reads uncompressed `SUBINT` binary tables without CFITSIO and streams calibrated float32 Stokes I (`BlockReader`), matching `sigpyproc` / `dspsr` scale, offset, zero-offset, weight, and 2-bit level rules.
  - Supports 1, 2, 4, 8 (signed/unsigned), and 16-bit samples, arbitrary `TDIM` axis permutations, and `1PB`/`1QB`/`1PE`/`1PD` FITS heap columns (`THEAP`).
- **Contiguous multi-file streams**:
  - `FilterbankStream` (SIGPROC `.fil`) and `SearchStream` (search-mode PSRFITS `.sf`/`.fits`/`.sfits`) join time-ordered split observations into a single `BlockReader` after verifying header identity, `sigpyproc` sample-gap tolerance (`1e-8 + 0.1 * tsamp`), and `NSUBOFFS` progression.
  - `psrio::open_block_source` and `psrio::formats::fbh5::open_block_source` open single files or contiguous multi-file spans as a type-erased `BlockSource`.
- **Filterbank and time-series writers**:
  - `FilterbankHeader::to_bytes()` and `write_to()` serialize SIGPROC headers while preserving unknown vendor keys in order and omitting legacy `nsamples`.
  - `FilterbankWriter` streams packed bytes (`write_block`, `write_bytes`) or unpacked samples (`write_samples`) across 1, 2, 4, 8 (signed/unsigned), 16, and 32-bit depths.
  - `SigprocTimeSeriesWriter` (`.tim`), `PrestoTimeSeriesWriter` (`.dat`/`.inf`), and format-dispatching `TimeSeriesWriter` stream single-channel 32-bit float time series and write the final sample count on `close()`.
- **Processing & redigitisation (`scrunch.hpp`, `digifil.hpp`)**:
  - `fscrunch_inplace` and gulp-invariant `TimeScruncher`.
  - `psrio::digifil::Pipeline` and `digifil::run`: port of `dspsr`'s `digifil` / `sigpyproc`'s `spp_digifil` (IF selection, `fscrunch`, `tscrunch`, running or constant rescaling, and 1/2/4/8/16/-32-bit digitisation).
- **CLI application (`PSRIO_BUILD_APPLICATIONS`)**:
  - Unified `psrio` executable (built only when `PSRIO_BUILD_APPLICATIONS=ON`; `psrio::psrio` remains strictly header-only) with subcommands `inspect`, `slice`, `splice`, `decimate`, `convert`, `digifil`, and `dedisperse` (powered by `dmt` `ddmt`, `sdmt`, and `fdmt`).

## [0.4.0] - 2026-11-03

- **Lower compiler floor**: GCC 11+ and Clang 15+ (was GCC 13+ / Clang 18+).
  GCC 11 is the oldest libstdc++ with `std::source_location`, `std::bit_cast`,
  `std::numbers`, and a usable `<ranges>`. Clang 15 is the floor from before
  `std::format` required GCC 13 and Clang 18.
  - Diagnostic and metadata strings use `fmt::format`. `psrio::psrio` links
    `fmt::fmt-header-only`. A build fetches fmt 12.1.0 (hash-pinned) unless that
    target already exists. psrio does not install fmt.
  - An installed package calls `find_dependency(fmt 12.1 CONFIG)`. fmt 12.1 or
    newer must already be on the prefix.
  - A numeric HDF5 `VERSION` is formatted with `{:.6g}`.
  - New option `PSRIO_INSTALL` (default: top-level build only) guards the install rules.
  - CI builds GCC 11 and Clang 15 on Ubuntu 22.04, GCC 13 and Clang 18 on
    Ubuntu 24.04, and a consumer of the installed package.

## [0.3.0] - 2026-10-03

- **Baseband block front**:
  - `psrio::concepts::BasebandReader`, move-only `psrio::BasebandSource`, and `psrio::FrequencyStitch`.
  - Canonical reads are time-major: `[time][antenna][channel][polarization][component]`.
  - `GuppiReader` indexes GUPPI RAW blocks, drops `OVERLAP`, transposes `1SFA` payloads, and unpacks 2, 4,
  8, and 16-bit complex samples. `GuppiReader::open` joins a time sequence and stitches files that differ
  in `OBSFREQ`.
  - `DadaReader` reads header-only DADA files (`NDIM` 1 or 2, `NBIT` 1/2/4/8/16/32/-32) and joins a time
  sequence by `OBS_OFFSET`.
  - `SampleType::kInt16` for signed 16-bit voltages. SIGPROC 16-bit intensity stays `kUInt16`.
  - `read_voltages` exports a dual-polarisation block as `TFPRI` or `FTPRI`, with channel 0 at the lowest
  frequency when asked. `read_block` stays time-major in native channel order.
  - `psrio::BitsInfo` (and `psrio::DigitizationInfo`) `constexpr` class providing standard SIGPROC/PRESTO bit packing factors, byte item sizes, and digitization statistics (min, max, mean, sigma, scale) across 1, 2, 4, 8, 16, and 32 bits.
  - Public `psrio::pack_sub_byte` with both caller-managed span and convenience allocating overloads.
  - In-place packing (`psrio::pack_inplace`) and backwards in-place unpacking (`psrio::unpack_inplace`) with zero memory allocations.

## [0.2.0] - 2026-10-02

- **Intensity block front**:
  - `psrio::concepts::BlockReader` and move-only `psrio::BlockSource` for filterbank-like streams.
  - `read_block` copies packed time samples and may return a short count. `read_bytes` is unchanged and still requires an exact byte count.
  - `skip` moves the sample cursor forward or backward. `read_samples` unpacks into caller storage.
  - Metadata getters: `nchans`, `nifs`, `nbits`, `sample_type`, `bytes_per_sample`, `tsamp`, `tstart`, `fch1`, `foff`, `beam`, `spectra_rate`, `utc_start`, and `has_nsamples`.
  - `MemoryBlock` for an in-memory packed stream. `reverse_channels`, and `astro::mjd_to_time`.

- **GUPPI RAW baseband front** (`psrio::formats::guppi::RawReader`):
  - Parses 80-byte headers, DIRECTIO padding, and payload bytes. It does not model `BlockReader`.

- **Optional readers** (off unless the matching CMake option is on; neither is included by `psrio.hpp`):
  - FBH5 via `PSRIO_WITH_HDF5` and `psrio::fbh5`.
  - PSRDADA via `PSRIO_WITH_PSRDADA` and `psrio::psrdada`. `RingReader` streams one intensity observation from a ring.

## [0.1.0] - 2026-10-01

### Added

- **Core Architecture**:
  - Pure header-only C++20 library architecture with zero compiled binary artifacts.
  - Public umbrella header `<psrio/psrio.hpp>` exposing core types and readers.
  - Generic single-channel streaming reader concept `psrio::concepts::TimeSeriesReader`.
  - Memory-mapped I/O (`mmap`) support with zero-copy views and caller-managed buffer unpacking.

- **SIGPROC Filterbank (`.fil`)**:
  - Binary header parser (`formats::sigproc::FilterbankHeader`) supporting all standard keywords, frequency tables, and vendor extra keys.
  - Chunked streaming reader (`formats::sigproc::FilterbankReader`) supporting 1, 2, 4, 8 (signed/unsigned), 16, and 32-bit samples.
  - Sub-byte bit ordering options: `BitOrder::kLsbFirst` (DSPSR default) and `BitOrder::kMsbFirst` (PRESTO convention).

- **Unified Observational Metadata (`psrio::Header`)**:
  - Flat, idiomatic C++20 struct normalizing physical, timing, celestial, and telescope parameters.
  - Astronomical conversion helpers (MJD to Gregorian date, RA/Dec conversions, duration formatting, frequency center/bandwidth).
  - Factory methods: `Header::from_sigproc`, `Header::from_inffile`, and auto-detecting `Header::from_file`.
  - PRESTO `.inf` exporter: `Header::make_inf`.

- **Single-Channel Time Series (`psrio::timeseries`)**:
  - `psrio::TimeSeriesReader`: Lite streaming reader that parses metadata on construction and unpacks directly into user-provided `std::span<float>` with zero heap allocations.
  - `psrio::TimeSeries`: In-memory 1D container with data span access, metadata inspection, and disk exporters (`to_tim`, `to_dat`).
  - Robust PRESTO `.inf` metadata parser supporting multiple PRESTO tool output dialects.

- **Testing & Quality Assurance**:
  - Comprehensive Catch2 v3 test suite.
  - Real observational test verification using `sigpyproc3` datasets.
  - Unit tests for endian swapping, bit packing/unpacking, sexagesimal coordinate conversion.

- **CMake Packaging & Integration**:
  - Support for `CPM.cmake`, `FetchContent`, and `find_package(psrio CONFIG)`.
  - Automatic `cxx_std_20` requirement propagation to consumer targets.
  - Isolation of Catch2 and tests when included as a subproject (`PSRIO_BUILD_TESTS=OFF`).
