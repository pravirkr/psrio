#pragma once

/// Baseband block front. Intensity readers stay on `BlockSource`.
/// GUPPI RAW and DADA model `concepts::BasebandReader` and can be stored in
/// `BasebandSource`. `FrequencyStitch` presents several bands as one channel
/// axis.

#include "psrio/common/types.hpp"
#include "psrio/detail/baseband_layout.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/detail/finite.hpp"
#include "psrio/detail/skip.hpp"
#include "psrio/header.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <exception>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

namespace psrio {

enum class BasebandFormat : std::uint8_t { kGuppiRaw, kDada, kMemory };

/// On-disk axis order. Readers present canonical time-major samples.
enum class BasebandOrder : std::uint8_t { kTimeMajor, kChannelMajor };

/// Axis order for a dual-polarisation export. Outermost axis first.
enum class VoltageOrder : std::uint8_t {
    kTimeMajor, ///< `[time][channel][pol][real, imag]` (`TFPRI`)
    kFreqMajor, ///< `[channel][time][pol][real, imag]` (`FTPRI`)
};

/// How `read_voltages` and `read_groups` lay out one block.
struct VoltageRead {
    VoltageOrder order{VoltageOrder::kFreqMajor};
    /// true: channel 0 is the lowest frequency, so a negative `foff` reverses
    /// each band and the band order. false: the recorded channel and band
    /// order is kept (channel 0 at `fch1`), which needs no reordering.
    bool frequency_ascending{true};
};

/// Samples `[start, start + count)` of a stream.
struct SampleSpan {
    std::uint64_t start{0};
    std::uint64_t count{0};

    bool operator==(const SampleSpan&) const = default;
};

/**
 * @brief Flat metadata for one baseband voltage stream.
 *
 * This is not `psrio::Header` and it is not an intensity block. Format cards
 * that do not have a field are kept in `extra`.
 */
struct BasebandHeader {
    BasebandFormat format{BasebandFormat::kMemory};
    BasebandOrder order{BasebandOrder::kTimeMajor};
    std::uint64_t npol{1};
    std::uint64_t nchan{1};
    std::uint64_t nants{1};
    int nbit{8};
    int ndim{2};
    bool samples_signed{true};
    bool msb_first{false};
    double tsamp{0.0};
    double tstart{0.0};
    std::time_t utc_start{0};
    double fch1{0.0};
    double foff{0.0};
    double center_frequency{0.0};
    double bandwidth{0.0};
    std::string source{"Unknown"};
    std::string telescope{"Unknown"};
    std::string backend;
    std::string filename;
    std::uint64_t overlap{0};
    std::uint64_t nsamples{0};
    bool has_nsamples{false};
    std::vector<ExtraKey> extra;

    /// One time sample: every antenna, channel, polarization, and component.
    [[nodiscard]] std::uint64_t bytes_per_sample() const {
        detail::BasebandLayout layout;
        layout.nants = nants;
        layout.nchan = nchan;
        layout.npol  = npol;
        layout.nbit  = nbit;
        layout.ndim  = ndim;
        return detail::sample_stride(layout);
    }

    /// Complex or real values in one time sample (`nants * nchan * npol`).
    [[nodiscard]] std::uint64_t values_per_sample() const {
        return detail::geometry_values(nants, nchan, npol);
    }

    [[nodiscard]] SampleType sample_type() const {
        if (nbit < 0) {
            return SampleType::kFloat32;
        }
        switch (nbit) {
        case 1:
            return SampleType::kUInt1;
        case 2:
            return SampleType::kUInt2;
        case 4:
            return SampleType::kUInt4;
        case 8:
            return samples_signed ? SampleType::kInt8 : SampleType::kUInt8;
        case 16:
            return samples_signed ? SampleType::kInt16 : SampleType::kUInt16;
        case 32:
            return SampleType::kUInt32;
        default:
            throw ValidationError("psrio: baseband bit depth is not supported");
        }
    }

    [[nodiscard]] double tobs() const noexcept {
        return static_cast<double>(nsamples) * tsamp;
    }
};

namespace concepts {

/**
 * @brief Packed baseband stream read one block of time samples at a time.
 *
 * The sample cursor counts time. `read_block` copies canonical packed bytes:
 * `[time][antenna][channel][polarization][component]`. `read_samples` unpacks
 * that same layout. A complex stream rejects a real destination.
 *
 * `read_groups` fills one buffer per frequency group (one per stitched band,
 * in the order `group_nchans` reports) without joining them. Each buffer
 * must hold at least `nsamps * group_bytes_per_sample` bytes; only that
 * prefix is written. In `FTPRI` order each channel spans `nsamps` samples.
 * On a short read at the end of the stream, samples `[got, nsamps)` of every
 * channel are zero. `native_block_nsamps` is the recorded block length in
 * samples (0 for a continuous stream). `select_channels(begin, end)` keeps
 * channels `[begin, end)` in recorded order and resets the cursor.
 * `gap_spans(start, count)` lists the samples in `[start, start + count)` that
 * the reader zero-fills because the recorder lost them, sorted and disjoint.
 * An open reader has a finite `tsamp() > 0`; opening a file without one throws.
 */
template <typename R>
concept BasebandReader = requires(R& reader,
                                  const R& reader_const,
                                  std::uint64_t count,
                                  std::int64_t delta,
                                  std::span<std::byte> bytes,
                                  std::span<float> floats,
                                  std::span<std::int8_t> i8s,
                                  std::span<std::int16_t> i16s,
                                  std::span<std::complex<float>> cfloats,
                                  std::span<std::complex<std::int8_t>> ci8s,
                                  std::span<std::complex<std::int16_t>> ci16s,
                                  std::span<std::span<std::byte>> groups) {
    { reader_const.header() } -> std::same_as<const BasebandHeader&>;
    { reader_const.npol() } -> std::same_as<std::uint64_t>;
    { reader_const.nchan() } -> std::same_as<std::uint64_t>;
    { reader_const.nants() } -> std::same_as<std::uint64_t>;
    { reader_const.nbit() } -> std::same_as<int>;
    { reader_const.ndim() } -> std::same_as<int>;
    { reader_const.sample_type() } -> std::same_as<SampleType>;
    { reader_const.samples_signed() } -> std::same_as<bool>;
    { reader_const.msb_first() } -> std::same_as<bool>;
    { reader_const.bytes_per_sample() } -> std::same_as<std::uint64_t>;
    { reader_const.nsamples() } -> std::same_as<std::uint64_t>;
    { reader_const.has_nsamples() } -> std::same_as<bool>;
    { reader_const.tsamp() } -> std::same_as<double>;
    { reader_const.tstart() } -> std::same_as<double>;
    { reader_const.utc_start() } -> std::same_as<std::time_t>;
    { reader_const.fch1() } -> std::same_as<double>;
    { reader_const.foff() } -> std::same_as<double>;
    { reader_const.bandwidth() } -> std::same_as<double>;
    { reader_const.center_frequency() } -> std::same_as<double>;
    { reader_const.source_name() } -> std::convertible_to<std::string_view>;
    { reader_const.telescope() } -> std::convertible_to<std::string_view>;
    { reader_const.tell() } -> std::same_as<std::uint64_t>;
    { reader.seek(count) };
    { reader.rewind() };
    { reader.skip(delta) };
    { reader.read_block(count, bytes) } -> std::same_as<std::uint64_t>;
    { reader.read_bytes(count, bytes) } -> std::same_as<std::uint64_t>;
    {
        reader.read_voltages(count, VoltageRead{}, bytes)
    } -> std::same_as<std::uint64_t>;
    { reader.read_samples(count, floats) } -> std::same_as<std::uint64_t>;
    { reader.read_samples(count, i8s) } -> std::same_as<std::uint64_t>;
    { reader.read_samples(count, i16s) } -> std::same_as<std::uint64_t>;
    { reader.read_samples(count, cfloats) } -> std::same_as<std::uint64_t>;
    { reader.read_samples(count, ci8s) } -> std::same_as<std::uint64_t>;
    { reader.read_samples(count, ci16s) } -> std::same_as<std::uint64_t>;
    { reader_const.num_groups() } -> std::same_as<std::size_t>;
    {
        reader_const.group_nchans(VoltageRead{})
    } -> std::same_as<std::vector<std::uint64_t>>;
    { reader_const.native_block_nsamps() } -> std::same_as<std::uint64_t>;
    { reader.read_native(count, bytes) } -> std::same_as<std::uint64_t>;
    {
        reader.read_groups(count, VoltageRead{}, groups)
    } -> std::same_as<std::uint64_t>;
    { reader.read_groups(count, groups) } -> std::same_as<std::uint64_t>;
    {
        reader.read_groups(count, VoltageRead{})
    } -> std::same_as<std::vector<std::vector<std::byte>>>;
    { reader_const.dropped_packets() } -> std::same_as<std::uint64_t>;
    { reader_const.dropped_samples() } -> std::same_as<std::uint64_t>;
    { reader.select_channels(count, count) };
    {
        reader_const.gap_spans(count, count)
    } -> std::same_as<std::vector<SampleSpan>>;
};

} // namespace concepts

template <typename T> inline constexpr bool kIsBasebandComplex = false;

template <typename T>
inline constexpr bool kIsBasebandComplex<std::complex<T>> = true;

namespace detail {

inline void require_block(std::uint64_t count,
                          std::span<const std::byte> dest,
                          std::uint64_t stride) {
    if (count > 0U &&
        stride > (std::numeric_limits<std::uint64_t>::max() / count)) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    if (dest.size() != count * stride) {
        throw ValidationError(
            "psrio: destination size does not match requested samples");
    }
}

template <typename T>
void require_values(std::uint64_t count,
                    std::span<const T> dest,
                    const BasebandHeader& header) {
    const auto values = header.values_per_sample();
    if (count > 0U &&
        values > (std::numeric_limits<std::uint64_t>::max() / count)) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    if (dest.size() != count * values) {
        throw ValidationError(
            "psrio: destination size does not match requested samples");
    }
    if (header.ndim == 2 && !kIsBasebandComplex<T>) {
        throw ValidationError(
            "psrio: complex baseband samples need a complex destination");
    }
    if (header.ndim == 1 && kIsBasebandComplex<T>) {
        throw ValidationError(
            "psrio: real baseband samples need a real destination");
    }
}

inline void require_dual_pol_bytes(std::uint64_t nsamps,
                                   std::span<const std::byte> dest,
                                   const BasebandHeader& header,
                                   std::uint64_t stride) {
    if (header.nants != 1U || header.npol != 2U || header.ndim != 2 ||
        (header.nbit != 2 && header.nbit != 4 && header.nbit != 8)) {
        throw ValidationError(
            "psrio: voltage export needs one antenna, two polarisations, "
            "and 2-, 4-, or 8-bit complex samples");
    }
    require_block(nsamps, dest, stride);
}

/// Sort spans and join the ones that overlap or touch.
inline std::vector<SampleSpan> merge_spans(std::vector<SampleSpan> spans) {
    std::ranges::sort(spans, {}, &SampleSpan::start);
    std::vector<SampleSpan> out;
    for (const auto& span : spans) {
        if (span.count == 0U) {
            continue;
        }
        if (!out.empty() && span.start <= out.back().start + out.back().count) {
            const auto end   = std::max(out.back().start + out.back().count,
                                        span.start + span.count);
            out.back().count = end - out.back().start;
        } else {
            out.push_back(span);
        }
    }
    return out;
}

/// The first `nsamps * stride` bytes of a group buffer, which must fit.
inline std::span<std::byte> group_dest(std::span<std::byte> dest,
                                       std::uint64_t nsamps,
                                       std::uint64_t stride) {
    if (nsamps > 0U &&
        stride > (std::numeric_limits<std::uint64_t>::max() / nsamps)) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    const auto needed = nsamps * stride;
    if (dest.size() < needed) {
        throw ValidationError("psrio: dest_groups buffer is too small");
    }
    return dest.first(static_cast<std::size_t>(needed));
}

/// Zeroes samples `[got, nsamps)` of every channel of a voltage block holding
/// `slot` bytes per channel and sample.
inline void zero_voltage_tail(std::span<std::byte> dest,
                              std::uint64_t nchan,
                              std::uint64_t nsamps,
                              std::uint64_t got,
                              std::uint64_t slot,
                              bool freq_major) {
    if (got >= nsamps || nchan == 0U || slot == 0U) {
        return;
    }
    if (!freq_major) {
        const auto from = static_cast<std::size_t>(got * nchan * slot);
        std::memset(dest.data() + from, 0, dest.size() - from);
        return;
    }
    for (std::uint64_t channel = 0; channel < nchan; ++channel) {
        std::memset(dest.data() + static_cast<std::size_t>(
                                      ((channel * nsamps) + got) * slot),
                    0, static_cast<std::size_t>((nsamps - got) * slot));
    }
}

/// Copies a `got`-sample voltage block into one laid out for `nsamps`
/// samples, zeroing the rest.
inline void spread_voltage_block(std::span<const std::byte> packed,
                                 std::span<std::byte> dest,
                                 std::uint64_t nchan,
                                 std::uint64_t got,
                                 std::uint64_t nsamps,
                                 std::uint64_t slot,
                                 bool freq_major) {
    if (!freq_major) {
        std::memcpy(dest.data(), packed.data(),
                    static_cast<std::size_t>(got * nchan * slot));
    } else {
        for (std::uint64_t channel = 0; channel < nchan; ++channel) {
            std::memcpy(
                dest.data() + static_cast<std::size_t>(channel * nsamps * slot),
                packed.data() + static_cast<std::size_t>(channel * got * slot),
                static_cast<std::size_t>(got * slot));
        }
    }
    zero_voltage_tail(dest, nchan, nsamps, got, slot, freq_major);
}

} // namespace detail

/// Canonical packed voltages held in memory.
class MemoryBaseband {
public:
    MemoryBaseband(BasebandHeader header, std::vector<std::byte> samples)
        : m_header(std::move(header)),
          m_owned(std::move(samples)) {
        m_bytes = m_owned;
        init();
    }

    template <typename Span>
        requires(!std::same_as<std::remove_cvref_t<Span>,
                               std::vector<std::byte>>) &&
                    std::convertible_to<Span, std::span<const std::byte>>
    MemoryBaseband(BasebandHeader header, Span samples)
        : m_header(std::move(header)),
          m_bytes(samples) {
        init();
    }

    MemoryBaseband(const MemoryBaseband&)                = delete;
    MemoryBaseband& operator=(const MemoryBaseband&)     = delete;
    MemoryBaseband(MemoryBaseband&&) noexcept            = default;
    MemoryBaseband& operator=(MemoryBaseband&&) noexcept = default;
    ~MemoryBaseband()                                    = default;

    [[nodiscard]] const BasebandHeader& header() const noexcept {
        return m_header;
    }
    [[nodiscard]] std::uint64_t npol() const noexcept { return m_header.npol; }
    [[nodiscard]] std::uint64_t nchan() const noexcept {
        return m_header.nchan;
    }
    [[nodiscard]] std::uint64_t nants() const noexcept {
        return m_header.nants;
    }
    [[nodiscard]] int nbit() const noexcept { return m_header.nbit; }
    [[nodiscard]] int ndim() const noexcept { return m_header.ndim; }
    [[nodiscard]] SampleType sample_type() const {
        return m_header.sample_type();
    }
    [[nodiscard]] bool samples_signed() const noexcept {
        return m_header.samples_signed;
    }
    [[nodiscard]] bool msb_first() const noexcept { return m_header.msb_first; }
    void set_msb_first(bool msb) noexcept { m_header.msb_first = msb; }
    [[nodiscard]] std::uint64_t bytes_per_sample() const noexcept {
        return m_stride;
    }
    [[nodiscard]] std::uint64_t nsamples() const noexcept {
        return m_header.nsamples;
    }
    [[nodiscard]] bool has_nsamples() const noexcept {
        return m_header.has_nsamples;
    }
    [[nodiscard]] double tsamp() const noexcept { return m_header.tsamp; }
    [[nodiscard]] double tstart() const noexcept { return m_header.tstart; }
    [[nodiscard]] std::time_t utc_start() const noexcept {
        return m_header.utc_start;
    }
    [[nodiscard]] double fch1() const noexcept { return m_header.fch1; }
    [[nodiscard]] double foff() const noexcept { return m_header.foff; }
    [[nodiscard]] double bandwidth() const noexcept {
        return m_header.bandwidth;
    }
    [[nodiscard]] double center_frequency() const noexcept {
        return m_header.center_frequency;
    }
    [[nodiscard]] std::string_view source_name() const noexcept {
        return m_header.source;
    }
    [[nodiscard]] std::string_view telescope() const noexcept {
        return m_header.telescope;
    }
    [[nodiscard]] std::uint64_t tell() const noexcept { return m_sample; }

    void seek(std::uint64_t sample) {
        if (!m_header.has_nsamples) {
            throw ValidationError("psrio: baseband length is not known");
        }
        if (sample > m_header.nsamples) {
            throw ValidationError("psrio: seek is past the readable samples");
        }
        m_sample = sample;
    }

    void rewind() { seek(0); }

    void skip(std::int64_t delta) {
        if (!m_header.has_nsamples) {
            throw ValidationError("psrio: baseband length is not known");
        }
        m_sample = detail::apply_skip(m_sample, delta, m_header.nsamples);
    }

    std::uint64_t read_block(std::uint64_t count, std::span<std::byte> dest) {
        detail::require_block(count, dest, m_stride);
        const auto take = std::min(count, available());
        if (take == 0U) {
            return 0U;
        }
        std::memcpy(dest.data(),
                    m_bytes.data() +
                        static_cast<std::size_t>(m_sample * m_stride),
                    static_cast<std::size_t>(take * m_stride));
        m_sample += take;
        return take;
    }

    std::uint64_t read_bytes(std::uint64_t nbytes, std::span<std::byte> dest) {
        if (dest.size() != nbytes) {
            throw ValidationError(
                "psrio: destination size does not match requested bytes");
        }
        if (m_stride == 0U || nbytes % m_stride != 0U) {
            throw ValidationError(
                "psrio: byte request must be a multiple of the sample stride");
        }
        return read_block(nbytes / m_stride, dest) * m_stride;
    }

    template <typename T>
    std::uint64_t read_samples(std::uint64_t count, std::span<T> dest) {
        detail::require_values(count, std::span<const T>(dest), m_header);
        const auto take = std::min(count, available());
        if (take == 0U) {
            return 0U;
        }
        const auto packed =
            m_bytes.subspan(static_cast<std::size_t>(m_sample * m_stride),
                            static_cast<std::size_t>(take * m_stride));
        const auto values      = take * m_header.values_per_sample();
        auto geometry          = layout();
        geometry.channel_major = false;
        geometry.pol_major     = false;
        if constexpr (kIsBasebandComplex<T>) {
            detail::unpack_complex(
                packed, dest.first(static_cast<std::size_t>(values)), geometry);
        } else {
            detail::unpack_components(
                packed, dest.first(static_cast<std::size_t>(values)), geometry);
        }
        m_sample += take;
        return take;
    }

    template <typename T>
    [[nodiscard]] std::vector<T> read_samples(std::uint64_t count) {
        const auto values = count * m_header.values_per_sample();
        std::vector<T> out(static_cast<std::size_t>(values));
        const auto actual = read_samples(count, std::span<T>(out));
        out.resize(
            static_cast<std::size_t>(actual * m_header.values_per_sample()));
        return out;
    }

    std::uint64_t read_voltages(std::uint64_t nsamps,
                                VoltageRead how,
                                std::span<std::byte> dest) {
        detail::require_dual_pol_bytes(nsamps, dest, m_header, m_stride);
        const auto take = std::min(nsamps, available());
        if (take == 0U) {
            return 0U;
        }
        const auto needed = static_cast<std::size_t>(take * m_stride);
        if (m_scratch_bytes.size() < needed) {
            m_scratch_bytes.resize(needed);
        }
        const std::span<std::byte> native(m_scratch_bytes.data(), needed);
        const auto got = read_block(take, native);
        detail::arrange_dual_pol(
            native.first(static_cast<std::size_t>(got * m_stride)), got, nsamps,
            m_header.nchan, m_header.nbit,
            how.frequency_ascending && m_header.foff < 0.0,
            how.order == VoltageOrder::kFreqMajor, dest);
        return got;
    }

    [[nodiscard]] static std::size_t num_groups() noexcept { return 1; }

    /// Keep channels `[begin, end)`. The samples are copied once into a
    /// buffer this reader owns. Resets the cursor.
    void select_channels(std::uint64_t begin, std::uint64_t end) {
        if (begin >= end || end > m_header.nchan) {
            throw ValidationError("psrio: channel selection is out of range");
        }
        const auto per_channel_bits =
            m_header.npol * static_cast<std::uint64_t>(m_header.ndim) *
            static_cast<std::uint64_t>(detail::component_bits(m_header.nbit));
        if (per_channel_bits % 8U != 0U) {
            throw ValidationError("psrio: channel selection needs whole bytes "
                                  "per channel");
        }
        const auto channel_bytes = per_channel_bits / 8U;
        const auto antenna_bytes = m_header.nchan * channel_bytes;
        const auto keep_bytes    = (end - begin) * channel_bytes;
        const auto rows          = m_header.nsamples * m_header.nants;
        std::vector<std::byte> kept(
            static_cast<std::size_t>(rows * keep_bytes));
        for (std::uint64_t row = 0; row < rows; ++row) {
            std::memcpy(kept.data() +
                            static_cast<std::size_t>(row * keep_bytes),
                        m_bytes.data() +
                            static_cast<std::size_t>((row * antenna_bytes) +
                                                     (begin * channel_bytes)),
                        static_cast<std::size_t>(keep_bytes));
        }
        m_header.fch1 += static_cast<double>(begin) * m_header.foff;
        m_header.nchan = end - begin;
        m_header.bandwidth =
            std::abs(m_header.foff) * static_cast<double>(m_header.nchan);
        m_header.center_frequency =
            m_header.fch1 +
            (m_header.foff * (static_cast<double>(m_header.nchan) - 1.0) / 2.0);
        m_owned  = std::move(kept);
        m_bytes  = m_owned;
        m_sample = 0;
        init();
    }

    [[nodiscard]] std::vector<std::uint64_t>
    group_nchans(VoltageRead /*how*/ = {}) const {
        return {m_header.nchan};
    }

    [[nodiscard]] static std::uint64_t native_block_nsamps() noexcept {
        return 0;
    }

    std::uint64_t read_native(std::uint64_t count, std::span<std::byte> dest) {
        return read_block(count, dest);
    }

    std::uint64_t read_groups(std::uint64_t nsamps,
                              VoltageRead how,
                              std::span<std::span<std::byte>> dest_groups) {
        if (dest_groups.size() != 1U) {
            throw ValidationError(
                "psrio: dest_groups size must match num_groups()");
        }
        const auto dest = detail::group_dest(dest_groups[0], nsamps, m_stride);
        const auto got  = read_voltages(nsamps, how, dest);
        detail::zero_voltage_tail(dest, m_header.nchan, nsamps, got,
                                  static_cast<std::uint64_t>(m_header.nbit) *
                                      4U / 8U,
                                  how.order == VoltageOrder::kFreqMajor);
        return got;
    }

    std::uint64_t read_groups(std::uint64_t nsamps,
                              std::span<std::span<std::byte>> dest_groups) {
        return read_groups(nsamps, VoltageRead{}, dest_groups);
    }

    [[nodiscard]] std::vector<std::vector<std::byte>>
    read_groups(std::uint64_t nsamps, VoltageRead how = {}) {
        std::vector<std::vector<std::byte>> buffers(1);
        buffers[0].resize(static_cast<std::size_t>(nsamps * m_stride));
        std::array<std::span<std::byte>, 1> group_array{buffers[0]};
        const std::span<std::span<std::byte>> spans(group_array.data(), 1);
        read_groups(nsamps, how, spans);
        return buffers;
    }

    [[nodiscard]] static std::vector<SampleSpan>
    gap_spans(std::uint64_t /*start*/, std::uint64_t /*count*/) {
        return {};
    }

    [[nodiscard]] static std::uint64_t dropped_packets() noexcept { return 0; }
    [[nodiscard]] static std::uint64_t dropped_samples() noexcept { return 0; }

private:
    [[nodiscard]] std::uint64_t available() const {
        if (!m_header.has_nsamples) {
            throw ValidationError("psrio: baseband length is not known");
        }
        if (m_sample > m_header.nsamples) {
            throw ValidationError(
                "psrio: reader cursor is past the readable samples");
        }
        return m_header.nsamples - m_sample;
    }

    [[nodiscard]] detail::BasebandLayout layout() const {
        detail::BasebandLayout out;
        out.nants          = m_header.nants;
        out.nchan          = m_header.nchan;
        out.npol           = m_header.npol;
        out.nbit           = m_header.nbit;
        out.ndim           = m_header.ndim;
        out.samples_signed = m_header.samples_signed;
        out.msb_first      = m_header.msb_first;
        out.channel_major  = m_header.order == BasebandOrder::kChannelMajor;
        return out;
    }

    void init() {
        if (!detail::is_finite(m_header.tsamp) || m_header.tsamp <= 0.0) {
            throw ValidationError(
                "psrio: memory baseband tsamp must be positive");
        }
        m_header.order        = BasebandOrder::kTimeMajor;
        m_header.has_nsamples = true;
        m_stride              = m_header.bytes_per_sample();
        if (m_stride == 0U ||
            m_bytes.size() % static_cast<std::size_t>(m_stride) != 0U) {
            throw ValidationError("psrio: memory baseband length is not a "
                                  "whole number of samples");
        }
        m_header.nsamples = m_bytes.size() / static_cast<std::size_t>(m_stride);
    }

    BasebandHeader m_header;
    std::uint64_t m_sample{0};
    std::uint64_t m_stride{0};
    mutable std::vector<std::byte> m_scratch_bytes;
    std::vector<std::byte> m_owned;
    std::span<const std::byte> m_bytes;
};

class BasebandSource {
public:
    template <concepts::BasebandReader R>
        requires(!std::same_as<std::remove_cvref_t<R>, BasebandSource>)
    explicit BasebandSource(R reader)
        : m_impl(std::make_unique<Model<R>>(std::move(reader))) {}

    BasebandSource(const BasebandSource&)                = delete;
    BasebandSource& operator=(const BasebandSource&)     = delete;
    BasebandSource(BasebandSource&&) noexcept            = default;
    BasebandSource& operator=(BasebandSource&&) noexcept = default;
    ~BasebandSource()                                    = default;

    [[nodiscard]] const BasebandHeader& header() const {
        return impl().header();
    }
    [[nodiscard]] std::uint64_t npol() const { return impl().npol(); }
    [[nodiscard]] std::uint64_t nchan() const { return impl().nchan(); }
    [[nodiscard]] std::uint64_t nants() const { return impl().nants(); }
    [[nodiscard]] int nbit() const { return impl().nbit(); }
    [[nodiscard]] int ndim() const { return impl().ndim(); }
    [[nodiscard]] SampleType sample_type() const {
        return impl().sample_type();
    }
    [[nodiscard]] bool samples_signed() const {
        return impl().samples_signed();
    }
    [[nodiscard]] bool msb_first() const { return impl().msb_first(); }
    void set_msb_first(bool msb) { impl().set_msb_first(msb); }
    [[nodiscard]] std::uint64_t bytes_per_sample() const {
        return impl().bytes_per_sample();
    }
    [[nodiscard]] std::uint64_t nsamples() const { return impl().nsamples(); }
    [[nodiscard]] bool has_nsamples() const { return impl().has_nsamples(); }
    [[nodiscard]] double tsamp() const { return impl().tsamp(); }
    [[nodiscard]] double tstart() const { return impl().tstart(); }
    [[nodiscard]] std::time_t utc_start() const { return impl().utc_start(); }
    [[nodiscard]] double fch1() const { return impl().fch1(); }
    [[nodiscard]] double foff() const { return impl().foff(); }
    [[nodiscard]] double bandwidth() const { return impl().bandwidth(); }
    [[nodiscard]] double center_frequency() const {
        return impl().center_frequency();
    }
    [[nodiscard]] std::string_view source_name() const {
        return impl().source_name();
    }
    [[nodiscard]] std::string_view telescope() const {
        return impl().telescope();
    }
    [[nodiscard]] std::uint64_t tell() const { return impl().tell(); }

    void seek(std::uint64_t sample) { impl().seek(sample); }
    void rewind() { impl().rewind(); }
    void skip(std::int64_t delta) { impl().skip(delta); }

    std::uint64_t read_block(std::uint64_t count, std::span<std::byte> dest) {
        return impl().read_block(count, dest);
    }
    std::uint64_t read_voltages(std::uint64_t nsamps,
                                VoltageRead how,
                                std::span<std::byte> dest) {
        return impl().read_voltages(nsamps, how, dest);
    }
    std::uint64_t read_bytes(std::uint64_t nbytes, std::span<std::byte> dest) {
        return impl().read_bytes(nbytes, dest);
    }
    std::uint64_t read_samples(std::uint64_t count, std::span<float> dest) {
        return impl().read_samples(count, dest);
    }
    std::uint64_t read_samples(std::uint64_t count,
                               std::span<std::int8_t> dest) {
        return impl().read_samples(count, dest);
    }
    std::uint64_t read_samples(std::uint64_t count,
                               std::span<std::int16_t> dest) {
        return impl().read_samples(count, dest);
    }
    std::uint64_t read_samples(std::uint64_t count,
                               std::span<std::complex<float>> dest) {
        return impl().read_samples(count, dest);
    }
    std::uint64_t read_samples(std::uint64_t count,
                               std::span<std::complex<std::int8_t>> dest) {
        return impl().read_samples(count, dest);
    }
    std::uint64_t read_samples(std::uint64_t count,
                               std::span<std::complex<std::int16_t>> dest) {
        return impl().read_samples(count, dest);
    }

    template <typename T = std::complex<float>>
    [[nodiscard]] std::vector<T> read_samples(std::uint64_t count) {
        const auto values = count * header().values_per_sample();
        std::vector<T> out(static_cast<std::size_t>(values));
        const auto actual = read_samples(count, std::span<T>(out));
        out.resize(
            static_cast<std::size_t>(actual * header().values_per_sample()));
        return out;
    }

    [[nodiscard]] std::vector<std::byte> read_block(std::uint64_t count) {
        std::vector<std::byte> out(
            static_cast<std::size_t>(count * bytes_per_sample()));
        const auto actual = read_block(count, std::span<std::byte>(out));
        out.resize(static_cast<std::size_t>(actual * bytes_per_sample()));
        return out;
    }

    [[nodiscard]] std::size_t num_groups() const { return impl().num_groups(); }

    [[nodiscard]] std::vector<std::uint64_t>
    group_nchans(VoltageRead how = {}) const {
        return impl().group_nchans(how);
    }

    [[nodiscard]] std::uint64_t native_block_nsamps() const {
        return impl().native_block_nsamps();
    }

    void select_channels(std::uint64_t begin, std::uint64_t end) {
        impl().select_channels(begin, end);
    }

    std::uint64_t read_native(std::uint64_t count, std::span<std::byte> dest) {
        return impl().read_native(count, dest);
    }

    std::uint64_t read_groups(std::uint64_t nsamps,
                              VoltageRead how,
                              std::span<std::span<std::byte>> dest_groups) {
        return impl().read_groups(nsamps, how, dest_groups);
    }

    std::uint64_t read_groups(std::uint64_t nsamps,
                              std::span<std::span<std::byte>> dest_groups) {
        return impl().read_groups(nsamps, VoltageRead{}, dest_groups);
    }

    [[nodiscard]] std::vector<std::vector<std::byte>>
    read_groups(std::uint64_t nsamps, VoltageRead how = {}) {
        return impl().read_groups(nsamps, how);
    }

    [[nodiscard]] std::uint64_t dropped_packets() const {
        return impl().dropped_packets();
    }

    [[nodiscard]] std::uint64_t dropped_samples() const {
        return impl().dropped_samples();
    }

    [[nodiscard]] std::vector<SampleSpan> gap_spans(std::uint64_t start,
                                                    std::uint64_t count) const {
        return impl().gap_spans(start, count);
    }

private:
    struct Concept {
        Concept(const Concept&)            = delete;
        Concept& operator=(const Concept&) = delete;
        Concept(Concept&&)                 = delete;
        Concept& operator=(Concept&&)      = delete;
        virtual ~Concept()                 = default;

        [[nodiscard]] virtual const BasebandHeader& header() const       = 0;
        [[nodiscard]] virtual std::uint64_t npol() const                 = 0;
        [[nodiscard]] virtual std::uint64_t nchan() const                = 0;
        [[nodiscard]] virtual std::uint64_t nants() const                = 0;
        [[nodiscard]] virtual int nbit() const                           = 0;
        [[nodiscard]] virtual int ndim() const                           = 0;
        [[nodiscard]] virtual SampleType sample_type() const             = 0;
        [[nodiscard]] virtual bool samples_signed() const                = 0;
        [[nodiscard]] virtual bool msb_first() const                     = 0;
        virtual void set_msb_first(bool msb)                             = 0;
        [[nodiscard]] virtual std::uint64_t bytes_per_sample() const     = 0;
        [[nodiscard]] virtual std::uint64_t nsamples() const             = 0;
        [[nodiscard]] virtual bool has_nsamples() const                  = 0;
        [[nodiscard]] virtual double tsamp() const                       = 0;
        [[nodiscard]] virtual double tstart() const                      = 0;
        [[nodiscard]] virtual std::time_t utc_start() const              = 0;
        [[nodiscard]] virtual double fch1() const                        = 0;
        [[nodiscard]] virtual double foff() const                        = 0;
        [[nodiscard]] virtual double bandwidth() const                   = 0;
        [[nodiscard]] virtual double center_frequency() const            = 0;
        [[nodiscard]] virtual std::string_view source_name() const       = 0;
        [[nodiscard]] virtual std::string_view telescope() const         = 0;
        [[nodiscard]] virtual std::uint64_t tell() const                 = 0;
        virtual void seek(std::uint64_t sample)                          = 0;
        virtual void rewind()                                            = 0;
        virtual void skip(std::int64_t delta)                            = 0;
        virtual std::uint64_t read_block(std::uint64_t count,
                                         std::span<std::byte> dest)      = 0;
        virtual std::uint64_t read_voltages(std::uint64_t nsamps,
                                            VoltageRead how,
                                            std::span<std::byte> dest)   = 0;
        virtual std::uint64_t read_bytes(std::uint64_t nbytes,
                                         std::span<std::byte> dest)      = 0;
        virtual std::uint64_t read_samples(std::uint64_t count,
                                           std::span<float> dest)        = 0;
        virtual std::uint64_t read_samples(std::uint64_t count,
                                           std::span<std::int8_t> dest)  = 0;
        virtual std::uint64_t read_samples(std::uint64_t count,
                                           std::span<std::int16_t> dest) = 0;
        virtual std::uint64_t
        read_samples(std::uint64_t count,
                     std::span<std::complex<float>> dest) = 0;
        virtual std::uint64_t
        read_samples(std::uint64_t count,
                     std::span<std::complex<std::int8_t>> dest) = 0;
        virtual std::uint64_t
        read_samples(std::uint64_t count,
                     std::span<std::complex<std::int16_t>> dest) = 0;
        [[nodiscard]] virtual std::size_t num_groups() const     = 0;
        [[nodiscard]] virtual std::vector<std::uint64_t>
        group_nchans(VoltageRead how) const                             = 0;
        [[nodiscard]] virtual std::uint64_t native_block_nsamps() const = 0;
        virtual void select_channels(std::uint64_t begin,
                                     std::uint64_t end)                 = 0;
        virtual std::uint64_t read_native(std::uint64_t count,
                                          std::span<std::byte> dest)    = 0;
        virtual std::uint64_t
        read_groups(std::uint64_t nsamps,
                    VoltageRead how,
                    std::span<std::span<std::byte>> dest_groups) = 0;
        virtual std::vector<std::vector<std::byte>>
        read_groups(std::uint64_t nsamps, VoltageRead how)          = 0;
        [[nodiscard]] virtual std::uint64_t dropped_packets() const = 0;
        [[nodiscard]] virtual std::uint64_t dropped_samples() const = 0;
        [[nodiscard]] virtual std::vector<SampleSpan>
        gap_spans(std::uint64_t start, std::uint64_t count) const = 0;

    protected:
        Concept() = default;
    };

    template <concepts::BasebandReader R> struct Model final : Concept {
        explicit Model(R reader) : m_reader(std::move(reader)) {}

        [[nodiscard]] const BasebandHeader& header() const override {
            return m_reader.header();
        }
        [[nodiscard]] std::uint64_t npol() const override {
            return m_reader.npol();
        }
        [[nodiscard]] std::uint64_t nchan() const override {
            return m_reader.nchan();
        }
        [[nodiscard]] std::uint64_t nants() const override {
            return m_reader.nants();
        }
        [[nodiscard]] int nbit() const override { return m_reader.nbit(); }
        [[nodiscard]] int ndim() const override { return m_reader.ndim(); }
        [[nodiscard]] SampleType sample_type() const override {
            return m_reader.sample_type();
        }
        [[nodiscard]] bool samples_signed() const override {
            return m_reader.samples_signed();
        }
        [[nodiscard]] bool msb_first() const override {
            return m_reader.msb_first();
        }
        void set_msb_first(bool msb) override { m_reader.set_msb_first(msb); }
        [[nodiscard]] std::uint64_t bytes_per_sample() const override {
            return m_reader.bytes_per_sample();
        }
        [[nodiscard]] std::uint64_t nsamples() const override {
            return m_reader.nsamples();
        }
        [[nodiscard]] bool has_nsamples() const override {
            return m_reader.has_nsamples();
        }
        [[nodiscard]] double tsamp() const override { return m_reader.tsamp(); }
        [[nodiscard]] double tstart() const override {
            return m_reader.tstart();
        }
        [[nodiscard]] std::time_t utc_start() const override {
            return m_reader.utc_start();
        }
        [[nodiscard]] double fch1() const override { return m_reader.fch1(); }
        [[nodiscard]] double foff() const override { return m_reader.foff(); }
        [[nodiscard]] double bandwidth() const override {
            return m_reader.bandwidth();
        }
        [[nodiscard]] double center_frequency() const override {
            return m_reader.center_frequency();
        }
        [[nodiscard]] std::string_view source_name() const override {
            return m_reader.source_name();
        }
        [[nodiscard]] std::string_view telescope() const override {
            return m_reader.telescope();
        }
        [[nodiscard]] std::uint64_t tell() const override {
            return m_reader.tell();
        }
        void seek(std::uint64_t sample) override { m_reader.seek(sample); }
        void rewind() override { m_reader.rewind(); }
        void skip(std::int64_t delta) override { m_reader.skip(delta); }
        std::uint64_t read_block(std::uint64_t count,
                                 std::span<std::byte> dest) override {
            return m_reader.read_block(count, dest);
        }
        std::uint64_t read_voltages(std::uint64_t nsamps,
                                    VoltageRead how,
                                    std::span<std::byte> dest) override {
            return m_reader.read_voltages(nsamps, how, dest);
        }
        std::uint64_t read_bytes(std::uint64_t nbytes,
                                 std::span<std::byte> dest) override {
            return m_reader.read_bytes(nbytes, dest);
        }
        std::uint64_t read_samples(std::uint64_t count,
                                   std::span<float> dest) override {
            return m_reader.read_samples(count, dest);
        }
        std::uint64_t read_samples(std::uint64_t count,
                                   std::span<std::int8_t> dest) override {
            return m_reader.read_samples(count, dest);
        }
        std::uint64_t read_samples(std::uint64_t count,
                                   std::span<std::int16_t> dest) override {
            return m_reader.read_samples(count, dest);
        }
        std::uint64_t
        read_samples(std::uint64_t count,
                     std::span<std::complex<float>> dest) override {
            return m_reader.read_samples(count, dest);
        }
        std::uint64_t
        read_samples(std::uint64_t count,
                     std::span<std::complex<std::int8_t>> dest) override {
            return m_reader.read_samples(count, dest);
        }
        std::uint64_t
        read_samples(std::uint64_t count,
                     std::span<std::complex<std::int16_t>> dest) override {
            return m_reader.read_samples(count, dest);
        }
        [[nodiscard]] std::size_t num_groups() const override {
            return m_reader.num_groups();
        }
        [[nodiscard]] std::vector<std::uint64_t>
        group_nchans(VoltageRead how) const override {
            return m_reader.group_nchans(how);
        }
        [[nodiscard]] std::uint64_t native_block_nsamps() const override {
            return m_reader.native_block_nsamps();
        }
        void select_channels(std::uint64_t begin, std::uint64_t end) override {
            m_reader.select_channels(begin, end);
        }
        std::uint64_t read_native(std::uint64_t count,
                                  std::span<std::byte> dest) override {
            return m_reader.read_native(count, dest);
        }
        std::uint64_t
        read_groups(std::uint64_t nsamps,
                    VoltageRead how,
                    std::span<std::span<std::byte>> dest_groups) override {
            return m_reader.read_groups(nsamps, how, dest_groups);
        }
        std::vector<std::vector<std::byte>>
        read_groups(std::uint64_t nsamps, VoltageRead how) override {
            return m_reader.read_groups(nsamps, how);
        }
        [[nodiscard]] std::uint64_t dropped_packets() const override {
            return m_reader.dropped_packets();
        }
        [[nodiscard]] std::uint64_t dropped_samples() const override {
            return m_reader.dropped_samples();
        }
        [[nodiscard]] std::vector<SampleSpan>
        gap_spans(std::uint64_t start, std::uint64_t count) const override {
            return m_reader.gap_spans(start, count);
        }

        R m_reader;
    };

    [[nodiscard]] const Concept& impl() const {
        if (m_impl == nullptr) {
            throw ValidationError("psrio: baseband source is empty");
        }
        return *m_impl;
    }
    [[nodiscard]] Concept& impl() {
        if (m_impl == nullptr) {
            throw ValidationError("psrio: baseband source is empty");
        }
        return *m_impl;
    }

    std::unique_ptr<Concept> m_impl;
};

[[nodiscard]] inline double
lowest_channel_frequency(const BasebandHeader& header) {
    if (header.nchan == 0U) {
        return header.fch1;
    }
    const auto last =
        header.fch1 + (header.foff * static_cast<double>(header.nchan - 1U));
    return std::min(header.fch1, last);
}

[[nodiscard]] inline double
highest_channel_frequency(const BasebandHeader& header) {
    if (header.nchan == 0U) {
        return header.fch1;
    }
    const auto last =
        header.fch1 + (header.foff * static_cast<double>(header.nchan - 1U));
    return std::max(header.fch1, last);
}

/// Options for opening a set of baseband files as one stream.
struct BasebandOpenOptions {
    /// Reject frequency bands that leave a gap or overlap between them.
    bool require_contiguous{true};
    /// Keep only channels whose centre frequency lies in `[low, high]` MHz.
    /// Bands with no such channel are not opened for reading. Empty: keep
    /// every channel.
    std::optional<std::pair<double, double>> freq_range_mhz;
    /// Drop each block's cached file pages once it has been read, so a long
    /// stream does not fill the page cache (which batch systems may count
    /// against the job's memory).
    bool drop_cache{true};
    /// Threads that may read frequency bands at once (1: serial).
    std::size_t nthreads{1};
};

/// Channels `[begin, end)` of `header` whose centre frequency lies in
/// `[low, high]` MHz, in recorded order. Empty (`begin == end`) if none.
[[nodiscard]] inline std::pair<std::uint64_t, std::uint64_t>
channels_in_range(const BasebandHeader& header, double low, double high) {
    std::uint64_t begin = header.nchan;
    std::uint64_t end   = 0;
    for (std::uint64_t channel = 0; channel < header.nchan; ++channel) {
        const auto centre =
            header.fch1 + (static_cast<double>(channel) * header.foff);
        if (centre >= low && centre <= high) {
            begin = std::min(begin, channel);
            end   = channel + 1U;
        }
    }
    return begin < end ? std::pair{begin, end} : std::pair{end, end};
}

/// How `FrequencyStitch` joins its bands.
struct StitchOptions {
    /// Reject bands that leave a frequency gap or overlap between them.
    bool require_contiguous{true};
    /// Each band's first sample on one shared sample grid (for example from
    /// packet counters), in the order the bands are given. Empty: derived
    /// from each band's `tstart`.
    std::vector<std::int64_t> start_samples;
    /// Threads `read_groups` may use to read bands at once (1: serial).
    std::size_t nthreads{1};
};

/// Several baseband bands read as one stream with a single channel axis.
///
/// When foff >= 0, bands are ordered ascending in frequency.
/// When foff < 0, bands are ordered descending in frequency so channel 0 is
/// at the highest sky frequency, maintaining monotonic channel ordering.
///
/// Bands may start and end at different times. The stream starts where the
/// latest band starts and ends where the earliest band ends; each band is
/// read from its own offset into that common span.
class FrequencyStitch {
public:
    explicit FrequencyStitch(std::vector<BasebandSource> bands,
                             StitchOptions options = {}) {
        if (bands.empty()) {
            throw ValidationError("psrio: frequency stitch needs a band");
        }
        if (!options.start_samples.empty() &&
            options.start_samples.size() != bands.size()) {
            throw ValidationError(
                "psrio: stitch start_samples needs one entry per band");
        }
        std::vector<std::size_t> order(bands.size());
        for (std::size_t index = 0; index < order.size(); ++index) {
            order[index] = index;
        }
        const bool descending = bands.front().header().foff < 0.0;
        std::ranges::stable_sort(
            order, [&](std::size_t left, std::size_t right) {
                const auto& lhs = bands[left].header();
                const auto& rhs = bands[right].header();
                return descending ? highest_channel_frequency(lhs) >
                                        highest_channel_frequency(rhs)
                                  : lowest_channel_frequency(lhs) <
                                        lowest_channel_frequency(rhs);
            });
        std::vector<BasebandSource> sorted;
        std::vector<std::int64_t> starts;
        sorted.reserve(bands.size());
        for (const auto index : order) {
            sorted.push_back(std::move(bands[index]));
            if (!options.start_samples.empty()) {
                starts.push_back(options.start_samples[index]);
            }
        }
        const auto& first = sorted.front().header();
        for (const auto& band : sorted) {
            check_compatible(first, band.header());
            const auto antenna_bits =
                band.header().nchan * band.header().npol *
                static_cast<std::uint64_t>(band.header().ndim) *
                static_cast<std::uint64_t>(
                    detail::component_bits(band.header().nbit));
            if (antenna_bits % 8U != 0U) {
                throw ValidationError("psrio: stitched band is not a whole "
                                      "number of bytes per antenna");
            }
        }
        if (options.require_contiguous) {
            check_contiguous(sorted);
        }
        m_grid    = start_grid(sorted, starts);
        m_bands   = std::move(sorted);
        m_threads = std::max<std::size_t>(options.nthreads, 1U);
        init_span();
    }

    /// Keep stitched channels `[begin, end)` in recorded order (the order of
    /// `read_groups` with `frequency_ascending = false`). Bands left with no
    /// channels are dropped and the common time span is recomputed from the
    /// rest. Resets the cursor.
    ///
    /// If a band refuses its range, the bands narrowed before it stay
    /// narrowed, every band is kept, and the stitch describes them as they
    /// are (cursor at the start) before the error propagates.
    void select_channels(std::uint64_t begin, std::uint64_t end) {
        if (begin >= end || end > m_header.nchan) {
            throw ValidationError("psrio: channel selection is out of range");
        }
        // Each band's range within itself; empty for bands to drop.
        std::vector<std::pair<std::uint64_t, std::uint64_t>> ranges;
        ranges.reserve(m_bands.size());
        std::uint64_t base = 0;
        for (const auto& band : m_bands) {
            const auto channels = band.nchan();
            const auto first    = base;
            base += channels;
            const auto lo = std::max(begin, first);
            const auto hi = std::min(end, base);
            ranges.emplace_back(lo < hi ? lo - first : 0U,
                                lo < hi ? hi - first : 0U);
        }
        try {
            for (std::size_t index = 0; index < m_bands.size(); ++index) {
                const auto [lo, hi] = ranges[index];
                if (lo < hi && hi - lo != m_bands[index].nchan()) {
                    m_bands[index].select_channels(lo, hi);
                }
            }
        } catch (...) {
            init_span();
            throw;
        }
        std::vector<BasebandSource> kept;
        std::vector<std::int64_t> grid;
        for (std::size_t index = 0; index < m_bands.size(); ++index) {
            if (ranges[index].first < ranges[index].second) {
                kept.push_back(std::move(m_bands[index]));
                grid.push_back(m_grid[index]);
            }
        }
        m_bands = std::move(kept);
        m_grid  = std::move(grid);
        init_span();
    }

    /// Samples skipped at the start of each band (in stitched band order)
    /// to reach the common start.
    [[nodiscard]] const std::vector<std::uint64_t>&
    band_offsets() const noexcept {
        return m_offsets;
    }

    FrequencyStitch(const FrequencyStitch&)                = delete;
    FrequencyStitch& operator=(const FrequencyStitch&)     = delete;
    FrequencyStitch(FrequencyStitch&&) noexcept            = default;
    FrequencyStitch& operator=(FrequencyStitch&&) noexcept = default;
    ~FrequencyStitch()                                     = default;

    [[nodiscard]] const BasebandHeader& header() const noexcept {
        return m_header;
    }
    [[nodiscard]] std::uint64_t npol() const noexcept { return m_header.npol; }
    [[nodiscard]] std::uint64_t nchan() const noexcept {
        return m_header.nchan;
    }
    [[nodiscard]] std::uint64_t nants() const noexcept {
        return m_header.nants;
    }
    [[nodiscard]] int nbit() const noexcept { return m_header.nbit; }
    [[nodiscard]] int ndim() const noexcept { return m_header.ndim; }
    [[nodiscard]] SampleType sample_type() const {
        return m_header.sample_type();
    }
    [[nodiscard]] bool samples_signed() const noexcept {
        return m_header.samples_signed;
    }
    [[nodiscard]] bool msb_first() const noexcept { return m_header.msb_first; }
    void set_msb_first(bool msb) {
        m_header.msb_first = msb;
        for (auto& band : m_bands) {
            band.set_msb_first(msb);
        }
    }
    [[nodiscard]] std::uint64_t bytes_per_sample() const noexcept {
        return m_stride;
    }
    [[nodiscard]] std::uint64_t nsamples() const noexcept {
        return m_header.nsamples;
    }
    [[nodiscard]] bool has_nsamples() const noexcept {
        return m_header.has_nsamples;
    }
    [[nodiscard]] double tsamp() const noexcept { return m_header.tsamp; }
    [[nodiscard]] double tstart() const noexcept { return m_header.tstart; }
    [[nodiscard]] std::time_t utc_start() const noexcept {
        return m_header.utc_start;
    }
    [[nodiscard]] double fch1() const noexcept { return m_header.fch1; }
    [[nodiscard]] double foff() const noexcept { return m_header.foff; }
    [[nodiscard]] double bandwidth() const noexcept {
        return m_header.bandwidth;
    }
    [[nodiscard]] double center_frequency() const noexcept {
        return m_header.center_frequency;
    }
    [[nodiscard]] std::string_view source_name() const noexcept {
        return m_header.source;
    }
    [[nodiscard]] std::string_view telescope() const noexcept {
        return m_header.telescope;
    }
    [[nodiscard]] std::uint64_t tell() const noexcept { return m_sample; }

    void seek(std::uint64_t sample) {
        if (!m_header.has_nsamples) {
            throw ValidationError("psrio: baseband length is not known");
        }
        if (sample > m_header.nsamples) {
            throw ValidationError("psrio: seek is past the readable samples");
        }
        m_sample = sample;
        seek_bands(sample);
    }

    void rewind() { seek(0); }

    void skip(std::int64_t delta) {
        if (!m_header.has_nsamples) {
            throw ValidationError("psrio: baseband length is not known");
        }
        const auto landing =
            detail::apply_skip(m_sample, delta, m_header.nsamples);
        seek(landing);
    }

    [[nodiscard]] std::uint64_t available() const {
        if (!m_header.has_nsamples) {
            throw ValidationError("psrio: baseband length is not known");
        }
        if (m_sample > m_header.nsamples) {
            throw ValidationError(
                "psrio: reader cursor is past the readable samples");
        }
        return m_header.nsamples - m_sample;
    }

    std::uint64_t read_block(std::uint64_t count, std::span<std::byte> dest) {
        detail::require_block(count, dest, m_stride);
        const auto take = std::min(count, available());
        if (take == 0U) {
            return 0U;
        }
        const auto origin = m_sample;
        try {
            std::uint64_t antenna_offset = 0;
            const auto out_antenna       = m_stride / m_header.nants;
            for (auto& band : m_bands) {
                const auto band_stride  = band.bytes_per_sample();
                const auto band_antenna = band_stride / band.nants();
                const auto needed =
                    static_cast<std::size_t>(take * band_stride);
                if (m_stitch_scratch.size() < needed) {
                    m_stitch_scratch.resize(needed);
                }
                const std::span<std::byte> scratch(m_stitch_scratch.data(),
                                                   needed);
                const auto got = band.read_block(take, scratch);
                if (got != take) {
                    throw FormatError("psrio: baseband band ended early");
                }
                for (std::uint64_t time = 0; time < take; ++time) {
                    for (std::uint64_t antenna = 0; antenna < m_header.nants;
                         ++antenna) {
                        std::memcpy(dest.data() + static_cast<std::size_t>(
                                                      (time * m_stride) +
                                                      (antenna * out_antenna) +
                                                      antenna_offset),
                                    scratch.data() +
                                        static_cast<std::size_t>(
                                            (time * band_stride) +
                                            (antenna * band_antenna)),
                                    static_cast<std::size_t>(band_antenna));
                    }
                }
                antenna_offset += band_antenna;
            }
        } catch (...) {
            seek_bands(origin);
            m_sample = origin;
            throw;
        }
        m_sample = origin + take;
        return take;
    }

    std::uint64_t read_bytes(std::uint64_t nbytes, std::span<std::byte> dest) {
        if (dest.size() != nbytes) {
            throw ValidationError(
                "psrio: destination size does not match requested bytes");
        }
        if (m_stride == 0U || nbytes % m_stride != 0U) {
            throw ValidationError(
                "psrio: byte request must be a multiple of the sample stride");
        }
        return read_block(nbytes / m_stride, dest) * m_stride;
    }

    std::uint64_t read_native(std::uint64_t count, std::span<std::byte> dest) {
        return read_block(count, dest);
    }

    /// Each band reverses itself when its spacing is negative.
    /// When frequency_ascending is true, bands are arranged in ascending
    /// frequency order.
    std::uint64_t read_voltages(std::uint64_t nsamps,
                                VoltageRead how,
                                std::span<std::byte> dest) {
        detail::require_dual_pol_bytes(nsamps, dest, m_header, m_stride);
        const auto take = std::min(nsamps, available());
        if (take == 0U) {
            return 0U;
        }
        const auto origin = m_sample;
        const auto slot   = static_cast<std::uint64_t>(m_header.nbit) * 4U / 8U;
        const bool freq_major = how.order == VoltageOrder::kFreqMajor;
        try {
            std::uint64_t channel_base = 0;
            const auto process_band    = [&](BasebandSource& band) {
                const auto band_channels = band.nchan();
                const auto needed =
                    static_cast<std::size_t>(take * band.bytes_per_sample());
                if (m_stitch_scratch.size() < needed) {
                    m_stitch_scratch.resize(needed);
                }
                const std::span<std::byte> scratch(m_stitch_scratch.data(),
                                                   needed);
                const auto got = band.read_voltages(take, how, scratch);
                if (got != take) {
                    throw FormatError("psrio: baseband band ended early");
                }
                for (std::uint64_t channel = 0; channel < band_channels;
                     ++channel) {
                    const auto dest_channel = channel_base + channel;
                    if (freq_major) {
                        std::memcpy(
                            dest.data() + static_cast<std::size_t>(
                                              (dest_channel * nsamps) * slot),
                            scratch.data() + static_cast<std::size_t>(
                                                 (channel * take) * slot),
                            static_cast<std::size_t>(take * slot));
                    } else {
                        for (std::uint64_t time = 0; time < take; ++time) {
                            std::memcpy(
                                dest.data() + static_cast<std::size_t>(
                                                  ((time * m_header.nchan) +
                                                   dest_channel) *
                                                  slot),
                                scratch.data() +
                                    static_cast<std::size_t>(
                                        ((time * band_channels) + channel) *
                                        slot),
                                static_cast<std::size_t>(slot));
                        }
                    }
                }
                channel_base += band_channels;
            };

            if (how.frequency_ascending && m_header.foff < 0.0) {
                for (auto it = m_bands.rbegin(); it != m_bands.rend(); ++it) {
                    process_band(*it);
                }
            } else {
                for (auto& band : m_bands) {
                    process_band(band);
                }
            }
        } catch (...) {
            seek_bands(origin);
            m_sample = origin;
            throw;
        }
        m_sample = origin + take;
        return take;
    }

    template <typename T>
    std::uint64_t read_samples(std::uint64_t count, std::span<T> dest) {
        detail::require_values(count, std::span<const T>(dest), m_header);
        const auto take = std::min(count, available());
        if (take == 0U) {
            return 0U;
        }
        const auto origin = m_sample;
        try {
            std::uint64_t value_offset = 0;
            const auto out_antenna     = m_header.nchan * m_header.npol;
            auto& band_scratch         = scratch_for<T>();
            for (auto& band : m_bands) {
                const auto band_values  = band.header().values_per_sample();
                const auto band_antenna = band.nchan() * band.npol();
                const auto needed =
                    static_cast<std::size_t>(take * band_values);
                if (band_scratch.size() < needed) {
                    band_scratch.resize(needed);
                }
                const std::span<T> scratch(band_scratch.data(), needed);
                const auto got = band.read_samples(take, scratch);
                if (got != take) {
                    throw FormatError("psrio: baseband band ended early");
                }
                for (std::uint64_t time = 0; time < take; ++time) {
                    for (std::uint64_t antenna = 0; antenna < m_header.nants;
                         ++antenna) {
                        const auto dest_index =
                            (((time * m_header.nants) + antenna) *
                             out_antenna) +
                            value_offset;
                        const auto source_index =
                            ((time * m_header.nants) + antenna) * band_antenna;
                        std::copy_n(
                            scratch.begin() +
                                static_cast<std::ptrdiff_t>(source_index),
                            static_cast<std::ptrdiff_t>(band_antenna),
                            dest.begin() +
                                static_cast<std::ptrdiff_t>(dest_index));
                    }
                }
                value_offset += band_antenna;
            }
        } catch (...) {
            seek_bands(origin);
            m_sample = origin;
            throw;
        }
        m_sample = origin + take;
        return take;
    }

    template <typename T>
    [[nodiscard]] std::vector<T> read_samples(std::uint64_t count) {
        const auto values = count * m_header.values_per_sample();
        std::vector<T> out(static_cast<std::size_t>(values));
        const auto actual = read_samples(count, std::span<T>(out));
        out.resize(
            static_cast<std::size_t>(actual * m_header.values_per_sample()));
        return out;
    }

    [[nodiscard]] std::size_t num_groups() const noexcept {
        return m_bands.size();
    }

    /// Channels per group, in the group order `read_groups` uses with `how`.
    [[nodiscard]] std::vector<std::uint64_t>
    group_nchans(VoltageRead how = {}) const {
        std::vector<std::uint64_t> out;
        out.reserve(m_bands.size());
        for (std::size_t group = 0; group < m_bands.size(); ++group) {
            out.push_back(m_bands[band_index(group, how)].nchan());
        }
        return out;
    }

    /// The bands' common block length, or 0 when they differ.
    [[nodiscard]] std::uint64_t native_block_nsamps() const {
        const auto first = m_bands.front().native_block_nsamps();
        for (const auto& band : m_bands) {
            if (band.native_block_nsamps() != first) {
                return 0;
            }
        }
        return first;
    }

    /// One group per band. With `how.frequency_ascending` and a negative
    /// `foff`, groups run from the lowest band up and each band's channels
    /// are reversed; otherwise the recorded order is kept.
    std::uint64_t read_groups(std::uint64_t nsamps,
                              VoltageRead how,
                              std::span<std::span<std::byte>> dest_groups) {
        if (dest_groups.size() != m_bands.size()) {
            throw ValidationError(
                "psrio: dest_groups size must match num_groups()");
        }
        const bool freq_major = how.order == VoltageOrder::kFreqMajor;
        std::vector<std::span<std::byte>> outs(m_bands.size());
        for (std::size_t group = 0; group < m_bands.size(); ++group) {
            outs[group] = detail::group_dest(
                dest_groups[group], nsamps,
                m_bands[band_index(group, how)].bytes_per_sample());
        }
        const auto take   = std::min(nsamps, available());
        const auto origin = m_sample;
        try {
            if (take > 0U && take == nsamps && m_threads > 1U &&
                m_bands.size() > 1U) {
                read_groups_parallel(take, how, outs);
                m_sample = origin + take;
                return take;
            }
            for (std::size_t group = 0; group < m_bands.size(); ++group) {
                auto& band          = m_bands[band_index(group, how)];
                const auto channels = band.nchan();
                const auto slot =
                    channels == 0U ? 0U : band.bytes_per_sample() / channels;
                if (take == 0U) {
                    detail::zero_voltage_tail(outs[group], channels, nsamps, 0,
                                              slot, freq_major);
                    continue;
                }
                // A full read lands in place. A short one keeps the nsamps
                // channel stride by reading into scratch and spreading out.
                std::span<std::byte> target = outs[group];
                if (take < nsamps) {
                    const auto needed = static_cast<std::size_t>(
                        take * band.bytes_per_sample());
                    if (m_stitch_scratch.size() < needed) {
                        m_stitch_scratch.resize(needed);
                    }
                    target =
                        std::span<std::byte>(m_stitch_scratch.data(), needed);
                }
                const std::span<std::span<std::byte>> single(&target, 1);
                if (band.read_groups(take, how, single) != take) {
                    throw FormatError("psrio: baseband band ended early");
                }
                if (take < nsamps) {
                    detail::spread_voltage_block(target, outs[group], channels,
                                                 take, nsamps, slot,
                                                 freq_major);
                }
            }
        } catch (...) {
            seek_bands(origin);
            m_sample = origin;
            throw;
        }
        m_sample = origin + take;
        return take;
    }

    std::uint64_t read_groups(std::uint64_t nsamps,
                              std::span<std::span<std::byte>> dest_groups) {
        return read_groups(nsamps, VoltageRead{}, dest_groups);
    }

    [[nodiscard]] std::vector<std::vector<std::byte>>
    read_groups(std::uint64_t nsamps, VoltageRead how = {}) {
        const auto n = m_bands.size();
        std::vector<std::vector<std::byte>> buffers(n);
        std::vector<std::span<std::byte>> spans(n);
        for (std::size_t group = 0; group < n; ++group) {
            buffers[group].resize(static_cast<std::size_t>(
                nsamps * m_bands[band_index(group, how)].bytes_per_sample()));
            spans[group] = std::span<std::byte>(buffers[group]);
        }
        read_groups(nsamps, how, spans);
        return buffers;
    }

    /// Packets lost in every band's files, including any outside the
    /// common span.
    [[nodiscard]] std::uint64_t dropped_packets() const {
        std::uint64_t total = 0;
        for (const auto& band : m_bands) {
            total += band.dropped_packets();
        }
        return total;
    }

    /// Zero-filled samples summed over bands, counting only those inside
    /// the common span.
    [[nodiscard]] std::uint64_t dropped_samples() const {
        std::uint64_t total = 0;
        for (std::size_t index = 0; index < m_bands.size(); ++index) {
            if (!m_header.has_nsamples) {
                total += m_bands[index].dropped_samples();
                continue;
            }
            for (const auto& span : m_bands[index].gap_spans(
                     m_offsets[index], m_header.nsamples)) {
                total += span.count;
            }
        }
        return total;
    }

    /// Samples lost in any band, in stitched sample coordinates.
    [[nodiscard]] std::vector<SampleSpan> gap_spans(std::uint64_t start,
                                                    std::uint64_t count) const {
        std::vector<SampleSpan> all;
        if (m_header.has_nsamples) {
            if (start >= m_header.nsamples) {
                return all;
            }
            count = std::min(count, m_header.nsamples - start);
        }
        for (std::size_t index = 0; index < m_bands.size(); ++index) {
            const auto offset = m_offsets[index];
            for (const auto& span :
                 m_bands[index].gap_spans(offset + start, count)) {
                all.push_back(
                    {.start = span.start - offset, .count = span.count});
            }
        }
        return detail::merge_spans(std::move(all));
    }

private:
    /// Bands are stored in recorded order: ascending for foff >= 0, else
    /// descending. Ascending reads of a descending stitch walk them backward.
    [[nodiscard]] std::size_t band_index(std::size_t group,
                                         VoltageRead how) const noexcept {
        const bool reverse = how.frequency_ascending && m_header.foff < 0.0;
        return reverse ? (m_bands.size() - 1U - group) : group;
    }

    /// Full-length group reads with bands spread over up to m_threads
    /// threads. Each band is read by one thread into its own buffer; the
    /// first error is rethrown here once every thread has finished.
    void read_groups_parallel(std::uint64_t take,
                              VoltageRead how,
                              std::span<std::span<std::byte>> outs) {
        const auto workers = std::min<std::size_t>(m_threads, m_bands.size());
        std::vector<std::exception_ptr> errors(workers);
        const auto work = [&](std::size_t worker) {
            try {
                for (auto group = worker; group < m_bands.size();
                     group += workers) {
                    std::span<std::byte> target = outs[group];
                    const std::span<std::span<std::byte>> single(&target, 1);
                    if (m_bands[band_index(group, how)].read_groups(
                            take, how, single) != take) {
                        throw FormatError("psrio: baseband band ended early");
                    }
                }
            } catch (...) {
                errors[worker] = std::current_exception();
            }
        };
        std::vector<std::thread> threads;
        threads.reserve(workers - 1U);
        const auto join_all = [&threads] {
            for (auto& thread : threads) {
                thread.join();
            }
        };
        try {
            for (std::size_t worker = 1; worker < workers; ++worker) {
                threads.emplace_back(work, worker);
            }
        } catch (...) {
            join_all();
            throw;
        }
        work(0); // catches everything itself
        join_all();
        for (const auto& error : errors) {
            if (error) {
                std::rethrow_exception(error);
            }
        }
    }

    void seek_bands(std::uint64_t sample) {
        for (std::size_t index = 0; index < m_bands.size(); ++index) {
            m_bands[index].seek(m_offsets[index] + sample);
        }
    }

    /// Adjacent bands must meet: the channel spacing across the join equals
    /// the spacing within a band.
    static void check_contiguous(const std::vector<BasebandSource>& bands) {
        for (std::size_t index = 1; index < bands.size(); ++index) {
            const auto& prev  = bands[index - 1U].header();
            const auto& next  = bands[index].header();
            const auto step   = std::abs(prev.foff);
            const auto across = prev.foff < 0.0
                                    ? lowest_channel_frequency(prev) -
                                          highest_channel_frequency(next)
                                    : lowest_channel_frequency(next) -
                                          highest_channel_frequency(prev);
            if (std::abs(across - step) > 1e-3 * step) {
                throw ValidationError(
                    "psrio: stitched bands are not contiguous in frequency "
                    "(gap or overlap between bands)");
            }
        }
    }

    /// Each band's first sample on a grid shared by all bands. `starts` (if
    /// given) is that grid; otherwise `tstart` sets it, rounded to whole
    /// samples. Either way the start times must agree with the grid to
    /// within the precision of an MJD double.
    static std::vector<std::int64_t>
    start_grid(const std::vector<BasebandSource>& bands,
               std::span<const std::int64_t> starts) {
        // Grid positions stay within +-2^62 so offsets between bands fit.
        constexpr double kLimit = 4611686018427387904.0;
        const auto in_range     = [&](double value) {
            return detail::is_finite(value) && std::abs(value) < kLimit;
        };
        for (const auto start : starts) {
            if (!in_range(static_cast<double>(start))) {
                throw ValidationError(
                    "psrio: stitched band start sample is out of range");
            }
        }
        const auto& first = bands.front().header();
        const auto tsamp  = first.tsamp;
        std::vector<std::int64_t> grid(bands.size(), 0);
        for (std::size_t index = 0; index < bands.size(); ++index) {
            const auto tstart = bands[index].header().tstart;
            if (!starts.empty() && (tstart == 0.0 || first.tstart == 0.0)) {
                // No start time to check the grid against.
                grid[index] = starts[index] - starts[0];
                continue;
            }
            if (tsamp <= 0.0) {
                if (tstart != first.tstart || !starts.empty()) {
                    throw ValidationError("psrio: stitched bands need a "
                                          "sample interval to align");
                }
                continue;
            }
            const auto samples = (tstart - first.tstart) * 86400.0 / tsamp;
            if (!in_range(samples)) {
                throw ValidationError("psrio: stitched band start times are "
                                      "not finite or too far apart");
            }
            const auto scale =
                std::max(std::abs(first.tstart), std::abs(tstart));
            const auto mjd_ulp =
                std::nextafter(scale, std::numeric_limits<double>::max()) -
                scale;
            const auto slack = 0.1 + (2.0 * mjd_ulp * 86400.0 / tsamp);
            const auto offset =
                starts.empty() ? static_cast<std::int64_t>(std::round(samples))
                               : starts[index] - starts[0];
            if (std::abs(samples - static_cast<double>(offset)) > slack) {
                throw ValidationError(
                    starts.empty()
                        ? "psrio: stitched band starts are not a whole "
                          "number of samples apart"
                        : "psrio: stitched band start samples do not match "
                          "their start times");
            }
            grid[index] = offset;
        }
        return grid;
    }

    /// Offsets into each band, the common length, and the joined header.
    void init_span() {
        const auto latest = *std::ranges::max_element(m_grid);
        m_offsets.assign(m_bands.size(), 0U);
        std::size_t latest_band = 0;
        bool known_length       = true;
        std::uint64_t common    = std::numeric_limits<std::uint64_t>::max();
        std::uint64_t channels  = 0;
        for (std::size_t index = 0; index < m_bands.size(); ++index) {
            m_offsets[index] =
                static_cast<std::uint64_t>(latest - m_grid[index]);
            if (m_offsets[index] == 0U) {
                latest_band = index;
            }
            const auto& header = m_bands[index].header();
            channels += header.nchan;
            if (!header.has_nsamples) {
                known_length = false;
                continue;
            }
            if (header.nsamples <= m_offsets[index]) {
                throw ValidationError(
                    "psrio: stitched bands do not overlap in time");
            }
            common = std::min(common, header.nsamples - m_offsets[index]);
        }
        const bool aligned = std::ranges::all_of(
            m_offsets, [](std::uint64_t offset) { return offset == 0U; });
        if (!known_length && !aligned) {
            throw ValidationError("psrio: stitched bands of unknown length "
                                  "must start together");
        }
        m_header              = m_bands.front().header();
        m_header.nchan        = channels;
        m_header.order        = BasebandOrder::kTimeMajor;
        m_header.overlap      = 0;
        m_header.tstart       = m_bands[latest_band].header().tstart;
        m_header.utc_start    = m_bands[latest_band].header().utc_start;
        m_header.has_nsamples = known_length;
        m_header.nsamples     = known_length ? common : 0U;
        m_header.bandwidth =
            std::abs(m_header.foff) * static_cast<double>(channels);
        m_header.center_frequency =
            m_header.fch1 +
            (m_header.foff * (static_cast<double>(channels) - 1.0) / 2.0);
        m_stride = m_header.bytes_per_sample();
        m_sample = 0;
        if (known_length) {
            seek_bands(0);
        }
    }

    static void check_compatible(const BasebandHeader& first,
                                 const BasebandHeader& other) {
        if (first.npol != other.npol || first.nbit != other.nbit ||
            first.ndim != other.ndim || first.nants != other.nants ||
            first.samples_signed != other.samples_signed) {
            throw ValidationError(
                "psrio: stitched bands do not share a geometry");
        }
        if (std::abs(first.tsamp - other.tsamp) > 1e-12) {
            throw ValidationError(
                "psrio: stitched bands do not share a sample interval");
        }
        if (std::abs(first.foff - other.foff) > 1e-6) {
            throw ValidationError(
                "psrio: stitched bands do not share a channel spacing");
        }
    }

    template <typename T> std::vector<T>& scratch_for() const {
        if constexpr (std::is_same_v<T, float>) {
            return m_scratch_f;
        } else if constexpr (std::is_same_v<T, std::int8_t>) {
            return m_scratch_i8;
        } else if constexpr (std::is_same_v<T, std::int16_t>) {
            return m_scratch_i16;
        } else if constexpr (std::is_same_v<T, std::complex<float>>) {
            return m_scratch_cf;
        } else if constexpr (std::is_same_v<T, std::complex<std::int8_t>>) {
            return m_scratch_ci8;
        } else if constexpr (std::is_same_v<T, std::complex<std::int16_t>>) {
            return m_scratch_ci16;
        } else {
            static_assert(sizeof(T) == 0, "psrio: unsupported sample type");
        }
    }

    BasebandHeader m_header;
    std::uint64_t m_sample{0};
    std::uint64_t m_stride{0};
    std::vector<BasebandSource> m_bands;
    std::vector<std::int64_t> m_grid;
    std::vector<std::uint64_t> m_offsets;
    std::size_t m_threads{1};
    mutable std::vector<std::byte> m_stitch_scratch;
    mutable std::vector<float> m_scratch_f;
    mutable std::vector<std::int8_t> m_scratch_i8;
    mutable std::vector<std::int16_t> m_scratch_i16;
    mutable std::vector<std::complex<float>> m_scratch_cf;
    mutable std::vector<std::complex<std::int8_t>> m_scratch_ci8;
    mutable std::vector<std::complex<std::int16_t>> m_scratch_ci16;
};

static_assert(concepts::BasebandReader<MemoryBaseband>);
static_assert(concepts::BasebandReader<FrequencyStitch>);

} // namespace psrio
