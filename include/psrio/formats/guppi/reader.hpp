#pragma once

#include "psrio/baseband.hpp"
#include "psrio/common/types.hpp"
#include "psrio/detail/baseband_layout.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/detail/mmap.hpp"
#include "psrio/detail/rfile.hpp"
#include "psrio/detail/sample_time.hpp"
#include "psrio/detail/skip.hpp"
#include "psrio/formats/guppi/header.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <exception>
#include <filesystem>
#include <fmt/format.h>
#include <limits>
#include <optional>
#include <span>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace psrio::formats::guppi {

class GuppiSet;

/// Sequential byte reader for a GUPPI RAW file.
///
/// The file alternates an ASCII header, optional DIRECTIO padding, and one
/// `BLOCSIZE` payload. `tell` and `seek` use file byte offsets. A seek that
/// lands inside the current payload resumes the byte read. A seek outside
/// that window waits for `read_header`. This reader does not model
/// `concepts::BlockReader` or `concepts::BasebandReader`.
class RawReader {
public:
    explicit RawReader(const std::filesystem::path& path) {
        try {
            m_file = detail::MappedFile(path);
            m_file.advise_sequential();
        } catch (const std::exception& ex) {
            throw IoError(ex.what());
        }
        m_bytes = m_file.bytes();
    }

    RawReader(const RawReader&)                = delete;
    RawReader& operator=(const RawReader&)     = delete;
    RawReader(RawReader&&) noexcept            = default;
    RawReader& operator=(RawReader&&) noexcept = default;
    ~RawReader()                               = default;

    /// Byte offset of the next read.
    [[nodiscard]] std::uint64_t tell() const noexcept { return m_pos; }

    /// Move to a file byte offset. The current payload window stays armed
    /// when @p byte_offset still lies inside it.
    void seek(std::uint64_t byte_offset) {
        if (byte_offset > m_bytes.size()) {
            throw ValidationError(
                "psrio: GUPPI seek is past the end of the file");
        }
        m_pos        = byte_offset;
        m_in_payload = m_has_payload && byte_offset >= m_payload_begin &&
                       byte_offset < m_payload_end;
    }

    void rewind() { seek(0); }

    /// Parse the header at the current offset and leave the cursor on the
    /// payload that follows it. The cursor does not move when parsing fails.
    GuppiHeader read_header() {
        if (m_in_payload) {
            throw ValidationError(
                "psrio: GUPPI payload remains; finish it or seek before the "
                "next header");
        }
        if (m_pos > m_bytes.size()) {
            throw FormatError(
                "psrio: GUPPI cursor is past the end of the file");
        }
        GuppiHeader header;
        const auto consumed =
            header.parse(m_bytes.subspan(static_cast<std::size_t>(m_pos)));
        const auto header_end = m_pos + consumed;
        if (!header.has_key("BLOCSIZE")) {
            m_pos           = header_end;
            m_has_payload   = false;
            m_in_payload    = false;
            m_payload_begin = 0;
            m_payload_end   = 0;
            return header;
        }
        const auto bloc = header.get<std::int64_t>("BLOCSIZE");
        if (bloc < 0) {
            throw ValidationError("psrio: GUPPI BLOCSIZE must be >= 0");
        }
        const auto payload = static_cast<std::uint64_t>(bloc);
        if (payload > m_bytes.size() - header_end) {
            throw FormatError(
                "psrio: GUPPI payload extends past the end of the file");
        }
        m_pos           = header_end;
        m_payload_begin = header_end;
        m_payload_end   = header_end + payload;
        m_has_payload   = true;
        m_in_payload    = payload > 0U;
        return header;
    }

    /// Copy the next payload bytes. The return count is short at the end of
    /// the current payload. @p dest must have size @p nbytes.
    std::uint64_t read_bytes(std::uint64_t nbytes, std::span<std::byte> dest) {
        if (dest.size() != nbytes) {
            throw ValidationError(
                "psrio: destination size does not match requested bytes");
        }
        if (!m_in_payload) {
            throw ValidationError(
                "psrio: GUPPI read_bytes needs a header before the payload");
        }
        const auto available = m_payload_end - m_pos;
        const auto to_copy   = std::min(nbytes, available);
        if (to_copy > 0U) {
            std::memcpy(dest.data(),
                        m_bytes.data() + static_cast<std::size_t>(m_pos),
                        static_cast<std::size_t>(to_copy));
        }
        m_pos += to_copy;
        if (m_pos == m_payload_end) {
            m_in_payload = false;
        }
        return to_copy;
    }

    [[nodiscard]] std::vector<std::byte> read_bytes(std::uint64_t nbytes) {
        std::vector<std::byte> out(static_cast<std::size_t>(nbytes));
        const auto actual = read_bytes(nbytes, std::span<std::byte>(out));
        out.resize(static_cast<std::size_t>(actual));
        return out;
    }

    /// Zero-copy view of the next @p nbytes payload bytes.
    [[nodiscard]] std::span<const std::byte> view_bytes(std::uint64_t nbytes) {
        if (!m_in_payload) {
            throw ValidationError(
                "psrio: GUPPI view_bytes needs a header before the payload");
        }
        const auto available = m_payload_end - m_pos;
        if (nbytes > available) {
            throw ValidationError(
                "psrio: GUPPI view extends past the current payload");
        }
        const auto view = m_bytes.subspan(static_cast<std::size_t>(m_pos),
                                          static_cast<std::size_t>(nbytes));
        m_pos += nbytes;
        if (m_pos == m_payload_end) {
            m_in_payload = false;
        }
        return view;
    }

private:
    detail::MappedFile m_file;
    std::span<const std::byte> m_bytes;
    std::uint64_t m_pos{0};
    std::uint64_t m_payload_begin{0};
    std::uint64_t m_payload_end{0};
    bool m_has_payload{false};
    bool m_in_payload{false};
};

/// One GUPPI band, possibly split across time-ordered files.
///
/// `read_block` and `read_samples` return canonical time-major voltages.
/// Overlap samples are dropped. A `PKTIDX` jump raises `FormatError`.
class GuppiReader {
public:
    explicit GuppiReader(const std::filesystem::path& path) {
        open_one(path);
        if (m_blocks.empty()) {
            throw FormatError("psrio: GUPPI file has no data blocks");
        }
    }

    /// Time-ordered files of one frequency band.
    explicit GuppiReader(std::span<const std::filesystem::path> files) {
        if (files.empty()) {
            throw ValidationError("psrio: GUPPI file list is empty");
        }
        for (const auto& file : files) {
            open_one(file);
        }
        if (m_blocks.empty()) {
            throw FormatError("psrio: GUPPI file has no data blocks");
        }
    }

    /// The first block header of a file, read without mapping the file.
    [[nodiscard]] static GuppiHeader
    first_header(const std::filesystem::path& path) {
        const detail::ReadFile file(path, detail::Access::kNormal);
        GuppiHeader header;
        (void)read_header_at(file, 0, header);
        return header;
    }

    /// Open every file. One `OBSFREQ` is a time sequence. Several are stitched
    /// across frequency, aligned on their packet counters.
    [[nodiscard]] static GuppiSet
    open(std::span<const std::filesystem::path> files,
         const BasebandOpenOptions& options = {});

    GuppiReader(const GuppiReader&)                = delete;
    GuppiReader& operator=(const GuppiReader&)     = delete;
    GuppiReader(GuppiReader&&) noexcept            = default;
    GuppiReader& operator=(GuppiReader&&) noexcept = default;
    ~GuppiReader()                                 = default;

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

    /// On-disk payload of one block (selected channels only), including
    /// overlap samples. Empty for a zero-filled packet gap.
    [[nodiscard]] std::vector<std::byte>
    view_native(std::uint64_t block_index) {
        if (block_index >= m_blocks.size()) {
            throw ValidationError("psrio: GUPPI block index is out of range");
        }
        const auto& block = m_blocks[block_index];
        std::vector<std::byte> out;
        if (block.is_gap) {
            return out;
        }
        verify(block);
        out.resize(static_cast<std::size_t>(block.payload_bytes));
        file_for(block.file_index).read_at(block.payload, out);
        return out;
    }

    /// Ask the kernel to drop each block's cached pages once it has been
    /// read (on by default). Turn off to re-read the same data cheaply.
    void set_drop_cache(bool enable) {
        m_drop_cache = enable;
        for (auto& stored : m_files) {
            stored.file.set_drop_cache(enable);
        }
    }

    /// Open file descriptors this reader holds (at most two).
    [[nodiscard]] std::size_t open_files() const noexcept {
        return m_open.size();
    }

    std::uint64_t read_block(std::uint64_t count, std::span<std::byte> dest) {
        detail::require_block(count, dest, m_stride);
        const auto origin = m_sample;
        try {
            return read_block_from(count, dest);
        } catch (...) {
            m_sample = origin;
            throw;
        }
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

    /// Read raw baseband samples in native file layout (FTPRI for GUPPI raw)
    /// without transposing axes to canonical time-major order. Channel-major
    /// data from several antennas has one row per antenna and channel.
    std::uint64_t read_native(std::uint64_t count, std::span<std::byte> dest) {
        detail::require_block(count, dest, m_stride);
        const auto origin = m_sample;
        try {
            return read_native_from(count, dest);
        } catch (...) {
            m_sample = origin;
            throw;
        }
    }

    std::uint64_t read_voltages(std::uint64_t nsamps,
                                VoltageRead how,
                                std::span<std::byte> dest) {
        detail::require_dual_pol_bytes(nsamps, dest, m_header, m_stride);
        const auto take_total = std::min(nsamps, available());
        if (take_total == 0U) {
            return 0U;
        }
        if (how.order != VoltageOrder::kFreqMajor || !channel_major_copy()) {
            const auto needed = static_cast<std::size_t>(take_total * m_stride);
            if (m_scratch_bytes.size() < needed) {
                m_scratch_bytes.resize(needed);
            }
            const std::span<std::byte> native(m_scratch_bytes.data(), needed);
            const auto got = read_block(take_total, native);
            detail::arrange_dual_pol(
                native.first(static_cast<std::size_t>(got * m_stride)), got,
                nsamps, m_header.nchan, m_header.nbit,
                how.frequency_ascending && m_header.foff < 0.0,
                how.order == VoltageOrder::kFreqMajor, dest);
            return got;
        }
        return read_channel_major(
            nsamps, how.frequency_ascending && (m_header.foff < 0.0), dest);
    }

    [[nodiscard]] static std::size_t num_groups() noexcept { return 1; }

    [[nodiscard]] std::vector<std::uint64_t>
    group_nchans(VoltageRead /*how*/ = {}) const {
        return {m_header.nchan};
    }

    /// Keep only channels `[begin, end)` of the current channel axis, in
    /// recorded order. Channel-major blocks hold each channel contiguously, so
    /// the dropped channels' bytes are never read. Resets the cursor.
    void select_channels(std::uint64_t begin, std::uint64_t end) {
        if (begin >= end || end > m_header.nchan) {
            throw ValidationError("psrio: channel selection is out of range");
        }
        if (!channel_major_copy()) {
            throw ValidationError("psrio: GUPPI channel selection needs "
                                  "channel-major data from one antenna");
        }
        const auto disk_begin = m_chan_begin + begin;
        const auto disk_end   = m_chan_begin + end;
        m_header.fch1 += static_cast<double>(begin) * m_header.foff;
        m_header.nchan = end - begin;
        m_header.bandwidth =
            std::abs(m_header.foff) * static_cast<double>(m_header.nchan);
        m_header.center_frequency =
            m_header.fch1 +
            (m_header.foff * (static_cast<double>(m_header.nchan) - 1.0) / 2.0);
        m_chan_begin           = disk_begin;
        m_chan_end             = disk_end;
        const auto offset_bin  = m_layout.offset_binary;
        m_stride               = m_header.bytes_per_sample();
        m_layout               = layout();
        m_layout.offset_binary = offset_bin;
        for (auto& block : m_blocks) {
            if (!block.is_gap) {
                select_payload(block);
            }
        }
        m_sample = 0;
    }

    /// Index of the first sample on the recorder's packet-counter grid
    /// (`PKTIDX` times samples per packet). Empty without `PKTIDX` and
    /// `PKTSIZE`, which also leave `tstart` unadjusted for the counter.
    /// @throws FormatError if the index does not fit in 63 bits.
    [[nodiscard]] std::optional<std::int64_t> packet_start_sample() const {
        if (m_blocks.empty() || !m_blocks.front().has_pktidx ||
            !m_proto.has_key("PKTSIZE")) {
            return std::nullopt;
        }
        const auto& block = m_blocks.front();
        const auto step =
            packet_step(m_proto, block.valid * m_disk_stride, block.valid);
        if (step == 0U || block.valid % step != 0U) {
            return std::nullopt;
        }
        const auto per_packet = static_cast<std::int64_t>(block.valid / step);
        // Half the range, so that two bands can be compared.
        constexpr auto kMax = std::numeric_limits<std::int64_t>::max() / 2;
        if (per_packet > 0 && (block.pktidx > kMax / per_packet ||
                               block.pktidx < -(kMax / per_packet))) {
            throw FormatError(fmt::format(
                "psrio: GUPPI PKTIDX {} is out of range", block.pktidx));
        }
        return block.pktidx * per_packet;
    }

    /// Valid (overlap-free) samples in one recorded block.
    [[nodiscard]] std::uint64_t native_block_nsamps() const noexcept {
        return m_blocks.empty() ? 0U : m_blocks.front().valid;
    }

    std::uint64_t read_groups(std::uint64_t nsamps,
                              VoltageRead how,
                              std::span<std::span<std::byte>> dest_groups) {
        if (dest_groups.size() != 1U) {
            throw ValidationError(
                "psrio: dest_groups size must match num_groups()");
        }
        const auto dest = detail::group_dest(dest_groups[0], nsamps, m_stride);
        const bool freq_major = how.order == VoltageOrder::kFreqMajor;
        std::uint64_t got     = 0;
        if (freq_major && channel_major_copy()) {
            got = read_channel_major(
                nsamps, how.frequency_ascending && (m_header.foff < 0.0), dest);
        } else {
            got = read_voltages(nsamps, how, dest);
        }
        detail::zero_voltage_tail(
            dest, m_header.nchan, nsamps, got,
            m_header.nchan == 0U ? 0U : m_stride / m_header.nchan, freq_major);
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

    /// Zero-filled samples (lost packets) in `[start, start + count)`.
    [[nodiscard]] std::vector<SampleSpan> gap_spans(std::uint64_t start,
                                                    std::uint64_t count) const {
        std::vector<SampleSpan> out;
        if (count == 0U || m_dropped_samples == 0U ||
            start >= m_header.nsamples) {
            return out;
        }
        const auto stop   = start + std::min(count, m_header.nsamples - start);
        const auto* block = &find_block(start);
        auto index        = static_cast<std::size_t>(block - m_blocks.data());
        for (; index < m_blocks.size(); ++index) {
            const auto& item = m_blocks[index];
            if (item.first >= stop) {
                break;
            }
            if (!item.is_gap) {
                continue;
            }
            const auto lo = std::max(start, item.first);
            const auto hi = std::min(stop, item.first + item.valid);
            if (lo < hi) {
                out.push_back({.start = lo, .count = hi - lo});
            }
        }
        return out;
    }

    [[nodiscard]] std::uint64_t dropped_packets() const noexcept {
        return m_dropped_packets;
    }

    [[nodiscard]] std::uint64_t dropped_samples() const noexcept {
        return m_dropped_samples;
    }

    template <typename T>
    std::uint64_t read_samples(std::uint64_t count, std::span<T> dest) {
        detail::require_values(count, std::span<const T>(dest), m_header);
        const auto take = std::min(count, available());
        if (take == 0U) {
            return 0U;
        }
        const auto needed = static_cast<std::size_t>(take * m_stride);
        if (m_scratch_bytes.size() < needed) {
            m_scratch_bytes.resize(needed);
        }
        const std::span<std::byte> packed(m_scratch_bytes.data(), needed);
        const auto got         = read_block(take, packed);
        const auto values      = got * m_header.values_per_sample();
        auto geometry          = m_layout;
        geometry.channel_major = false;
        geometry.pol_major     = false;
        geometry.offset_binary = false;
        if constexpr (kIsBasebandComplex<T>) {
            detail::unpack_complex(
                packed.first(static_cast<std::size_t>(got * m_stride)),
                dest.first(static_cast<std::size_t>(values)), geometry);
        } else {
            detail::unpack_components(
                packed.first(static_cast<std::size_t>(got * m_stride)),
                dest.first(static_cast<std::size_t>(values)), geometry);
        }
        return got;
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

private:
    /// read_block's loop; the caller restores the cursor if it throws.
    std::uint64_t read_block_from(std::uint64_t count,
                                  std::span<std::byte> dest) {
        std::uint64_t done = 0;
        while (done < count) {
            const auto left = available();
            if (left == 0U) {
                break;
            }
            const auto& block = find_block(m_sample);
            const auto into   = m_sample - block.first;
            const auto room   = block.valid - into;
            const auto take   = std::min(count - done, room);
            const auto dest_slice =
                dest.subspan(static_cast<std::size_t>(done * m_stride),
                             static_cast<std::size_t>(take * m_stride));
            if (block.is_gap) {
                std::memset(dest_slice.data(), 0, dest_slice.size());
            } else if (row_copy() || !m_layout.channel_major) {
                // Read just this span, packed as a block of `take` samples.
                const auto stage = staging(take * m_stride);
                read_span(block, into, take, stage, take, 0, false, false);
                detail::copy_to_canonical(stage, take, 0, take, m_layout,
                                          dest_slice);
            } else {
                const auto stage = staging(block.payload_bytes);
                read_whole(block, stage);
                detail::copy_to_canonical(stage, block.native_ntime, into, take,
                                          m_layout, dest_slice);
            }
            finish(block, into + take);
            m_sample += take;
            done += take;
        }
        return done;
    }

    /// read_native's loop; the caller restores the cursor if it throws.
    std::uint64_t read_native_from(std::uint64_t count,
                                   std::span<std::byte> dest) {
        const auto rows      = native_rows();
        const auto row_bytes = rows > 0U ? (m_stride / rows) : m_stride;
        std::uint64_t done   = 0;
        while (done < count) {
            const auto left = available();
            if (left == 0U) {
                break;
            }
            const auto& block = find_block(m_sample);
            const auto into   = m_sample - block.first;
            const auto room   = block.valid - into;
            const auto take   = std::min(count - done, room);

            if (block.is_gap) {
                if (!m_layout.channel_major) {
                    const auto dest_slice =
                        dest.subspan(static_cast<std::size_t>(done * m_stride),
                                     static_cast<std::size_t>(take * m_stride));
                    std::memset(dest_slice.data(), 0, dest_slice.size());
                } else {
                    for (std::uint64_t row = 0; row < rows; ++row) {
                        auto* dst_row = dest.data() +
                                        static_cast<std::size_t>(
                                            ((row * count) + done) * row_bytes);
                        std::memset(dst_row, 0,
                                    static_cast<std::size_t>(take * row_bytes));
                    }
                }
            } else if (!m_layout.channel_major || row_copy()) {
                read_span(block, into, take, dest, count, done, false, true);
            } else {
                // Channels are not whole bytes: transpose the whole block.
                const auto stage = staging(block.payload_bytes);
                read_whole(block, stage);
                const auto dest_slice =
                    dest.subspan(static_cast<std::size_t>(done * m_stride),
                                 static_cast<std::size_t>(take * m_stride));
                detail::copy_to_canonical(stage, block.native_ntime, into, take,
                                          m_layout, dest_slice);
            }
            finish(block, into + take);
            m_sample += take;
            done += take;
        }
        return done;
    }

    /// Copies channel-major blocks into an `FTPRI` destination holding
    /// `nsamps` samples per channel, optionally reversing the channels.
    std::uint64_t read_channel_major(std::uint64_t nsamps,
                                     bool reverse_channels,
                                     std::span<std::byte> dest) {
        const auto pol_dim_bytes =
            static_cast<std::size_t>(m_stride / m_header.nchan);
        const auto origin  = m_sample;
        std::uint64_t done = 0;
        try {
            while (done < nsamps) {
                const auto left = available();
                if (left == 0U) {
                    break;
                }
                const auto& block = find_block(m_sample);
                const auto into   = m_sample - block.first;
                const auto room   = block.valid - into;
                const auto take   = std::min(nsamps - done, room);

                if (block.is_gap) {
                    for (std::uint64_t c = 0; c < m_header.nchan; ++c) {
                        const auto dest_c =
                            reverse_channels ? (m_header.nchan - 1U - c) : c;
                        auto* dst_c =
                            dest.data() +
                            static_cast<std::size_t>(
                                ((dest_c * nsamps) + done) * pol_dim_bytes);
                        std::memset(
                            dst_c, 0,
                            static_cast<std::size_t>(take * pol_dim_bytes));
                    }
                } else {
                    read_span(block, into, take, dest, nsamps, done,
                              reverse_channels, true);
                }
                finish(block, into + take);
                m_sample += take;
                done += take;
            }
        } catch (...) {
            m_sample = origin;
            throw;
        }
        return done;
    }

    /// Rows of a channel-major block: one per antenna and channel.
    [[nodiscard]] std::uint64_t native_rows() const noexcept {
        return m_header.nants * m_header.nchan;
    }

    /// Channel-major rows of whole bytes: a span of samples is one copy per
    /// row.
    [[nodiscard]] bool row_copy() const noexcept {
        const auto rows = native_rows();
        return m_layout.channel_major && rows != 0U && m_stride % rows == 0U;
    }

    /// Whole-byte channel-major data from one antenna, the layout group reads
    /// and channel selection work on.
    [[nodiscard]] bool channel_major_copy() const noexcept {
        return row_copy() && m_header.nants == 1U;
    }

    struct StoredFile {
        detail::ReadFile file;
    };

    /// Header bytes read in one request; longer headers are read again.
    static constexpr std::uint64_t kHeaderProbeBytes = std::uint64_t{32} << 10U;
    /// File descriptors kept open while streaming.
    static constexpr std::size_t kOpenFiles = 2;
    /// Bytes of a header card's keyword field.
    static constexpr std::size_t kKeywordBytes = 8;

    /// Parse the block header at byte @p offset of @p file.
    static std::uint64_t read_header_at(const detail::ReadFile& file,
                                        std::uint64_t offset,
                                        GuppiHeader& header) {
        if (offset >= file.size() || file.size() - offset < kRecordBytes) {
            throw FormatError("psrio: GUPPI trailing bytes are not a header");
        }
        const auto left    = file.size() - offset;
        const auto largest = std::min<std::uint64_t>(
            left, (kMaxHeaderRecords * kRecordBytes) + kDirectioAlignBytes);
        auto want = std::min(left, kHeaderProbeBytes);
        std::vector<std::byte> buffer;
        while (true) {
            buffer.resize(static_cast<std::size_t>(want));
            file.read_at(offset, buffer);
            try {
                return header.parse(buffer);
            } catch (const FormatError&) {
                if (want >= largest) {
                    throw;
                }
                want = largest;
            }
        }
    }

    struct Block {
        std::uint64_t file_index{0};
        std::uint64_t disk_payload{0};
        std::uint64_t payload{0};
        std::uint64_t payload_bytes{0};
        std::uint64_t native_ntime{0};
        std::uint64_t valid{0};
        std::uint64_t first{0};
        std::int64_t pktidx{0};
        std::uint64_t header_offset{0};
        bool has_pktidx{false};
        bool is_gap{false};
        /// False until the header on disk has been checked against the index.
        mutable bool verified{true};
    };

    /// Bytes of one channel at one sample (all polarisations, components).
    [[nodiscard]] std::uint64_t pol_bytes() const noexcept {
        return m_disk_nchan == 0U ? 0U : m_disk_stride / m_disk_nchan;
    }

    /// Narrow a channel-major block's payload to the selected channels.
    void select_payload(Block& block) const noexcept {
        if (m_chan_begin == 0U && m_chan_end == m_disk_nchan) {
            block.payload       = block.disk_payload;
            block.payload_bytes = block.native_ntime * m_disk_stride;
            return;
        }
        block.payload = block.disk_payload +
                        (m_chan_begin * block.native_ntime * pol_bytes());
        block.payload_bytes =
            (m_chan_end - m_chan_begin) * block.native_ntime * pol_bytes();
    }

    void open_one(const std::filesystem::path& path) {
        StoredFile stored;
        stored.file = detail::ReadFile(path);
        stored.file.set_drop_cache(m_drop_cache);
        m_files.push_back(std::move(stored));
        if (m_header.filename.empty()) {
            m_header.filename = path.string();
        }
        const auto index = m_files.size() - 1U;
        index_file(index);
        m_files[index].file.close_fd();
    }

    /// Index every block of a file. A file of equal blocks whose last header
    /// continues the first one's PKTIDX run is indexed from those two
    /// headers; the blocks between are checked when first read. Any other
    /// file has every header read.
    void index_file(std::uint64_t file_index) {
        const auto& file = m_files[file_index].file;
        const auto size  = file.size();
        GuppiHeader first;
        const auto consumed = read_header_at(file, 0, first);
        const auto bloc     = block_size(first);
        if (bloc > size - consumed) {
            throw FormatError(
                "psrio: GUPPI payload extends past the end of the file");
        }
        adopt(first, file_index, consumed, bloc);
        detail::require_sample_time(m_header.tsamp, m_header.filename);
        if (index_uniform(file_index, first, consumed, bloc)) {
            return;
        }
        // Walk the headers after the first block.
        std::uint64_t pos = consumed + bloc;
        while (pos < size) {
            GuppiHeader header;
            const auto used    = read_header_at(file, pos, header);
            const auto bytes   = block_size(header);
            const auto payload = pos + used;
            if (bytes > size - payload) {
                throw FormatError(
                    "psrio: GUPPI payload extends past the end of the file");
            }
            adopt(header, file_index, payload, bytes);
            m_blocks.back().header_offset = pos;
            pos                           = payload + bytes;
        }
    }

    /// Index a file of equal blocks from its first and last headers.
    bool index_uniform(std::uint64_t file_index,
                       const GuppiHeader& first,
                       std::uint64_t consumed,
                       std::uint64_t bloc) {
        const auto& file       = m_files[file_index].file;
        const auto block_bytes = consumed + bloc;
        const auto head_pktidx = m_blocks.back().pktidx;
        const auto head_valid  = m_blocks.back().valid;
        if (!m_blocks.back().has_pktidx || block_bytes == 0U ||
            file.size() % block_bytes != 0U) {
            return false;
        }
        const auto nblocks = file.size() / block_bytes;
        if (nblocks < 2U) {
            return nblocks == 1U;
        }
        const auto step = static_cast<std::int64_t>(
            packet_step(first, head_valid * m_disk_stride, head_valid));
        // The last header must start where equal blocks would put it: the
        // same first keyword, the same size and keys, and the PKTIDX that
        // continues the first block. Anything else (a header read from the
        // middle of another block) means the blocks differ; walk them all.
        const auto last_offset = (nblocks - 1U) * block_bytes;
        std::array<std::byte, kKeywordBytes> head_key{};
        std::array<std::byte, kKeywordBytes> last_key{};
        file.read_at(0, head_key);
        file.read_at(last_offset, last_key);
        if (head_key != last_key) {
            return false;
        }
        GuppiHeader last;
        try {
            if (read_header_at(file, last_offset, last) != consumed ||
                last.size() != first.size() || block_size(last) != bloc ||
                !same_band(first, last) || !last.has_key("PKTIDX") ||
                last.int_or("PKTIDX", std::int64_t{0}) !=
                    head_pktidx +
                        (static_cast<std::int64_t>(nblocks - 1U) * step)) {
                return false;
            }
        } catch (const FormatError&) {
            return false;
        } catch (const ValidationError&) {
            return false;
        }
        auto header = first;
        for (std::uint64_t block = 1; block < nblocks; ++block) {
            header.set("PKTIDX",
                       head_pktidx + (static_cast<std::int64_t>(block) * step));
            adopt(header, file_index, (block * block_bytes) + consumed, bloc);
            m_blocks.back().header_offset = block * block_bytes;
            m_blocks.back().verified      = block == nblocks - 1U;
        }
        return true;
    }

    [[nodiscard]] static std::uint64_t block_size(const GuppiHeader& header) {
        if (!header.has_key("BLOCSIZE")) {
            throw FormatError("psrio: GUPPI block is missing BLOCSIZE");
        }
        const auto bloc = header.int_or("BLOCSIZE", std::int64_t{-1});
        if (bloc < 0) {
            throw ValidationError("psrio: GUPPI BLOCSIZE must be >= 0");
        }
        return static_cast<std::uint64_t>(bloc);
    }

    /// The open file behind @p file_index, keeping at most kOpenFiles open.
    detail::ReadFile& file_for(std::uint64_t file_index) {
        auto& file = m_files[file_index].file;
        if (!file.is_open()) {
            file.ensure_open();
            m_open.push_back(file_index);
            while (m_open.size() > kOpenFiles) {
                m_files[m_open.front()].file.close_fd();
                m_open.erase(m_open.begin());
            }
        }
        return file;
    }

    /// Check a block indexed without reading its header.
    void verify(const Block& block) {
        if (block.verified) {
            return;
        }
        GuppiHeader header;
        const auto used = read_header_at(file_for(block.file_index),
                                         block.header_offset, header);
        if (block.header_offset + used != block.disk_payload ||
            block_size(header) != block.native_ntime * m_disk_stride ||
            !same_band(m_proto, header) || !header.has_key("PKTIDX") ||
            header.int_or("PKTIDX", std::int64_t{0}) != block.pktidx) {
            throw FormatError(fmt::format(
                "psrio: GUPPI block header at byte {} of '{}' does not match "
                "the file's first and last headers",
                block.header_offset,
                m_files[block.file_index].file.path().string()));
        }
        block.verified = true;
    }

    /// A reusable buffer of @p bytes bytes for one block's samples.
    std::span<std::byte> staging(std::uint64_t bytes) {
        if (m_stage.size() < bytes) {
            m_stage.resize(static_cast<std::size_t>(bytes));
        }
        return {m_stage.data(), static_cast<std::size_t>(bytes)};
    }

    /// The whole (selected) payload of a block.
    void read_whole(const Block& block, std::span<std::byte> out) {
        verify(block);
        file_for(block.file_index).read_at(block.payload, out);
    }

    /// Samples `[into, into + take)` of a data block. Channel-major data
    /// lands row by row (one row per antenna and channel) at
    /// `((row * dest_nsamps) + dest_first)` samples (rows reversed if asked,
    /// for one antenna only); time-major data lands contiguously at sample
    /// `dest_first`. Each row is one positioned read.
    void read_span(const Block& block,
                   std::uint64_t into,
                   std::uint64_t take,
                   std::span<std::byte> dest,
                   std::uint64_t dest_nsamps,
                   std::uint64_t dest_first,
                   bool reverse_channels,
                   bool offset_binary) {
        verify(block);
        const auto& file = file_for(block.file_index);
        if (!m_layout.channel_major) {
            const auto slice =
                dest.subspan(static_cast<std::size_t>(dest_first * m_stride),
                             static_cast<std::size_t>(take * m_stride));
            file.read_at(block.payload + (into * m_stride), slice);
            if (offset_binary && m_layout.offset_binary) {
                detail::apply_offset_binary(slice);
            }
            return;
        }
        const auto rows = native_rows();
        const auto pol  = m_stride / rows;
        if (into == 0U && take == block.native_ntime && dest_first == 0U &&
            dest_nsamps == take && (!reverse_channels || rows == 1U)) {
            // A whole block in recorded order is the selected payload as it
            // sits on disk: one read.
            const auto slice =
                dest.first(static_cast<std::size_t>(block.payload_bytes));
            file.read_at(block.payload, slice);
            if (offset_binary && m_layout.offset_binary) {
                detail::apply_offset_binary(slice);
            }
            return;
        }
        for (std::uint64_t c = 0; c < rows; ++c) {
            const auto dest_c = reverse_channels ? (rows - 1U - c) : c;
            const auto slice =
                dest.subspan(static_cast<std::size_t>(
                                 ((dest_c * dest_nsamps) + dest_first) * pol),
                             static_cast<std::size_t>(take * pol));
            file.read_at(block.payload +
                             (((c * block.native_ntime) + into) * pol),
                         slice);
            if (offset_binary && m_layout.offset_binary) {
                detail::apply_offset_binary(slice);
            }
        }
    }

    /// Drop a block's cached pages once the reader has passed its end.
    void finish(const Block& block, std::uint64_t reached) {
        if (block.is_gap || reached < block.valid || !m_drop_cache) {
            return;
        }
        file_for(block.file_index)
            .release(block.disk_payload, block.native_ntime * m_disk_stride);
    }

    void adopt(const GuppiHeader& header,
               std::uint64_t file_index,
               std::uint64_t payload,
               std::uint64_t bloc) {
        const auto native  = header.ntime();
        const auto overlap = header.int_or("OVERLAP", std::int64_t{0});
        if (native <= 0 || overlap < 0 || overlap >= native) {
            throw ValidationError(
                "psrio: GUPPI overlap does not fit in the block");
        }
        if (m_blocks.empty()) {
            const auto filename   = m_header.filename;
            m_proto               = header;
            m_header              = header.to_baseband_header();
            m_header.filename     = filename;
            m_header.nsamples     = 0;
            m_header.has_nsamples = true;
            m_layout              = layout();
            m_layout.offset_binary =
                header.has_key("PKTFMT") &&
                equals_ignore_case(header.string_or("PKTFMT", ""), "VDIF");
            m_stride      = m_header.bytes_per_sample();
            m_disk_stride = m_stride;
            m_disk_nchan  = m_header.nchan;
            m_chan_end    = m_header.nchan;
        } else if (!same_band(m_proto, header)) {
            throw ValidationError(
                "psrio: GUPPI blocks do not share a geometry");
        }
        const auto native_u = static_cast<std::uint64_t>(native);
        if (m_disk_stride == 0U || bloc != native_u * m_disk_stride) {
            throw ValidationError(
                "psrio: GUPPI BLOCSIZE does not match the geometry");
        }
        Block block;
        block.file_index    = file_index;
        block.disk_payload  = payload;
        block.payload       = payload;
        block.payload_bytes = bloc;
        block.native_ntime  = native_u;
        block.valid         = native_u - static_cast<std::uint64_t>(overlap);
        select_payload(block);
        block.first      = m_header.nsamples;
        block.has_pktidx = header.has_key("PKTIDX");
        if (block.has_pktidx) {
            block.pktidx = header.int_or("PKTIDX", std::int64_t{0});
            // Leaves room to add the packets of a whole file.
            constexpr std::int64_t kMaxPktidx = 4'611'686'018'427'387'904;
            if (block.pktidx > kMaxPktidx || block.pktidx < -kMaxPktidx) {
                throw FormatError(fmt::format(
                    "psrio: GUPPI PKTIDX {} is out of range", block.pktidx));
            }
        }
        if (!m_blocks.empty()) {
            if (!block.has_pktidx || !m_blocks.back().has_pktidx) {
                throw FormatError(
                    "psrio: GUPPI PKTIDX is required across blocks");
            }
            if (block.pktidx < m_blocks.back().pktidx) {
                throw FormatError("psrio: GUPPI PKTIDX moved backward");
            }
            const auto step = static_cast<std::int64_t>(
                packet_step(header, block.valid * m_disk_stride, block.valid));
            const auto expected = m_blocks.back().pktidx + step;
            if (block.pktidx > expected) {
                const auto diff = block.pktidx - expected;
                static constexpr std::uint64_t kMaxPacketJump = 10'000'000;
                if (std::cmp_greater(diff, kMaxPacketJump)) {
                    throw FormatError(fmt::format(
                        "psrio: GUPPI PKTIDX jump from {} to {} exceeds "
                        "maximum allowed gap ({})",
                        m_blocks.back().pktidx, block.pktidx, kMaxPacketJump));
                }
                std::uint64_t dropped_samps = 0;
                if (step > 0 && block.valid > 0 &&
                    block.valid % static_cast<std::uint64_t>(step) == 0U) {
                    dropped_samps =
                        static_cast<std::uint64_t>(diff) *
                        (block.valid / static_cast<std::uint64_t>(step));
                } else {
                    const auto width = header.packet_bytes();
                    if (width > 0 && m_disk_stride > 0) {
                        dropped_samps =
                            (static_cast<std::uint64_t>(diff) * width) /
                            m_disk_stride;
                    } else {
                        dropped_samps = static_cast<std::uint64_t>(diff);
                    }
                }
                m_dropped_packets += static_cast<std::uint64_t>(diff);
                m_dropped_samples += dropped_samps;

                Block gap_block;
                gap_block.first      = m_header.nsamples;
                gap_block.valid      = dropped_samps;
                gap_block.is_gap     = true;
                gap_block.has_pktidx = true;
                gap_block.pktidx     = expected;
                m_header.nsamples += dropped_samps;
                m_blocks.push_back(gap_block);
            } else if (block.pktidx < expected) {
                throw FormatError(
                    fmt::format("psrio: GUPPI PKTIDX jumped from {} to {}",
                                m_blocks.back().pktidx, block.pktidx));
            }
        }
        block.first = m_header.nsamples;
        m_header.nsamples += block.valid;
        m_blocks.push_back(block);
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

    [[nodiscard]] const Block& find_block(std::uint64_t sample) const {
        std::size_t lower = 0;
        std::size_t upper = m_blocks.size();
        while (lower + 1U < upper) {
            const auto mid = lower + ((upper - lower) / 2U);
            if (m_blocks[mid].first <= sample) {
                lower = mid;
            } else {
                upper = mid;
            }
        }
        return m_blocks[lower];
    }

    [[nodiscard]] static bool same_band(const GuppiHeader& first,
                                        const GuppiHeader& other) {
        if (first.int_or("OBSNCHAN", 0) != other.int_or("OBSNCHAN", 0) ||
            first.int_or("NPOL", 1) != other.int_or("NPOL", 1) ||
            first.int_or("NBITS", 8) != other.int_or("NBITS", 8) ||
            first.int_or("NANTS", 1) != other.int_or("NANTS", 1) ||
            first.int_or("BLOCSIZE", 0) != other.int_or("BLOCSIZE", 0) ||
            first.int_or("OVERLAP", 0) != other.int_or("OVERLAP", 0)) {
            return false;
        }
        if (first.real_or("TBIN", 0.0) != other.real_or("TBIN", 0.0) ||
            first.real_or("OBSFREQ", 0.0) != other.real_or("OBSFREQ", 0.0) ||
            first.channel_spacing() != other.channel_spacing()) {
            return false;
        }
        return equals_ignore_case(first.string_or("PKTFMT", ""),
                                  other.string_or("PKTFMT", ""));
    }

    [[nodiscard]] static std::uint64_t
    packet_step(const GuppiHeader& header,
                std::uint64_t valid_bytes,
                std::uint64_t valid_samples) {
        if (!header.has_key("PKTSIZE")) {
            return valid_samples;
        }
        const auto packet = header.int_or("PKTSIZE", std::int64_t{0});
        if (packet <= 0) {
            throw ValidationError("psrio: GUPPI PKTSIZE must be positive");
        }
        if (equals_ignore_case(header.string_or("PKTFMT", ""), "1SFA") &&
            header.int_or("NBITS", std::int64_t{8}) == 2 && packet % 4 != 0) {
            throw ValidationError(
                "psrio: GUPPI 2-bit PKTSIZE is not divisible by 4");
        }
        const auto width = header.packet_bytes();
        if (width == 0U || valid_bytes % width != 0U) {
            throw ValidationError(
                "psrio: GUPPI valid block is not a whole number of packets");
        }
        return valid_bytes / width;
    }

    [[nodiscard]] static bool equals_ignore_case(std::string_view left,
                                                 std::string_view right) {
        if (left.size() != right.size()) {
            return false;
        }
        for (std::size_t index = 0; index < left.size(); ++index) {
            const auto a = static_cast<unsigned char>(left[index]);
            const auto b = static_cast<unsigned char>(right[index]);
            if (std::tolower(a) != std::tolower(b)) {
                return false;
            }
        }
        return true;
    }

    BasebandHeader m_header;
    std::uint64_t m_sample{0};
    std::uint64_t m_stride{0};
    std::uint64_t m_disk_stride{0};
    std::uint64_t m_disk_nchan{0};
    std::uint64_t m_chan_begin{0};
    std::uint64_t m_chan_end{0};
    std::vector<std::byte> m_scratch_bytes;
    std::vector<std::byte> m_stage;
    std::vector<StoredFile> m_files;
    std::vector<std::size_t> m_open;
    bool m_drop_cache{true};
    std::vector<Block> m_blocks;
    GuppiHeader m_proto;
    detail::BasebandLayout m_layout;
    std::uint64_t m_dropped_packets{0};
    std::uint64_t m_dropped_samples{0};
};

/// Type-erased GUPPI set: one band, or several bands stitched in frequency.
class GuppiSet : public BasebandSource {
public:
    [[nodiscard]] static GuppiSet
    open(std::span<const std::filesystem::path> files,
         const BasebandOpenOptions& options = {});

private:
    explicit GuppiSet(BasebandSource source)
        : BasebandSource(std::move(source)) {}
};

inline GuppiSet GuppiReader::open(std::span<const std::filesystem::path> files,
                                  const BasebandOpenOptions& options) {
    return GuppiSet::open(files, options);
}

inline GuppiSet GuppiSet::open(std::span<const std::filesystem::path> files,
                               const BasebandOpenOptions& options) {
    if (files.empty()) {
        throw ValidationError("psrio: GUPPI file list is empty");
    }
    struct Group {
        double frequency{0.0};
        GuppiHeader header;
        std::vector<std::filesystem::path> paths;
        std::vector<std::int64_t> packet_index;
    };
    std::vector<Group> groups;
    for (const auto& file : files) {
        const auto header = GuppiReader::first_header(file);
        if (!header.has_key("OBSFREQ")) {
            throw FormatError("psrio: GUPPI header missing OBSFREQ");
        }
        const auto frequency = header.real_or("OBSFREQ", 0.0);
        const auto packet    = header.int_or("PKTIDX", std::int64_t{0});
        const auto found =
            std::ranges::find_if(groups, [&](const Group& group) {
                return group.frequency == frequency;
            });
        if (found == groups.end()) {
            groups.push_back(Group{
                .frequency    = frequency,
                .header       = header,
                .paths        = {file},
                .packet_index = {packet},
            });
        } else {
            found->paths.push_back(file);
            found->packet_index.push_back(packet);
        }
    }
    std::vector<BasebandSource> bands;
    bands.reserve(groups.size());
    StitchOptions stitch{
        .require_contiguous = options.require_contiguous,
        .start_samples      = {},
        .nthreads           = options.nthreads,
    };
    bool counted = true;
    for (auto& group : groups) {
        // Bands with no channel in range are skipped before their files are
        // opened.
        std::pair<std::uint64_t, std::uint64_t> selected{0, 0};
        if (options.freq_range_mhz) {
            const auto [low, high] = *options.freq_range_mhz;
            // Channels are visited one by one, so first check that a block
            // with OBSNCHAN of them can be in the file.
            std::error_code error;
            const auto bytes =
                std::filesystem::file_size(group.paths.front(), error);
            if (group.header.ntime() <= 0 || error ||
                std::cmp_greater(
                    group.header.int_or("BLOCSIZE", std::int64_t{0}), bytes)) {
                throw FormatError(
                    "psrio: GUPPI payload extends past the end of the file");
            }
            selected =
                channels_in_range(group.header.to_baseband_header(), low, high);
            if (selected.first == selected.second) {
                continue;
            }
        }
        std::vector<std::size_t> order(group.paths.size());
        for (std::size_t index = 0; index < order.size(); ++index) {
            order[index] = index;
        }
        std::ranges::stable_sort(
            order, [&](std::size_t left, std::size_t right) {
                return group.packet_index[left] < group.packet_index[right];
            });
        std::vector<std::filesystem::path> ordered;
        ordered.reserve(order.size());
        for (const auto index : order) {
            ordered.push_back(std::move(group.paths[index]));
        }
        GuppiReader reader(std::span<const std::filesystem::path>(
            ordered.data(), ordered.size()));
        reader.set_drop_cache(options.drop_cache);
        if (options.freq_range_mhz) {
            const auto [begin, end] = selected;
            if (end - begin != reader.nchan()) {
                reader.select_channels(begin, end);
            }
        }
        const auto start = reader.packet_start_sample();
        counted          = counted && start.has_value();
        stitch.start_samples.push_back(start.value_or(0));
        bands.emplace_back(std::move(reader));
    }
    if (bands.empty()) {
        throw ValidationError(
            "psrio: no GUPPI channel lies in the requested frequency range");
    }
    if (bands.size() == 1U) {
        return GuppiSet{std::move(bands.front())};
    }
    if (!counted) {
        stitch.start_samples.clear();
    }
    return GuppiSet{
        BasebandSource{FrequencyStitch{std::move(bands), std::move(stitch)}}};
}

static_assert(concepts::BasebandReader<GuppiReader>);

} // namespace psrio::formats::guppi
