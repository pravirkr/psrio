#pragma once

#include "psrio/astro.hpp"
#include "psrio/common/types.hpp"
#include "psrio/detail/endian.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/detail/parallel.hpp"
#include "psrio/detail/readahead.hpp"
#include "psrio/detail/rfile.hpp"
#include "psrio/detail/skip.hpp"
#include "psrio/formats/psrfits/table.hpp"
#include "psrio/formats/sigproc/header.hpp"
#include "psrio/packed.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <exception>
#include <filesystem>
#include <fmt/format.h>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace psrio::formats::psrfits {

/// Fixed dspsr quantization levels for 2-bit search-mode PSRFITS.
inline constexpr std::array<float, 4> kTwoBit{-2.0F, -0.5F, 0.5F, 2.0F};

} // namespace psrio::formats::psrfits

namespace psrio::formats::psrfits::detail {

inline constexpr double kFreqAtolMhz = 1.0e-4;

/// Row tag of a staging buffer that holds no complete row.
inline constexpr auto kNoRow = std::numeric_limits<std::uint64_t>::max();

struct DataLayout {
    std::array<int, 3> shape{};
    int time_axis{0};
    int pol_axis{1};
    int chan_axis{2};
    int elem_size{1};
    int group{1};
    int stride{0};
    bool fast{false};
    bool raw_contiguous{false};
    bool little_endian_i16{false};
};

struct PolPlan {
    bool sum{false};
};

[[nodiscard]] inline PolPlan plan_polarisation(std::string_view type,
                                               int npol) {
    PolPlan plan;
    const auto fail = [&](std::string_view message) {
        throw FormatError(std::string{message});
    };
    int allowed_a = 0;
    int allowed_b = 0;
    bool sum      = false;
    if (type == "AABB" || type == "XXYY" || type == "LLRR") {
        allowed_a = 2;
        sum       = true;
    } else if (type == "AABBCRCI" || type == "XXYYCRCI" || type == "LLRRCRCI") {
        allowed_a = 4;
        sum       = true;
    } else if (type == "INTEN" || type == "AA+BB") {
        allowed_a = 1;
    } else if (type == "STOKE" || type == "STOKES" || type == "IQUV") {
        allowed_a = 1;
        allowed_b = 4;
    } else {
        fail(
            fmt::format("psrio: unsupported PSRFITS POL_TYPE '{}' with NPOL {}",
                        type, npol));
    }
    if (npol != allowed_a && npol != allowed_b) {
        fail(fmt::format(
            "psrio: PSRFITS POL_TYPE '{}' is inconsistent with NPOL {}", type,
            npol));
    }
    plan.sum = sum;
    return plan;
}

[[nodiscard]] inline DataLayout make_layout(const Cards& header,
                                            const Column& data,
                                            int field,
                                            int nchan,
                                            int npol,
                                            int nbits,
                                            int nsblk) {
    if (nbits != 1 && nbits != 2 && nbits != 4 && nbits != 8 && nbits != 16) {
        throw FormatError(fmt::format(
            "psrio: PSRFITS NBITS {} is not 1, 2, 4, 8, or 16", nbits));
    }
    // Row sizes below are computed as int, with at most 16 bits a channel.
    if (nchan > std::numeric_limits<int>::max() / 16) {
        throw FormatError(
            fmt::format("psrio: PSRFITS NCHAN {} is too large", nchan));
    }
    const int samples_per_byte = nbits < 8 ? 8 / nbits : 1;
    if (nbits < 8 && (nchan * nbits) % 8 != 0) {
        throw FormatError(
            fmt::format("psrio: NCHAN {} is not a whole number of {}-bit bytes",
                        nchan, nbits));
    }
    const int packed_chan    = nbits < 8 ? (nchan * nbits) / 8 : nchan;
    const bool can_pack_time = nbits < 8 && (nsblk % samples_per_byte == 0);
    const int default_time   = can_pack_time ? nsblk / samples_per_byte : nsblk;
    int default_chan         = nchan;
    if (nbits < 8) {
        default_chan = can_pack_time ? nchan : packed_chan;
    } else if (nbits == 16 && data.element_bytes == 1U) {
        default_chan = nchan * 2;
    }
    std::vector<int> tdim;
    const auto tdim_key = fmt::format("TDIM{}", field);
    if (header.contains(tdim_key)) {
        tdim = parse_tdim(header.value(tdim_key));
    } else {
        tdim = {default_chan, npol, default_time};
    }
    if (tdim.size() != 3U) {
        throw FormatError(fmt::format(
            "psrio: DATA TDIM has {} axes, expected 3", tdim.size()));
    }
    std::uint64_t product = 1;
    for (const int axis : tdim) {
        product =
            checked_mul(product, static_cast<std::uint64_t>(axis), "TDIM");
    }
    if (!data.heap && product != data.repeat) {
        throw FormatError(fmt::format(
            "psrio: DATA TDIM product {} does not match TFORM repeat {}",
            product, data.repeat));
    }
    DataLayout layout;
    layout.shape     = {tdim[2], tdim[1], tdim[0]};
    layout.elem_size = static_cast<int>(data.element_bytes);
    if (nbits == 16) {
        if (layout.elem_size != 2 && layout.elem_size != 1) {
            throw FormatError(
                fmt::format("psrio: 16-bit DATA element size is {} byte(s)",
                            layout.elem_size));
        }
        layout.little_endian_i16 = (layout.elem_size == 1);
    } else if (layout.elem_size != 1) {
        throw FormatError(
            fmt::format("psrio: {}-bit DATA element size is {} byte(s)", nbits,
                        layout.elem_size));
    }

    constexpr auto kPerms  = std::to_array<std::array<int, 3>>({
        std::array<int, 3>{0, 1, 2},
        std::array<int, 3>{0, 2, 1},
        std::array<int, 3>{1, 0, 2},
        std::array<int, 3>{1, 2, 0},
        std::array<int, 3>{2, 0, 1},
        std::array<int, 3>{2, 1, 0},
    });
    const auto match_shape = [&](int want_time, int want_chan) -> int {
        const std::array<int, 3> wanted{want_time, npol, want_chan};
        if (layout.shape == wanted) {
            return 0;
        }
        int found = -1;
        for (std::size_t index = 0; index < kPerms.size(); ++index) {
            const auto& perm = kPerms[index];
            if (layout.shape[static_cast<std::size_t>(perm[0])] == want_time &&
                layout.shape[static_cast<std::size_t>(perm[1])] == npol &&
                layout.shape[static_cast<std::size_t>(perm[2])] == want_chan) {
                if (found >= 0) {
                    throw FormatError(fmt::format(
                        "psrio: DATA shape ({}, {}, {}) is ambiguous for "
                        "time {}, pol {}, chan {}",
                        layout.shape[0], layout.shape[1], layout.shape[2],
                        want_time, npol, want_chan));
                }
                found = static_cast<int>(index);
            }
        }
        return found;
    };

    int time_len  = nsblk;
    int want_chan = layout.little_endian_i16 ? (nchan * 2) : nchan;
    int chosen    = -1;
    if (nbits < 8) {
        // Sub-byte PSRFITS uses either (NCHAN, NPOL, NSBLK/spb) or
        // (NCHAN*NBITS/8, NPOL, NSBLK). Check exact canonical axis order for
        // both conventions before trying permutations.
        if (can_pack_time &&
            layout.shape ==
                std::array<int, 3>{nsblk / samples_per_byte, npol, nchan}) {
            time_len  = nsblk / samples_per_byte;
            want_chan = nchan;
            chosen    = 0;
        } else if (layout.shape ==
                   std::array<int, 3>{nsblk, npol, packed_chan}) {
            time_len  = nsblk;
            want_chan = packed_chan;
            chosen    = 0;
        } else {
            if (can_pack_time) {
                time_len  = nsblk / samples_per_byte;
                want_chan = nchan;
                chosen    = match_shape(time_len, want_chan);
            }
            if (chosen < 0) {
                time_len  = nsblk;
                want_chan = packed_chan;
                chosen    = match_shape(time_len, want_chan);
            }
            if (chosen < 0 && !can_pack_time) {
                throw FormatError(fmt::format(
                    "psrio: NSBLK {} is not a whole number of {}-bit bytes",
                    nsblk, nbits));
            }
        }
    } else {
        chosen = match_shape(time_len, want_chan);
    }
    if (chosen < 0) {
        throw FormatError(fmt::format(
            "psrio: DATA shape ({}, {}, {}) does not match time {}, pol {}, "
            "chan {}",
            layout.shape[0], layout.shape[1], layout.shape[2], time_len, npol,
            want_chan));
    }
    const auto& perm = kPerms[static_cast<std::size_t>(chosen)];
    layout.time_axis = perm[0];
    layout.pol_axis  = perm[1];
    layout.chan_axis = perm[2];
    const int chan_len =
        layout.shape[static_cast<std::size_t>(layout.chan_axis)];
    layout.stride =
        nbits < 8 ? packed_chan : (nchan * 2 / (nbits == 16 ? 1 : 2));
    const int byte_len = chan_len * layout.elem_size;
    if (layout.stride <= 0 || byte_len % layout.stride != 0) {
        throw FormatError(
            "psrio: DATA channel axis does not pack into samples");
    }
    layout.group = byte_len / layout.stride;
    if (layout.group <= 0 ||
        checked_mul(static_cast<std::uint64_t>(time_len),
                    static_cast<std::uint64_t>(layout.group),
                    "samples") != static_cast<std::uint64_t>(nsblk)) {
        throw FormatError(
            fmt::format("psrio: DATA packing does not cover NSBLK {}", nsblk));
    }
    layout.fast = nbits >= 8 && layout.group == 1 && layout.time_axis == 0 &&
                  layout.pol_axis == 1 && layout.chan_axis == 2 &&
                  layout.shape[0] == time_len && layout.shape[1] == npol &&
                  layout.shape[2] == want_chan;
    if (layout.little_endian_i16 && !layout.fast) {
        // The channel axis counts bytes here, so the per-element decoder for
        // transposed data would mix the two halves of different samples.
        throw FormatError(
            "psrio: 16-bit DATA in a byte column must be stored as time, "
            "polarisation, channel");
    }
    // Time-major packed (1-, 2-, or 4-bit) bytes are always stored as
    // [time][pol][chan_bytes], as dspsr reads them. TDIM (NCHAN, NPOL,
    // NSBLK/spb) only scales the time axis so that the product matches TFORM
    // (e.g. CryoPAF); it does not group samples by polarisation.
    layout.raw_contiguous =
        layout.fast || (nbits < 8 && layout.time_axis == 0 &&
                        layout.pol_axis == 1 && layout.chan_axis == 2);
    return layout;
}

[[nodiscard]] inline int narrow_positive(std::int64_t value,
                                         std::string_view name) {
    if (value <= 0 ||
        value > static_cast<std::int64_t>(std::numeric_limits<int>::max())) {
        throw FormatError(
            fmt::format("psrio: PSRFITS {} {} is not usable", name, value));
    }
    return static_cast<int>(value);
}

/// Calibration of one decoded sample: the first and second summed products.
struct RowCalibration {
    const float* scl0{nullptr};
    const float* off0{nullptr};
    const float* scl1{nullptr};
    const float* off1{nullptr};
    const float* wts{nullptr};
    float zero{0.0F};
};

/// Stokes I of one time-major 8-bit sample. @p raw0 and @p raw1 hold the
/// first and second products of @p nchan channels.
template <bool Signed, bool Sum, bool Calibrated>
inline void decode_u8_row(const std::uint8_t* raw0,
                          const std::uint8_t* raw1,
                          const RowCalibration& cal,
                          std::size_t nchan,
                          float* out) noexcept {
    const auto as_float = [](std::uint8_t raw) {
        if constexpr (Signed) {
            return static_cast<float>(static_cast<std::int8_t>(raw));
        } else {
            return static_cast<float>(raw);
        }
    };
    if constexpr (!Calibrated) {
        for (std::size_t chan = 0; chan < nchan; ++chan) {
            // NOLINTNEXTLINE(misc-const-correctness): summed when Sum
            float value = as_float(raw0[chan]);
            if constexpr (Sum) {
                value += as_float(raw1[chan]);
            }
            out[chan] = value;
        }
        return;
    }
    const float* scl0 = cal.scl0;
    const float* off0 = cal.off0;
    const float* scl1 = cal.scl1;
    const float* off1 = cal.off1;
    const float* wts  = cal.wts;
    const float zero  = cal.zero;
    PSRIO_OMP(omp simd)
    for (std::size_t chan = 0; chan < nchan; ++chan) {
        // NOLINTNEXTLINE(misc-const-correctness): summed when Sum
        float value = ((as_float(raw0[chan]) - zero) * scl0[chan]) + off0[chan];
        if constexpr (Sum) {
            value += ((as_float(raw1[chan]) - zero) * scl1[chan]) + off1[chan];
        }
        out[chan] = value * wts[chan];
    }
}

/// Stokes I of one time-major 16-bit sample. @p base0 and @p base1 hold the
/// first and second products; ZERO_OFF does not apply.
template <bool Sum>
inline void decode_i16_row(const std::byte* base0,
                           const std::byte* base1,
                           bool little_endian,
                           bool calibrated,
                           const RowCalibration& cal,
                           std::size_t nchan,
                           float* out) noexcept {
    const auto load_i16 = [&](const std::byte* ptr) {
        return little_endian
                   ? ::psrio::detail::load_little_endian<std::int16_t>(ptr)
                   : load_be<std::int16_t>(ptr);
    };
    if (!calibrated) {
        for (std::size_t chan = 0; chan < nchan; ++chan) {
            // NOLINTNEXTLINE(misc-const-correctness): summed when Sum
            auto value = static_cast<float>(load_i16(base0 + (chan * 2U)));
            if constexpr (Sum) {
                value += static_cast<float>(load_i16(base1 + (chan * 2U)));
            }
            out[chan] = value;
        }
        return;
    }
    const float* scl0 = cal.scl0;
    const float* off0 = cal.off0;
    const float* scl1 = cal.scl1;
    const float* off1 = cal.off1;
    const float* wts  = cal.wts;
    for (std::size_t chan = 0; chan < nchan; ++chan) {
        const auto first = static_cast<float>(load_i16(base0 + (chan * 2U)));
        // NOLINTNEXTLINE(misc-const-correctness): summed when Sum
        float value = (first * scl0[chan]) + off0[chan];
        if constexpr (Sum) {
            const auto second =
                static_cast<float>(load_i16(base1 + (chan * 2U)));
            value += (second * scl1[chan]) + off1[chan];
        }
        out[chan] = value * wts[chan];
    }
}

/// Stokes I of one contiguous packed (1-, 2-, or 4-bit) sample. @p base0 and
/// @p base1 hold the first and second products, MSB-first across channels.
/// 2-bit data uses kTwoBit and ignores ZERO_OFF; 1- and 4-bit subtract
/// cal.zero when calibrated.
template <bool Sum>
inline void decode_packed_row(const std::byte* base0,
                              const std::byte* base1,
                              int nbits,
                              bool calibrated,
                              const RowCalibration& cal,
                              std::size_t nchan,
                              float* out) noexcept {
    const auto bits             = static_cast<unsigned>(nbits);
    const unsigned spb          = 8U / bits;
    const unsigned mask         = (1U << bits) - 1U;
    const std::size_t row_bytes = nchan / spb;
    const auto value_of         = [&](unsigned digit) noexcept -> float {
        if (nbits == 2) {
            return kTwoBit[static_cast<std::size_t>(digit)];
        }
        return calibrated ? (static_cast<float>(digit) - cal.zero)
                          : static_cast<float>(digit);
    };
    const float* scl0 = cal.scl0;
    const float* off0 = cal.off0;
    const float* scl1 = cal.scl1;
    const float* off1 = cal.off1;
    const float* wts  = cal.wts;
    for (std::size_t byte_idx = 0; byte_idx < row_bytes; ++byte_idx) {
        const auto byte0 =
            static_cast<unsigned>(static_cast<std::uint8_t>(base0[byte_idx]));
        // NOLINTNEXTLINE(misc-const-correctness): read when Sum
        unsigned byte1 = 0U;
        if constexpr (Sum) {
            byte1 = static_cast<unsigned>(
                static_cast<std::uint8_t>(base1[byte_idx]));
        }
        const std::size_t chan0 = byte_idx * spb;
        for (unsigned field = 0; field < spb; ++field) {
            const unsigned shift   = (spb - 1U - field) * bits;
            const std::size_t chan = chan0 + field;
            float value            = value_of((byte0 >> shift) & mask);
            if (calibrated) {
                value = (value * scl0[chan]) + off0[chan];
            }
            if constexpr (Sum) {
                float second = value_of((byte1 >> shift) & mask);
                if (calibrated) {
                    second = (second * scl1[chan]) + off1[chan];
                }
                value += second;
            }
            out[chan] = calibrated ? (value * wts[chan]) : value;
        }
    }
}

} // namespace psrio::formats::psrfits::detail

namespace psrio::formats::psrfits {

/**
 * @brief How the stored samples from SearchFile::read_raw() decode to the
 *        Stokes I that read_samples() returns.
 *
 * A raw sample is `npol * nchan` values of `nbits` bits, `[pol][chan]`, in
 * the stored channel order (sub-byte 1-, 2-, and 4-bit channels are packed
 * MSB-first within each byte, with `nchan * nbits` a multiple of 8). Stokes I
 * of channel `c` is product `pol0`, plus product `pol0 + 1` when `sum`. 2-bit
 * digits map through `kTwoBit` and ignore `zero`. With `calibrated`, each
 * product value `v` becomes `(v - zero) * scale + offset` (omitting `zero`
 * for 2- and 16-bit) and the result is multiplied by the channel weight
 * (RawCalibration); otherwise the product values are added as they are.
 */
struct RawLayout {
    std::uint64_t nchan{0};
    std::uint64_t npol{0};
    /// 1, 2, 4 (MSB-first packed), 8 (unsigned, or signed with `signint`), or
    /// 16 (signed).
    int nbits{0};
    /// Bytes in one raw sample: `npol * nchan * nbits / 8`.
    std::uint64_t sample_bytes{0};
    std::uint64_t pol0{0};
    bool sum{false};
    /// 8-bit values are `int8` (SIGNINT = 1).
    bool signint{false};
    /// 16-bit values are little-endian (raw byte column); else big-endian.
    bool little_endian{false};
    /// Apply DAT_SCL/DAT_OFFS/ZERO_OFF and DAT_WTS (DecodeOptions).
    bool calibrated{false};
    /// |ZERO_OFF| subtracted from 1-, 4-, and 8-bit values when calibrated;
    /// 0 for 2- and 16-bit or without DecodeOptions::scloffs.
    float zero{0.0F};

    bool operator==(const RawLayout&) const = default;
};

/// Samples `[first, first + count)` of a raw block that share one SUBINT
/// row's calibration.
struct RawSegment {
    std::uint64_t first{0};
    std::uint64_t count{0};
};

/**
 * @brief Calibration for a block from read_raw().
 *
 * Segment `k` uses `scales` and `offsets` at `k * npol * nchan`
 * (`[pol][chan]`) and `weights` at `k * nchan`. The arrays are empty when the
 * layout is not calibrated. A disabled option is filled with its identity
 * (scale 1, offset 0, weight 1).
 */
struct RawCalibration {
    std::vector<RawSegment> segments;
    std::vector<float> scales;
    std::vector<float> offsets;
    std::vector<float> weights;

    /// Samples covered by the segments.
    [[nodiscard]] std::uint64_t nsamples() const noexcept {
        return segments.empty() ? 0U
                                : segments.back().first + segments.back().count;
    }

    void clear() noexcept {
        segments.clear();
        scales.clear();
        offsets.clear();
        weights.clear();
    }
};

/// How SearchFile turns stored DATA into float samples.
struct DecodeOptions {
    /// Apply `DAT_SCL`, `DAT_OFFS`, and `ZERO_OFF` (dspsr `--scloffs`).
    /// Without them samples are the stored digits (2-bit data keeps the dspsr
    /// levels).
    bool scloffs{true};
    /// Multiply by `DAT_WTS`.
    bool weights{true};
    /// Stored polarisation product to read (0 .. NPOL-1, for example 0 for
    /// AA and 1 for BB), or -1 for Stokes I (the POL_TYPE rule below).
    int product{-1};
    /// Validate internal SUBINT OFFS_SUB contiguity at open. Set false for
    /// `--cont` when the caller guarantees contiguity.
    bool check_contiguity{true};
};

/**
 * @brief Search-mode PSRFITS file, streamed as calibrated Stokes I.
 *
 * The file is read with `pread`, not mapped: headers and the per-row
 * frequency, scale, offset, and weight cells are read as needed, and DATA is
 * staged a few MiB of time samples at a time. A reader holds one open file
 * descriptor and buffers of about kStageBytes.
 *
 * One uncompressed SUBINT binary table. Samples are float32 in `DAT_FREQ`
 * order, one IF. Coherence and two-product feeds (`AABBCRCI`, `AABB`, and the
 * XX/LL equivalents) sum the first two products. Intensity and Stokes labels
 * copy product 0. `DAT_SCL`, `DAT_OFFS`, `ZERO_OFF`, and `DAT_WTS` follow the
 * dspsr rules used by sigpyproc. Fold mode and tile compression are rejected.
 */
class SearchFile {
public:
    /// Bytes of DATA staged per read from a time-major SUBINT row.
    static constexpr std::uint64_t kStageBytes = std::uint64_t{16} << 20U;

    /// Blocks of ReadAhead::kBlockBytes read ahead of the caller.
    static constexpr std::size_t kReadAheadBlocks = 4;

    /// @throws IoError if @p path cannot be opened.
    /// @throws FormatError if @p path is not an uncompressed search-mode file.
    explicit SearchFile(const std::filesystem::path& path)
        : SearchFile(path, DecodeOptions{}) {}

    /// @throws ValidationError if @p options.product is not -1 or a stored
    ///         product.
    SearchFile(const std::filesystem::path& path, DecodeOptions options);

    SearchFile(const SearchFile&)                = delete;
    SearchFile& operator=(const SearchFile&)     = delete;
    SearchFile(SearchFile&&) noexcept            = default;
    SearchFile& operator=(SearchFile&&) noexcept = default;
    ~SearchFile()                                = default;

    /// SIGPROC header for the calibrated float stream (nbits 32, one IF).
    [[nodiscard]] sigproc::FilterbankHeader sigproc_header() const;

    /// Bits stored in the SUBINT DATA column, before calibration.
    [[nodiscard]] int input_nbits() const noexcept { return m_input_nbits; }

    /// Polarisation products stored in DATA, before the Stokes I sum.
    [[nodiscard]] std::uint64_t input_npol() const noexcept { return m_npol; }

    /// Samples in one SUBINT row (`NSBLK`).
    [[nodiscard]] std::uint64_t subint_samples() const noexcept {
        return m_nsblk;
    }

    /// True when samples are the sum of the first two stored products.
    [[nodiscard]] bool sums_polarisations() const noexcept { return m_sum; }

    [[nodiscard]] const DecodeOptions& decode_options() const noexcept {
        return m_options;
    }

    /// SUBINT rows in this file.
    [[nodiscard]] std::uint64_t nrows() const noexcept { return m_table.nrows; }

    /// `NSUBOFFS` from the sub-integration header, or the primary header.
    [[nodiscard]] std::optional<std::int64_t> nsuboffs() const {
        if (const auto value =
                detail::find_optional_integer(m_table.subint, "NSUBOFFS")) {
            return value;
        }
        return detail::find_optional_integer(m_table.primary, "NSUBOFFS");
    }

    /// Exact split start time (`STT_IMJD`, `STT_SMJD`, `STT_OFFS`).
    [[nodiscard]] std::int64_t stt_imjd() const noexcept { return m_stt_imjd; }
    [[nodiscard]] double stt_smjd() const noexcept { return m_stt_smjd; }
    [[nodiscard]] double stt_offs() const noexcept { return m_stt_offs; }

    /// Path and size in bytes of this file on disk.
    [[nodiscard]] const std::filesystem::path& path() const noexcept {
        return m_file.path();
    }
    [[nodiscard]] std::uint64_t file_size() const noexcept {
        return m_file.size();
    }
    /// True while the underlying OS file descriptor is open.
    [[nodiscard]] bool is_open() const noexcept { return m_file.is_open(); }

    [[nodiscard]] std::string_view pol_type() const noexcept {
        return m_pol_type;
    }

    /// Primary header `FRONTEND` (receiver), or empty.
    [[nodiscard]] std::string_view frontend() const noexcept {
        return m_frontend;
    }
    /// Primary header `BACKEND`, or empty.
    [[nodiscard]] std::string_view backend() const noexcept {
        return m_backend;
    }
    /// Primary header `OBS_MODE` (always SEARCH for a readable file).
    [[nodiscard]] std::string_view obs_mode() const noexcept {
        return m_obs_mode;
    }

    /// `CHAN_DM`: the DM the data were coherently dedispersed to, when the
    /// primary header records one.
    [[nodiscard]] std::optional<double> refdm() const noexcept {
        return m_has_dm ? std::optional<double>(m_dm) : std::nullopt;
    }

    [[nodiscard]] std::uint64_t nchans() const noexcept { return m_nchan; }
    [[nodiscard]] static std::uint64_t nifs() noexcept { return 1; }
    [[nodiscard]] static int nbits() noexcept { return 32; }
    [[nodiscard]] static SampleType sample_type() noexcept {
        return SampleType::kFloat32;
    }
    [[nodiscard]] std::uint64_t bytes_per_sample() const noexcept {
        return m_bytes_per_sample;
    }
    [[nodiscard]] std::uint64_t nsamples() const noexcept { return m_nsamples; }
    [[nodiscard]] static bool has_nsamples() noexcept { return true; }
    [[nodiscard]] double tsamp() const noexcept { return m_tsamp; }
    [[nodiscard]] double tstart() const noexcept { return m_tstart; }
    [[nodiscard]] std::string_view source_name() const noexcept {
        return m_source;
    }
    [[nodiscard]] std::string_view telescope() const noexcept {
        return m_telescope;
    }
    [[nodiscard]] double raj() const noexcept { return m_raj; }
    [[nodiscard]] double dej() const noexcept { return m_dej; }
    [[nodiscard]] double fch1() const noexcept { return m_fch1; }
    [[nodiscard]] double foff() const noexcept { return m_foff; }
    [[nodiscard]] double bandwidth() const noexcept { return m_bandwidth; }
    [[nodiscard]] double center_frequency() const noexcept { return m_centre; }
    [[nodiscard]] int beam() const noexcept { return m_beam; }
    [[nodiscard]] double spectra_rate() const noexcept {
        return m_tsamp > 0.0 ? 1.0 / m_tsamp : 0.0;
    }
    [[nodiscard]] std::time_t utc_start() const noexcept {
        return astro::mjd_to_time(m_tstart);
    }
    [[nodiscard]] std::uint64_t tell() const noexcept { return m_sample; }

    void set_fswap(bool enable) noexcept { m_fswap = enable; }
    [[nodiscard]] bool fswap_enabled() const noexcept { return m_fswap; }

    /// Drop cached file pages once their samples are read (Linux). Off by
    /// default.
    void set_drop_cache(bool enable) noexcept { m_file.set_drop_cache(enable); }

    /// Once reads run forward, stream the rest of the DATA on a background
    /// thread, read_ahead_blocks() blocks ahead of the caller. On by default.
    void set_prefetch(bool enable);

    /// Number of ReadAhead::kBlockBytes blocks buffered ahead of the caller.
    void set_read_ahead_blocks(std::size_t blocks) noexcept {
        m_read_ahead_blocks = std::max<std::size_t>(blocks, 1U);
    }

    /// Start streaming DATA from @p start_sample on a background thread
    /// before the first read_samples() call.
    void prefetch_start(std::uint64_t start_sample = 0);

    /// Free the staging buffers, for example once a stream has moved past
    /// this file. A later read allocates them again.
    void release_buffers();

    /// Free staging and calibration buffers and close the OS file descriptor.
    /// Metadata stays available, and a later read reopens the file on demand.
    void close_handle();

    void seek(std::uint64_t sample);
    void rewind() { seek(0); }
    void skip(std::int64_t delta);

    std::uint64_t read_block(std::uint64_t count, std::span<std::byte> dest);
    std::uint64_t read_samples(std::uint64_t count, std::span<float> dest);
    static std::uint64_t read_samples(std::uint64_t count,
                                      std::span<std::uint8_t> dest);
    static std::uint64_t read_samples(std::uint64_t count,
                                      std::span<std::uint16_t> dest);
    std::uint64_t read_bytes(std::uint64_t nbytes, std::span<std::byte> dest);

    /**
     * @brief Read every stored polarisation product, unpacked as dspsr does.
     *
     * Fills @p dest with `count * NPOL * NCHAN` floats ordered
     * `[time][pol][chan]`. Supports 1-, 2-, 4-, 8-, and 16-bit DATA:
     * - 1-, 4-, 8-bit: unsigned values (`SIGNINT` ignored), MSB-first for
     *   sub-byte packing; `fma(float(raw) - ZERO_OFF, DAT_SCL, DAT_OFFS)` with
     *   DecodeOptions::scloffs, or `float(raw)` without.
     * - 2-bit: MSB-first fixed dspsr levels `{-2, -0.5, +0.5, +2}` (`ZERO_OFF`
     *   ignored); `fma(level, DAT_SCL, DAT_OFFS)` with scloffs.
     * - 16-bit: signed `int16` (`ZERO_OFF` and `SIGNINT` ignored; big-endian
     *   for FITS `I` columns, little-endian for raw `B` columns).
     * DAT_WTS and DecodeOptions::product are ignored.
     *
     * @return Samples read, fewer than @p count at the end of the file.
     * @throws ValidationError if @p dest is the wrong size.
     */
    std::uint64_t read_products(std::uint64_t count, std::span<float> dest);

    /// True when DATA is stored as contiguous time-major 1-, 2-, 4-, 8-, or
    /// 16-bit samples (`[time][pol][chan]`), so read_raw() applies. Other
    /// layouts decode on the host with read_samples().
    [[nodiscard]] bool raw_supported() const noexcept {
        return m_layout.raw_contiguous;
    }

    /// How read_raw() samples decode to Stokes I.
    [[nodiscard]] RawLayout raw_layout() const;

    /**
     * Copy up to @p count stored samples, undecoded, into @p dest
     * (`count * raw_layout().sample_bytes` bytes; may be pinned memory), and
     * replace @p cal with their calibration (preserving vector capacity).
     * Channels stay in the stored order (fswap does not apply). decode_raw()
     * turns the block into what read_samples() returns (before fswap).
     * @return Samples read; short only at the end of the file.
     * @throws ValidationError if raw_supported() is false or @p dest is too
     *         small.
     */
    std::uint64_t read_raw(std::uint64_t count,
                           std::span<std::byte> dest,
                           RawCalibration& cal);

    /// Floats per sample from read_products(): NPOL * NCHAN.
    [[nodiscard]] std::uint64_t product_values() const noexcept {
        return m_npol * m_nchan;
    }

    /// Parsed primary and SUBINT headers, and the SUBINT column layout.
    [[nodiscard]] const detail::ParsedTable& table() const noexcept {
        return m_table;
    }

    template <typename T>
        requires std::same_as<T, float> || std::same_as<T, std::uint8_t> ||
                 std::same_as<T, std::uint16_t>
    std::uint64_t read(std::uint64_t count, std::span<T> dest) {
        return read_samples(count, dest);
    }

    [[nodiscard]] std::vector<std::byte> read_block(std::uint64_t count);
    [[nodiscard]] std::vector<std::byte> read_bytes(std::uint64_t nbytes);

    template <typename T = float>
        requires std::same_as<T, float> || std::same_as<T, std::uint8_t> ||
                 std::same_as<T, std::uint16_t>
    [[nodiscard]] std::vector<T> read_samples(std::uint64_t count) {
        const auto per_sample = m_nchan;
        std::vector<T> buffer(static_cast<std::size_t>(count * per_sample));
        const auto actual = read_samples(count, std::span<T>(buffer));
        buffer.resize(static_cast<std::size_t>(actual * per_sample));
        return buffer;
    }

private:
    friend class SearchStream;

    /// Append up to @p count raw samples into @p dest and their segments into
    /// @p cal (used by SearchStream across files). Rolls back @p cal on error.
    std::uint64_t read_raw_append(std::uint64_t count,
                                  std::span<std::byte> dest,
                                  RawCalibration& cal);

    void load(const std::filesystem::path& path);
    void load_geometry();
    void load_frequencies();
    void load_timing();
    void load_calibration(std::uint64_t row);

    /// DATA bytes holding samples [first, last) of one row. @p cell points at
    /// sample @p first for a time-major layout, or at the start of the row.
    struct Staged {
        const std::byte* cell{nullptr};
        std::uint64_t first{0};
        std::uint64_t last{0};
    };

    /// Make sample @p isamp of row @p isub, and those after it, available.
    Staged stage(std::uint64_t isub, std::uint64_t isamp);

    /// DATA range of row @p isub, checked against the expected cell size.
    [[nodiscard]] detail::CellRange data_range(std::uint64_t isub);

    /// Stream the file from @p offset to the end of the last DATA cell on a
    /// background thread.
    void start_read_ahead(std::uint64_t offset);

    /// Decode @p count samples from @p cell, starting at sample @p isamp
    /// relative to the cell, into @p dest.
    void decode_run(const std::byte* cell,
                    std::uint64_t isamp,
                    std::uint64_t count,
                    std::span<float> dest) const;

    [[nodiscard]] detail::Source source() const noexcept {
        return detail::Source(m_file);
    }
    void check_sample_request(std::uint64_t count,
                              std::size_t dest_values) const;

    /// Pointers into one row's calibration arrays for the decoded products.
    [[nodiscard]] detail::RowCalibration
    row_calibration(const float* scales,
                    const float* offsets,
                    const float* weights) const noexcept;

    /// Read @p count stored samples of row @p isub from sample @p isamp into
    /// @p dest, streaming forward reads as stage() does. Time-major only.
    void read_data(std::uint64_t isub,
                   std::uint64_t isamp,
                   std::uint64_t count,
                   std::span<std::byte> dest);

    /// Read @p range into @p dest, through the read-ahead stream when the
    /// read is part of a @p forward stream.
    void fetch(const detail::CellRange& range,
               bool forward,
               std::span<std::byte> dest);

    /// True when reading sample @p isamp of row @p isub continues the
    /// current forward stream.
    [[nodiscard]] bool continues_stream(std::uint64_t isub,
                                        std::uint64_t isamp) const noexcept;

    template <bool Signed, bool Sum, bool Calibrated>
    void decode_u8(const std::byte* cell,
                   std::uint64_t isamp,
                   std::span<float> dest) const;

    template <bool Sum>
    void decode_i16(const std::byte* cell,
                    std::uint64_t isamp,
                    std::span<float> dest) const;

    template <bool Sum>
    void decode_packed(const std::byte* cell,
                       std::uint64_t isamp,
                       std::span<float> dest) const;

    template <bool Sum>
    void decode_indexed(const std::byte* cell,
                        std::uint64_t isamp,
                        std::span<float> dest) const;

    [[nodiscard]] std::uint8_t packed_byte(const std::byte* cell,
                                           std::uint64_t isamp,
                                           int pol,
                                           int byte_index) const;

    [[nodiscard]] std::size_t
    element_index(std::uint64_t isamp, int pol, int chan) const;

    [[nodiscard]] double scalar_at(std::uint64_t row,
                                   const detail::Column& column);

    /// Bytes of a fixed-width metadata cell. The metadata columns of a row
    /// are read in one request and kept until another row is asked for.
    [[nodiscard]] std::span<const std::byte>
    meta_cell(std::uint64_t row, const detail::Column& column);

    /// True when the metadata of @p row, at file offset @p start, can come
    /// from the read-ahead stream instead of a separate read.
    [[nodiscard]] bool meta_streams(std::uint64_t row,
                                    std::uint64_t start) const noexcept;

    /// Unpack all products of @p count samples from @p cell (dspsr rule).
    void decode_products(const std::byte* cell,
                         std::uint64_t isamp,
                         std::uint64_t count,
                         std::span<float> dest) const;

    ::psrio::detail::ReadFile m_file;
    detail::ParsedTable m_table{};
    detail::Column m_data{};
    detail::Column m_scales_col{};
    detail::Column m_offsets_col{};
    detail::Column m_weights_col{};
    detail::DataLayout m_layout{};
    std::uint64_t m_nchan{0};
    std::uint64_t m_npol{0};
    std::uint64_t m_nsblk{0};
    std::uint64_t m_data_bytes{0};
    std::uint64_t m_nsamples{0};
    std::uint64_t m_sample{0};
    std::uint64_t m_bytes_per_sample{0};
    std::uint64_t m_cal_row{detail::kNoRow};
    int m_input_nbits{0};
    int m_beam{0};
    bool m_sum{false};
    bool m_signint{false};
    bool m_fswap{false};
    bool m_uniform{false};
    bool m_has_raj{false};
    bool m_has_dej{false};
    bool m_has_dm{false};
    float m_zero{0.0F};
    /// First stored product read by the decoders.
    std::uint64_t m_pol0{0};
    DecodeOptions m_options{};
    double m_tsamp{0.0};
    double m_tstart{0.0};
    std::int64_t m_stt_imjd{0};
    double m_stt_smjd{0.0};
    double m_stt_offs{0.0};
    double m_fch1{0.0};
    double m_foff{0.0};
    double m_bandwidth{0.0};
    double m_centre{0.0};
    double m_raj{0.0};
    double m_dej{0.0};
    double m_dm{0.0};
    std::optional<double> m_az_start;
    std::optional<double> m_za_start;
    std::string m_source;
    std::string m_telescope;
    std::string m_pol_type;
    std::string m_frontend;
    std::string m_backend;
    std::string m_obs_mode;
    std::vector<double> m_freqs;
    std::vector<double> m_scale_raw;
    std::vector<double> m_offset_raw;
    std::vector<double> m_weight_raw;
    std::vector<float> m_scales;
    std::vector<float> m_offsets;
    std::vector<float> m_weights;
    std::vector<float> m_floats;
    std::vector<std::byte> m_cell;
    std::vector<std::byte> m_meta;
    std::uint64_t m_meta_row{detail::kNoRow};
    std::uint64_t m_meta_first{0};
    std::uint64_t m_meta_bytes{0};
    std::vector<std::byte> m_stage;
    detail::CellRange m_data_range{};
    std::uint64_t m_data_row{detail::kNoRow};
    std::uint64_t m_stage_row{detail::kNoRow};
    std::uint64_t m_stage_first{0};
    std::uint64_t m_stage_last{0};
    detail::CellRange m_stage_range{};

    /// DATA streamed ahead on another thread while the caller decodes.
    /// Destroyed before m_file.
    std::unique_ptr<::psrio::detail::ReadAhead> m_ahead;
    bool m_prefetch{true};
    std::size_t m_read_ahead_blocks{kReadAheadBlocks};
};

inline SearchFile::SearchFile(const std::filesystem::path& path,
                              DecodeOptions options)
    : m_options(options) {
    load(path);
}

inline void SearchFile::load(const std::filesystem::path& path) {
    try {
        // Opening reads a little metadata from every row, so no sequential
        // read-ahead; DATA is read in large requests regardless.
        m_file =
            ::psrio::detail::ReadFile(path, ::psrio::detail::Access::kNormal);
    } catch (const std::exception& ex) {
        throw IoError(ex.what());
    }
    m_table             = detail::parse_search(source(), path.string());
    const auto& primary = m_table.primary;
    if (!detail::equals_ignore_case(primary.value("FITSTYPE"), "PSRFITS")) {
        throw FormatError(
            fmt::format("{}: psrio: FITSTYPE is not PSRFITS", path.string()));
    }
    const auto mode = primary.value("OBS_MODE");
    if (!detail::equals_ignore_case(mode, "SEARCH")) {
        throw FormatError(
            fmt::format("{}: psrio: OBS_MODE is '{}'; only SEARCH is supported",
                        path.string(), mode));
    }
    m_source    = primary.value("SRC_NAME");
    m_telescope = primary.value("TELESCOP");
    m_frontend  = primary.find("FRONTEND").value_or("");
    m_backend   = primary.find("BACKEND").value_or("");
    m_obs_mode  = mode;
    if (const auto ra = primary.find("RA")) {
        try {
            m_raj     = astro::string_to_packed(*ra, "right ascension");
            m_has_raj = true;
        } catch (const std::invalid_argument&) {
            m_has_raj = false;
        }
    }
    if (const auto dec = primary.find("DEC")) {
        try {
            m_dej     = astro::string_to_packed(*dec, "declination");
            m_has_dej = true;
        } catch (const std::invalid_argument&) {
            m_has_dej = false;
        }
    }
    if (const auto beam = detail::find_optional_integer(primary, "IBEAM")) {
        if (*beam < std::numeric_limits<int>::min() ||
            *beam > std::numeric_limits<int>::max()) {
            throw FormatError(
                fmt::format("{}: psrio: IBEAM {} does not fit in an int",
                            path.string(), *beam));
        }
        m_beam = static_cast<int>(*beam);
    }
    if (const auto dm = detail::find_optional_number(primary, "CHAN_DM")) {
        m_dm     = *dm;
        m_has_dm = true;
    }
    m_stt_imjd = primary.integer("STT_IMJD");
    m_stt_smjd = primary.number("STT_SMJD");
    m_stt_offs = primary.number("STT_OFFS");
    m_tstart =
        static_cast<double>(m_stt_imjd) + ((m_stt_smjd + m_stt_offs) / 86400.0);
    load_geometry();
    load_frequencies();
    load_timing();
}

inline void SearchFile::load_geometry() {
    const auto& sub = m_table.subint;
    const int npol  = detail::narrow_positive(sub.integer("NPOL"), "NPOL");
    const int nchan = detail::narrow_positive(sub.integer("NCHAN"), "NCHAN");
    const int nbits = detail::narrow_positive(sub.integer("NBITS"), "NBITS");
    const int nsblk = detail::narrow_positive(sub.integer("NSBLK"), "NSBLK");
    if (nchan < 2) {
        throw FormatError(fmt::format(
            "psrio: search files need at least two channels, NCHAN is {}",
            nchan));
    }
    m_tsamp = sub.number("TBIN");
    if (!(m_tsamp > 0.0)) {
        throw FormatError(fmt::format(
            "psrio: TBIN {} is not a positive sample interval", m_tsamp));
    }
    m_pol_type      = sub.value("POL_TYPE");
    const auto plan = detail::plan_polarisation(m_pol_type, npol);
    m_sum           = plan.sum;
    m_input_nbits   = nbits;
    m_npol          = static_cast<std::uint64_t>(npol);
    m_nchan         = static_cast<std::uint64_t>(nchan);
    m_nsblk         = static_cast<std::uint64_t>(nsblk);
    auto data_bits  = detail::checked_mul(m_nchan, m_npol, "DATA");
    data_bits       = detail::checked_mul(data_bits, m_nsblk, "DATA");
    data_bits = detail::checked_mul(data_bits,
                                    static_cast<std::uint64_t>(nbits), "DATA");
    if (data_bits % 8U != 0U) {
        throw FormatError("psrio: DATA does not fill a whole number of bytes");
    }
    m_data_bytes = data_bits / 8U;
    if (m_options.product >= 0) {
        if (std::cmp_greater_equal(m_options.product, npol)) {
            throw ValidationError(fmt::format(
                "psrio: polarisation product {} is out of range for NPOL {}",
                m_options.product, npol));
        }
        m_sum  = false;
        m_pol0 = static_cast<std::uint64_t>(m_options.product);
    } else if (m_options.product != -1) {
        throw ValidationError(fmt::format(
            "psrio: polarisation product must be -1 or 0 .. {}, got {}",
            npol - 1, m_options.product));
    }
    // dspsr flips negative ZERO_OFF to positive before subtracting it.
    m_zero =
        m_options.scloffs
            ? static_cast<float>(std::abs(
                  detail::find_optional_number(sub, "ZERO_OFF").value_or(0.0)))
            : 0.0F;
    m_signint = detail::find_optional_integer(sub, "SIGNINT").value_or(0) != 0;
    m_data    = detail::require_column(m_table, "DATA");
    const auto count = m_npol * m_nchan;
    if (m_options.scloffs) {
        m_scales_col  = detail::require_column(m_table, "DAT_SCL");
        m_offsets_col = detail::require_column(m_table, "DAT_OFFS");
        if ((!m_scales_col.heap && m_scales_col.repeat < count) ||
            (!m_offsets_col.heap && m_offsets_col.repeat < count)) {
            throw FormatError("psrio: DAT_SCL and DAT_OFFS must cover every "
                              "polarisation and channel");
        }
    }
    if (m_options.weights) {
        m_weights_col = detail::require_column(m_table, "DAT_WTS");
        if (!m_weights_col.heap && m_weights_col.repeat < m_nchan) {
            throw FormatError("psrio: DAT_WTS must cover every channel");
        }
    }
    // The span of a row holding the fixed-width metadata columns this reader
    // actually touches. Skipping unused DAT_SCL/DAT_OFFS/DAT_WTS avoids
    // reading hundreds of KiB per row when scloffs and weights are off.
    {
        std::uint64_t first    = std::numeric_limits<std::uint64_t>::max();
        std::uint64_t last     = 0;
        const auto include_col = [&](std::string_view name) {
            const auto* column = detail::find_column(m_table, name);
            if (column == nullptr || column->heap) {
                return;
            }
            first = std::min(first, column->offset);
            last  = std::max(last, column->offset + column->nbytes);
        };
        for (const auto* name : {
                 "TSUBINT",
                 "OFFS_SUB",
                 "TEL_AZ",
                 "TEL_ZEN",
                 "DAT_FREQ",
             }) {
            include_col(name);
        }
        if (m_options.weights) {
            include_col("DAT_WTS");
        }
        if (m_options.scloffs) {
            include_col("DAT_OFFS");
            include_col("DAT_SCL");
        }
        constexpr std::uint64_t kMetaMaxBytes = std::uint64_t{8} << 20U;
        if (last > first && last - first <= kMetaMaxBytes &&
            last <= m_table.row_bytes) {
            m_meta_first = first;
            m_meta_bytes = last - first;
        }
    }
    int field = 0;
    for (std::size_t index = 0; index < m_table.columns.size(); ++index) {
        if (m_table.columns[index].name == "DATA") {
            field = static_cast<int>(index) + 1;
            break;
        }
    }
    m_layout =
        detail::make_layout(sub, m_data, field, nchan, npol, nbits, nsblk);
    m_bytes_per_sample = detail::checked_mul(m_nchan, 4U, "float sample");
}

inline void SearchFile::load_frequencies() {
    const auto& freq_col = detail::require_column(m_table, "DAT_FREQ");
    if (!freq_col.heap && freq_col.repeat < m_nchan) {
        throw FormatError("psrio: DAT_FREQ is shorter than NCHAN");
    }
    m_freqs.resize(static_cast<std::size_t>(m_nchan));
    // Read only row 0 at open (matching dspsr/sigpyproc) so opening hundreds
    // of multi-subint files on parallel filesystems does O(1) reads per file
    // rather than O(nrows) scattered seeks.
    const auto* az_col  = detail::find_column(m_table, "TEL_AZ");
    const auto* zen_col = detail::find_column(m_table, "TEL_ZEN");
    if (az_col != nullptr) {
        try {
            m_az_start = scalar_at(0U, *az_col);
        } catch (const FormatError&) {
            m_az_start.reset();
        }
    }
    if (zen_col != nullptr) {
        try {
            m_za_start = scalar_at(0U, *zen_col);
        } catch (const FormatError&) {
            m_za_start.reset();
        }
    }
    detail::load_reals(meta_cell(0U, freq_col), freq_col, m_freqs);
    m_fch1    = m_freqs.front();
    m_uniform = true;
    // Each float32 value is up to half a unit in the last place off the true
    // grid, so take the step from both ends of the table and allow that much
    // more scatter. A 64-bit table gives the step directly.
    double step      = m_freqs[1] - m_freqs[0];
    double tolerance = detail::kFreqAtolMhz;
    if (freq_col.code == 'E') {
        step               = (m_freqs.back() - m_freqs.front()) /
                             static_cast<double>(m_freqs.size() - 1U);
        const auto largest = static_cast<float>(
            std::max(std::abs(m_freqs.front()), std::abs(m_freqs.back())));
        tolerance += static_cast<double>(
            std::nextafter(largest, std::numeric_limits<float>::max()) -
            largest);
    }
    for (std::size_t chan = 1; chan < m_freqs.size(); ++chan) {
        const double delta = m_freqs[chan] - m_freqs[chan - 1];
        if (std::abs(delta - step) > tolerance) {
            m_uniform = false;
            break;
        }
    }
    m_foff = m_uniform ? step : 0.0;
    if (m_uniform) {
        m_bandwidth = std::abs(m_foff) * static_cast<double>(m_nchan);
        m_centre =
            m_fch1 + (m_foff * (static_cast<double>(m_nchan) - 1.0) / 2.0);
    } else {
        m_bandwidth = std::abs(m_freqs.back() - m_freqs.front());
        double sum  = 0.0;
        for (const double freq : m_freqs) {
            sum += freq;
        }
        m_centre = sum / static_cast<double>(m_freqs.size());
    }
}

inline double SearchFile::scalar_at(std::uint64_t row,
                                    const detail::Column& column) {
    double value = 0.0;
    detail::load_reals(meta_cell(row, column), column,
                       std::span<double>(&value, 1));
    return value;
}

inline std::span<const std::byte>
SearchFile::meta_cell(std::uint64_t row, const detail::Column& column) {
    m_file.ensure_open();
    const bool together =
        !column.heap && m_meta_bytes > 0U && column.offset >= m_meta_first &&
        column.offset + column.nbytes <= m_meta_first + m_meta_bytes &&
        row < m_table.nrows;
    if (!together) {
        return detail::read_cell(source(), m_table, row, column, m_cell);
    }
    if (m_meta_row != row) {
        const auto start =
            m_table.data_offset +
            detail::checked_mul(row, m_table.row_bytes, "SUBINT row") +
            m_meta_first;
        m_meta_row = detail::kNoRow;
        m_meta.resize(static_cast<std::size_t>(m_meta_bytes));
        if (meta_streams(row, start)) {
            m_ahead->read(start, m_meta);
        } else {
            m_file.read_at(start, m_meta);
        }
        m_meta_row = row;
    }
    return std::span<const std::byte>(m_meta).subspan(
        static_cast<std::size_t>(column.offset - m_meta_first),
        static_cast<std::size_t>(column.nbytes));
}

// A forward stream that has staged a row's DATA to its end next holds the
// following row, so that row's metadata is served from the stream. Separate
// reads would fetch the same bytes again, one storage round trip per row,
// which on network file systems dominates the read time. Only columns stored
// after DATA are skipped, so no DATA the reader still needs is dropped.
inline bool SearchFile::meta_streams(std::uint64_t row,
                                     std::uint64_t start) const noexcept {
    return m_ahead != nullptr && m_stage_row != detail::kNoRow &&
           row == m_stage_row + 1U && m_stage_last == m_nsblk &&
           m_meta_first + m_meta_bytes <= m_data.offset &&
           m_ahead->covers(start, m_meta_bytes);
}

inline void SearchFile::load_timing() {
    const auto* durations = detail::find_column(m_table, "TSUBINT");
    const auto* centres   = detail::find_column(m_table, "OFFS_SUB");
    const double full     = static_cast<double>(m_nsblk) * m_tsamp;
    double first_tsub     = full;
    double last_tsub      = full;
    const auto last_row   = m_table.nrows - 1U;
    if (durations != nullptr) {
        first_tsub = scalar_at(0U, *durations);
        if (!(first_tsub > 0.0)) {
            throw FormatError("psrio: TSUBINT must be positive for every row");
        }
        if (m_table.nrows >= 2U &&
            std::abs(first_tsub - full) > (0.5 * m_tsamp)) {
            throw FormatError(
                "psrio: only the last sub-integration may be short");
        }
        last_tsub =
            last_row == 0U ? first_tsub : scalar_at(last_row, *durations);
        if (!(last_tsub > 0.0)) {
            throw FormatError("psrio: TSUBINT must be positive for every row");
        }
    }
    std::uint64_t trimmed =
        detail::checked_mul(m_nsblk, m_table.nrows, "sample count");
    if (durations != nullptr && std::abs(last_tsub - full) > (0.5 * m_tsamp)) {
        const auto samples = std::llround(last_tsub / m_tsamp);
        if (samples < 1 ||
            std::cmp_greater(static_cast<std::uint64_t>(samples), m_nsblk)) {
            throw FormatError(fmt::format(
                "psrio: last TSUBINT {} s is not between one sample and NSBLK",
                last_tsub));
        }
        trimmed = (last_row * m_nsblk) + static_cast<std::uint64_t>(samples);
    }
    if (m_options.check_contiguity && m_table.nrows >= 2U) {
        if (centres == nullptr) {
            throw FormatError("psrio: split files and row gaps are not "
                              "supported (no OFFS_SUB)");
        }
        const double first_offs = scalar_at(0U, *centres);
        const double last_offs  = scalar_at(last_row, *centres);
        const double expected =
            (static_cast<double>(last_row) * full) - (0.5 * (full - last_tsub));
        const double delta = last_offs - first_offs;
        if (std::abs(delta - expected) > (0.5 * m_tsamp)) {
            throw FormatError("psrio: sub-integrations are not contiguous");
        }
    }
    const auto capacity =
        detail::checked_mul(m_nsblk, m_table.nrows, "sample count");
    if (const auto nstot =
            detail::find_optional_integer(m_table.subint, "NSTOT")) {
        if (*nstot < 0 ||
            std::cmp_greater(static_cast<std::uint64_t>(*nstot), capacity)) {
            throw FormatError(fmt::format("psrio: NSTOT {} is outside 0..{}",
                                          *nstot, capacity));
        }
        // NSTOT == 0 is a common "unset" sentinel in PSRFITS templates.
        if (*nstot > 0) {
            if (std::cmp_greater(static_cast<std::uint64_t>(*nstot), trimmed)) {
                throw FormatError(fmt::format(
                    "psrio: NSTOT {} extends past the last sub-integration",
                    *nstot));
            }
            m_nsamples = static_cast<std::uint64_t>(*nstot);
        } else {
            m_nsamples = trimmed;
        }
    } else {
        m_nsamples = trimmed;
    }
}

inline sigproc::FilterbankHeader SearchFile::sigproc_header() const {
    sigproc::FilterbankHeader header;
    if (m_nchan >
        static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max())) {
        throw ValidationError("psrio: NCHAN does not fit in a SIGPROC header");
    }
    header.nchans    = static_cast<std::int32_t>(m_nchan);
    header.nifs      = 1;
    header.nbits     = 32;
    header.tsamp     = m_tsamp;
    header.tstart    = m_tstart;
    header.data_type = 1;
    header.fch1      = m_fch1;
    if (!m_source.empty()) {
        header.source_name = m_source;
    }
    if (const auto filename = m_file.path().filename().string();
        !filename.empty()) {
        header.rawdatafile = filename;
    }
    if (m_has_raj) {
        header.src_raj = m_raj;
    }
    if (m_has_dej) {
        header.src_dej = m_dej;
    }
    if (m_az_start.has_value()) {
        header.az_start = m_az_start;
    }
    if (m_za_start.has_value()) {
        header.za_start = m_za_start;
    }
    if (m_has_dm) {
        header.refdm = m_dm;
    }
    header.ibeam = m_beam;
    if (const auto id = sigproc::telescope_id_from_name(m_telescope)) {
        header.telescope_id = id;
    }
    if (const auto id = sigproc::machine_id_from_name(m_backend)) {
        header.machine_id = id;
    }
    if (m_uniform) {
        header.foff = m_foff;
    } else {
        header.frequency_table = m_freqs;
    }
    return header;
}

inline void SearchFile::seek(std::uint64_t sample) {
    if (sample > m_nsamples) {
        throw ValidationError("psrio: seek is past the readable samples");
    }
    m_sample = sample;
}

inline void SearchFile::skip(std::int64_t delta) {
    m_sample = ::psrio::detail::apply_skip(m_sample, delta, m_nsamples);
}

inline void SearchFile::check_sample_request(std::uint64_t count,
                                             std::size_t dest_values) const {
    if (count > 0U &&
        m_nchan > (std::numeric_limits<std::uint64_t>::max() / count)) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    if (dest_values != static_cast<std::size_t>(count * m_nchan)) {
        throw ValidationError(fmt::format(
            "psrio: destination has {} values but the request needs {}",
            dest_values, count * m_nchan));
    }
    if (m_sample > m_nsamples) {
        throw ValidationError(
            "psrio: reader cursor is past the readable samples");
    }
}

inline void SearchFile::load_calibration(std::uint64_t row) {
    if (m_cal_row == row) {
        return;
    }
    if (!m_options.scloffs && !m_options.weights) {
        m_cal_row = row;
        return;
    }
    m_cal_row        = detail::kNoRow;
    const auto count = static_cast<std::size_t>(m_npol * m_nchan);
    const auto nchan = static_cast<std::size_t>(m_nchan);
    m_scales.resize(count);
    m_offsets.resize(count);
    m_weights.resize(nchan);
    if (m_options.scloffs) {
        m_scale_raw.resize(count);
        m_offset_raw.resize(count);
        detail::load_reals(meta_cell(row, m_scales_col), m_scales_col,
                           m_scale_raw);
        detail::load_reals(meta_cell(row, m_offsets_col), m_offsets_col,
                           m_offset_raw);
        for (std::size_t index = 0; index < count; ++index) {
            m_scales[index]  = static_cast<float>(m_scale_raw[index]);
            m_offsets[index] = static_cast<float>(m_offset_raw[index]);
        }
    } else {
        std::ranges::fill(m_scales, 1.0F);
        std::ranges::fill(m_offsets, 0.0F);
    }
    if (m_options.weights) {
        m_weight_raw.resize(nchan);
        detail::load_reals(meta_cell(row, m_weights_col), m_weights_col,
                           m_weight_raw);
        for (std::size_t index = 0; index < nchan; ++index) {
            m_weights[index] = static_cast<float>(m_weight_raw[index]);
        }
    } else {
        std::ranges::fill(m_weights, 1.0F);
    }
    m_cal_row = row;
}

inline std::size_t
SearchFile::element_index(std::uint64_t isamp, int pol, int chan) const {
    std::array<int, 3> coord{};
    coord[static_cast<std::size_t>(m_layout.time_axis)] =
        static_cast<int>(isamp);
    coord[static_cast<std::size_t>(m_layout.pol_axis)]  = pol;
    coord[static_cast<std::size_t>(m_layout.chan_axis)] = chan;
    const auto row = (static_cast<std::size_t>(coord[0]) *
                      static_cast<std::size_t>(m_layout.shape[1])) +
                     static_cast<std::size_t>(coord[1]);
    return (row * static_cast<std::size_t>(m_layout.shape[2])) +
           static_cast<std::size_t>(coord[2]);
}

inline std::uint8_t SearchFile::packed_byte(const std::byte* cell,
                                            std::uint64_t isamp,
                                            int pol,
                                            int byte_index) const {
    const auto slot =
        static_cast<int>(isamp / static_cast<std::uint64_t>(m_layout.group));
    const auto within =
        static_cast<int>(isamp % static_cast<std::uint64_t>(m_layout.group));
    const int element = (within * m_layout.stride) + byte_index;
    std::array<int, 3> coord{};
    coord[static_cast<std::size_t>(m_layout.time_axis)] = slot;
    coord[static_cast<std::size_t>(m_layout.pol_axis)]  = pol;
    coord[static_cast<std::size_t>(m_layout.chan_axis)] = element;
    const auto row    = (static_cast<std::size_t>(coord[0]) *
                         static_cast<std::size_t>(m_layout.shape[1])) +
                        static_cast<std::size_t>(coord[1]);
    const auto linear = (row * static_cast<std::size_t>(m_layout.shape[2])) +
                        static_cast<std::size_t>(coord[2]);
    return static_cast<std::uint8_t>(cell[linear]);
}

template <bool Signed, bool Sum, bool Calibrated>
inline void SearchFile::decode_u8(const std::byte* cell,
                                  std::uint64_t isamp,
                                  std::span<float> dest) const {
    const auto nchan = static_cast<std::size_t>(m_nchan);
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
    const auto* raw0 = reinterpret_cast<const std::uint8_t*>(
        cell + (((isamp * m_npol) + m_pol0) * m_nchan));
    // Uncalibrated reads may leave the calibration arrays empty.
    const auto cal = [&] {
        if constexpr (Calibrated) {
            return row_calibration(m_scales.data(), m_offsets.data(),
                                   m_weights.data());
        } else {
            return detail::RowCalibration{};
        }
    }();
    detail::decode_u8_row<Signed, Sum, Calibrated>(raw0, raw0 + nchan, cal,
                                                   nchan, dest.data());
}

template <bool Sum>
inline void SearchFile::decode_i16(const std::byte* cell,
                                   std::uint64_t isamp,
                                   std::span<float> dest) const {
    const auto nchan  = static_cast<std::size_t>(m_nchan);
    const auto* base0 = cell + ((((isamp * m_npol) + m_pol0) * m_nchan) * 2U);
    const bool calibrated = m_options.scloffs || m_options.weights;
    detail::RowCalibration cal{};
    if (calibrated) {
        cal = row_calibration(m_scales.data(), m_offsets.data(),
                              m_weights.data());
    }
    detail::decode_i16_row<Sum>(base0, base0 + (nchan * 2U),
                                m_layout.little_endian_i16, calibrated, cal,
                                nchan, dest.data());
}

template <bool Sum>
inline void SearchFile::decode_packed(const std::byte* cell,
                                      std::uint64_t isamp,
                                      std::span<float> dest) const {
    const unsigned samples_per_byte = 8U / static_cast<unsigned>(m_input_nbits);
    const unsigned mask = (1U << static_cast<unsigned>(m_input_nbits)) - 1U;
    const auto pol0     = static_cast<int>(m_pol0);
    const auto value_of = [&](int pol, std::uint64_t chan) {
        const auto byte_index = static_cast<int>(chan / samples_per_byte);
        const auto field      = static_cast<unsigned>(chan % samples_per_byte);
        const auto shift      = (samples_per_byte - 1U - field) *
                                static_cast<unsigned>(m_input_nbits);
        const unsigned digit =
            (static_cast<unsigned>(packed_byte(cell, isamp, pol, byte_index)) >>
             shift) &
            mask;
        float raw = 0.0F;
        if (m_input_nbits == 2) {
            raw = kTwoBit[static_cast<std::size_t>(digit)];
        } else {
            raw = static_cast<float>(digit) - m_zero;
        }
        return raw;
    };
    const bool calibrated = m_options.scloffs || m_options.weights;
    const auto first0     = m_pol0 * m_nchan;
    const auto first1     = first0 + m_nchan;
    for (std::uint64_t chan = 0; chan < m_nchan; ++chan) {
        float value = value_of(pol0, chan);
        if (calibrated) {
            value =
                (value * m_scales[first0 + chan]) + m_offsets[first0 + chan];
        }
        if constexpr (Sum) {
            float second = value_of(pol0 + 1, chan);
            if (calibrated) {
                second = (second * m_scales[first1 + chan]) +
                         m_offsets[first1 + chan];
            }
            value += second;
        }
        dest[static_cast<std::size_t>(chan)] =
            calibrated ? (value * m_weights[chan]) : value;
    }
}

template <bool Sum>
inline void SearchFile::decode_indexed(const std::byte* cell,
                                       std::uint64_t isamp,
                                       std::span<float> dest) const {
    const auto raw_at = [&](int pol, std::uint64_t chan) {
        const auto linear = element_index(isamp, pol, static_cast<int>(chan));
        const auto* source =
            cell + (linear * static_cast<std::size_t>(m_layout.elem_size));
        if (m_input_nbits == 16) {
            return static_cast<float>(detail::load_be<std::int16_t>(source));
        }
        const auto byte   = static_cast<std::uint8_t>(source[0]);
        const float value = (m_signint && byte >= 128U)
                                ? static_cast<float>(byte) - 256.0F
                                : static_cast<float>(byte);
        return value - m_zero;
    };
    const bool calibrated = m_options.scloffs || m_options.weights;
    const auto pol0       = static_cast<int>(m_pol0);
    const auto first0     = m_pol0 * m_nchan;
    const auto first1     = first0 + m_nchan;
    for (std::uint64_t chan = 0; chan < m_nchan; ++chan) {
        float value = raw_at(pol0, chan);
        if (calibrated) {
            value =
                (value * m_scales[first0 + chan]) + m_offsets[first0 + chan];
        }
        if constexpr (Sum) {
            float second = raw_at(pol0 + 1, chan);
            if (calibrated) {
                second = (second * m_scales[first1 + chan]) +
                         m_offsets[first1 + chan];
            }
            value += second;
        }
        dest[static_cast<std::size_t>(chan)] =
            calibrated ? (value * m_weights[chan]) : value;
    }
}

inline detail::CellRange SearchFile::data_range(std::uint64_t isub) {
    m_file.ensure_open();
    const auto range = detail::locate_cell(source(), m_table, isub, m_data);
    if (range.nbytes != m_data_bytes) {
        throw FormatError(
            fmt::format("psrio: SUBINT row {} DATA has {} bytes, expected {}",
                        isub, range.nbytes, m_data_bytes));
    }
    return range;
}

inline SearchFile::Staged SearchFile::stage(std::uint64_t isub,
                                            std::uint64_t isamp) {
    if (m_stage_row == isub && isamp >= m_stage_first && isamp < m_stage_last) {
        return Staged{
            .cell  = m_stage.data(),
            .first = m_stage_first,
            .last  = m_stage_last,
        };
    }
    m_file.ensure_open();
    const bool forward = continues_stream(isub, isamp);
    m_file.release(m_stage_range.offset, m_stage_range.nbytes);
    if (m_data_row != isub) {
        m_data_range = data_range(isub);
        m_data_row   = isub;
    }
    std::uint64_t first = 0;
    std::uint64_t last  = m_nsblk;
    detail::CellRange range{m_data_range};
    if (m_layout.raw_contiguous) {
        // Time-major contiguous rows: read a run of whole samples.
        const auto stride = m_data_bytes / m_nsblk;
        const auto run    = std::max<std::uint64_t>(kStageBytes / stride, 1U);
        first             = isamp;
        last              = std::min(m_nsblk, isamp + run);
        range.offset      = m_data_range.offset + (first * stride);
        range.nbytes      = (last - first) * stride;
    }
    // Other layouts interleave time with the other axes: read the row.
    // A failed read leaves m_stage partly overwritten, so forget its row first.
    m_stage_row = detail::kNoRow;
    m_stage.resize(static_cast<std::size_t>(range.nbytes));
    fetch(range, forward, m_stage);
    m_stage_row   = isub;
    m_stage_first = first;
    m_stage_last  = last;
    m_stage_range = range;
    return Staged{
        .cell  = m_stage.data(),
        .first = m_stage_first,
        .last  = m_stage_last,
    };
}

// A read that starts where the last run ends is part of a forward stream;
// only then does the rest of the file stream ahead.
inline bool SearchFile::continues_stream(std::uint64_t isub,
                                         std::uint64_t isamp) const noexcept {
    return (m_stage_row == isub && isamp == m_stage_last) ||
           (m_stage_last == m_nsblk && m_stage_row + 1U == isub &&
            isamp == 0U) ||
           (m_stage_row == detail::kNoRow && isub == 0U && isamp == 0U);
}

inline void SearchFile::fetch(const detail::CellRange& range,
                              bool forward,
                              std::span<std::byte> dest) {
    if (m_ahead != nullptr &&
        (!m_ahead->covers(range.offset, range.nbytes) ||
         (range.offset - m_ahead->position()) > m_ahead->window_bytes())) {
        m_ahead.reset();
    }
    // Time-major contiguous rows stored in the table stream through m_ahead.
    if (m_ahead == nullptr && forward && m_prefetch &&
        m_layout.raw_contiguous && !m_data.heap) {
        start_read_ahead(range.offset);
    }
    if (m_ahead != nullptr) {
        m_ahead->read(range.offset, dest);
    } else {
        m_file.read_at(range.offset, dest);
    }
}

inline void SearchFile::read_data(std::uint64_t isub,
                                  std::uint64_t isamp,
                                  std::uint64_t count,
                                  std::span<std::byte> dest) {
    m_file.ensure_open();
    const bool forward = continues_stream(isub, isamp);
    m_file.release(m_stage_range.offset, m_stage_range.nbytes);
    if (m_data_row != isub) {
        m_data_range = data_range(isub);
        m_data_row   = isub;
    }
    const auto stride = m_data_bytes / m_nsblk;
    detail::CellRange range{m_data_range};
    range.offset = m_data_range.offset + (isamp * stride);
    range.nbytes = count * stride;
    fetch(range, forward, dest);
    // The run went to the caller, not to m_stage: mark the stream position
    // without a staged run, so stage() reads again.
    m_stage_row   = isub;
    m_stage_first = isamp + count;
    m_stage_last  = isamp + count;
    m_stage_range = range;
}

inline detail::RowCalibration
SearchFile::row_calibration(const float* scales,
                            const float* offsets,
                            const float* weights) const noexcept {
    const auto nchan = static_cast<std::size_t>(m_nchan);
    const auto pol0  = static_cast<std::size_t>(m_pol0);
    return detail::RowCalibration{
        .scl0 = scales + (pol0 * nchan),
        .off0 = offsets + (pol0 * nchan),
        .scl1 = scales + ((pol0 + 1U) * nchan),
        .off1 = offsets + ((pol0 + 1U) * nchan),
        .wts  = weights,
        .zero = m_zero,
    };
}

inline RawLayout SearchFile::raw_layout() const {
    return RawLayout{
        .nchan         = m_nchan,
        .npol          = m_npol,
        .nbits         = m_input_nbits,
        .sample_bytes  = m_data_bytes / m_nsblk,
        .pol0          = m_pol0,
        .sum           = m_sum,
        .signint       = m_input_nbits == 8 ? m_signint : false,
        .little_endian = m_layout.little_endian_i16,
        .calibrated    = m_options.scloffs || m_options.weights,
        .zero = (m_input_nbits == 1 || m_input_nbits == 4 || m_input_nbits == 8)
                    ? m_zero
                    : 0.0F,
    };
}

inline std::uint64_t SearchFile::read_raw(std::uint64_t count,
                                          std::span<std::byte> dest,
                                          RawCalibration& cal) {
    cal.clear();
    return read_raw_append(count, dest, cal);
}

inline std::uint64_t SearchFile::read_raw_append(std::uint64_t count,
                                                 std::span<std::byte> dest,
                                                 RawCalibration& cal) {
    if (!raw_supported()) {
        throw ValidationError("psrio: read_raw needs contiguous time-major "
                              "1, 2, 4, 8, or 16-bit DATA");
    }
    const auto stride = m_data_bytes / m_nsblk;
    if (count > 0U &&
        stride > (std::numeric_limits<std::uint64_t>::max() / count)) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    if (dest.size() < count * stride) {
        throw ValidationError(fmt::format(
            "psrio: destination has {} bytes but the block needs {}",
            dest.size(), count * stride));
    }
    if (m_sample > m_nsamples) {
        throw ValidationError(
            "psrio: reader cursor is past the readable samples");
    }
    const bool calibrated = m_options.scloffs || m_options.weights;
    const auto to_read    = std::min(count, m_nsamples - m_sample);
    const auto per_row    = static_cast<std::size_t>(m_npol * m_nchan);
    const auto nchan      = static_cast<std::size_t>(m_nchan);
    const auto saved_segs = cal.segments.size();
    const auto saved_scl  = cal.scales.size();
    const auto saved_off  = cal.offsets.size();
    const auto saved_wts  = cal.weights.size();
    auto segment_row      = std::numeric_limits<std::uint64_t>::max();
    std::uint64_t index   = 0;
    try {
        while (index < to_read) {
            const auto global = m_sample + index;
            const auto isub   = global / m_nsblk;
            const auto isamp  = global % m_nsblk;
            load_calibration(isub);
            const auto run = std::min(to_read - index, m_nsblk - isamp);
            read_data(isub, isamp, run,
                      dest.subspan(static_cast<std::size_t>(index * stride),
                                   static_cast<std::size_t>(run * stride)));
            if (segment_row == isub) {
                cal.segments.back().count += run;
            } else {
                cal.segments.push_back(
                    RawSegment{.first = cal.nsamples(), .count = run});
                if (calibrated) {
                    cal.scales.insert(cal.scales.end(), m_scales.begin(),
                                      m_scales.begin() +
                                          static_cast<std::ptrdiff_t>(per_row));
                    cal.offsets.insert(
                        cal.offsets.end(), m_offsets.begin(),
                        m_offsets.begin() +
                            static_cast<std::ptrdiff_t>(per_row));
                    cal.weights.insert(cal.weights.end(), m_weights.begin(),
                                       m_weights.begin() +
                                           static_cast<std::ptrdiff_t>(nchan));
                }
                segment_row = isub;
            }
            index += run;
        }
    } catch (...) {
        cal.segments.resize(saved_segs);
        cal.scales.resize(saved_scl);
        cal.offsets.resize(saved_off);
        cal.weights.resize(saved_wts);
        throw;
    }
    m_sample += to_read;
    return to_read;
}

inline void SearchFile::start_read_ahead(std::uint64_t offset) {
    m_file.ensure_open();
    const auto last = data_range(m_table.nrows - 1U);
    if (offset >= last.offset + last.nbytes) {
        return;
    }
    m_ahead = std::make_unique<::psrio::detail::ReadAhead>(
        m_file.duplicate(), offset, last.offset + last.nbytes,
        m_read_ahead_blocks);
}

inline void SearchFile::prefetch_start(std::uint64_t start_sample) {
    if (!m_prefetch || !m_layout.raw_contiguous || m_data.heap ||
        m_table.nrows == 0U) {
        return;
    }
    const auto isub = std::min(start_sample / m_nsblk, m_table.nrows - 1U);
    const auto isamp =
        start_sample / m_nsblk < m_table.nrows ? start_sample % m_nsblk : 0U;
    std::uint64_t offset = 0;
    if (m_stage_row == isub && isamp >= m_stage_first && isamp < m_stage_last) {
        // Samples [isamp, m_stage_last) are already in m_stage; continue
        // streaming past the staged range instead of restarting m_ahead.
        offset = m_stage_range.offset + m_stage_range.nbytes;
    } else {
        const auto stride = m_data_bytes / m_nsblk;
        offset            = data_range(isub).offset + (isamp * stride);
    }
    if (m_ahead != nullptr) {
        if (m_ahead->covers(offset, 0U) &&
            (offset - m_ahead->position()) <= m_ahead->window_bytes()) {
            return;
        }
        m_ahead.reset();
    }
    start_read_ahead(offset);
}

inline void SearchFile::set_prefetch(bool enable) {
    m_prefetch = enable;
    if (!enable) {
        m_ahead.reset();
    }
}

inline void SearchFile::release_buffers() {
    m_ahead.reset();
    m_file.release(m_stage_range.offset, m_stage_range.nbytes);
    m_stage       = {};
    m_floats      = {};
    m_cell        = {};
    m_meta        = {};
    m_meta_row    = detail::kNoRow;
    m_stage_row   = detail::kNoRow;
    m_stage_first = 0;
    m_stage_last  = 0;
    m_stage_range = {};
}

inline void SearchFile::close_handle() {
    release_buffers();
    m_scale_raw  = {};
    m_offset_raw = {};
    m_weight_raw = {};
    m_scales     = {};
    m_offsets    = {};
    m_weights    = {};
    m_cal_row    = detail::kNoRow;
    m_data_row   = detail::kNoRow;
    m_file.close_fd();
}

inline void SearchFile::decode_run(const std::byte* cell,
                                   std::uint64_t isamp,
                                   std::uint64_t count,
                                   std::span<float> dest) const {
    // Samples decode independently into disjoint rows of dest.
    [[maybe_unused]] const bool wide =
        ::psrio::detail::parallel_worthwhile(count * m_nchan);
    const auto nchan = static_cast<std::size_t>(m_nchan);
    const auto run   = [&](auto&& decode) {
        PSRIO_OMP(omp parallel for default(none) schedule(static) if (wide)
                      shared(count, decode, cell, isamp, dest, nchan))
        for (std::uint64_t index = 0; index < count; ++index) {
            decode(
                cell, isamp + index,
                dest.subspan(static_cast<std::size_t>(index) * nchan, nchan));
        }
    };
    if (m_input_nbits == 8 && m_layout.fast) {
        const bool calibrated = m_options.scloffs || m_options.weights;
        // nvcc 12.4 misparses a template lambda without the ().
        // NOLINTNEXTLINE(readability-redundant-lambda-parameter-list)
        const auto run_u8 = [&]<bool Signed, bool Sum>() {
            if (calibrated) {
                run([this](const std::byte* bytes, std::uint64_t sample,
                           std::span<float> out) {
                    decode_u8<Signed, Sum, true>(bytes, sample, out);
                });
            } else {
                run([this](const std::byte* bytes, std::uint64_t sample,
                           std::span<float> out) {
                    decode_u8<Signed, Sum, false>(bytes, sample, out);
                });
            }
        };
        if (m_sum) {
            if (m_signint) {
                run_u8.template operator()<true, true>();
            } else {
                run_u8.template operator()<false, true>();
            }
        } else if (m_signint) {
            run_u8.template operator()<true, false>();
        } else {
            run_u8.template operator()<false, false>();
        }
        return;
    }
    if (m_input_nbits == 16 && m_layout.fast) {
        if (m_sum) {
            run([this](const std::byte* bytes, std::uint64_t sample,
                       std::span<float> out) {
                decode_i16<true>(bytes, sample, out);
            });
        } else {
            run([this](const std::byte* bytes, std::uint64_t sample,
                       std::span<float> out) {
                decode_i16<false>(bytes, sample, out);
            });
        }
        return;
    }
    if (m_input_nbits < 8 && m_layout.raw_contiguous) {
        const bool calibrated   = m_options.scloffs || m_options.weights;
        const auto row_bytes    = static_cast<std::size_t>(m_layout.stride);
        const auto sample_bytes = static_cast<std::size_t>(m_npol) * row_bytes;
        const auto pol0_bytes   = static_cast<std::size_t>(m_pol0) * row_bytes;
        detail::RowCalibration cal{};
        if (calibrated) {
            cal = row_calibration(m_scales.data(), m_offsets.data(),
                                  m_weights.data());
        }
        const auto nbits = m_input_nbits;
        if (m_sum) {
            run([=](const std::byte* bytes, std::uint64_t sample,
                    std::span<float> out) {
                const std::byte* base0 =
                    bytes + (static_cast<std::size_t>(sample) * sample_bytes) +
                    pol0_bytes;
                detail::decode_packed_row<true>(base0, base0 + row_bytes, nbits,
                                                calibrated, cal, nchan,
                                                out.data());
            });
        } else {
            run([=](const std::byte* bytes, std::uint64_t sample,
                    std::span<float> out) {
                const std::byte* base0 =
                    bytes + (static_cast<std::size_t>(sample) * sample_bytes) +
                    pol0_bytes;
                detail::decode_packed_row<false>(base0, base0 + row_bytes,
                                                 nbits, calibrated, cal, nchan,
                                                 out.data());
            });
        }
        return;
    }
    if (m_input_nbits < 8) {
        if (m_sum) {
            run([this](const std::byte* bytes, std::uint64_t sample,
                       std::span<float> out) {
                decode_packed<true>(bytes, sample, out);
            });
        } else {
            run([this](const std::byte* bytes, std::uint64_t sample,
                       std::span<float> out) {
                decode_packed<false>(bytes, sample, out);
            });
        }
        return;
    }
    if (m_sum) {
        run([this](const std::byte* bytes, std::uint64_t sample,
                   std::span<float> out) {
            decode_indexed<true>(bytes, sample, out);
        });
    } else {
        run([this](const std::byte* bytes, std::uint64_t sample,
                   std::span<float> out) {
            decode_indexed<false>(bytes, sample, out);
        });
    }
}

inline std::uint64_t SearchFile::read_samples(std::uint64_t count,
                                              std::span<float> dest) {
    check_sample_request(count, dest.size());
    const auto to_read  = std::min(count, m_nsamples - m_sample);
    std::uint64_t index = 0;
    while (index < to_read) {
        const auto global = m_sample + index;
        const auto isub   = global / m_nsblk;
        const auto isamp  = global % m_nsblk;
        load_calibration(isub);
        const auto staged = stage(isub, isamp);
        const auto run    = std::min(to_read - index, staged.last - isamp);
        decode_run(staged.cell, isamp - staged.first, run,
                   dest.subspan(static_cast<std::size_t>(index * m_nchan),
                                static_cast<std::size_t>(run * m_nchan)));
        index += run;
    }
    if (m_fswap && to_read > 0U) {
        reverse_unpacked_channels(
            dest.first(static_cast<std::size_t>(to_read * m_nchan)), to_read,
            m_nchan, 1U);
    }
    m_sample += to_read;
    return to_read;
}

inline void SearchFile::decode_products(const std::byte* cell,
                                        std::uint64_t isamp,
                                        std::uint64_t count,
                                        std::span<float> dest) const {
    const auto nchan      = static_cast<std::size_t>(m_nchan);
    const auto npol       = static_cast<std::size_t>(m_npol);
    const auto values     = nchan * npol;
    const bool calibrated = m_options.scloffs;
    const float zero      = m_zero;
    const float* scl      = m_scales.data();
    const float* off      = m_offsets.data();

    if (m_input_nbits < 8) {
        const auto spb        = static_cast<unsigned>(8 / m_input_nbits);
        const auto nbits      = static_cast<unsigned>(m_input_nbits);
        const auto mask       = (1U << nbits) - 1U;
        const auto stride     = static_cast<std::size_t>(m_layout.stride);
        const bool time_major = m_layout.time_axis == 0 &&
                                m_layout.pol_axis == 1 &&
                                m_layout.chan_axis == 2;
        for (std::uint64_t index = 0; index < count; ++index) {
            float* out =
                dest.data() + (static_cast<std::size_t>(index) * values);
            const auto sample = isamp + index;
            for (std::size_t pol = 0; pol < npol; ++pol) {
                const auto pol_base = pol * nchan;
                const auto* row_bytes =
                    time_major
                        ? cell + (((static_cast<std::size_t>(sample) * npol) +
                                   pol) *
                                  stride)
                        : nullptr;
                for (std::size_t byte_idx = 0; byte_idx < stride; ++byte_idx) {
                    const auto byte = static_cast<unsigned>(
                        time_major
                            ? static_cast<std::uint8_t>(row_bytes[byte_idx])
                            : packed_byte(cell, sample, static_cast<int>(pol),
                                          static_cast<int>(byte_idx)));
                    const auto chan0 = byte_idx * spb;
                    for (unsigned field = 0; field < spb; ++field) {
                        const auto shift = (spb - 1U - field) * nbits;
                        const auto digit = (byte >> shift) & mask;
                        const auto at    = pol_base + chan0 + field;
                        if (m_input_nbits == 2) {
                            const float level =
                                kTwoBit[static_cast<std::size_t>(digit)];
                            out[at] = calibrated
                                          ? std::fma(level, scl[at], off[at])
                                          : level;
                        } else {
                            const auto raw = static_cast<float>(digit);
                            out[at] = calibrated ? std::fma(raw - zero, scl[at],
                                                            off[at])
                                                 : raw;
                        }
                    }
                }
            }
        }
        return;
    }

    if (m_input_nbits == 16) {
        const auto load_i16 = [&](const std::byte* ptr) {
            return static_cast<float>(
                m_layout.little_endian_i16
                    ? ::psrio::detail::load_little_endian<std::int16_t>(ptr)
                    : detail::load_be<std::int16_t>(ptr));
        };
        for (std::uint64_t index = 0; index < count; ++index) {
            float* out =
                dest.data() + (static_cast<std::size_t>(index) * values);
            if (m_layout.fast) {
                const auto* base =
                    cell +
                    (static_cast<std::size_t>(isamp + index) * values * 2U);
                for (std::size_t value = 0; value < values; ++value) {
                    const float raw = load_i16(base + (value * 2U));
                    out[value] = calibrated
                                     ? std::fma(raw, scl[value], off[value])
                                     : raw;
                }
                continue;
            }
            for (std::size_t pol = 0; pol < npol; ++pol) {
                for (std::size_t chan = 0; chan < nchan; ++chan) {
                    const auto linear =
                        element_index(isamp + index, static_cast<int>(pol),
                                      static_cast<int>(chan));
                    const float raw = load_i16(cell + (linear * 2U));
                    const auto at   = (pol * nchan) + chan;
                    out[at] =
                        calibrated ? std::fma(raw, scl[at], off[at]) : raw;
                }
            }
        }
        return;
    }

    // 8-bit: without --scloffs there is no calibration (load_calibration()
    // leaves the scale arrays empty): scale 1, offset 0 and ZERO_OFF 0 make
    // the value the raw byte, exactly as fma(raw - 0, 1, 0).
    for (std::uint64_t index = 0; index < count; ++index) {
        float* out = dest.data() + (static_cast<std::size_t>(index) * values);
        if (!calibrated) {
            for (std::size_t pol = 0; pol < npol; ++pol) {
                for (std::size_t chan = 0; chan < nchan; ++chan) {
                    const auto linear =
                        m_layout.fast
                            ? (static_cast<std::size_t>(isamp + index) *
                               values) +
                                  (pol * nchan) + chan
                            : element_index(isamp + index,
                                            static_cast<int>(pol),
                                            static_cast<int>(chan));
                    out[(pol * nchan) + chan] = static_cast<float>(
                        static_cast<std::uint8_t>(cell[linear]));
                }
            }
            continue;
        }
        if (m_layout.fast) {
            // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
            const auto* raw = reinterpret_cast<const std::uint8_t*>(
                cell + ((isamp + index) * values));
            PSRIO_OMP(omp simd)
            for (std::size_t value = 0; value < values; ++value) {
                out[value] = std::fma(static_cast<float>(raw[value]) - zero,
                                      scl[value], off[value]);
            }
            continue;
        }
        for (std::size_t pol = 0; pol < npol; ++pol) {
            for (std::size_t chan = 0; chan < nchan; ++chan) {
                const auto linear =
                    element_index(isamp + index, static_cast<int>(pol),
                                  static_cast<int>(chan));
                const auto raw = static_cast<std::uint8_t>(cell[linear]);
                const auto at  = (pol * nchan) + chan;
                out[at] =
                    std::fma(static_cast<float>(raw) - zero, scl[at], off[at]);
            }
        }
    }
}

inline std::uint64_t SearchFile::read_products(std::uint64_t count,
                                               std::span<float> dest) {
    const auto per_sample = product_values();
    if (count > 0U &&
        per_sample > (std::numeric_limits<std::uint64_t>::max() / count)) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    if (dest.size() != static_cast<std::size_t>(count * per_sample)) {
        throw ValidationError(fmt::format(
            "psrio: destination has {} values but the request needs {}",
            dest.size(), count * per_sample));
    }
    if (m_sample > m_nsamples) {
        throw ValidationError(
            "psrio: reader cursor is past the readable samples");
    }
    const auto to_read  = std::min(count, m_nsamples - m_sample);
    std::uint64_t index = 0;
    while (index < to_read) {
        const auto global = m_sample + index;
        const auto isub   = global / m_nsblk;
        const auto isamp  = global % m_nsblk;
        load_calibration(isub);
        const auto staged = stage(isub, isamp);
        const auto run    = std::min(to_read - index, staged.last - isamp);
        decode_products(
            staged.cell, isamp - staged.first, run,
            dest.subspan(static_cast<std::size_t>(index * per_sample),
                         static_cast<std::size_t>(run * per_sample)));
        index += run;
    }
    m_sample += to_read;
    return to_read;
}

inline std::uint64_t
SearchFile::read_samples(std::uint64_t /*count*/,
                         std::span<std::uint8_t> /*dest*/) {
    throw ValidationError("psrio: calibrated PSRFITS samples unpack to float");
}

inline std::uint64_t
SearchFile::read_samples(std::uint64_t /*count*/,
                         std::span<std::uint16_t> /*dest*/) {
    throw ValidationError("psrio: calibrated PSRFITS samples unpack to float");
}

inline std::uint64_t SearchFile::read_block(std::uint64_t count,
                                            std::span<std::byte> dest) {
    if (count > 0U && m_bytes_per_sample >
                          (std::numeric_limits<std::uint64_t>::max() / count)) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    const auto bytes_needed = count * m_bytes_per_sample;
    if (dest.size() < bytes_needed) {
        throw ValidationError(fmt::format(
            "psrio: destination has {} bytes but the block needs {}",
            dest.size(), bytes_needed));
    }
    if (m_sample > m_nsamples) {
        throw ValidationError(
            "psrio: reader cursor is past the readable samples");
    }
    const auto to_read = std::min(count, m_nsamples - m_sample);
    m_floats.resize(static_cast<std::size_t>(to_read * m_nchan));
    const auto got = read_samples(to_read, std::span<float>(m_floats));
    auto* out      = dest.data();
    if constexpr (std::endian::native == std::endian::little) {
        std::memcpy(out, m_floats.data(), m_floats.size() * sizeof(float));
    } else {
        for (std::size_t index = 0; index < m_floats.size(); ++index) {
            auto bits = std::bit_cast<std::uint32_t>(m_floats[index]);
            bits      = ::psrio::detail::to_little_endian(bits);
            std::memcpy(out + (index * 4U), &bits, sizeof(bits));
        }
    }
    return got;
}

inline std::uint64_t SearchFile::read_bytes(std::uint64_t nbytes,
                                            std::span<std::byte> dest) {
    if (nbytes == 0U || m_bytes_per_sample == 0U ||
        nbytes % m_bytes_per_sample != 0U) {
        throw ValidationError("psrio: byte request must be a positive multiple "
                              "of the sample stride");
    }
    if (dest.size() != nbytes) {
        throw ValidationError(fmt::format(
            "psrio: destination has {} bytes but the request needs {}",
            dest.size(), nbytes));
    }
    const auto samples = nbytes / m_bytes_per_sample;
    if (m_sample > m_nsamples || samples > m_nsamples - m_sample) {
        throw ValidationError(
            "psrio: byte request extends past the readable samples");
    }
    const auto got = read_block(samples, dest);
    return got * m_bytes_per_sample;
}

inline std::vector<std::byte> SearchFile::read_block(std::uint64_t count) {
    std::vector<std::byte> out(
        static_cast<std::size_t>(count * m_bytes_per_sample));
    const auto actual = read_block(count, out);
    out.resize(static_cast<std::size_t>(actual * m_bytes_per_sample));
    return out;
}

inline std::vector<std::byte> SearchFile::read_bytes(std::uint64_t nbytes) {
    std::vector<std::byte> out(static_cast<std::size_t>(nbytes));
    const auto actual = read_bytes(nbytes, out);
    out.resize(static_cast<std::size_t>(actual));
    return out;
}

/**
 * Decode a block from read_raw() to calibrated Stokes I, as read_samples()
 * does (the same per-sample code), into @p dest: `cal.nsamples() * nchan`
 * floats, channels in the stored order. The CPU reference for decoders that
 * run elsewhere, such as on a GPU.
 * @throws ValidationError if the sizes do not match @p layout.
 */
inline void decode_raw(const RawLayout& layout,
                       std::span<const std::byte> data,
                       const RawCalibration& cal,
                       std::span<float> dest) {
    const auto checked_size = [](std::uint64_t left, std::uint64_t right) {
        if (left != 0U &&
            right > (std::numeric_limits<std::uint64_t>::max() / left)) {
            throw ValidationError("psrio: raw block size overflows");
        }
        return left * right;
    };
    const bool valid_bits = layout.nbits == 1 || layout.nbits == 2 ||
                            layout.nbits == 4 || layout.nbits == 8 ||
                            layout.nbits == 16;
    if (!valid_bits || layout.npol == 0U || layout.pol0 >= layout.npol ||
        (layout.sum && layout.pol0 + 1U >= layout.npol)) {
        throw ValidationError(
            "psrio: raw layout is not contiguous time-major 1, 2, 4, 8, or "
            "16-bit data");
    }
    const auto per_row_u64      = checked_size(layout.npol, layout.nchan);
    std::uint64_t pol_bytes_u64 = 0;
    if (layout.nbits < 8) {
        const auto spb = 8U / static_cast<std::uint64_t>(layout.nbits);
        if (layout.nchan % spb != 0U) {
            throw ValidationError("psrio: packed raw layout NCHAN is not a "
                                  "whole number of bytes");
        }
        pol_bytes_u64 = layout.nchan / spb;
    } else {
        pol_bytes_u64 = checked_size(
            layout.nchan, static_cast<std::uint64_t>(layout.nbits / 8));
    }
    const auto expected_stride = checked_size(layout.npol, pol_bytes_u64);
    if (layout.sample_bytes != expected_stride) {
        throw ValidationError(
            "psrio: raw layout sample_bytes does not match geometry");
    }
    std::uint64_t max_sample = 0;
    for (const auto& segment : cal.segments) {
        if (segment.first >
            std::numeric_limits<std::uint64_t>::max() - segment.count) {
            throw ValidationError("psrio: raw segment sample range overflows");
        }
        max_sample = std::max(max_sample, segment.first + segment.count);
    }
    const auto need_bytes  = checked_size(max_sample, layout.sample_bytes);
    const auto need_floats = checked_size(max_sample, layout.nchan);
    if (need_bytes > data.size() || need_floats > dest.size()) {
        throw ValidationError(
            "psrio: raw block or destination is smaller than its segments");
    }
    const auto nseg = cal.segments.size();
    if (layout.calibrated) {
        const auto need_cal =
            checked_size(static_cast<std::uint64_t>(nseg), per_row_u64);
        const auto need_wts =
            checked_size(static_cast<std::uint64_t>(nseg), layout.nchan);
        if (cal.scales.size() < need_cal || cal.offsets.size() < need_cal ||
            cal.weights.size() < need_wts) {
            throw ValidationError(
                "psrio: raw calibration does not cover every segment");
        }
    }
    const auto nchan     = static_cast<std::size_t>(layout.nchan);
    const auto per_row   = static_cast<std::size_t>(per_row_u64);
    const auto stride    = static_cast<std::size_t>(layout.sample_bytes);
    const auto pol0      = static_cast<std::size_t>(layout.pol0);
    const auto pol_bytes = static_cast<std::size_t>(pol_bytes_u64);
    for (std::size_t seg = 0; seg < nseg; ++seg) {
        const auto& segment = cal.segments[seg];
        detail::RowCalibration row{};
        if (layout.calibrated) {
            const float* scales  = cal.scales.data() + (seg * per_row);
            const float* offsets = cal.offsets.data() + (seg * per_row);
            row                  = detail::RowCalibration{
                .scl0 = scales + (pol0 * nchan),
                .off0 = offsets + (pol0 * nchan),
                .scl1 = scales + ((pol0 + 1U) * nchan),
                .off1 = offsets + ((pol0 + 1U) * nchan),
                .wts  = cal.weights.data() + (seg * nchan),
                .zero = layout.zero,
            };
        }
        for (std::uint64_t index = 0; index < segment.count; ++index) {
            const auto sample = static_cast<std::size_t>(segment.first + index);
            const std::byte* first =
                data.data() + (sample * stride) + (pol0 * pol_bytes);
            const std::byte* second = first + pol_bytes;
            float* out              = dest.data() + (sample * nchan);
            if (layout.nbits < 8) {
                if (layout.sum) {
                    detail::decode_packed_row<true>(first, second, layout.nbits,
                                                    layout.calibrated, row,
                                                    nchan, out);
                } else {
                    detail::decode_packed_row<false>(
                        first, second, layout.nbits, layout.calibrated, row,
                        nchan, out);
                }
                continue;
            }
            if (layout.nbits == 16) {
                if (layout.sum) {
                    detail::decode_i16_row<true>(
                        first, second, layout.little_endian, layout.calibrated,
                        row, nchan, out);
                } else {
                    detail::decode_i16_row<false>(
                        first, second, layout.little_endian, layout.calibrated,
                        row, nchan, out);
                }
                continue;
            }
            // NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast)
            const auto* raw0 = reinterpret_cast<const std::uint8_t*>(first);
            const auto* raw1 = reinterpret_cast<const std::uint8_t*>(second);
            // NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast)
            // nvcc 12.4 misparses a template lambda without the ().
            // NOLINTNEXTLINE(readability-redundant-lambda-parameter-list)
            const auto run = [&]<bool Signed, bool Sum>() {
                if (layout.calibrated) {
                    detail::decode_u8_row<Signed, Sum, true>(raw0, raw1, row,
                                                             nchan, out);
                } else {
                    detail::decode_u8_row<Signed, Sum, false>(raw0, raw1, row,
                                                              nchan, out);
                }
            };
            if (layout.signint) {
                if (layout.sum) {
                    run.template operator()<true, true>();
                } else {
                    run.template operator()<true, false>();
                }
            } else if (layout.sum) {
                run.template operator()<false, true>();
            } else {
                run.template operator()<false, false>();
            }
        }
    }
}

} // namespace psrio::formats::psrfits
