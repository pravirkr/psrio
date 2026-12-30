#pragma once

#include "psrio/detail/exceptions.hpp"
#include "psrio/detail/finite.hpp"
#include "psrio/detail/mjd.hpp"
#include "psrio/detail/parallel.hpp"
#include "psrio/formats/psrfits/stream.hpp"
#include "psrio/formats/psrfits/table.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fmt/format.h>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace psrio::formats::psrfits {

/// dspsr's and psrchive's dispersion constant: a delay is
/// `DM / 2.41e-4 * (1/f1^2 - 1/f2^2)` seconds with frequencies in MHz.
inline constexpr double kDspsrDispersion = 2.41e-4;

/**
 * @brief Band and per-channel dispersion delays, computed as dspsr does.
 *
 * Channel centres come from OBSFREQ, OBSBW, and NCHAN
 * (`dsp::Observation::get_centre_frequency`); DAT_FREQ is not used.
 * Delays follow `dsp::Dedispersion::SampleDelay` and `dsp::SampleDelay`:
 * `D_c = floor(DM/2.41e-4 * (1/f0^2 - 1/fc^2) * rate + 0.5)` relative to the
 * centre frequency f0, a span centre delay from the mean of the first and
 * last channel frequencies, and `applied_c = span + zero - D_c >= 0`, the
 * number of samples channel c is advanced by.
 */
struct DspsrBand {
    double centre_frequency{0.0};
    double bandwidth{0.0};
    double rate{0.0};
    double dm{0.0};
    std::vector<double> frequencies;
    /// Samples each channel is advanced by (all zero without dedispersion).
    std::vector<std::int64_t> applied;
    /// dspsr's `zero_delay`: output time stamps move by zero/rate.
    std::int64_t zero_delay{0};
    /// Delay of the span centre relative to f0 (normally 0).
    std::int64_t span_centre{0};
    /// Largest |D_c| over the band, in samples.
    std::int64_t max_abs_delay{0};
    bool dedisperse{false};

    [[nodiscard]] std::int64_t max_applied() const {
        return applied.empty() ? 0 : *std::ranges::max_element(applied);
    }
    [[nodiscard]] std::int64_t min_applied() const {
        return applied.empty() ? 0 : *std::ranges::min_element(applied);
    }
};

/// dspsr channel centre frequencies (MHz) from the band centre and width.
[[nodiscard]] inline std::vector<double> dspsr_channel_frequencies(
    double centre, double bandwidth, std::uint64_t nchan) {
    std::vector<double> freqs(static_cast<std::size_t>(nchan));
    const double base = centre - (0.5 * bandwidth) +
                        (0.5 * bandwidth / static_cast<double>(nchan));
    for (std::uint64_t chan = 0; chan < nchan; ++chan) {
        const auto channel = static_cast<double>(chan);
        freqs[static_cast<std::size_t>(chan)] =
            base + (channel * bandwidth / static_cast<double>(nchan));
    }
    return freqs;
}

/// Seconds a signal at @p from_mhz arrives before one at @p to_mhz
/// (positive when @p from_mhz is the higher frequency), dspsr's constant.
[[nodiscard]] inline double
dispersion_offset(double dm, double from_mhz, double to_mhz) {
    return (dm / kDspsrDispersion) *
           ((1.0 / (to_mhz * to_mhz)) - (1.0 / (from_mhz * from_mhz)));
}

/// dispersion_offset() from @p freq to @p centre (MHz) in samples, rounded
/// to nearest with halves up: the per-channel shift dspsr applies.
[[nodiscard]] inline std::int64_t
dspsr_sample_delay(double dm, double centre, double freq, double rate) {
    const double seconds = dispersion_offset(dm, freq, centre);
    return static_cast<std::int64_t>(std::floor((seconds * rate) + 0.5));
}

[[nodiscard]] inline DspsrBand make_dspsr_band(double centre,
                                               double bandwidth,
                                               std::uint64_t nchan,
                                               double rate,
                                               double dm,
                                               bool dedisperse) {
    if (nchan == 0U || !::psrio::detail::is_finite(rate) || rate <= 0.0) {
        throw ValidationError("psrio: a band needs channels and a sample rate");
    }
    DspsrBand band;
    band.centre_frequency = centre;
    band.bandwidth        = bandwidth;
    band.rate             = rate;
    band.dm               = dm;
    band.dedisperse       = dedisperse;
    band.frequencies      = dspsr_channel_frequencies(centre, bandwidth, nchan);
    std::vector<std::int64_t> delays(band.frequencies.size());
    for (std::size_t chan = 0; chan < delays.size(); ++chan) {
        delays[chan] =
            dspsr_sample_delay(dm, centre, band.frequencies[chan], rate);
        band.max_abs_delay =
            std::max(band.max_abs_delay,
                     delays[chan] < 0 ? -delays[chan] : delays[chan]);
    }
    band.applied.assign(delays.size(), 0);
    if (!dedisperse) {
        return band;
    }
    const double mid = (band.frequencies.front() + band.frequencies.back()) / 2;
    const double span_delay = dispersion_offset(dm, mid, centre);
    band.span_centre =
        static_cast<std::int64_t>(std::floor((span_delay * rate) + 0.5));
    std::int64_t zero = 0;
    for (const auto delay : delays) {
        zero = std::max(zero, delay - band.span_centre);
    }
    band.zero_delay = zero;
    for (std::size_t chan = 0; chan < delays.size(); ++chan) {
        band.applied[chan] = band.span_centre + zero - delays[chan];
    }
    return band;
}

/**
 * @brief One folded sub-integration taken from a search-mode stream.
 *
 * Output sample `o` (counted from the start of the stream) of channel c is
 * input sample `o + applied_c`. The window is output samples
 * `[first, first + nsamples)`, folded into `nbin` bins of
 * `nsamples / nbin` consecutive samples, so bin 0 starts the window.
 */
struct ExtractWindow {
    std::uint64_t first{0};
    std::uint64_t nsamples{0};
    std::uint32_t nbin{0};

    [[nodiscard]] std::uint64_t samples_per_bin() const {
        return nbin == 0U ? 0U : nsamples / nbin;
    }
};

/// Input samples [first, last) a window reads.
struct InputSpan {
    std::uint64_t first{0};
    std::uint64_t last{0};
};

/// Usable --toa range [earliest, latest] for a window inside a stream.
struct ToaRange {
    ::psrio::detail::Mjd earliest;
    ::psrio::detail::Mjd latest;
};

[[nodiscard]] inline InputSpan input_span(const ExtractWindow& window,
                                          const DspsrBand& band) {
    return InputSpan{
        .first = window.first + static_cast<std::uint64_t>(band.min_applied()),
        .last  = window.first + window.nsamples +
                 static_cast<std::uint64_t>(band.max_applied()),
    };
}

/// Minimum input samples needed to hold a window of @p nsamples with @p band.
[[nodiscard]] inline std::uint64_t
required_input_samples(std::uint64_t nsamples, const DspsrBand& band) {
    return nsamples + static_cast<std::uint64_t>(band.max_applied());
}

/// Earliest and latest --toa (at @p toa_freq MHz) whose centred window of
/// @p nsamples samples fits inside @p stream_samples. Returns std::nullopt
/// if the stream is too short to hold the window and its dispersion sweep.
[[nodiscard]] inline std::optional<ToaRange>
usable_toa_range(const ::psrio::detail::Mjd& stream_start,
                 double toa_freq,
                 std::uint64_t nsamples,
                 const DspsrBand& band,
                 std::uint64_t stream_samples) {
    const auto need = required_input_samples(nsamples, band);
    if (stream_samples < need) {
        return std::nullopt;
    }
    const auto max_first = stream_samples - need;
    const auto centre_offset =
        band.dedisperse ? band.span_centre + band.zero_delay : 0;
    const double shift =
        dispersion_offset(band.dm, toa_freq, band.centre_frequency);
    const auto half    = static_cast<std::int64_t>(nsamples / 2U);
    const auto toa_for = [&](std::uint64_t first) {
        const auto sample =
            static_cast<std::int64_t>(first) + half + centre_offset;
        return (stream_start + (static_cast<double>(sample) / band.rate)) -
               shift;
    };
    return ToaRange{
        .earliest = toa_for(0U),
        .latest   = toa_for(max_first),
    };
}

inline void check_window(const ExtractWindow& window,
                         const DspsrBand& band,
                         std::uint64_t stream_samples) {
    if (window.nbin == 0U || window.nsamples == 0U) {
        throw ValidationError("psrio: the window needs samples and bins");
    }
    if (window.nsamples % window.nbin != 0U) {
        throw ValidationError(
            fmt::format("psrio: {} samples do not divide into {} bins",
                        window.nsamples, window.nbin));
    }
    const auto need = required_input_samples(window.nsamples, band);
    if (stream_samples < need) {
        throw ValidationError(fmt::format(
            "psrio: the data are {:.6f} s ({} samples) long, but the window "
            "and dispersion sweep need {:.6f} s ({} samples)",
            static_cast<double>(stream_samples) / band.rate, stream_samples,
            static_cast<double>(need) / band.rate, need));
    }
    const auto span = input_span(window, band);
    if (span.last > stream_samples) {
        throw ValidationError(fmt::format(
            "psrio: the window needs input samples {}..{} ({:.6f}..{:.6f} s) "
            "but the data end at {} ({:.6f} s)",
            span.first, span.last, static_cast<double>(span.first) / band.rate,
            static_cast<double>(span.last) / band.rate, stream_samples,
            static_cast<double>(stream_samples) / band.rate));
    }
}

/// Parse a decimal MJD string without losing the fraction to a double.
[[nodiscard]] inline ::psrio::detail::Mjd parse_mjd(std::string_view text) {
    text             = detail::trim(text);
    const auto dot   = text.find('.');
    const auto ipart = text.substr(0, dot);
    int days         = 0;
    const auto [ptr, ec] =
        std::from_chars(ipart.data(), ipart.data() + ipart.size(), days);
    if (ec != std::errc{} || ptr != ipart.data() + ipart.size() || days < 0) {
        throw ValidationError(fmt::format("psrio: '{}' is not an MJD", text));
    }
    double frac = 0.0;
    if (dot != std::string_view::npos) {
        const auto digits = std::string{"0"} + std::string{text.substr(dot)};
        const auto* begin = digits.data();
        const auto* end   = digits.data() + digits.size();
        const auto [fptr, fec] = std::from_chars(begin, end, frac);
        if (fec != std::errc{} || fptr != end) {
            throw ValidationError(
                fmt::format("psrio: '{}' is not an MJD", text));
        }
    }
    return ::psrio::detail::Mjd(days, 0, 0.0) + (frac * 86400.0);
}

/// MJD as text with 15 decimal places in the day fraction.
[[nodiscard]] inline std::string format_mjd(const ::psrio::detail::Mjd& mjd) {
    const double frac =
        (static_cast<double>(mjd.second()) + mjd.fraction()) / 86400.0;
    const auto text = fmt::format("{:.15f}", frac);
    if (text.starts_with("1.")) {
        return fmt::format("{}.000000000000000", mjd.day() + 1);
    }
    return fmt::format("{}{}", mjd.day(), text.substr(1));
}

/**
 * @brief Times stored for a window, following dspsr's arithmetic.
 *
 * dspsr stamps the block that holds the window as
 * `STT + load/rate (+ zero_delay/rate)`, with `load` the start of the
 * SUBINT row at or before the window, and the sub-integration as that plus
 * `(first - load)/rate`. The epoch is the mid-time pulled back to a multiple
 * of the period counted from MJD 0 (`dsp::PhaseSeries::get_mid_time`).
 */
struct WindowTiming {
    ::psrio::detail::Mjd start;
    double period{0.0};
    double tsubint{0.0};
    double offs_sub{0.0};
};

[[nodiscard]] inline WindowTiming
window_timing(const ::psrio::detail::Mjd& stream_start,
              std::uint64_t nsblk,
              const ExtractWindow& window,
              const DspsrBand& band) {
    const double rate = band.rate;
    const auto load   = (window.first / nsblk) * nsblk;
    auto block        = stream_start + (static_cast<double>(load) / rate);
    if (band.dedisperse) {
        block = block + (static_cast<double>(band.zero_delay) / rate);
    }
    WindowTiming out;
    out.start      = block + (static_cast<double>(window.first - load) / rate);
    const auto end = out.start + (static_cast<double>(window.nsamples) / rate);
    out.period     = static_cast<double>(window.nsamples) / rate;
    out.tsubint    = static_cast<double>(window.nsamples) / rate;
    auto mid       = ::psrio::detail::Mjd::midpoint(out.start, end);
    const double phase = std::fmod(mid.in_seconds(), out.period) / out.period;
    mid -= phase * out.period;
    out.offs_sub = mid.seconds_since(out.start);
    return out;
}

/// Time stamp of output sample @p sample (start of the sample).
[[nodiscard]] inline ::psrio::detail::Mjd
output_time(const ::psrio::detail::Mjd& stream_start,
            std::uint64_t sample,
            const DspsrBand& band) {
    return stream_start +
           (static_cast<double>(static_cast<std::int64_t>(sample) +
                                (band.dedisperse ? band.zero_delay : 0)) /
            band.rate);
}

/**
 * @brief Window of @p nsamples output samples centred on a burst.
 *
 * @p toa is the arrival time at @p toa_freq (MHz). It is moved to the band
 * centre with dspsr's constant, and the window is placed so that the
 * output sample holding that time is sample `nsamples / 2`, the first sample
 * of bin `nbin / 2`.
 * @throws ValidationError if the window would start before the data.
 */
[[nodiscard]] inline ExtractWindow
centred_window(const ::psrio::detail::Mjd& stream_start,
               const ::psrio::detail::Mjd& toa,
               double toa_freq,
               std::uint64_t nsamples,
               std::uint32_t nbin,
               const DspsrBand& band) {
    const double shift =
        dispersion_offset(band.dm, toa_freq, band.centre_frequency);
    const auto at_centre = toa + shift;
    const double seconds = at_centre.seconds_since(stream_start);
    const auto sample =
        static_cast<std::int64_t>(std::llround(seconds * band.rate));
    // Channel f0 of output o reads input o + span + zero.
    const std::int64_t output =
        sample - (band.dedisperse ? band.span_centre + band.zero_delay : 0);
    const std::int64_t first =
        output - static_cast<std::int64_t>(nsamples / 2U);
    if (first < 0 || first + band.min_applied() < 0) {
        throw ValidationError(fmt::format(
            "psrio: the window would start {:.6f} s before the data",
            -static_cast<double>(first) / band.rate));
    }
    return ExtractWindow{
        .first    = static_cast<std::uint64_t>(first),
        .nsamples = nsamples,
        .nbin     = nbin,
    };
}

/**
 * @brief Fold a window of every stored product into @p out.
 *
 * Reads the input once, in chunks of at most @p chunk_bytes. Each sample is
 * unpacked as dspsr does (SearchStream::read_products), summed in float in
 * time order per bin, and divided by the bin's sample count in double, as
 * `dsp::Archiver` does.
 *
 * @param out `[pol][chan][bin]` amplitudes, NPOL * NCHAN * nbin floats.
 */
inline void fold_window(SearchStream& stream,
                        const ExtractWindow& window,
                        const DspsrBand& band,
                        std::span<float> out,
                        std::uint64_t chunk_bytes = std::uint64_t{64} << 20U) {
    if (stream.has_nsamples()) {
        check_window(window, band, stream.nsamples());
    } else {
        if (window.nbin == 0U || window.nsamples == 0U) {
            throw ValidationError("psrio: the window needs samples and bins");
        }
        if (window.nsamples % window.nbin != 0U) {
            throw ValidationError(
                fmt::format("psrio: {} samples do not divide into {} bins",
                            window.nsamples, window.nbin));
        }
    }
    const auto nchan = static_cast<std::size_t>(stream.nchans());
    const auto npol  = static_cast<std::size_t>(stream.input_npol());
    const auto nbin  = static_cast<std::size_t>(window.nbin);
    if (band.applied.size() != nchan) {
        throw ValidationError("psrio: band and stream disagree on NCHAN");
    }
    if (out.size() != npol * nchan * nbin) {
        throw ValidationError(
            fmt::format("psrio: fold output has {} values, needs {}",
                        out.size(), npol * nchan * nbin));
    }
    std::ranges::fill(out, 0.0F);
    const auto per_sample = npol * nchan;
    const auto span       = input_span(window, band);
    const auto spb        = static_cast<std::int64_t>(window.samples_per_bin());
    const auto nsamples   = static_cast<std::int64_t>(window.nsamples);
    const auto chunk =
        std::max<std::uint64_t>(1U, chunk_bytes / (per_sample * sizeof(float)));
    std::vector<float> buffer;
    stream.seek(span.first);
    for (std::uint64_t at = span.first; at < span.last;) {
        const auto count = std::min(chunk, span.last - at);
        buffer.resize(static_cast<std::size_t>(count) * per_sample);
        const auto got = stream.read_products(count, buffer);
        if (got != count) {
            const auto available = at + got;
            throw ValidationError(fmt::format(
                "psrio: the window needs input samples {}..{} ({:.6f}..{:.6f} "
                "s) but the data end at {} ({:.6f} s)",
                span.first, span.last,
                static_cast<double>(span.first) / band.rate,
                static_cast<double>(span.last) / band.rate, available,
                static_cast<double>(available) / band.rate));
        }
        const auto base   = static_cast<std::int64_t>(at) -
                            static_cast<std::int64_t>(window.first);
        const float* data = buffer.data();
        const auto ncount = static_cast<std::int64_t>(count);
        [[maybe_unused]] const bool wide =
            ::psrio::detail::parallel_worthwhile(count * per_sample);
        PSRIO_OMP(omp parallel for default(none) schedule(static) if (wide)
                      shared(nchan, npol, nbin, per_sample, band, spb, nsamples,
                             ncount, base, data, out))
        for (std::size_t chan = 0; chan < nchan; ++chan) {
            const auto shift = band.applied[chan];
            // Sample t of the chunk is output index base + t - shift.
            const auto lo = std::max<std::int64_t>(0, shift - base);
            const auto hi =
                std::min<std::int64_t>(ncount, nsamples + shift - base);
            for (std::size_t pol = 0; pol < npol; ++pol) {
                float* prof = out.data() + (((pol * nchan) + chan) * nbin);
                const float* input = data + (pol * nchan) + chan;
                for (std::int64_t t = lo; t < hi; ++t) {
                    const auto index = base + t - shift;
                    prof[static_cast<std::size_t>(index / spb)] +=
                        input[static_cast<std::size_t>(t) * per_sample];
                }
            }
        }
        at += count;
    }
    const auto hits = static_cast<double>(spb);
    for (auto& value : out) {
        value = static_cast<float>(static_cast<double>(value) / (1.0 * hits));
    }
}

/// psrchive state string for the archive's POL_TYPE.
[[nodiscard]] inline std::string_view archive_pol_type(std::string_view input,
                                                       std::uint64_t npol) {
    if (npol == 1U) {
        return "INTEN";
    }
    if (npol == 2U) {
        return "AABB";
    }
    if (input == "IQUV" || input == "STOKES" || input == "STOKE") {
        return "IQUV";
    }
    return "AABBCRCI";
}

/// One frequency sub-band participating in a multi-band stitched cutout.
struct SubBand {
    SearchStream* stream{nullptr};
    ::psrio::detail::Mjd start;
    std::uint64_t channel_offset{0};
    std::uint64_t nchan{0};
    double centre_frequency{0.0};
    double bandwidth{0.0};
};

/// Combined channel grid and per-band layout across frequency sub-bands.
struct MultiBandPlan {
    DspsrBand band;
    std::vector<SubBand> subbands;
    /// Per-channel weights (1 for covered channels, 0 for missing-band gaps).
    std::vector<float> weights;
    /// Latest sub-band start MJD (first epoch where every sub-band has data).
    ::psrio::detail::Mjd common_start;
    /// Number of gap channels filled with zero weight.
    std::uint64_t gap_channels{0};
};

/**
 * @brief Build a unified frequency-stitched band plan from multiple sub-bands.
 *
 * Sub-bands are validated for matching TBIN, NPOL, POL_TYPE, channel width
 * sign and spacing, and sorted in the direction of OBSBW. Integer-channel gaps
 * between sub-bands (e.g. a missing receiver sub-band) are filled with zero
 * weight so the output archive retains a uniform PSRCHIVE frequency grid.
 */
[[nodiscard]] inline MultiBandPlan make_multiband_plan(
    std::span<SearchStream* const> streams, double dm, bool dedisperse) {
    if (streams.empty()) {
        throw ValidationError("psrio: multi-band cutout needs at least one "
                              "sub-band");
    }
    for (const auto* stream : streams) {
        if (stream == nullptr) {
            throw ValidationError("psrio: null sub-band stream");
        }
    }
    const auto* ref     = streams.front();
    const double tsamp  = ref->tsamp();
    const double rate   = 1.0 / tsamp;
    const auto npol     = ref->input_npol();
    const auto pol_type = std::string(ref->pol_type());
    const double ref_bw = ref->bandwidth();
    if (!::psrio::detail::is_finite(tsamp) || tsamp <= 0.0 ||
        ref->nchans() == 0U || ref_bw == 0.0) {
        throw FormatError("psrio: sub-band has invalid timing or frequency "
                          "metadata");
    }
    const double df = ref_bw / static_cast<double>(ref->nchans());

    std::vector<SubBand> subbands;
    subbands.reserve(streams.size());
    for (auto* stream : streams) {
        if (std::abs(stream->tsamp() - tsamp) > (1e-9 * tsamp)) {
            throw FormatError(fmt::format(
                "psrio: sub-band TBIN mismatch ({:.12g} s vs {:.12g} s)",
                stream->tsamp(), tsamp));
        }
        if (stream->input_npol() != npol || stream->pol_type() != pol_type) {
            throw FormatError(fmt::format(
                "psrio: sub-band polarisation mismatch ({} {} vs {} {})",
                stream->input_npol(), stream->pol_type(), npol, pol_type));
        }
        if (stream->nchans() == 0U || stream->bandwidth() == 0.0) {
            throw FormatError("psrio: sub-band has empty frequency axis");
        }
        const double band_df =
            stream->bandwidth() / static_cast<double>(stream->nchans());
        if ((band_df > 0.0) != (df > 0.0)) {
            throw FormatError("psrio: sub-bands have opposite OBSBW signs");
        }
        if (std::abs(band_df - df) > (1e-6 * std::abs(df))) {
            throw FormatError(fmt::format(
                "psrio: sub-band channel width mismatch ({:.9g} vs {:.9g} MHz)",
                band_df, df));
        }
        const auto& prim = stream->file(0).table().primary;
        const ::psrio::detail::Mjd band_start(prim.integer("STT_IMJD"),
                                              prim.integer("STT_SMJD"),
                                              prim.number("STT_OFFS"));
        subbands.push_back(SubBand{
            .stream           = stream,
            .start            = band_start,
            .channel_offset   = 0,
            .nchan            = stream->nchans(),
            .centre_frequency = stream->center_frequency(),
            .bandwidth        = stream->bandwidth(),
        });
    }

    std::ranges::sort(subbands, [&](const SubBand& left, const SubBand& right) {
        return df > 0.0 ? left.centre_frequency < right.centre_frequency
                        : left.centre_frequency > right.centre_frequency;
    });

    const auto band_first_freq = [&](const SubBand& sub) {
        return sub.centre_frequency - (0.5 * sub.bandwidth) + (0.5 * df);
    };
    const auto band_last_freq = [&](const SubBand& sub) {
        return band_first_freq(sub) +
               (static_cast<double>(sub.nchan - 1U) * df);
    };

    std::uint64_t total_nchan  = 0;
    std::uint64_t gap_channels = 0;
    for (std::size_t idx = 0; idx < subbands.size(); ++idx) {
        if (idx > 0U) {
            const double step_chans = (band_first_freq(subbands[idx]) -
                                       band_last_freq(subbands[idx - 1U])) /
                                      df;
            if (step_chans < (1.0 - 1e-3)) {
                throw FormatError(fmt::format(
                    "psrio: frequency sub-bands at {:.4f} MHz and {:.4f} MHz "
                    "overlap",
                    subbands[idx - 1U].centre_frequency,
                    subbands[idx].centre_frequency));
            }
            const double gap_double = step_chans - 1.0;
            const auto gap          = std::llround(gap_double);
            if (gap < 0 ||
                std::abs(gap_double - static_cast<double>(gap)) > 1e-3) {
                throw FormatError(fmt::format(
                    "psrio: frequency sub-bands at {:.4f} MHz and {:.4f} MHz "
                    "do not lie on a uniform {:.6f} MHz channel grid",
                    subbands[idx - 1U].centre_frequency,
                    subbands[idx].centre_frequency, std::abs(df)));
            }
            const auto gap_u = static_cast<std::uint64_t>(gap);
            total_nchan += gap_u;
            gap_channels += gap_u;
        }
        subbands[idx].channel_offset = total_nchan;
        total_nchan += subbands[idx].nchan;
    }

    std::vector<float> weights(static_cast<std::size_t>(total_nchan), 0.0F);
    for (const auto& sub : subbands) {
        for (std::uint64_t lc = 0; lc < sub.nchan; ++lc) {
            weights[static_cast<std::size_t>(sub.channel_offset + lc)] = 1.0F;
        }
    }

    const double first_freq = band_first_freq(subbands.front());
    const double total_bw   = static_cast<double>(total_nchan) * df;
    const double total_centre =
        first_freq + (0.5 * static_cast<double>(total_nchan - 1U) * df);

    auto common_start = subbands.front().start;
    for (std::size_t idx = 1; idx < subbands.size(); ++idx) {
        if (subbands[idx].start.seconds_since(common_start) > 0.0) {
            common_start = subbands[idx].start;
        }
    }

    MultiBandPlan plan;
    plan.band = make_dspsr_band(total_centre, total_bw, total_nchan, rate, dm,
                                dedisperse);
    plan.subbands     = std::move(subbands);
    plan.weights      = std::move(weights);
    plan.common_start = common_start;
    plan.gap_channels = gap_channels;
    return plan;
}

/// Window timing metadata for an arbitrary output window start MJD.
[[nodiscard]] inline WindowTiming
window_timing_at(const ::psrio::detail::Mjd& win_start,
                 std::uint64_t nsamples,
                 double rate) {
    WindowTiming out;
    out.start          = win_start;
    out.period         = static_cast<double>(nsamples) / rate;
    out.tsubint        = out.period;
    const auto end     = out.start + out.period;
    auto mid           = ::psrio::detail::Mjd::midpoint(out.start, end);
    const double phase = std::fmod(mid.in_seconds(), out.period) / out.period;
    mid -= phase * out.period;
    out.offs_sub = mid.seconds_since(out.start);
    return out;
}

/// Output window start MJD centred on @p toa (at @p toa_freq MHz) across a
/// stitched multi-band plan, snapped to the sample grid of `plan.common_start`.
[[nodiscard]] inline ::psrio::detail::Mjd
multiband_window_start_for_toa(const MultiBandPlan& plan,
                               const ::psrio::detail::Mjd& toa,
                               double toa_freq,
                               std::uint64_t nsamples) {
    const double shift =
        dispersion_offset(plan.band.dm, toa_freq, plan.band.centre_frequency);
    const auto at_centre    = toa + shift;
    const auto half_samples = nsamples / 2U;
    const double half    = static_cast<double>(half_samples) / plan.band.rate;
    const auto raw_start = at_centre - half;
    const auto snapped   = static_cast<std::int64_t>(std::llround(
        raw_start.seconds_since(plan.common_start) * plan.band.rate));
    return plan.common_start + (static_cast<double>(snapped) / plan.band.rate);
}

/// Output window start MJD for `-S <start_seconds>` relative to
/// `plan.common_start` (band-centre arrival time of the window start).
[[nodiscard]] inline ::psrio::detail::Mjd
multiband_window_start_for_seconds(const MultiBandPlan& plan,
                                   double start_seconds) {
    const auto sample =
        static_cast<std::int64_t>(std::llround(start_seconds * plan.band.rate));
    const auto offset =
        sample - (plan.band.dedisperse ? plan.band.span_centre : 0);
    return plan.common_start + (static_cast<double>(offset) / plan.band.rate);
}

/// Earliest and latest valid output window start MJDs whose dispersion-shifted
/// samples fit inside every sub-band of @p plan.
[[nodiscard]] inline std::optional<
    std::pair<::psrio::detail::Mjd, ::psrio::detail::Mjd>>
usable_multiband_window_range(const MultiBandPlan& plan,
                              std::uint64_t nsamples) {
    if (plan.subbands.empty()) {
        return std::nullopt;
    }
    const double rate    = plan.band.rate;
    const double win_sec = static_cast<double>(nsamples) / rate;
    ::psrio::detail::Mjd earliest;
    ::psrio::detail::Mjd latest;
    bool have = false;
    for (const auto& sub : plan.subbands) {
        if (!sub.stream->has_nsamples()) {
            return std::nullopt;
        }
        double min_delay = 0.0;
        double max_delay = 0.0;
        if (plan.band.dedisperse) {
            min_delay = std::numeric_limits<double>::infinity();
            max_delay = -std::numeric_limits<double>::infinity();
            for (std::uint64_t lc = 0; lc < sub.nchan; ++lc) {
                const auto gc =
                    static_cast<std::size_t>(sub.channel_offset + lc);
                const double d =
                    dispersion_offset(plan.band.dm, plan.band.frequencies[gc],
                                      plan.band.centre_frequency);
                min_delay = std::min(min_delay, d);
                max_delay = std::max(max_delay, d);
            }
        }
        const auto sub_earliest = sub.start + max_delay;
        const auto sub_latest =
            sub.start + (static_cast<double>(sub.stream->nsamples()) / rate) -
            win_sec + min_delay;
        if (!have) {
            earliest = sub_earliest;
            latest   = sub_latest;
            have     = true;
        } else {
            if (sub_earliest.seconds_since(earliest) > 0.0) {
                earliest = sub_earliest;
            }
            if (sub_latest.seconds_since(latest) < 0.0) {
                latest = sub_latest;
            }
        }
    }
    if (!have || earliest.seconds_since(latest) > 0.0) {
        return std::nullopt;
    }
    return std::pair{earliest, latest};
}

/// Earliest and latest usable `--toa` (at @p toa_freq MHz) across all
/// sub-bands of @p plan.
[[nodiscard]] inline std::optional<ToaRange> usable_multiband_toa_range(
    const MultiBandPlan& plan, double toa_freq, std::uint64_t nsamples) {
    const auto win_range = usable_multiband_window_range(plan, nsamples);
    if (!win_range.has_value()) {
        return std::nullopt;
    }
    const auto half_samples = nsamples / 2U;
    const double half = static_cast<double>(half_samples) / plan.band.rate;
    const double shift =
        dispersion_offset(plan.band.dm, toa_freq, plan.band.centre_frequency);
    return ToaRange{
        .earliest = (win_range->first + half) - shift,
        .latest   = (win_range->second + half) - shift,
    };
}

/**
 * @brief Fold a window across multiple frequency sub-bands into one output
 * buffer.
 *
 * Each sub-band is aligned from its own `STT_IMJD/SMJD/OFFS` to @p win_start
 * (with per-channel dispersion delays referenced to
 * `plan.band.centre_frequency` when `plan.band.dedisperse` is true) and
 * streamed in bounded @p chunk_bytes chunks into its channel slice of @p out.
 * Any gap channels between sub-bands remain zero.
 *
 * @param out `[pol][chan][bin]` amplitudes, NPOL * total_nchan * nbin floats.
 */
inline void fold_multiband_window(const MultiBandPlan& plan,
                                  const ::psrio::detail::Mjd& win_start,
                                  std::uint64_t nsamples,
                                  std::uint32_t nbin,
                                  std::span<float> out,
                                  std::uint64_t chunk_bytes = std::uint64_t{64}
                                                              << 20U) {
    if (plan.subbands.empty()) {
        throw ValidationError("psrio: multi-band fold needs a sub-band");
    }
    if (nbin == 0U || nsamples == 0U) {
        throw ValidationError("psrio: the window needs samples and bins");
    }
    if (nsamples % nbin != 0U) {
        throw ValidationError(fmt::format(
            "psrio: {} samples do not divide into {} bins", nsamples, nbin));
    }
    const auto total_nchan = plan.band.frequencies.size();
    const auto npol =
        static_cast<std::size_t>(plan.subbands.front().stream->input_npol());
    const auto nbin_sz = static_cast<std::size_t>(nbin);
    if (out.size() != npol * total_nchan * nbin_sz) {
        throw ValidationError(
            fmt::format("psrio: fold output has {} values, needs {}",
                        out.size(), npol * total_nchan * nbin_sz));
    }

    const double rate = plan.band.rate;
    const auto spb    = static_cast<std::int64_t>(nsamples / nbin);
    const auto ns_i64 = static_cast<std::int64_t>(nsamples);

    struct BandSchedule {
        std::uint64_t span_first{0};
        std::uint64_t span_last{0};
        std::vector<std::int64_t> local_shifts;
    };
    std::vector<BandSchedule> schedules;
    schedules.reserve(plan.subbands.size());

    // Validate every sub-band's input coverage before reading any data.
    for (const auto& sub : plan.subbands) {
        const auto sub_nchan = static_cast<std::size_t>(sub.nchan);
        std::vector<std::int64_t> starts(sub_nchan);
        const double delta_samples = win_start.seconds_since(sub.start) * rate;
        const bool on_grid =
            std::abs(delta_samples - std::round(delta_samples)) < 1e-6;
        const auto base_sample =
            static_cast<std::int64_t>(std::llround(delta_samples));
        std::int64_t min_s = std::numeric_limits<std::int64_t>::max();
        std::int64_t max_s = std::numeric_limits<std::int64_t>::min();
        for (std::size_t lc = 0; lc < sub_nchan; ++lc) {
            const auto gc  = static_cast<std::size_t>(sub.channel_offset) + lc;
            std::int64_t s = base_sample;
            if (plan.band.dedisperse) {
                if (on_grid) {
                    s = base_sample -
                        dspsr_sample_delay(plan.band.dm,
                                           plan.band.centre_frequency,
                                           plan.band.frequencies[gc], rate);
                } else {
                    const double d_sec = dispersion_offset(
                        plan.band.dm, plan.band.frequencies[gc],
                        plan.band.centre_frequency);
                    s = static_cast<std::int64_t>(
                        std::llround(delta_samples - (d_sec * rate)));
                }
            }
            starts[lc] = s;
            min_s      = std::min(min_s, s);
            max_s      = std::max(max_s, s);
        }
        if (min_s < 0) {
            throw ValidationError(fmt::format(
                "psrio: sub-band {:.4f} MHz window starts {:.6f} s before the "
                "data",
                sub.centre_frequency, -static_cast<double>(min_s) / rate));
        }
        const auto span_first = static_cast<std::uint64_t>(min_s);
        const auto span_last  = static_cast<std::uint64_t>(max_s) + nsamples;
        if (sub.stream->has_nsamples() && span_last > sub.stream->nsamples()) {
            throw ValidationError(fmt::format(
                "psrio: sub-band {:.4f} MHz needs input samples {}..{} "
                "({:.6f}..{:.6f} s) but the data end at {} ({:.6f} s)",
                sub.centre_frequency, span_first, span_last,
                static_cast<double>(span_first) / rate,
                static_cast<double>(span_last) / rate, sub.stream->nsamples(),
                static_cast<double>(sub.stream->nsamples()) / rate));
        }
        std::vector<std::int64_t> local_shifts(sub_nchan);
        for (std::size_t lc = 0; lc < sub_nchan; ++lc) {
            local_shifts[lc] = starts[lc] - min_s;
        }
        schedules.push_back(BandSchedule{
            .span_first   = span_first,
            .span_last    = span_last,
            .local_shifts = std::move(local_shifts),
        });
    }

    std::ranges::fill(out, 0.0F);
    std::vector<float> buffer;
    for (std::size_t idx = 0; idx < plan.subbands.size(); ++idx) {
        const auto& sub       = plan.subbands[idx];
        const auto& sched     = schedules[idx];
        const auto sub_nchan  = static_cast<std::size_t>(sub.nchan);
        const auto chan_off   = static_cast<std::size_t>(sub.channel_offset);
        const auto per_sample = npol * sub_nchan;
        const auto chunk      = std::max<std::uint64_t>(
            1U, chunk_bytes / (per_sample * sizeof(float)));
        sub.stream->seek(sched.span_first);
        for (std::uint64_t at = sched.span_first; at < sched.span_last;) {
            const auto count = std::min(chunk, sched.span_last - at);
            buffer.resize(static_cast<std::size_t>(count) * per_sample);
            const auto got = sub.stream->read_products(count, buffer);
            if (got != count) {
                const auto available = at + got;
                throw ValidationError(fmt::format(
                    "psrio: sub-band {:.4f} MHz needs input samples {}..{} "
                    "({:.6f}..{:.6f} s) but the data end at {} ({:.6f} s)",
                    sub.centre_frequency, sched.span_first, sched.span_last,
                    static_cast<double>(sched.span_first) / rate,
                    static_cast<double>(sched.span_last) / rate, available,
                    static_cast<double>(available) / rate));
            }
            const auto base = static_cast<std::int64_t>(at - sched.span_first);
            const float* data = buffer.data();
            const auto ncount = static_cast<std::int64_t>(count);
            [[maybe_unused]] const bool wide =
                ::psrio::detail::parallel_worthwhile(count * per_sample);
            PSRIO_OMP(omp parallel for default(none) schedule(static) if (wide)
                          shared(sub_nchan, total_nchan, chan_off, npol,
                                 nbin_sz, per_sample, sched, spb, ns_i64,
                                 ncount, base, data, out))
            for (std::size_t lc = 0; lc < sub_nchan; ++lc) {
                const auto shift = sched.local_shifts[lc];
                const auto lo    = std::max<std::int64_t>(0, shift - base);
                const auto hi =
                    std::min<std::int64_t>(ncount, ns_i64 + shift - base);
                const auto gc = chan_off + lc;
                for (std::size_t pol = 0; pol < npol; ++pol) {
                    float* prof =
                        out.data() + (((pol * total_nchan) + gc) * nbin_sz);
                    const float* input = data + (pol * sub_nchan) + lc;
                    for (std::int64_t t = lo; t < hi; ++t) {
                        const auto index = base + t - shift;
                        prof[static_cast<std::size_t>(index / spb)] +=
                            input[static_cast<std::size_t>(t) * per_sample];
                    }
                }
            }
            at += count;
        }
        // Release this sub-band's read buffers before moving to the next band.
        sub.stream->release_buffers();
    }

    const auto hits = static_cast<double>(spb);
    for (auto& value : out) {
        value = static_cast<float>(static_cast<double>(value) / (1.0 * hits));
    }
}

} // namespace psrio::formats::psrfits
