#include "common.hpp"

#include <CLI/CLI.hpp>
#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <fmt/format.h>
#include <limits>
#include <memory>
#include <optional>
#include <psrio/detail/exceptions.hpp>
#include <psrio/detail/mjd.hpp>
#include <psrio/formats/psrfits.hpp>
#include <psrio/formats/psrfits/archive.hpp>
#include <psrio/formats/psrfits/extract.hpp>
#include <psrio/formats/psrfits/table.hpp>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace psrio::cli {

namespace {

namespace psrfits = ::psrio::formats::psrfits;

/// Window length: samples per bin and the whole window, in samples.
struct WindowLength {
    std::uint64_t per_bin{0};
    std::uint64_t nsamples{0};
};

struct CutoutOptions {
    std::vector<std::filesystem::path> inputs;
    std::filesystem::path output;
    std::string extension{"ar"};
    double dm{0.0};
    bool dedisperse{false};
    std::uint32_t nbin{0};
    bool scloffs{false};
    std::optional<std::string> toa;
    std::string toa_freq{"top"};
    std::optional<double> start_seconds;
    std::optional<double> length_seconds;
    double margin{0.1};
    std::string max_memory{"8G"};
};

/// Parse a memory limit like "8G", "512M", "4096K", or "0" (unlimited).
std::uint64_t parse_memory_bytes(std::string_view text) {
    text = psrfits::detail::trim(text);
    if (text.empty()) {
        throw ValidationError("psrio: --max-memory cannot be empty");
    }
    double amount        = 0.0;
    const auto* begin    = text.data();
    const auto* end      = text.data() + text.size();
    const auto [ptr, ec] = std::from_chars(begin, end, amount);
    if (ec != std::errc{} || !std::isfinite(amount) || amount < 0.0) {
        throw ValidationError(fmt::format(
            "psrio: --max-memory '{}' is not a valid size (e.g. 8G, 512M, 0)",
            text));
    }
    std::string unit;
    for (const char* cur = ptr; cur < end; ++cur) {
        const auto ch = static_cast<unsigned char>(*cur);
        if (std::isspace(ch) == 0) {
            unit.push_back(static_cast<char>(std::toupper(ch)));
        }
    }
    double scale = 1.0;
    if (unit.empty() || unit == "B") {
        scale = 1.0;
    } else if (unit == "K" || unit == "KB" || unit == "KIB") {
        scale = 1024.0;
    } else if (unit == "M" || unit == "MB" || unit == "MIB") {
        scale = 1024.0 * 1024.0;
    } else if (unit == "G" || unit == "GB" || unit == "GIB") {
        scale = 1024.0 * 1024.0 * 1024.0;
    } else if (unit == "T" || unit == "TB" || unit == "TIB") {
        scale = 1024.0 * 1024.0 * 1024.0 * 1024.0;
    } else {
        throw ValidationError(fmt::format(
            "psrio: --max-memory '{}' has unknown unit '{}' (use B, K, M, G, "
            "or T)",
            text, unit));
    }
    if (amount == 0.0) {
        return 0U;
    }
    const double bytes = amount * scale;
    if (!std::isfinite(bytes) ||
        bytes >=
            static_cast<double>(std::numeric_limits<std::uint64_t>::max())) {
        return std::numeric_limits<std::uint64_t>::max();
    }
    return static_cast<std::uint64_t>(std::llround(bytes));
}

std::string format_bytes(std::uint64_t bytes) {
    constexpr double kKiB = 1024.0;
    constexpr double kMiB = 1024.0 * 1024.0;
    constexpr double kGiB = 1024.0 * 1024.0 * 1024.0;
    if (bytes >= static_cast<std::uint64_t>(kGiB)) {
        return fmt::format("{:.2f} GiB", static_cast<double>(bytes) / kGiB);
    }
    if (bytes >= static_cast<std::uint64_t>(kMiB)) {
        return fmt::format("{:.2f} MiB", static_cast<double>(bytes) / kMiB);
    }
    if (bytes >= static_cast<std::uint64_t>(kKiB)) {
        return fmt::format("{:.2f} KiB", static_cast<double>(bytes) / kKiB);
    }
    return fmt::format("{} B", bytes);
}

/// Frequency named by --toa-freq: top, bottom, centre, inf, or MHz.
double toa_frequency(std::string_view text, const psrfits::DspsrBand& band) {
    const auto [low, high] = std::ranges::minmax(band.frequencies);
    if (text == "top") {
        return high;
    }
    if (text == "bottom") {
        return low;
    }
    if (text == "centre" || text == "center") {
        return band.centre_frequency;
    }
    if (text == "inf") {
        return std::numeric_limits<double>::infinity();
    }
    double mhz = 0.0;
    const auto [ptr, ec] =
        std::from_chars(text.data(), text.data() + text.size(), mhz);
    if (ec != std::errc{} || ptr != text.data() + text.size() || !(mhz > 0.0)) {
        throw ValidationError(fmt::format(
            "psrio: --toa-freq '{}' is not top, bottom, centre, inf, or a "
            "frequency in MHz",
            text));
    }
    return mhz;
}

std::string command_line(const CutoutOptions& opts) {
    std::string cmd =
        fmt::format("psrio cutout -D {} -b {}", opts.dm, opts.nbin);
    if (opts.dedisperse) {
        cmd += " -K";
    }
    if (opts.scloffs) {
        cmd += " --scloffs";
    }
    if (opts.toa.has_value()) {
        cmd += fmt::format(" --toa {} --toa-freq {}", *opts.toa, opts.toa_freq);
    }
    if (opts.start_seconds.has_value()) {
        cmd += fmt::format(" -S {}", *opts.start_seconds);
    }
    if (opts.length_seconds.has_value()) {
        cmd += fmt::format(" -T {}", *opts.length_seconds);
    }
    for (const auto& path : opts.inputs) {
        cmd += ' ';
        cmd += path.filename().string();
    }
    return cmd;
}

void run_cutout(const CutoutOptions& opts, const Context& ctx) {
    if (opts.toa.has_value() == opts.start_seconds.has_value()) {
        throw ValidationError("psrio: give either --toa or -S, not both");
    }
    if (opts.nbin == 0U) {
        throw ValidationError("psrio: -b must be at least 1");
    }
    for (const auto& path : opts.inputs) {
        if (!psrfits::is_search_path(path)) {
            throw ValidationError(fmt::format(
                "psrio: cutout reads search-mode PSRFITS (.sf, .fits), not "
                "'{}'",
                path.string()));
        }
    }
    const auto max_memory_bytes = parse_memory_bytes(opts.max_memory);
    const psrfits::DecodeOptions decode_opts{
        .scloffs = opts.scloffs,
        .weights = false,
        .product = -1,
    };

    // Helper: check output buffer size against addressable memory and
    // --max-memory.
    const auto check_buffer_bytes = [&](std::uint64_t npol,
                                        std::uint64_t nchan) -> std::size_t {
        const auto nprof = psrfits::detail::checked_mul(npol, nchan, "archive");
        const auto nvals =
            psrfits::detail::checked_mul(nprof, opts.nbin, "archive");
        const auto nbytes =
            psrfits::detail::checked_mul(nvals, sizeof(float), "archive");
        if (nvals > (std::numeric_limits<std::size_t>::max() / sizeof(float))) {
            throw ValidationError(fmt::format(
                "psrio: archive buffer ({} pol x {} chan x {} bin) exceeds "
                "addressable memory",
                npol, nchan, opts.nbin));
        }
        if (max_memory_bytes > 0U && nbytes > max_memory_bytes) {
            throw ValidationError(fmt::format(
                "psrio: archive buffer ({} pol x {} chan x {} bin = {}) "
                "exceeds --max-memory ({}); raise --max-memory or reduce -b",
                npol, nchan, opts.nbin, format_bytes(nbytes),
                format_bytes(max_memory_bytes)));
        }
        return static_cast<std::size_t>(nvals);
    };

    const auto compute_window_samples = [&](const psrfits::DspsrBand& band,
                                            double rate) -> WindowLength {
        std::uint64_t wanted = 0;
        if (opts.length_seconds.has_value()) {
            if (!(*opts.length_seconds > 0.0)) {
                throw ValidationError("psrio: -T must be positive");
            }
            wanted = static_cast<std::uint64_t>(
                std::llround(*opts.length_seconds * rate));
        } else if (opts.dedisperse) {
            throw ValidationError("psrio: -K needs the window length -T");
        } else {
            wanted = static_cast<std::uint64_t>(
                std::ceil(2.0 * static_cast<double>(band.max_abs_delay) *
                          (1.0 + opts.margin)));
        }
        wanted             = std::max<std::uint64_t>(wanted, opts.nbin);
        const auto per_bin = (wanted + opts.nbin - 1U) / opts.nbin;
        return WindowLength{
            .per_bin  = per_bin,
            .nsamples = per_bin * opts.nbin,
        };
    };

    const auto resolve_output_path =
        [&](const ::psrio::detail::Mjd& start) -> std::filesystem::path {
        std::filesystem::path output = opts.output;
        if (output.empty()) {
            auto mjd = psrfits::format_mjd(start);
            mjd.resize(mjd.size() - 2U);
            output =
                fmt::format("{}_{}.{}", opts.inputs.front().stem().string(),
                            mjd, opts.extension);
        }
        require_distinct(opts.inputs, output);
        return output;
    };

    // Group multiple inputs by (OBSFREQ, OBSBW, NCHAN) unless lazy --cont is
    // requested (so 500+ single-band files never open all headers up front).
    std::vector<std::vector<std::filesystem::path>> band_groups;
    if (opts.inputs.size() > 1U && !ctx.force_contiguity) {
        struct BandKey {
            double obsfreq{0.0};
            double obsbw{0.0};
            std::uint64_t nchan{0};
        };
        std::vector<BandKey> keys;
        for (const auto& path : opts.inputs) {
            psrfits::SearchFile probe(path, decode_opts);
            const BandKey key{
                .obsfreq = probe.center_frequency(),
                .obsbw   = probe.bandwidth(),
                .nchan   = probe.nchans(),
            };
            probe.close_handle();
            bool matched = false;
            for (std::size_t idx = 0; idx < keys.size(); ++idx) {
                if (keys[idx].nchan == key.nchan &&
                    std::abs(keys[idx].obsfreq - key.obsfreq) <= 1e-6 &&
                    std::abs(keys[idx].obsbw - key.obsbw) <= 1e-6) {
                    band_groups[idx].push_back(path);
                    matched = true;
                    break;
                }
            }
            if (!matched) {
                keys.push_back(key);
                band_groups.push_back({path});
            }
        }
    }

    if (band_groups.size() > 1U) {
        std::vector<std::unique_ptr<psrfits::SearchStream>> streams;
        std::vector<psrfits::SearchStream*> stream_ptrs;
        streams.reserve(band_groups.size());
        stream_ptrs.reserve(band_groups.size());
        for (const auto& group : band_groups) {
            auto stream =
                std::make_unique<psrfits::SearchStream>(group, decode_opts);
            stream->set_drop_cache(ctx.drop_cache);
            stream_ptrs.push_back(stream.get());
            streams.push_back(std::move(stream));
        }

        const auto plan =
            psrfits::make_multiband_plan(stream_ptrs, opts.dm, opts.dedisperse);
        const auto& first        = plan.subbands.front().stream->file(0);
        const auto input_primary = first.table().primary;
        const auto input_subint  = first.table().subint;
        const auto backend       = std::string(first.backend());
        if (opts.scloffs && (backend == "GUPPI" || backend == "PUPPI" ||
                             backend == "VEGAS" || backend == "COBALT")) {
            ctx.warn("psrio cutout: dspsr ignores -scloffs for {} data; this "
                     "output applies DAT_SCL and DAT_OFFS",
                     backend);
        }

        const double rate     = plan.band.rate;
        const auto window_len = compute_window_samples(plan.band, rate);
        const auto per_bin    = window_len.per_bin;
        const auto nsamples   = window_len.nsamples;
        ctx.info("psrio cutout: stitching {} frequency bands ({:.3f} .. "
                 "{:.3f} MHz, {} chan)",
                 plan.subbands.size(), plan.band.frequencies.front(),
                 plan.band.frequencies.back(), plan.band.frequencies.size());
        if (plan.gap_channels > 0U) {
            ctx.warn("psrio cutout: filling {} missing channel(s) across "
                     "frequency gaps with zero weight",
                     plan.gap_channels);
        }

        const auto win_range =
            psrfits::usable_multiband_window_range(plan, nsamples);
        if (!win_range.has_value()) {
            throw ValidationError(
                "psrio: the combined sub-bands do not overlap long enough to "
                "hold the requested window and dispersion sweep");
        }

        ::psrio::detail::Mjd win_start;
        if (opts.toa.has_value()) {
            const auto toa  = psrfits::parse_mjd(*opts.toa);
            const auto freq = toa_frequency(opts.toa_freq, plan.band);
            const auto toa_range =
                psrfits::usable_multiband_toa_range(plan, freq, nsamples);
            win_start = psrfits::multiband_window_start_for_toa(plan, toa, freq,
                                                                nsamples);
            if (win_start.seconds_since(win_range->first) < -0.5 / rate ||
                win_start.seconds_since(win_range->second) > 0.5 / rate) {
                const auto suffix =
                    toa_range.has_value()
                        ? fmt::format("; usable --toa range is {} .. {}",
                                      psrfits::format_mjd(toa_range->earliest),
                                      psrfits::format_mjd(toa_range->latest))
                        : std::string{};
                throw ValidationError(fmt::format(
                    "psrio: --toa {} (at --toa-freq {}) puts the multi-band "
                    "window outside the data{}",
                    *opts.toa, opts.toa_freq, suffix));
            }
        } else {
            win_start = psrfits::multiband_window_start_for_seconds(
                plan, *opts.start_seconds);
            const double earliest_s =
                win_range->first.seconds_since(plan.common_start);
            const double latest_s =
                win_range->second.seconds_since(plan.common_start);
            if (*opts.start_seconds < 0.0 ||
                win_start.seconds_since(win_range->first) < -0.5 / rate ||
                win_start.seconds_since(win_range->second) > 0.5 / rate) {
                throw ValidationError(fmt::format(
                    "psrio: -S {:.6f} s puts the multi-band window outside "
                    "the data; usable -S range is {:.6f} .. {:.6f} s",
                    *opts.start_seconds, earliest_s, latest_s));
            }
        }

        const auto timing =
            psrfits::window_timing_at(win_start, nsamples, rate);
        ctx.info("psrio cutout: window starts at MJD {} ({} samples, {} per "
                 "bin, P = {:.9g} s)",
                 psrfits::format_mjd(timing.start), nsamples, per_bin,
                 timing.period);

        const auto npol = plan.subbands.front().stream->input_npol();
        const auto nchan =
            static_cast<std::uint64_t>(plan.band.frequencies.size());
        const auto nvals = check_buffer_bytes(npol, nchan);
        std::vector<float> amps(nvals);
        psrfits::fold_multiband_window(plan, win_start, nsamples, opts.nbin,
                                       amps);

        psrfits::FoldArchiveSpec spec;
        spec.input_primary = input_primary;
        spec.input_subint  = input_subint;
        spec.start         = timing.start;
        spec.period        = timing.period;
        spec.tsubint       = timing.tsubint;
        spec.offs_sub      = timing.offs_sub;
        spec.nbin          = opts.nbin;
        spec.nchan         = static_cast<std::uint32_t>(nchan);
        spec.npol          = static_cast<std::uint32_t>(npol);
        spec.pol_type      = psrfits::archive_pol_type(
            plan.subbands.front().stream->pol_type(), npol);
        spec.dm               = opts.dm;
        spec.dedispersed      = opts.dedisperse;
        spec.centre_frequency = plan.band.centre_frequency;
        spec.bandwidth        = plan.band.bandwidth;
        spec.frequencies      = plan.band.frequencies;
        spec.weights          = plan.weights;
        spec.command          = command_line(opts);
        spec.created          = std::time(nullptr);

        const auto output = resolve_output_path(timing.start);
        psrfits::write_fold_archive(output, spec, amps);
        ctx.info("psrio cutout: wrote {} ({} pol, {} chan, {} bin)",
                 output.string(), npol, nchan, opts.nbin);
        return;
    }

    const bool check_contiguity = !ctx.force_contiguity;
    const bool lazy = ctx.force_contiguity && opts.inputs.size() > 1U;
    psrfits::SearchStream stream(opts.inputs, decode_opts, {}, check_contiguity,
                                 lazy);
    stream.set_drop_cache(ctx.drop_cache);
    const auto& first = stream.file(0);
    // Copy header cards before fold_window(): in lazy --cont mode advancing
    // past file 0 closes and resets stream.file(0).
    const auto input_primary = first.table().primary;
    const auto input_subint  = first.table().subint;
    const auto backend       = std::string(first.backend());
    if (opts.scloffs && (backend == "GUPPI" || backend == "PUPPI" ||
                         backend == "VEGAS" || backend == "COBALT")) {
        ctx.warn("psrio cutout: dspsr ignores -scloffs for {} data; this "
                 "output applies DAT_SCL and DAT_OFFS",
                 backend);
    }
    const ::psrio::detail::Mjd stream_start(input_primary.integer("STT_IMJD"),
                                            input_primary.integer("STT_SMJD"),
                                            input_primary.number("STT_OFFS"));
    const double rate = 1.0 / stream.tsamp();
    const auto band   = psrfits::make_dspsr_band(
        input_primary.number("OBSFREQ"), input_primary.number("OBSBW"),
        stream.nchans(), rate, opts.dm, opts.dedisperse);

    // Window length: whole samples per bin.
    // Named fields, not a structured binding: clang 18 with OpenMP cannot
    // capture a structured binding in a lambda.
    const auto window_len = compute_window_samples(band, rate);
    const auto per_bin    = window_len.per_bin;
    const auto nsamples   = window_len.nsamples;

    const auto need = psrfits::required_input_samples(nsamples, band);
    std::optional<std::uint64_t> max_first;
    if (stream.has_nsamples()) {
        if (stream.nsamples() < need) {
            throw ValidationError(fmt::format(
                "psrio: the data are {:.6f} s ({} samples) long, but the "
                "window and dispersion sweep need {:.6f} s ({} samples)",
                static_cast<double>(stream.nsamples()) / rate,
                stream.nsamples(), static_cast<double>(need) / rate, need));
        }
        max_first = stream.nsamples() - need;
    }

    psrfits::ExtractWindow window{};
    if (opts.toa.has_value()) {
        const auto toa  = psrfits::parse_mjd(*opts.toa);
        const auto freq = toa_frequency(opts.toa_freq, band);
        const auto range =
            stream.has_nsamples()
                ? psrfits::usable_toa_range(stream_start, freq, nsamples, band,
                                            stream.nsamples())
                : std::nullopt;
        const auto earliest_toa = [&] {
            const auto centre_offset =
                band.dedisperse ? band.span_centre + band.zero_delay : 0;
            const auto sample =
                static_cast<std::int64_t>(nsamples / 2U) + centre_offset;
            const double shift = psrfits::dispersion_offset(
                band.dm, freq, band.centre_frequency);
            return (stream_start + (static_cast<double>(sample) / rate)) -
                   shift;
        };
        const auto range_suffix = [&]() -> std::string {
            if (!range.has_value()) {
                return fmt::format("; earliest usable --toa is {}",
                                   psrfits::format_mjd(earliest_toa()));
            }
            return fmt::format("; usable --toa range is {} .. {}",
                               psrfits::format_mjd(range->earliest),
                               psrfits::format_mjd(range->latest));
        };
        try {
            window = psrfits::centred_window(stream_start, toa, freq, nsamples,
                                             opts.nbin, band);
        } catch (const ValidationError&) {
            throw ValidationError(fmt::format(
                "psrio: --toa {} (at --toa-freq {}) starts the window before "
                "the data{}",
                *opts.toa, opts.toa_freq, range_suffix()));
        }
        if (max_first.has_value() && window.first > *max_first) {
            throw ValidationError(fmt::format(
                "psrio: --toa {} (at --toa-freq {}) extends past the end of "
                "the data{}",
                *opts.toa, opts.toa_freq, range_suffix()));
        }
    } else {
        // -S is the band-centre arrival time of the window start. With -K,
        // output sample o holds that time for input o + span + zero.
        const auto centre_shift =
            opts.dedisperse ? band.span_centre + band.zero_delay : 0;
        const auto at_centre  = std::llround(*opts.start_seconds * rate);
        const auto first      = at_centre - centre_shift;
        const double earliest = static_cast<double>(centre_shift) / rate;
        if (*opts.start_seconds < 0.0 || first < 0 ||
            (max_first.has_value() && std::cmp_greater(first, *max_first))) {
            if (max_first.has_value()) {
                const double latest =
                    static_cast<double>(static_cast<std::int64_t>(*max_first) +
                                        centre_shift) /
                    rate;
                throw ValidationError(fmt::format(
                    "psrio: -S {:.6f} s puts the window outside the data; "
                    "usable -S range is {:.6f} .. {:.6f} s",
                    *opts.start_seconds, earliest, latest));
            }
            throw ValidationError(fmt::format(
                "psrio: -S {:.6f} s starts the window before the data; "
                "earliest usable -S is {:.6f} s",
                *opts.start_seconds, earliest));
        }
        window = psrfits::ExtractWindow{
            .first    = static_cast<std::uint64_t>(first),
            .nsamples = nsamples,
            .nbin     = opts.nbin,
        };
    }
    if (stream.has_nsamples()) {
        psrfits::check_window(window, band, stream.nsamples());
    }

    const auto timing = psrfits::window_timing(
        stream_start, stream.subint_samples(), window, band);
    const auto span = psrfits::input_span(window, band);
    ctx.info("psrio cutout: window starts at MJD {} ({} samples, {} per bin, "
             "P = {:.9g} s)",
             psrfits::format_mjd(timing.start), nsamples, per_bin,
             timing.period);
    ctx.debug("psrio cutout: output samples {}..{}, input samples {}..{}, "
              "zero delay {}, largest shift {}",
              window.first, window.first + nsamples, span.first, span.last,
              band.zero_delay, band.max_applied());

    const auto npol  = stream.input_npol();
    const auto nchan = stream.nchans();
    const auto nvals = check_buffer_bytes(npol, nchan);
    std::vector<float> amps(nvals);
    psrfits::fold_window(stream, window, band, amps);

    psrfits::FoldArchiveSpec spec;
    spec.input_primary    = input_primary;
    spec.input_subint     = input_subint;
    spec.start            = timing.start;
    spec.period           = timing.period;
    spec.tsubint          = timing.tsubint;
    spec.offs_sub         = timing.offs_sub;
    spec.nbin             = opts.nbin;
    spec.nchan            = static_cast<std::uint32_t>(nchan);
    spec.npol             = static_cast<std::uint32_t>(npol);
    spec.pol_type         = psrfits::archive_pol_type(stream.pol_type(), npol);
    spec.dm               = opts.dm;
    spec.dedispersed      = opts.dedisperse;
    spec.centre_frequency = band.centre_frequency;
    spec.bandwidth        = band.bandwidth;
    spec.frequencies      = band.frequencies;
    spec.command          = command_line(opts);
    spec.created          = std::time(nullptr);

    const auto output = resolve_output_path(timing.start);
    psrfits::write_fold_archive(output, spec, amps);
    ctx.info("psrio cutout: wrote {} ({} pol, {} chan, {} bin)",
             output.string(), npol, nchan, opts.nbin);
}

} // namespace

void add_cutout(CLI::App& app, Context& ctx) {
    const auto opts = std::make_shared<CutoutOptions>();
    auto* sub       = app.add_subcommand(
        "cutout", "Cut a burst out of search-mode PSRFITS into a PSRCHIVE "
                  "archive, as dspsr -s would");
    sub->add_option("inputs", opts->inputs,
                    "Search-mode PSRFITS files (.sf, .fits); supports "
                    "multiple time chunks and/or frequency sub-bands")
        ->required()
        ->expected(1, -1)
        ->check(CLI::ExistingFile);
    sub->add_option("-D,--dm", opts->dm, "Dispersion measure (pc cm^-3)")
        ->required();
    sub->add_flag("-K,--dedisperse", opts->dedisperse,
                  "Remove inter-channel dispersion delays (dspsr -K)");
    sub->add_option("-b,--nbin", opts->nbin, "Phase bins in the profile")
        ->required();
    sub->add_flag("--scloffs", opts->scloffs,
                  "Apply DAT_SCL, DAT_OFFS and ZERO_OFF (dspsr -scloffs)");
    sub->add_option("--toa", opts->toa,
                    "Burst arrival time (MJD) at --toa-freq; the window is "
                    "centred on it");
    sub->add_option("--toa-freq", opts->toa_freq,
                    "Frequency of --toa: top, bottom, centre, inf, or MHz")
        ->capture_default_str();
    sub->add_option("-S,--start", opts->start_seconds,
                    "Window start, seconds from the start of the data "
                    "(band-centre time with -K)");
    sub->add_option("-T,--length", opts->length_seconds,
                    "Window length in seconds, rounded up to whole samples "
                    "per bin (default without -K: the band's sweep, twice, "
                    "plus --margin)");
    sub->add_option("--margin", opts->margin,
                    "Fraction added to the default window length")
        ->capture_default_str()
        ->check(CLI::NonNegativeNumber);
    sub->add_option("-O,--output", opts->output,
                    "Output archive (default: <first input stem>_<MJD>.<ext>)");
    sub->add_option("-e,--ext", opts->extension,
                    "Extension of the default name")
        ->capture_default_str();
    sub->add_option("--max-memory", opts->max_memory,
                    "Maximum output buffer RAM, e.g. 8G, 512M, or 0 for "
                    "unlimited")
        ->capture_default_str();
    add_threads_option(*sub);
    sub->callback([opts, &ctx] { run_cutout(*opts, ctx); });
}

} // namespace psrio::cli
