#include "cutout_fixture.hpp"
#include "psrfits_bytes.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/detail/mjd.hpp"
#include "psrio/detail/rfile.hpp"
#include "psrio/formats/psrfits/archive.hpp"
#include "psrio/formats/psrfits/extract.hpp"
#include "psrio/formats/psrfits/fits_writer.hpp"
#include "psrio/formats/psrfits/reader.hpp"
#include "psrio/formats/psrfits/stream.hpp"
#include "psrio/formats/psrfits/table.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iterator>
#include <span>
#include <string>
#include <unistd.h>
#include <vector>

namespace {

namespace fs = std::filesystem;
namespace pf = psrio::formats::psrfits;
using psrio::detail::Mjd;
using psrio::test::BurstFixture;

class TempDir {
public:
    TempDir() {
        static std::atomic<int> counter{0};
        m_path = fs::temp_directory_path() /
                 ("psrio_cutout_" + std::to_string(::getpid()) + "_" +
                  std::to_string(counter.fetch_add(1)));
        fs::remove_all(m_path);
        fs::create_directories(m_path);
    }
    ~TempDir() { fs::remove_all(m_path); }
    TempDir(const TempDir&)            = delete;
    TempDir& operator=(const TempDir&) = delete;
    TempDir(TempDir&&)                 = delete;
    TempDir& operator=(TempDir&&)      = delete;
    [[nodiscard]] fs::path operator/(const std::string& name) const {
        return m_path / name;
    }

private:
    fs::path m_path;
};

/// Stream start of the fixture, as dspsr builds it from STT_*.
Mjd fixture_start() { return {59630, 3600, 0.5}; }

pf::DspsrBand fixture_band(const BurstFixture& fixture, bool dedisperse) {
    return pf::make_dspsr_band(BurstFixture::kObsFreq, BurstFixture::kObsBw,
                               BurstFixture::kNchan, 1.0 / BurstFixture::kTbin,
                               fixture.dm, dedisperse);
}

/// fma(raw - 127.5, 2, 1), the fixture's calibrated value.
float calibrated(std::uint8_t raw) {
    return std::fma(static_cast<float>(raw) - 127.5F, 2.0F, 1.0F);
}

std::vector<float> fold(pf::SearchStream& stream,
                        const pf::ExtractWindow& window,
                        const pf::DspsrBand& band) {
    std::vector<float> out(static_cast<std::size_t>(
        stream.input_npol() * stream.nchans() * window.nbin));
    // A small chunk so the window spans several reads.
    pf::fold_window(stream, window, band, out, 4096);
    return out;
}

} // namespace

TEST_CASE("dspsr sample delays and band", "[cutout]") {
    // Parkes UWL: dspsr -K advanced STT by 3128 samples (0.200192 s).
    const auto uwl =
        pf::make_dspsr_band(2368.0, 3328.0, 6656, 1.0 / 6.4e-05, 413.0, true);
    CHECK(uwl.frequencies.front() == 704.25);
    CHECK(uwl.frequencies.back() == 4031.75);
    CHECK(uwl.span_centre == 0);
    CHECK(uwl.zero_delay == 3128);
    CHECK(uwl.applied.back() == 0);
    CHECK(uwl.min_applied() == 0);
    CHECK(uwl.applied.front() ==
          3128 - pf::dspsr_sample_delay(413.0, 2368.0, 704.25, 15625.0));

    const auto flat =
        pf::make_dspsr_band(2368.0, 3328.0, 6656, 1.0 / 6.4e-05, 413.0, false);
    CHECK(flat.zero_delay == 0);
    CHECK(flat.max_applied() == 0);
    CHECK(flat.max_abs_delay ==
          -pf::dspsr_sample_delay(413.0, 2368.0, 704.25, 15625.0));

    const double offset = pf::dispersion_offset(413.0, 4031.75, 2368.0);
    CHECK(offset == Catch::Approx(0.2001859).margin(1e-6));
    CHECK(std::llround(offset * 15625.0) == 3128);
}

TEST_CASE("Mjd and window timing reproduce dspsr's stored times",
          "[cutout][mjd]") {
    // Parkes UWL file uwl_220220_084024_122.sf, dspsr -S 5.24288 -c 0.065536
    // -b 1024 -s: STT_SMJD 34875, STT_OFFS 0.246540000000194, and
    // OFFS_SUB of the first sub-integration as below.
    const Mjd start(59630, 34870, 0.00366000000019373);
    const double rate = 1.0 / 6.4e-05;
    const auto flat =
        pf::make_dspsr_band(2368.0, 3328.0, 6656, rate, 413.0, false);
    const pf::ExtractWindow window{
        .first = 81920, .nsamples = 1024, .nbin = 1024};
    const auto timing = pf::window_timing(start, 8192, window, flat);
    CHECK(timing.start.day() == 59630);
    CHECK(timing.start.second() == 34875);
    CHECK(pf::Card::format_double(timing.start.fraction()) ==
          "0.246540000000194");
    CHECK(timing.offs_sub == -0.018380552232550973);
    CHECK(timing.period == 0.065536);

    // The same window with -K: STT moves by 3128 samples. (dspsr writes
    // ...194 with -U 16384 and ...193 with -U 8192: its block layout changes
    // the last rounding. OFFS_SUB is the same either way.)
    const auto band =
        pf::make_dspsr_band(2368.0, 3328.0, 6656, rate, 413.0, true);
    const auto dedispersed = pf::window_timing(start, 8192, window, band);
    CHECK(pf::Card::format_double(dedispersed.start.fraction()) ==
          "0.446732000000194");
    CHECK(dedispersed.offs_sub == -0.021964050035285343);

    const auto parsed = pf::parse_mjd("59630.403700000000001");
    CHECK(parsed.day() == 59630);
    CHECK(pf::format_mjd(parsed) == "59630.403700000000001");
    CHECK(pf::format_mjd(Mjd(59630, 0, 0.0)) == "59630.000000000000000");
    CHECK_THROWS_AS(pf::parse_mjd("abc"), psrio::ValidationError);

    // Seconds carry into days and back.
    const Mjd before(59630, 86399, 0.75);
    const auto late = before + 0.5;
    CHECK(late.day() == 59631);
    CHECK(late.second() == 0);
    CHECK(late.fraction() == 0.25);
    CHECK(late.seconds_since(before) == 0.5);
    CHECK(before.seconds_since(late) == -0.5);
    CHECK((late - 0.5) == before);

    // A negative interval keeps every part non-positive.
    const Mjd back(0, 0, -1.25);
    CHECK(back.second() == -1);
    CHECK(back.fraction() == -0.25);
    CHECK(Mjd(0, 2, -0.25).fraction() == 0.75);

    // Midpoints, including an odd number of whole seconds.
    const auto mid = Mjd::midpoint(Mjd(59630, 10, 0.5), Mjd(59630, 13, 0.0));
    CHECK(mid.day() == 59630);
    CHECK(mid.second() == 11);
    CHECK(mid.fraction() == 0.75);
}

TEST_CASE("quantise_profile matches psrchive's int16 rule", "[cutout]") {
    const std::array<float, 4> amps{-1.0F, 0.0F, 1.0F, 2.0F};
    std::array<std::int16_t, 4> data{};
    const auto scale  = pf::quantise_profile(amps, data);
    const double low  = -32751.0;
    const double high = 32750.0;
    CHECK(scale.offset ==
          static_cast<float>(((-1.0 * high) - (2.0 * low)) / (high - low)));
    CHECK(scale.scale == static_cast<float>(3.0 / (high - low)));
    CHECK(data[0] == -32751);
    CHECK(data[3] == 32750);
    for (std::size_t bin = 0; bin < amps.size(); ++bin) {
        const float back =
            (static_cast<float>(data[bin]) * scale.scale) + scale.offset;
        CHECK(std::abs(back - amps[bin]) <= scale.scale);
    }

    // A flat profile stores scale 0, the value as offset, and zeros.
    const std::array<float, 3> flat{5.0F, 5.0F, 5.0F};
    std::array<std::int16_t, 3> zeros{1, 1, 1};
    const auto flat_scale = pf::quantise_profile(flat, zeros);
    CHECK(flat_scale.scale == 0.0F);
    CHECK(flat_scale.offset == 5.0F);
    CHECK(zeros == std::array<std::int16_t, 3>{0, 0, 0});

    std::array<std::int16_t, 2> wrong{};
    CHECK_THROWS_AS(pf::quantise_profile(amps, wrong), psrio::ValidationError);
}

TEST_CASE("FITS cards follow CFITSIO formatting", "[cutout][fits]") {
    CHECK(pf::Card::format_double(2368.0) == "2368.");
    CHECK(pf::Card::format_double(6.4e-05) == "6.4E-05");
    CHECK(pf::Card::format_double(1e-05) == "1.E-05");
    CHECK(pf::Card::format_double(-4554231.6) == "-4554231.6");
    const auto real = pf::Card::real("OBSFREQ", 2368.0, "[MHz] centre").image();
    CHECK(real.size() == 80U);
    CHECK(real.starts_with("OBSFREQ =                2368. / [MHz] centre"));
    const auto text = pf::Card::string("SRC_NAME", "a'b").image();
    CHECK(text.starts_with("SRC_NAME= 'a''b    '"));
    CHECK(pf::Card::integer("NBIN", 1024).image().substr(10, 20) ==
          "                1024");
}

TEST_CASE("read_products unpacks every product as dspsr", "[cutout][psrfits]") {
    const TempDir dir;
    const BurstFixture fixture;
    const auto path = dir / "burst.sf";
    fixture.write(path, 0, fixture.nrows);
    const std::vector<fs::path> paths{path};

    pf::SearchStream calibrated_stream(
        paths,
        pf::DecodeOptions{.scloffs = true, .weights = true, .product = 1});
    CHECK(calibrated_stream.product_values() == 32U);
    calibrated_stream.seek(3);
    std::vector<float> one(32);
    REQUIRE(calibrated_stream.read_products(1, one) == 1U);
    for (int pol = 0; pol < 4; ++pol) {
        for (int chan = 0; chan < 8; ++chan) {
            // Weights (0 for channel 0) and the product choice are ignored.
            CHECK(one[static_cast<std::size_t>((pol * 8) + chan)] ==
                  calibrated(fixture.raw(3, pol, chan)));
        }
    }

    pf::SearchStream raw_stream(paths, pf::DecodeOptions{.scloffs = false});
    raw_stream.seek(3);
    REQUIRE(raw_stream.read_products(1, one) == 1U);
    CHECK(one[0] == 100.0F);
    CHECK(one[16] == 50.0F);
    std::vector<float> wrong(5);
    CHECK_THROWS_AS(raw_stream.read_products(1, wrong), psrio::ValidationError);

    // No calibration at all (as psrio cutout without --scloffs): the reader
    // loads no scale arrays, and the values are still the raw bytes.
    pf::SearchStream bare_stream(
        paths, pf::DecodeOptions{.scloffs = false, .weights = false});
    bare_stream.seek(3);
    std::vector<float> bare(32);
    REQUIRE(bare_stream.read_products(1, bare) == 1U);
    for (int pol = 0; pol < 4; ++pol) {
        for (int chan = 0; chan < 8; ++chan) {
            CHECK(bare[static_cast<std::size_t>((pol * 8) + chan)] ==
                  static_cast<float>(fixture.raw(3, pol, chan)));
        }
    }
}

TEST_CASE("fold_window dedisperses and centres the burst", "[cutout]") {
    const TempDir dir;
    const BurstFixture fixture;
    const auto path = dir / "burst.sf";
    fixture.write(path, 0, fixture.nrows);
    const std::vector<fs::path> paths{path};
    pf::SearchStream stream(paths, pf::DecodeOptions{.scloffs = true});
    const auto band = fixture_band(fixture, true);
    REQUIRE(band.zero_delay > 0);

    // TOA of the pulse at the band centre; dspsr's f0 channel of output o
    // reads input o + span + zero.
    const auto toa = fixture_start() +
                     (static_cast<double>(fixture.pulse) * BurstFixture::kTbin);
    const auto window = pf::centred_window(
        fixture_start(), toa, BurstFixture::kObsFreq, 128, 32, band);
    CHECK(window.first + band.span_centre + band.zero_delay + 64 ==
          fixture.pulse);

    // The same burst named by its arrival at the top channel.
    const double top = band.frequencies.back();
    const auto toa_top =
        toa - pf::dispersion_offset(fixture.dm, top, BurstFixture::kObsFreq);
    const auto from_top =
        pf::centred_window(fixture_start(), toa_top, top, 128, 32, band);
    CHECK(from_top.first == window.first);

    const auto amps  = fold(stream, window, band);
    const float base = calibrated(BurstFixture::kBaseline);
    const float peak =
        (calibrated(BurstFixture::kPulse) + (3.0F * base)) / 4.0F;
    for (int pol = 0; pol < 2; ++pol) {
        for (int chan = 0; chan < 8; ++chan) {
            const auto* prof =
                amps.data() +
                (static_cast<std::size_t>((pol * 8) + chan) * 32U);
            for (int bin = 0; bin < 32; ++bin) {
                INFO("pol " << pol << " chan " << chan << " bin " << bin);
                CHECK(prof[bin] == (bin == 16 ? peak : base));
            }
        }
    }
    for (int chan = 0; chan < 8; ++chan) {
        const auto* prof =
            amps.data() + (static_cast<std::size_t>(16 + chan) * 32U);
        CHECK(prof[0] == calibrated(static_cast<std::uint8_t>(
                             BurstFixture::kCross + chan)));
    }
}

TEST_CASE("fold_window keeps the sweep without -K", "[cutout]") {
    const TempDir dir;
    const BurstFixture fixture;
    const auto path = dir / "burst.sf";
    fixture.write(path, 0, fixture.nrows);
    const std::vector<fs::path> paths{path};
    pf::SearchStream stream(paths, pf::DecodeOptions{.scloffs = false});
    const auto band = fixture_band(fixture, false);
    const auto toa = fixture_start() +
                     (static_cast<double>(fixture.pulse) * BurstFixture::kTbin);
    const auto window = pf::centred_window(
        fixture_start(), toa, BurstFixture::kObsFreq, 256, 256, band);
    CHECK(window.first == fixture.pulse - 128);
    const auto amps   = fold(stream, window, band);
    const auto delays = fixture.delays();
    for (int chan = 0; chan < 8; ++chan) {
        const auto* prof =
            amps.data() + (static_cast<std::size_t>(chan) * 256U);
        const auto peak =
            std::distance(prof, std::max_element(prof, prof + 256));
        CHECK(peak == 128 - delays[static_cast<std::size_t>(chan)]);
        CHECK(prof[peak] == 200.0F);
    }
}

TEST_CASE("fold_window reads across contiguous files", "[cutout][stream]") {
    const TempDir dir;
    const BurstFixture fixture;
    fixture.write(dir / "whole.sf", 0, fixture.nrows);
    fixture.write(dir / "a.sf", 0, 8);
    fixture.write(dir / "b.sf", 8, 8);
    const std::vector<fs::path> whole{dir / "whole.sf"};
    const std::vector<fs::path> split{dir / "a.sf", dir / "b.sf"};
    pf::SearchStream one(whole, pf::DecodeOptions{.scloffs = true});
    pf::SearchStream two(split, pf::DecodeOptions{.scloffs = true});
    const auto band = fixture_band(fixture, true);
    // Output samples 450..578 read input across the boundary at 512.
    const pf::ExtractWindow window{.first = 450, .nsamples = 128, .nbin = 64};
    CHECK(fold(one, window, band) == fold(two, window, band));
}

TEST_CASE("fold_window rejects windows outside the data", "[cutout]") {
    const TempDir dir;
    const BurstFixture fixture;
    fixture.write(dir / "burst.sf", 0, fixture.nrows);
    const std::vector<fs::path> paths{dir / "burst.sf"};
    pf::SearchStream stream(paths, pf::DecodeOptions{});
    const auto band = fixture_band(fixture, true);
    std::vector<float> out(std::size_t{4} * 8U * 16U);
    CHECK_THROWS_AS(pf::fold_window(stream,
                                    {.first = 1000, .nsamples = 32, .nbin = 16},
                                    band, out),
                    psrio::ValidationError);
    CHECK_THROWS_AS(pf::fold_window(stream,
                                    {.first = 0, .nsamples = 33, .nbin = 16},
                                    band, out),
                    psrio::ValidationError);
    CHECK_THROWS_AS(pf::centred_window(fixture_start(), fixture_start(),
                                       BurstFixture::kObsFreq, 64, 16, band),
                    psrio::ValidationError);
}

TEST_CASE("write_fold_archive writes a readable fold-mode PSRFITS file",
          "[cutout][fits]") {
    const TempDir dir;
    const BurstFixture fixture;
    fixture.write(dir / "burst.sf", 0, fixture.nrows);
    const std::vector<fs::path> paths{dir / "burst.sf"};
    pf::SearchStream stream(paths, pf::DecodeOptions{.scloffs = true});
    const auto band = fixture_band(fixture, true);
    const pf::ExtractWindow window{.first = 400, .nsamples = 64, .nbin = 64};
    const auto amps   = fold(stream, window, band);
    const auto timing = pf::window_timing(fixture_start(), 64, window, band);

    pf::FoldArchiveSpec spec;
    spec.input_primary    = stream.file(0).table().primary;
    spec.input_subint     = stream.file(0).table().subint;
    spec.start            = timing.start;
    spec.period           = timing.period;
    spec.tsubint          = timing.tsubint;
    spec.offs_sub         = timing.offs_sub;
    spec.nbin             = 64;
    spec.nchan            = 8;
    spec.npol             = 4;
    spec.pol_type         = pf::archive_pol_type(stream.pol_type(), 4);
    spec.dm               = fixture.dm;
    spec.dedispersed      = true;
    spec.centre_frequency = band.centre_frequency;
    spec.bandwidth        = band.bandwidth;
    spec.frequencies      = band.frequencies;
    spec.command          = "psrio cutout test";
    spec.created          = 0;
    const auto out        = dir / "out.ar";
    pf::write_fold_archive(out, spec, amps);
    CHECK(fs::file_size(out) % 2880U == 0U);

    const psrio::detail::ReadFile file(out);
    const pf::detail::Source source(file);
    const auto table = pf::detail::parse_search(source, out.string());
    CHECK(table.primary.value("OBS_MODE") == "PSR");
    CHECK(table.primary.value("COORD_MD") == "J2000");
    CHECK(table.primary.value("RA") == "05:08:03.508");
    CHECK(table.primary.value("DEC") == "+26:03:38.504");
    CHECK(table.primary.value("IBEAM") == "1");
    CHECK(table.primary.value("SCANLEN") == "*");
    CHECK(table.primary.integer("STT_IMJD") == timing.start.day());
    CHECK(table.primary.integer("STT_SMJD") == timing.start.second());
    CHECK(table.subint.value("POL_TYPE") == "AABBCRCI");
    CHECK(table.subint.integer("NBIN") == 64);
    CHECK(table.subint.number("TBIN") == BurstFixture::kTbin);
    CHECK(table.subint.number("ZERO_OFF") == 127.5);
    CHECK(table.subint.value("NSUBOFFS") == "*");
    CHECK(table.nrows == 1U);

    std::vector<std::byte> cell;
    std::vector<double> freqs(8);
    pf::detail::load_reals(
        pf::detail::read_cell(source, table, 0,
                              pf::detail::require_column(table, "DAT_FREQ"),
                              cell),
        pf::detail::require_column(table, "DAT_FREQ"), freqs);
    CHECK(freqs == band.frequencies);
    std::vector<double> weights(8);
    pf::detail::load_reals(
        pf::detail::read_cell(source, table, 0,
                              pf::detail::require_column(table, "DAT_WTS"),
                              cell),
        pf::detail::require_column(table, "DAT_WTS"), weights);
    CHECK(std::ranges::all_of(weights, [](double w) { return w == 1.0; }));

    std::vector<double> scales(32);
    std::vector<double> offsets(32);
    pf::detail::load_reals(
        pf::detail::read_cell(source, table, 0,
                              pf::detail::require_column(table, "DAT_SCL"),
                              cell),
        pf::detail::require_column(table, "DAT_SCL"), scales);
    pf::detail::load_reals(
        pf::detail::read_cell(source, table, 0,
                              pf::detail::require_column(table, "DAT_OFFS"),
                              cell),
        pf::detail::require_column(table, "DAT_OFFS"), offsets);
    const auto& data = pf::detail::require_column(table, "DATA");
    CHECK(data.repeat == std::uint64_t{4} * 8U * 64U);
    std::vector<double> stored(static_cast<std::size_t>(data.repeat));
    pf::detail::load_reals(pf::detail::read_cell(source, table, 0, data, cell),
                           data, stored);
    for (std::size_t prof = 0; prof < 32U; ++prof) {
        for (std::size_t bin = 0; bin < 64U; ++bin) {
            const auto value =
                (stored[(prof * 64U) + bin] * scales[prof]) + offsets[prof];
            const auto want = static_cast<double>(amps[(prof * 64U) + bin]);
            CHECK(std::abs(value - want) <= std::max(scales[prof], 1e-6));
        }
    }
}

TEST_CASE("write_fold_archive clamps HISTORY NBIN as psrchive does",
          "[cutout][fits]") {
    const TempDir dir;
    const BurstFixture fixture;
    fixture.write(dir / "burst.sf", 0, 2);
    const std::vector<fs::path> paths{dir / "burst.sf"};
    const pf::SearchStream stream(paths, pf::DecodeOptions{});
    constexpr std::uint32_t kBins = 32768;
    pf::FoldArchiveSpec spec;
    spec.input_primary    = stream.file(0).table().primary;
    spec.input_subint     = stream.file(0).table().subint;
    spec.start            = fixture_start();
    spec.period           = 1.0;
    spec.tsubint          = 1.0;
    spec.nbin             = kBins;
    spec.nchan            = 8;
    spec.npol             = 4;
    spec.pol_type         = "AABBCRCI";
    spec.dm               = 1.0;
    spec.centre_frequency = BurstFixture::kObsFreq;
    spec.bandwidth        = BurstFixture::kObsBw;
    spec.frequencies      = pf::dspsr_channel_frequencies(
        BurstFixture::kObsFreq, BurstFixture::kObsBw, BurstFixture::kNchan);
    std::vector<float> amps(std::size_t{4} * 8U * kBins, 1.0F);
    amps[7]        = 2.0F;
    const auto out = dir / "wide.ar";
    pf::write_fold_archive(out, spec, amps);

    const psrio::detail::ReadFile file(out);
    const pf::detail::Source source(file);
    std::uint64_t history_at = 0;
    (void)pf::detail::parse_header(source, 0, history_at);
    std::uint64_t row_at = 0;
    const auto history   = pf::detail::parse_header(source, history_at, row_at);
    REQUIRE(history.value("EXTNAME") == "HISTORY");
    std::vector<std::byte> row(
        static_cast<std::size_t>(history.integer("NAXIS1")));
    source.read(row_at, row);
    // DATE_PRO 24, PROC_CMD 256, SCALE 8, POL_TYPE 8, NSUB 4, NPOL 2, NBIN 2.
    constexpr std::size_t kScale = 24 + 256;
    constexpr std::size_t kNbin  = kScale + 8 + 8 + 4 + 2;
    CHECK(pf::detail::load_be<std::int16_t>(row.data() + kNbin) == 32767);
    CHECK(std::all_of(row.begin() + kScale, row.begin() + kScale + 8,
                      [](std::byte b) { return b == std::byte{0}; }));
    CHECK(std::all_of(row.begin() + kNbin + 2, row.end(),
                      [](std::byte b) { return b == std::byte{0}; }));

    const auto table = pf::detail::parse_search(source, out.string());
    CHECK(table.subint.integer("NBIN") == kBins);
}

TEST_CASE("write_fold_archive preserves PSRFITS unset '*' numeric placeholders",
          "[cutout][fits]") {
    const TempDir dir;
    pf::FoldArchiveSpec spec;
    spec.input_primary.add("TELESCOP", "Effelsberg");
    spec.input_primary.add("BACKEND", "EDD");
    spec.input_primary.add("ANT_X", "*");
    spec.input_primary.add("ANT_Y", "*");
    spec.input_primary.add("ANT_Z", "");
    spec.input_primary.add("NRCVR", "*");
    spec.input_primary.add("TCYCLE", "*");
    spec.input_primary.add("CHAN_DM", "*");
    spec.input_primary.add("STT_LST", "*");
    spec.input_subint.add("TBIN", "6.4e-05");
    spec.input_subint.add("NBITS", "8");
    spec.input_subint.add("ZERO_OFF", "*");
    spec.input_subint.add("SIGNINT", "*");
    spec.input_subint.add("NSBLK", "2048");
    spec.input_subint.add("NCH_STRT", "*");
    spec.start            = fixture_start();
    spec.period           = 0.1;
    spec.tsubint          = 0.1;
    spec.nbin             = 8;
    spec.nchan            = 2;
    spec.npol             = 1;
    spec.pol_type         = "INTEN";
    spec.dm               = 348.8;
    spec.centre_frequency = 1101.5625;
    spec.bandwidth        = 750.0;
    spec.frequencies      = pf::dspsr_channel_frequencies(1101.5625, 750.0, 2);
    const std::vector<float> amps(16, 1.0F);

    const auto out = dir / "unset.ar";
    pf::write_fold_archive(out, spec, amps);

    const psrio::detail::ReadFile file(out);
    const pf::detail::Source source(file);
    const auto table = pf::detail::parse_search(source, out.string());
    CHECK(table.primary.value("ANT_X") == "*");
    CHECK(table.primary.value("ANT_Y") == "*");
    CHECK(table.primary.value("ANT_Z") == "*");
    CHECK(table.primary.value("NRCVR") == "*");
    CHECK(table.primary.value("TCYCLE") == "*");
    CHECK(table.primary.value("CHAN_DM") == "*");
    CHECK(table.primary.value("STT_LST") == "*");
    CHECK(table.subint.value("ZERO_OFF") == "*");
    CHECK(table.subint.value("SIGNINT") == "*");
    CHECK(table.subint.value("NCH_STRT") == "*");
}

TEST_CASE("usable_toa_range bounds valid windows and detects short streams",
          "[cutout]") {
    const BurstFixture fixture;
    const auto band  = fixture_band(fixture, true);
    const auto total = static_cast<std::uint64_t>(fixture.nrows) *
                       static_cast<std::uint64_t>(BurstFixture::kNsblk);
    const auto need  = pf::required_input_samples(128U, band);
    REQUIRE(need < total);

    // Too short to fit window + dispersion sweep.
    CHECK_FALSE(pf::usable_toa_range(fixture_start(), BurstFixture::kObsFreq,
                                     128U, band, need - 1U)
                    .has_value());

    const auto range = pf::usable_toa_range(
        fixture_start(), band.frequencies.back(), 128U, band, total);
    REQUIRE(range.has_value());
    const auto w_first =
        pf::centred_window(fixture_start(), range->earliest,
                           band.frequencies.back(), 128U, 32U, band);
    const auto w_last =
        pf::centred_window(fixture_start(), range->latest,
                           band.frequencies.back(), 128U, 32U, band);
    CHECK(w_first.first == 0U);
    CHECK(w_last.first == total - need);
    CHECK_NOTHROW(pf::check_window(w_first, band, total));
    CHECK_NOTHROW(pf::check_window(w_last, band, total));
}

TEST_CASE("cutout ignores input POLYCO HDU and matches plain input",
          "[cutout][fits]") {
    const TempDir dir;
    const BurstFixture fixture;
    fixture.write(dir / "plain.sf", 0, fixture.nrows, false);
    fixture.write(dir / "polyco.sf", 0, fixture.nrows, true);
    const std::vector<fs::path> plain_paths{dir / "plain.sf"};
    const std::vector<fs::path> poly_paths{dir / "polyco.sf"};
    pf::SearchStream s_plain(plain_paths, pf::DecodeOptions{.scloffs = true});
    pf::SearchStream s_poly(poly_paths, pf::DecodeOptions{.scloffs = true});
    const auto band = fixture_band(fixture, true);
    const pf::ExtractWindow window{.first = 400, .nsamples = 128, .nbin = 32};
    CHECK(fold(s_plain, window, band) == fold(s_poly, window, band));
}

TEST_CASE("read_products unpacks 1, 2, 4, and 16-bit DATA as dspsr does",
          "[cutout][psrfits]") {
    using psrio::test::append_be;
    using psrio::test::FitsFileBytes;

    const TempDir dir;
    const auto write_depth = [&](const fs::path& path, int nbits, int npol,
                                 std::string_view pol_type, double zero_off,
                                 std::string_view tform_code,
                                 std::string_view tdim,
                                 std::span<const std::byte> data_bytes) {
        constexpr int kNchan = 8;
        constexpr int kNsblk = 8;
        FitsFileBytes file;
        file.begin_hdu();
        file.key("SIMPLE", "T");
        file.key("BITPIX", "8");
        file.key("NAXIS", "0");
        file.key("EXTEND", "T");
        file.key("FITSTYPE", "'PSRFITS'");
        file.key("OBS_MODE", "'SEARCH'");
        file.key("TELESCOP", "'Parkes'");
        file.key("SRC_NAME", "'DepthTest'");
        file.key("OBSFREQ", "1400.0");
        file.key("OBSBW", "8.0");
        file.key("OBSNCHAN", "8");
        file.key("STT_IMJD", "59630");
        file.key("STT_SMJD", "3600");
        file.key("STT_OFFS", "0.0");
        file.end_header();

        const auto nprof = kNchan * npol;
        const auto row_bytes =
            static_cast<std::size_t>(16 + (8 * kNchan) + (4 * kNchan) +
                                     (8 * nprof)) +
            data_bytes.size();
        const auto repeat =
            tform_code == "I" ? data_bytes.size() / 2U : data_bytes.size();
        file.begin_hdu();
        file.key("XTENSION", "'BINTABLE'");
        file.key("BITPIX", "8");
        file.key("NAXIS", "2");
        file.key("NAXIS1", std::to_string(row_bytes));
        file.key("NAXIS2", "1");
        file.key("PCOUNT", "0");
        file.key("GCOUNT", "1");
        file.key("TFIELDS", "7");
        file.key("EXTNAME", "'SUBINT'");
        file.key("TTYPE1", "'TSUBINT'");
        file.key("TFORM1", "'1D'");
        file.key("TTYPE2", "'OFFS_SUB'");
        file.key("TFORM2", "'1D'");
        file.key("TTYPE3", "'DAT_FREQ'");
        file.key("TFORM3", "'8D'");
        file.key("TTYPE4", "'DAT_WTS'");
        file.key("TFORM4", "'8E'");
        file.key("TTYPE5", "'DAT_OFFS'");
        file.key("TFORM5", fmt::format("'{}E'", nprof));
        file.key("TTYPE6", "'DAT_SCL'");
        file.key("TFORM6", fmt::format("'{}E'", nprof));
        file.key("TTYPE7", "'DATA'");
        file.key("TFORM7", fmt::format("'{}{}'", repeat, tform_code));
        file.key("TDIM7", fmt::format("'{}'", tdim));
        file.key("NPOL", std::to_string(npol));
        file.key("NCHAN", "8");
        file.key("NBITS", std::to_string(nbits));
        file.key("NSBLK", std::to_string(kNsblk));
        file.key("TBIN", "0.001");
        file.key("POL_TYPE", fmt::format("'{}'", pol_type));
        file.key("ZERO_OFF", fmt::format("{}", zero_off));
        file.key("SIGNINT", "1");
        file.end_header();

        std::vector<std::byte> row;
        append_be(row, 0.008);
        append_be(row, 0.004);
        for (int c = 0; c < kNchan; ++c) {
            append_be(row, 1396.5 + static_cast<double>(c));
        }
        for (int c = 0; c < kNchan; ++c) {
            append_be(row, 1.0F);
        }
        for (int p = 0; p < nprof; ++p) {
            append_be(row, 10.0F);
        }
        for (int p = 0; p < nprof; ++p) {
            append_be(row, 2.0F);
        }
        row.insert(row.end(), data_bytes.begin(), data_bytes.end());
        REQUIRE(row.size() == row_bytes);
        file.raw(row);
        file.pad_data();
        file.write(path);
    };

    // 1-bit MSB-first: 0xB2 = 10110010.
    {
        std::vector<std::byte> raw(8, std::byte{0});
        raw[0]          = std::byte{0xB2};
        const auto path = dir / "d1.sf";
        write_depth(path, 1, 1, "INTEN", 0.5, "B", "(8,1,1)", raw);
        const std::vector<fs::path> paths{path};
        pf::SearchStream plain(
            paths, pf::DecodeOptions{.scloffs = false, .weights = false});
        pf::SearchStream cal(
            paths, pf::DecodeOptions{.scloffs = true, .weights = false});
        std::vector<float> got_p(8);
        std::vector<float> got_c(8);
        REQUIRE(plain.read_products(1, got_p) == 1U);
        REQUIRE(cal.read_products(1, got_c) == 1U);
        CHECK(got_p == std::vector<float>{1, 0, 1, 1, 0, 0, 1, 0});
        CHECK(got_c == std::vector<float>{11, 9, 11, 11, 9, 9, 11, 9});
    }

    // 2-bit NPOL=2 with both (NCHAN,NPOL,NSBLK/4) and (stride,NPOL,NSBLK).
    for (const auto* tdim : {"(8,2,2)", "(2,2,8)"}) {
        std::vector<std::byte> raw(32, std::byte{0});
        // Sample 0 pol 0: 0x1B (0,1,2,3), 0xE4 (3,2,1,0).
        // Sample 0 pol 1: 0x00 (0,0,0,0), 0xFF (3,3,3,3).
        raw[0]          = std::byte{0x1B};
        raw[1]          = std::byte{0xE4};
        raw[2]          = std::byte{0x00};
        raw[3]          = std::byte{0xFF};
        const auto path = dir / (std::string("d2_") + tdim + ".sf");
        write_depth(path, 2, 2, "AABB", 1.5, "B", tdim, raw);
        const std::vector<fs::path> paths{path};
        pf::SearchStream plain(
            paths, pf::DecodeOptions{.scloffs = false, .weights = false});
        pf::SearchStream cal(
            paths, pf::DecodeOptions{.scloffs = true, .weights = false});
        std::vector<float> got_p(16);
        std::vector<float> got_c(16);
        REQUIRE(plain.read_products(1, got_p) == 1U);
        REQUIRE(cal.read_products(1, got_c) == 1U);
        CHECK(got_p == std::vector<float>{-2.0F, -0.5F, 0.5F, 2.0F, 2.0F, 0.5F,
                                          -0.5F, -2.0F, -2.0F, -2.0F, -2.0F,
                                          -2.0F, 2.0F, 2.0F, 2.0F, 2.0F});
        CHECK(got_c == std::vector<float>{6.0F, 9.0F, 11.0F, 14.0F, 14.0F,
                                          11.0F, 9.0F, 6.0F, 6.0F, 6.0F, 6.0F,
                                          6.0F, 14.0F, 14.0F, 14.0F, 14.0F});
    }

    // 4-bit MSB-first, unsigned even with SIGNINT=1.
    {
        std::vector<std::byte> raw(32, std::byte{0});
        raw[0]          = std::byte{0x01};
        raw[1]          = std::byte{0x23};
        raw[2]          = std::byte{0x89};
        raw[3]          = std::byte{0xEF};
        const auto path = dir / "d4.sf";
        write_depth(path, 4, 1, "INTEN", 7.5, "B", "(4,1,8)", raw);
        const std::vector<fs::path> paths{path};
        pf::SearchStream plain(
            paths, pf::DecodeOptions{.scloffs = false, .weights = false});
        pf::SearchStream cal(
            paths, pf::DecodeOptions{.scloffs = true, .weights = false});
        std::vector<float> got_p(8);
        std::vector<float> got_c(8);
        REQUIRE(plain.read_products(1, got_p) == 1U);
        REQUIRE(cal.read_products(1, got_c) == 1U);
        CHECK(got_p == std::vector<float>{0, 1, 2, 3, 8, 9, 14, 15});
        CHECK(got_c == std::vector<float>{-5, -3, -1, 1, 11, 13, 23, 25});
    }

    // 16-bit: both FITS big-endian 'I' and raw little-endian 'B' (ZERO_OFF
    // ignored).
    {
        const std::array<std::int16_t, 8> vals{0,  1,    100,   1000,
                                               -1, -100, -1000, 32767};
        std::vector<std::byte> be_raw;
        std::vector<std::byte> le_raw(128, std::byte{0});
        for (int s = 0; s < 8; ++s) {
            for (int c = 0; c < 8; ++c) {
                const auto v = s == 0 ? vals[static_cast<std::size_t>(c)]
                                      : std::int16_t{0};
                append_be(be_raw, v);
                if (s == 0) {
                    const auto u =
                        static_cast<unsigned>(static_cast<std::uint16_t>(v));
                    le_raw[static_cast<std::size_t>(c) * 2U] =
                        std::byte{static_cast<unsigned char>(u & 0xFFU)};
                    le_raw[(static_cast<std::size_t>(c) * 2U) + 1U] = std::byte{
                        static_cast<unsigned char>((u >> 8U) & 0xFFU)};
                }
            }
        }
        const auto p_be = dir / "d16_be.sf";
        const auto p_le = dir / "d16_le.sf";
        write_depth(p_be, 16, 1, "INTEN", 100.0, "I", "(8,1,8)", be_raw);
        write_depth(p_le, 16, 1, "INTEN", 100.0, "B", "(16,1,8)", le_raw);
        for (const auto& path : {p_be, p_le}) {
            const std::vector<fs::path> paths{path};
            pf::SearchStream plain(
                paths, pf::DecodeOptions{.scloffs = false, .weights = false});
            pf::SearchStream cal(
                paths, pf::DecodeOptions{.scloffs = true, .weights = false});
            std::vector<float> got_p(8);
            std::vector<float> got_c(8);
            REQUIRE(plain.read_products(1, got_p) == 1U);
            REQUIRE(cal.read_products(1, got_c) == 1U);
            CHECK(got_p ==
                  std::vector<float>{0, 1, 100, 1000, -1, -100, -1000, 32767});
            CHECK(got_c ==
                  std::vector<float>{10, 12, 210, 2010, 8, -190, -1990, 65544});
        }
    }
}

TEST_CASE("fold_window works on lazy --cont multi-file streams",
          "[cutout][stream]") {
    const TempDir dir;
    const BurstFixture fixture;
    fixture.write(dir / "whole.sf", 0, fixture.nrows);
    fixture.write(dir / "a.sf", 0, 4);
    fixture.write(dir / "b.sf", 4, 4);
    fixture.write(dir / "c.sf", 8, 4);
    fixture.write(dir / "d.sf", 12, 4);
    const std::vector<fs::path> whole{dir / "whole.sf"};
    const std::vector<fs::path> split{dir / "a.sf", dir / "b.sf", dir / "c.sf",
                                      dir / "d.sf"};
    pf::SearchStream eager(whole, pf::DecodeOptions{.scloffs = true});
    const auto band = fixture_band(fixture, true);

    // Seek directly into file 2 while file 3 remains unopened.
    {
        pf::SearchStream lazy(split, pf::DecodeOptions{.scloffs = true}, {},
                              false, true);
        REQUIRE_FALSE(lazy.has_nsamples());
        const pf::ExtractWindow window{
            .first = 560, .nsamples = 128, .nbin = 64};
        CHECK(fold(eager, window, band) == fold(lazy, window, band));
    }

    // Seek to an exact file boundary (sample 256 = start of b.sf) and cross
    // into c.sf.
    {
        pf::SearchStream lazy(split, pf::DecodeOptions{.scloffs = true}, {},
                              false, true);
        const pf::ExtractWindow window{
            .first = 256, .nsamples = 320, .nbin = 64};
        CHECK(fold(eager, window, band) == fold(lazy, window, band));
    }

    // Window extending past the end of a lazy stream reports EOF cleanly.
    {
        pf::SearchStream lazy(split, pf::DecodeOptions{.scloffs = true}, {},
                              false, true);
        const pf::ExtractWindow oob{.first = 900, .nsamples = 256, .nbin = 64};
        CHECK_THROWS_AS(fold(lazy, oob, band), psrio::ValidationError);
    }
}

TEST_CASE("multi-band cutout stitches frequency sub-bands, STT_OFFS offsets, "
          "and gaps",
          "[cutout][multiband]") {
    const TempDir dir;
    const BurstFixture fixture;
    const double rate = 1.0 / BurstFixture::kTbin;
    const psrio::detail::Mjd base_start(59630, 3600, 0.5);
    const auto burst_mjd =
        base_start + (static_cast<double>(fixture.pulse) * BurstFixture::kTbin);

    // 1. Splitting 8 channels into 4 sub-bands (zero STT_OFFS shift, passed in
    // scrambled frequency order) matches the single 8-channel file bit-for-bit
    // both with -K and without -K.
    fixture.write(dir / "whole.sf", 0, fixture.nrows);
    fixture.write_subband(dir / "b0.sf", 0, fixture.nrows, 0, 2);
    fixture.write_subband(dir / "b1.sf", 0, fixture.nrows, 2, 2);
    fixture.write_subband(dir / "b2.sf", 0, fixture.nrows, 4, 2);
    fixture.write_subband(dir / "b3.sf", 0, fixture.nrows, 6, 2);

    const std::vector<fs::path> whole_paths{dir / "whole.sf"};
    pf::SearchStream whole(whole_paths, pf::DecodeOptions{.scloffs = true});
    const std::vector<fs::path> p0{dir / "b0.sf"};
    const std::vector<fs::path> p1{dir / "b1.sf"};
    const std::vector<fs::path> p2{dir / "b2.sf"};
    const std::vector<fs::path> p3{dir / "b3.sf"};
    pf::SearchStream s0(p0, pf::DecodeOptions{.scloffs = true});
    pf::SearchStream s1(p1, pf::DecodeOptions{.scloffs = true});
    pf::SearchStream s2(p2, pf::DecodeOptions{.scloffs = true});
    pf::SearchStream s3(p3, pf::DecodeOptions{.scloffs = true});
    // Pass bands in scrambled order to verify automatic frequency sorting.
    std::array<pf::SearchStream*, 4> scrambled{&s2, &s0, &s3, &s1};

    for (const bool dedisperse : {true, false}) {
        const auto single_band = fixture_band(fixture, dedisperse);
        const auto win =
            pf::centred_window(base_start, burst_mjd, BurstFixture::kObsFreq,
                               128, 32, single_band);
        const auto ref = fold(whole, win, single_band);

        const auto plan =
            pf::make_multiband_plan(scrambled, fixture.dm, dedisperse);
        REQUIRE(plan.gap_channels == 0U);
        REQUIRE(plan.band.frequencies.size() == 8U);
        CHECK(plan.band.centre_frequency ==
              Catch::Approx(BurstFixture::kObsFreq));
        CHECK(plan.band.bandwidth == Catch::Approx(BurstFixture::kObsBw));
        CHECK(plan.weights == std::vector<float>(8U, 1.0F));

        const auto win_start = pf::multiband_window_start_for_toa(
            plan, burst_mjd, BurstFixture::kObsFreq, 128);
        std::vector<float> got(ref.size());
        pf::fold_multiband_window(plan, win_start, 128, 32, got);
        CHECK(got == ref);
    }

    // 2. Non-zero fractional-sample per-band STT_OFFS shifts (as on Effelsberg
    // UBB) align every sub-band's burst into the exact centre bin nbin/2.
    fixture.write_subband(dir / "sh0.sf", 0, fixture.nrows, 0, 2, 0.0053);
    fixture.write_subband(dir / "sh1.sf", 0, fixture.nrows, 2, 2, -0.0032);
    fixture.write_subband(dir / "sh2.sf", 0, fixture.nrows, 4, 2, 0.0000);
    fixture.write_subband(dir / "sh3.sf", 0, fixture.nrows, 6, 2, 0.0117);
    const std::vector<fs::path> sp0{dir / "sh0.sf"};
    const std::vector<fs::path> sp1{dir / "sh1.sf"};
    const std::vector<fs::path> sp2{dir / "sh2.sf"};
    const std::vector<fs::path> sp3{dir / "sh3.sf"};
    pf::SearchStream ss0(sp0, pf::DecodeOptions{.scloffs = true});
    pf::SearchStream ss1(sp1, pf::DecodeOptions{.scloffs = true});
    pf::SearchStream ss2(sp2, pf::DecodeOptions{.scloffs = true});
    pf::SearchStream ss3(sp3, pf::DecodeOptions{.scloffs = true});
    std::array<pf::SearchStream*, 4> shifted{&ss3, &ss1, &ss0, &ss2};
    const auto sh_plan  = pf::make_multiband_plan(shifted, fixture.dm, true);
    const auto sh_start = pf::multiband_window_start_for_toa(
        sh_plan, burst_mjd, BurstFixture::kObsFreq, 128);
    constexpr std::uint32_t kNbin = 32;
    std::vector<float> sh_amps(std::size_t{4} * 8U * kNbin);
    pf::fold_multiband_window(sh_plan, sh_start, 128, kNbin, sh_amps);
    // Burst must peak at bin kNbin/2 (bin 16) in AA/BB of EVERY channel 0..7!
    for (std::size_t pol = 0; pol < 2U; ++pol) {
        for (std::size_t chan = 0; chan < 8U; ++chan) {
            const auto base    = ((pol * 8U) + chan) * kNbin;
            const auto peak_it = std::max_element(
                sh_amps.begin() + static_cast<std::ptrdiff_t>(base),
                sh_amps.begin() + static_cast<std::ptrdiff_t>(base + kNbin));
            const auto peak_bin = static_cast<std::size_t>(
                peak_it -
                (sh_amps.begin() + static_cast<std::ptrdiff_t>(base)));
            CHECK(peak_bin == kNbin / 2U);
        }
    }

    // 3. Missing middle sub-band fills gap channels with zero weight and
    // preserves uniform OBSFREQ/OBSBW/DAT_FREQ in write_fold_archive.
    std::array<pf::SearchStream*, 3> gapped{&s0, &s2, &s3};
    const auto gap_plan = pf::make_multiband_plan(gapped, fixture.dm, true);
    CHECK(gap_plan.gap_channels == 2U);
    CHECK(gap_plan.band.frequencies.size() == 8U);
    CHECK(gap_plan.weights == std::vector<float>{1, 1, 0, 0, 1, 1, 1, 1});
    const auto gap_start = pf::multiband_window_start_for_toa(
        gap_plan, burst_mjd, BurstFixture::kObsFreq, 128);
    std::vector<float> gap_amps(std::size_t{4} * 8U * kNbin);
    pf::fold_multiband_window(gap_plan, gap_start, 128, kNbin, gap_amps);
    // Gap channels (2, 3) are identically zero across all pols/bins.
    for (std::size_t pol = 0; pol < 4U; ++pol) {
        for (const std::size_t chan : {std::size_t{2}, std::size_t{3}}) {
            const auto base = ((pol * 8U) + chan) * kNbin;
            for (std::size_t bin = 0; bin < kNbin; ++bin) {
                CHECK(gap_amps[base + bin] == 0.0F);
            }
        }
    }
    const auto gap_ar = dir / "gapped.ar";
    pf::FoldArchiveSpec spec;
    spec.input_primary    = s0.file(0).table().primary;
    spec.input_subint     = s0.file(0).table().subint;
    const auto timing     = pf::window_timing_at(gap_start, 128, rate);
    spec.start            = timing.start;
    spec.period           = timing.period;
    spec.tsubint          = timing.tsubint;
    spec.offs_sub         = timing.offs_sub;
    spec.nbin             = kNbin;
    spec.nchan            = 8U;
    spec.npol             = 4U;
    spec.pol_type         = "AABBCRCI";
    spec.dm               = fixture.dm;
    spec.dedispersed      = true;
    spec.centre_frequency = gap_plan.band.centre_frequency;
    spec.bandwidth        = gap_plan.band.bandwidth;
    spec.frequencies      = gap_plan.band.frequencies;
    spec.weights          = gap_plan.weights;
    pf::write_fold_archive(gap_ar, spec, gap_amps);
    const psrio::detail::ReadFile gap_file(gap_ar);
    const pf::detail::Source gap_source(gap_file);
    const auto parsed = pf::detail::parse_search(gap_source, gap_ar.string());
    CHECK(parsed.primary.number("OBSFREQ") ==
          Catch::Approx(BurstFixture::kObsFreq));
    CHECK(parsed.primary.number("OBSBW") ==
          Catch::Approx(BurstFixture::kObsBw));
    CHECK(parsed.primary.integer("OBSNCHAN") == 8);

    // 4. Overlapping sub-bands are rejected.
    fixture.write_subband(dir / "overlap.sf", 0, fixture.nrows, 1, 2);
    const std::vector<fs::path> ov_paths{dir / "overlap.sf"};
    pf::SearchStream s_ov(ov_paths, pf::DecodeOptions{.scloffs = true});
    std::array<pf::SearchStream*, 2> overlapping{&s0, &s_ov};
    CHECK_THROWS_AS(pf::make_multiband_plan(overlapping, fixture.dm, true),
                    psrio::FormatError);
}
