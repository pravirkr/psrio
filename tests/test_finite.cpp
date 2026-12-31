// Infinity and NaN in headers. CMake builds this file twice: with the other
// tests, and on its own with -ffast-math, under which std::isfinite() is
// always true.

#include "psrio/detail/contiguity.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/detail/finite.hpp"
#include "psrio/digifil.hpp"
#include "psrio/formats/dada.hpp"
#include "psrio/formats/guppi/header.hpp"
#include "psrio/formats/memory.hpp"
#include "psrio/formats/presto/inf.hpp"
#include "psrio/formats/psrfits/table.hpp"
#include "psrio/formats/sigproc/header.hpp"
#include "psrio/formats/sigproc/reader.hpp"
#include "psrio/formats/sigproc/stream.hpp"
#include "psrio/header.hpp"
#include "psrio/timeseries.hpp"
#include "sigproc_bytes.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <array>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fmt/format.h>
#include <fstream>
#include <ios>
#include <string>
#include <string_view>
#include <unistd.h>
#include <vector>

using psrio::FormatError;
using psrio::ValidationError;
using psrio::detail::is_finite;
using psrio::detail::is_nan;

namespace {

/// Parsed at run time, so that the compiler cannot fold it.
double number(const std::string& text) {
    return std::strtod(text.c_str(), nullptr);
}

std::vector<std::byte> to_bytes(std::string_view text, std::size_t size) {
    std::vector<std::byte> out(size);
    std::memcpy(out.data(), text.data(), text.size());
    return out;
}

} // namespace

TEST_CASE("is_finite and is_nan look at the bits", "[finite]") {
    for (const auto* text : {"inf", "-inf", "nan", "-nan"}) {
        CHECK_FALSE(is_finite(number(text)));
        CHECK_FALSE(is_finite(static_cast<float>(number(text))));
    }
    for (const auto* text : {"0", "-0", "1.5", "-3e38", "1e-45"}) {
        CHECK(is_finite(number(text)));
        CHECK(is_finite(static_cast<float>(number(text))));
        CHECK_FALSE(is_nan(static_cast<float>(number(text))));
    }
    CHECK(is_finite(number("1.7976931348623157e308")));
    CHECK(is_nan(static_cast<float>(number("nan"))));
    CHECK(is_nan(static_cast<float>(number("-nan"))));
    CHECK_FALSE(is_nan(static_cast<float>(number("inf"))));
}

TEST_CASE("Headers with infinite or NaN values are rejected", "[finite]") {
    const std::string bad  = GENERATE("nan", "inf", "-inf");
    const std::string good = "1.0";

    SECTION("SIGPROC") {
        using psrio::formats::sigproc::FilterbankHeader;
        for (const std::string_view key :
             {"", "tsamp", "tstart", "fch1", "foff", "refdm", "fchannel"}) {
            CAPTURE(key);
            const auto value = [&](std::string_view name) {
                return number(name == key ? bad : good);
            };
            psrio::test::SigprocBytes bytes;
            bytes.string("HEADER_START");
            bytes.key_i32("nchans", 1);
            bytes.key_i32("nbits", 8);
            for (const auto* name :
                 {"tsamp", "tstart", "fch1", "foff", "refdm"}) {
                bytes.key_f64(name, value(name));
            }
            if (key == "fchannel") {
                bytes.string("FREQUENCY_START");
                bytes.key_f64("fchannel", number(bad));
                bytes.string("FREQUENCY_END");
            }
            bytes.string("HEADER_END");
            const auto header = FilterbankHeader::parse(bytes.out, "test");
            if (key.empty()) {
                CHECK_NOTHROW(header.validate());
                CHECK_NOTHROW(psrio::Header::from_sigproc(header, "test"));
            } else {
                CHECK_THROWS_AS(header.validate(), ValidationError);
                CHECK_THROWS_AS(psrio::Header::from_sigproc(header, "test"),
                                ValidationError);
            }
        }
    }
    SECTION("PRESTO") {
        for (const auto* key :
             {" Epoch of observation (MJD)", " Width of each time series bin",
              " Dispersion measure (cm-3 pc)",
              " Central freq of low channel (Mhz)",
              " Channel bandwidth (Mhz)"}) {
            CAPTURE(key);
            using psrio::formats::presto::parse_inf;
            CHECK_NOTHROW(parse_inf(fmt::format("{} = {}\n", key, good), "t"));
            CHECK_THROWS_AS(parse_inf(fmt::format("{} = {}\n", key, bad), "t"),
                            FormatError);
        }
    }
    SECTION("GUPPI") {
        for (const std::string_view key :
             {"", "OBSFREQ", "CHAN_BW", "TBIN", "STT_OFFS"}) {
            for (const auto* quote : {"", "'"}) {
                CAPTURE(key, quote);
                std::string text;
                const auto card = [&text](std::string_view record) {
                    text += fmt::format("{:<80}", record);
                };
                for (const auto* record :
                     {"OBSNCHAN= 4", "NPOL    = 1", "NBITS   = 8",
                      "BLOCSIZE= 128", "STT_IMJD= 60000"}) {
                    card(record);
                }
                for (const std::string_view name :
                     {"OBSFREQ", "CHAN_BW", "TBIN", "STT_OFFS"}) {
                    card(fmt::format("{:<8}= {}{}{}", name, quote,
                                     name == key ? bad : good, quote));
                }
                card("END");
                psrio::formats::guppi::GuppiHeader header;
                header.parse(to_bytes(text, text.size()));
                if (key.empty()) {
                    CHECK_NOTHROW(header.to_baseband_header());
                } else {
                    CHECK_THROWS_AS(header.to_baseband_header(), FormatError);
                }
            }
        }
    }
    SECTION("DADA") {
        const auto read = [](std::string_view key, const std::string& value) {
            const auto text =
                fmt::format("HEADER DADA\nHDR_SIZE 512\nNBIT 8\n"
                            "NPOL 1\nNDIM 1\n{}{} {}\n",
                            key == "TSAMP" ? "" : "TSAMP 1.0\n", key, value);
            psrio::formats::dada::DadaHeader header;
            header.parse(to_bytes(text, 512));
            return header.to_baseband_header();
        };
        for (const auto* key : {"TSAMP", "FREQ", "BW", "MJD_START"}) {
            CAPTURE(key);
            CHECK_NOTHROW(read(key, good));
            CHECK_THROWS_AS(read(key, bad), FormatError);
        }
    }
    SECTION("PSRFITS") {
        psrio::formats::psrfits::detail::Cards cards;
        cards.add("TBIN", bad);
        CHECK_THROWS_AS(cards.number("TBIN"), FormatError);
    }
    SECTION("time gaps between files") {
        using psrio::detail::require_sample_gap;
        using psrio::detail::require_split_mjd_gap;
        const double value = number(bad);
        CHECK_THROWS_AS(require_sample_gap(value, 1, 1.0, 1.0, "t"),
                        FormatError);
        CHECK_THROWS_AS(require_sample_gap(1.0, 1, value, 1.0, "t"),
                        FormatError);
        CHECK_THROWS_AS(require_sample_gap(1.0, 1, 1.0, value, "t"),
                        FormatError);
        CHECK_THROWS_AS(
            require_split_mjd_gap(1, value, 0.0, 1, 1.0, 1, 1.0, 0.0, "t"),
            FormatError);
        // Finite, but the gap and the file length are both infinite.
        const double huge = number("1e308");
        CHECK_THROWS_AS(
            require_split_mjd_gap(0, 0.0, 0.0, 100, huge, 0, huge, huge, "t"),
            FormatError);
    }
    SECTION("digifil options") {
        psrio::digifil::Config config;
        config.rescale_clip = number(bad);
        CHECK_THROWS_AS(config.validate(), ValidationError);
    }
}

TEST_CASE("An unknown pointing or period is not an error", "[finite]") {
    using psrio::formats::sigproc::FilterbankHeader;
    using psrio::formats::sigproc::FilterbankReader;
    using psrio::formats::sigproc::FilterbankStream;
    const std::string bad = GENERATE("nan", "inf", "-inf");
    const auto file       = [](const std::string& value, double tstart) {
        psrio::test::SigprocBytes bytes;
        bytes.string("HEADER_START");
        bytes.key_i32("nchans", 1);
        bytes.key_i32("nbits", 8);
        bytes.key_f64("tsamp", 1.0);
        bytes.key_f64("tstart", tstart);
        bytes.key_f64("fch1", 1400.0);
        bytes.key_f64("foff", -1.0);
        for (const auto* key :
             {"src_raj", "src_dej", "az_start", "za_start", "period"}) {
            bytes.key_f64(key, number(value));
        }
        bytes.string("HEADER_END");
        bytes.out.resize(bytes.out.size() + 8U);
        return bytes.out;
    };
    const auto raw = FilterbankHeader::parse(file(bad, 60000.0), "test");
    // The raw header keeps what the file says.
    REQUIRE(raw.src_raj.has_value());
    CHECK_FALSE(is_finite(*raw.src_raj));
    CHECK(raw.ra_string().empty());
    CHECK(raw.dec_string().empty());
    CHECK_FALSE(raw.ra_hours().has_value());
    CHECK_FALSE(raw.dec_degrees().has_value());

    const auto header = psrio::Header::from_sigproc(raw, "test");
    for (const double value : {header.raj, header.dej, header.az_start,
                               header.za_start, header.period}) {
        CHECK(is_finite(value));
        CHECK(value == 0.0);
    }
    CHECK(header.ra.empty());

    const auto dir = std::filesystem::temp_directory_path() /
                     fmt::format("psrio-unknown-{}", ::getpid());
    std::filesystem::create_directories(dir);
    const std::array<std::filesystem::path, 2> paths{dir / "a.fil",
                                                     dir / "b.fil"};
    for (std::size_t i = 0; i < paths.size(); ++i) {
        const auto bytes =
            file(bad, 60000.0 + (static_cast<double>(i) * 8.0 / 86400.0));
        std::ofstream out(paths[i], std::ios::binary);
        // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
        out.write(reinterpret_cast<const char*>(bytes.data()),
                  static_cast<std::streamsize>(bytes.size()));
    }
    const FilterbankReader reader(paths[0]);
    CHECK((is_finite(reader.raj()) && is_finite(reader.dej())));
    const FilterbankStream stream(paths);
    CHECK(stream.nsamples() == 16U);
    CHECK((is_finite(stream.raj()) && is_finite(stream.dej())));
    std::filesystem::rename(paths[0], dir / "a.tim");
    const psrio::TimeSeriesReader series(dir / "a.tim");
    CHECK((is_finite(series.raj()) && is_finite(series.dej())));
    std::filesystem::remove_all(dir);

    psrio::MemoryInfo info;
    info.nchans = 1;
    info.tsamp  = 1.0;
    info.raj    = number(bad);
    info.dej    = number(bad);
    const psrio::MemoryBlock block(info, std::vector<std::byte>(1));
    CHECK((is_finite(block.raj()) && is_finite(block.dej())));
}

TEST_CASE("A MemoryBlock needs a positive sample time", "[finite][memory]") {
    psrio::MemoryInfo info;
    info.nchans = 1;
    for (const auto* text : {"0", "-1", "nan", "inf"}) {
        CAPTURE(text);
        info.tsamp = number(text);
        CHECK_THROWS_AS(psrio::MemoryBlock(info, std::vector<std::byte>(1)),
                        ValidationError);
    }
    info.tsamp = 1.0;
    CHECK_NOTHROW(psrio::MemoryBlock(info, std::vector<std::byte>(1)));
}
