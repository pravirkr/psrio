#include "psrfits_bytes.hpp"
#include "psrio/block_source.hpp"
#include "psrio/common/types.hpp"
#include "psrio/detail/contiguity.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/formats/psrfits.hpp"
#include "psrio/formats/sigproc.hpp"
#include "psrio/open.hpp"

#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <fmt/format.h>
#include <fstream>
#include <iterator>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <thread>
#include <unistd.h>
#include <utility>
#include <vector>

using Catch::Matchers::ContainsSubstring;
using psrio::formats::psrfits::SearchStream;
using psrio::formats::sigproc::FilterbankHeader;
using psrio::formats::sigproc::FilterbankStream;
using psrio::formats::sigproc::FilterbankWriter;
using psrio::test::append_be;
using psrio::test::FitsFileBytes;

namespace {

class TempPath {
public:
    explicit TempPath(std::string_view name) {
        m_path = std::filesystem::temp_directory_path() /
                 ("psrio_stream_" + std::to_string(::getpid()) + "_" +
                  std::string(name));
        std::filesystem::remove(m_path);
    }
    ~TempPath() { std::filesystem::remove(m_path); }
    TempPath(const TempPath&)            = delete;
    TempPath& operator=(const TempPath&) = delete;
    TempPath(TempPath&&)                 = delete;
    TempPath& operator=(TempPath&&)      = delete;
    [[nodiscard]] const std::filesystem::path& path() const { return m_path; }

private:
    std::filesystem::path m_path;
};

FilterbankHeader fil_header(double tstart, std::string source = "stream") {
    FilterbankHeader header;
    header.nchans      = 2;
    header.nifs        = 1;
    header.nbits       = 8;
    header.tsamp       = 1.0;
    header.tstart      = tstart;
    header.fch1        = 1400.0;
    header.foff        = -1.0;
    header.source_name = std::move(source);
    return header;
}

void write_fil(const std::filesystem::path& path,
               double tstart,
               std::span<const std::uint8_t> samples,
               std::string source             = "stream",
               std::optional<std::string> raw = std::nullopt) {
    auto header        = fil_header(tstart, std::move(source));
    header.rawdatafile = std::move(raw);
    FilterbankWriter writer(path, header);
    std::vector<std::byte> bytes(samples.size());
    for (std::size_t i = 0; i < samples.size(); ++i) {
        bytes[i] = static_cast<std::byte>(samples[i]);
    }
    writer.write_block(samples.size() / 2U, bytes);
    writer.close();
}

double mjd_after(double tstart, std::uint64_t samples, double tsamp) {
    return tstart + (static_cast<double>(samples) * tsamp / 86400.0);
}

void write_search(const std::filesystem::path& path,
                  double stt_offs,
                  std::optional<std::int64_t> nsuboffs,
                  std::string_view source,
                  std::span<const std::uint8_t> data) {
    FitsFileBytes file;
    file.begin_hdu();
    file.key("SIMPLE", "T");
    file.key("BITPIX", "8");
    file.key("NAXIS", "0");
    file.key("EXTEND", "T");
    file.key("FITSTYPE", "'PSRFITS'");
    file.key("OBS_MODE", "'SEARCH'");
    file.key("TELESCOP", "'Parkes'");
    file.key("SRC_NAME", std::string("'") + std::string(source) + "'");
    file.key("STT_IMJD", "50000");
    file.key("STT_SMJD", "0");
    file.key("STT_OFFS", std::to_string(stt_offs));
    file.key("CHAN_DM", "12.5");
    file.key("IBEAM", "1");
    file.end_header();

    file.begin_hdu();
    file.key("XTENSION", "'BINTABLE'");
    file.key("BITPIX", "8");
    file.key("NAXIS", "2");
    file.key("NAXIS1", "60");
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
    file.key("TFORM3", "'2D'");
    file.key("TTYPE4", "'DAT_WTS'");
    file.key("TFORM4", "'2E'");
    file.key("TTYPE5", "'DAT_OFFS'");
    file.key("TFORM5", "'2E'");
    file.key("TTYPE6", "'DAT_SCL'");
    file.key("TFORM6", "'2E'");
    file.key("TTYPE7", "'DATA'");
    file.key("TFORM7", "'4B'");
    file.key("NPOL", "1");
    file.key("NCHAN", "2");
    file.key("NBITS", "8");
    file.key("NSBLK", "2");
    file.key("TBIN", "1.0");
    file.key("POL_TYPE", "'INTEN'");
    file.key("ZERO_OFF", "0.0");
    file.key("SIGNINT", "0");
    if (nsuboffs.has_value()) {
        file.key("NSUBOFFS", std::to_string(*nsuboffs));
    }
    file.end_header();

    std::vector<std::byte> row;
    append_be(row, 2.0);
    append_be(row, 1.0);
    append_be(row, 1400.0);
    append_be(row, 1399.0);
    append_be(row, 1.0F);
    append_be(row, 1.0F);
    append_be(row, 0.0F);
    append_be(row, 0.0F);
    append_be(row, 1.0F);
    append_be(row, 1.0F);
    for (const auto value : data) {
        append_be(row, value);
    }
    REQUIRE(row.size() == 60U);
    REQUIRE(data.size() == 4U);
    file.raw(row);
    file.pad_data();
    file.write(path);
}

} // namespace

TEST_CASE("FilterbankStream joins contiguous SIGPROC files",
          "[sigproc][stream]") {
    static_assert(psrio::concepts::BlockReader<FilterbankStream>);

    const TempPath first("a.fil");
    const TempPath second("b.fil");
    constexpr std::array<std::uint8_t, 4> kLeft  = {1, 2, 3, 4};
    constexpr std::array<std::uint8_t, 4> kRight = {5, 6, 7, 8};
    write_fil(first.path(), 50000.0, kLeft);
    write_fil(second.path(), mjd_after(50000.0, 2, 1.0), kRight, "stream",
              "raw.dat");

    const std::array<std::filesystem::path, 2> paths = {first.path(),
                                                        second.path()};
    FilterbankStream stream(paths);
    CHECK(stream.nsamples() == 4U);
    CHECK(stream.header().nsamples() == 4U);
    CHECK(stream.tstart() == 50000.0);
    CHECK(stream.source_name() == "stream");

    std::vector<std::uint8_t> got(6);
    CHECK(stream.read_samples(3, std::span<std::uint8_t>(got)) == 3U);
    CHECK(got == std::vector<std::uint8_t>{1, 2, 3, 4, 5, 6});
    CHECK(stream.tell() == 3U);

    stream.seek(2);
    stream.set_fswap(true);
    std::vector<std::uint8_t> swapped(4);
    CHECK(stream.read_samples(2, std::span<std::uint8_t>(swapped)) == 2U);
    CHECK(swapped == std::vector<std::uint8_t>{6, 5, 8, 7});

    stream.seek(1);
    stream.set_fswap(false);
    std::vector<std::byte> raw(6);
    CHECK(stream.read_bytes(6, raw) == 6U);
    CHECK(raw[0] == std::byte{3});
    CHECK(raw[1] == std::byte{4});
    CHECK(raw[2] == std::byte{5});
    CHECK(raw[4] == std::byte{7});

    psrio::BlockSource block =
        psrio::open_block_source(std::span<const std::filesystem::path>(paths));
    CHECK(block.nsamples() == 4U);
    std::vector<float> floats(2);
    block.seek(3);
    CHECK(block.read_samples(1, std::span<float>(floats)) == 1U);
    CHECK(floats[0] == 7.0F);
    CHECK(floats[1] == 8.0F);

    stream.rewind();
    CHECK(stream.read_samples<std::uint8_t>(2) ==
          std::vector<std::uint8_t>{1, 2, 3, 4});
}

TEST_CASE("FilterbankStream rejects a gap or a different header",
          "[sigproc][stream]") {
    const TempPath first("a.fil");
    const TempPath second("b.fil");
    constexpr std::array<std::uint8_t, 4> kSamples = {1, 2, 3, 4};
    write_fil(first.path(), 50000.0, kSamples);
    write_fil(second.path(), mjd_after(50000.0, 3, 1.0), kSamples);
    const std::array<std::filesystem::path, 2> gapped = {first.path(),
                                                         second.path()};
    CHECK_THROWS_WITH(FilterbankStream(gapped),
                      ContainsSubstring("not contiguous"));

    write_fil(second.path(), mjd_after(50000.0, 2, 1.0), kSamples, "other");
    const std::array<std::filesystem::path, 2> renamed = {first.path(),
                                                          second.path()};
    CHECK_THROWS_WITH(FilterbankStream(renamed),
                      ContainsSubstring("source_name"));

    write_fil(second.path(), mjd_after(50000.0, 2, 1.0), kSamples);
    const std::array<std::filesystem::path, 2> reversed = {second.path(),
                                                           first.path()};
    FilterbankStream sorted(reversed);
    CHECK(sorted.reordered());
    CHECK(sorted.nsamples() == 4U);
    CHECK(sorted.tstart() == 50000.0);

    const std::array<std::filesystem::path, 2> duplicate = {first.path(),
                                                            first.path()};
    CHECK_THROWS_WITH(FilterbankStream(duplicate),
                      ContainsSubstring("duplicate"));
}

TEST_CASE("SearchStream reads across the file boundary", "[psrfits][stream]") {
    static_assert(psrio::concepts::BlockReader<SearchStream>);

    const TempPath first("a.sf");
    const TempPath second("b.sf");
    constexpr std::array<std::uint8_t, 4> kLeft  = {10, 20, 30, 40};
    constexpr std::array<std::uint8_t, 4> kRight = {50, 60, 70, 80};
    write_search(first.path(), 0.0, 0, "Join", kLeft);
    write_search(second.path(), 2.0, 1, "Join", kRight);
    const std::array<std::filesystem::path, 2> paths = {first.path(),
                                                        second.path()};

    SearchStream stream(paths);
    std::vector<float> got(6);
    REQUIRE(stream.read_samples(3, std::span<float>(got)) == 3U);
    CHECK(got == std::vector<float>{10.0F, 20.0F, 30.0F, 40.0F, 50.0F, 60.0F});

    stream.seek(2);
    stream.set_fswap(true);
    std::vector<float> swapped(4);
    REQUIRE(stream.read_samples(2, std::span<float>(swapped)) == 2U);
    CHECK(swapped == std::vector<float>{60.0F, 50.0F, 80.0F, 70.0F});

    const psrio::BlockSource block =
        psrio::open_block_source(std::span<const std::filesystem::path>(paths));
    CHECK(block.nsamples() == 4U);

    stream.rewind();
    stream.set_fswap(false);
    CHECK(stream.read_samples<float>(2) ==
          std::vector<float>{10.0F, 20.0F, 30.0F, 40.0F});
}

TEST_CASE("SearchStream reads raw samples across the file boundary",
          "[psrfits][stream][raw]") {
    using psrio::formats::psrfits::decode_raw;
    using psrio::formats::psrfits::RawCalibration;
    const TempPath first("raw_a.sf");
    const TempPath second("raw_b.sf");
    constexpr std::array<std::uint8_t, 4> kLeft  = {10, 20, 30, 40};
    constexpr std::array<std::uint8_t, 4> kRight = {50, 60, 70, 80};
    write_search(first.path(), 0.0, 0, "Join", kLeft);
    write_search(second.path(), 2.0, 1, "Join", kRight);
    const std::array<std::filesystem::path, 2> paths = {first.path(),
                                                        second.path()};

    SearchStream stream(paths);
    REQUIRE(stream.raw_supported());
    const auto layout = stream.raw_layout();
    CHECK(layout.sample_bytes == 2U);
    CHECK_FALSE(layout.sum);
    stream.seek(1);
    RawCalibration cal;
    std::vector<std::byte> raw(6);
    REQUIRE(stream.read_raw(3, raw, cal) == 3U);
    CHECK(raw == std::vector<std::byte>{std::byte{30}, std::byte{40},
                                        std::byte{50}, std::byte{60},
                                        std::byte{70}, std::byte{80}});
    // One segment per file row: sample 1 of the first file, then the second.
    REQUIRE(cal.segments.size() == 2U);
    CHECK(cal.segments[1].first == 1U);
    CHECK(cal.segments[1].count == 2U);
    std::vector<float> got(6);
    decode_raw(layout, raw, cal, got);
    SearchStream reference(paths);
    reference.seek(1);
    CHECK(got == reference.read_samples<float>(3));
    // Read again without clearing cal: cal is replaced, and at EOF it is empty.
    CHECK(stream.read_raw(1, raw, cal) == 0U);
    CHECK(cal.segments.empty());

    // BlockSource::target unwraps SearchStream cleanly for callers.
    psrio::BlockSource wrapped{SearchStream(paths)};
    auto* unwrapped = wrapped.target<SearchStream>();
    REQUIRE(unwrapped != nullptr);
    CHECK(unwrapped->raw_supported());
    CHECK(unwrapped->raw_layout() == layout);
}

TEST_CASE("SearchStream raw reads handle lazy mode and mismatched layouts",
          "[psrfits][stream][raw]") {
    using psrio::formats::psrfits::decode_raw;
    using psrio::formats::psrfits::DecodeOptions;
    using psrio::formats::psrfits::RawCalibration;

    const auto write_custom =
        [](const std::filesystem::path& path, double stt_offs,
           std::int64_t nsuboffs, double zero_off, int signint, int nbits,
           std::string_view tdim, std::span<const std::uint8_t> data) {
            constexpr int kNchan = 4;
            constexpr int kNsblk = 2;
            const std::size_t data_bytes =
                (static_cast<std::size_t>(kNchan * kNsblk) *
                 static_cast<std::size_t>(nbits)) /
                8U;
            REQUIRE(data.size() == data_bytes);
            FitsFileBytes file;
            file.begin_hdu();
            file.key("SIMPLE", "T");
            file.key("BITPIX", "8");
            file.key("NAXIS", "0");
            file.key("EXTEND", "T");
            file.key("FITSTYPE", "'PSRFITS'");
            file.key("OBS_MODE", "'SEARCH'");
            file.key("TELESCOP", "'Parkes'");
            file.key("SRC_NAME", "'RawStream'");
            file.key("STT_IMJD", "50000");
            file.key("STT_SMJD", "0");
            file.key("STT_OFFS", std::to_string(stt_offs));
            file.key("IBEAM", "1");
            file.end_header();

            std::vector<std::byte> row;
            append_be(row, 2.0);
            append_be(row, 1.0);
            for (int c = 0; c < kNchan; ++c) {
                append_be(row, 1400.0 - static_cast<double>(c));
            }
            for (int c = 0; c < kNchan; ++c) {
                append_be(row, 1.0F);
            }
            for (int c = 0; c < kNchan; ++c) {
                append_be(row, 0.0F);
            }
            for (int c = 0; c < kNchan; ++c) {
                append_be(row, 1.0F);
            }
            for (const auto b : data) {
                append_be(row, b);
            }

            file.begin_hdu();
            file.key("XTENSION", "'BINTABLE'");
            file.key("BITPIX", "8");
            file.key("NAXIS", "2");
            file.key("NAXIS1", std::to_string(row.size()));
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
            file.key("TFORM3", "'4D'");
            file.key("TTYPE4", "'DAT_WTS'");
            file.key("TFORM4", "'4E'");
            file.key("TTYPE5", "'DAT_OFFS'");
            file.key("TFORM5", "'4E'");
            file.key("TTYPE6", "'DAT_SCL'");
            file.key("TFORM6", "'4E'");
            file.key("TTYPE7", "'DATA'");
            file.key("TFORM7", std::to_string(data_bytes) + "B");
            if (!tdim.empty()) {
                file.key("TDIM7", tdim);
            }
            file.key("NPOL", "1");
            file.key("NCHAN", "4");
            file.key("NBITS", std::to_string(nbits));
            file.key("NSBLK", "2");
            file.key("TBIN", "1.0");
            file.key("POL_TYPE", "'INTEN'");
            file.key("ZERO_OFF", std::to_string(zero_off));
            file.key("SIGNINT", std::to_string(signint));
            file.key("NSUBOFFS", std::to_string(nsuboffs));
            file.end_header();
            file.raw(row);
            file.pad_data();
            file.write(path);
        };

    constexpr std::array<std::uint8_t, 8> kA = {10, 20, 30, 40, 50, 60, 70, 80};
    constexpr std::array<std::uint8_t, 8> kB = {11, 21, 31, 41, 51, 61, 71, 81};

    SECTION("lazy multi-file stream reads raw across boundary") {
        const TempPath first("raw_lazy_a.sf");
        const TempPath second("raw_lazy_b.sf");
        write_custom(first.path(), 0.0, 0, 2.0, 0, 8, "'(4,1,2)'", kA);
        write_custom(second.path(), 2.0, 1, 2.0, 0, 8, "'(4,1,2)'", kB);
        const std::array<std::filesystem::path, 2> paths = {first.path(),
                                                            second.path()};

        SearchStream stream(paths, DecodeOptions{}, {}, false, true);
        REQUIRE(stream.raw_supported());
        const auto layout = stream.raw_layout();
        std::vector<std::byte> raw(16);
        RawCalibration cal;
        REQUIRE(stream.read_raw(4, raw, cal) == 4U);
        REQUIRE(cal.segments.size() == 2U);
        std::vector<float> got(16);
        decode_raw(layout, raw, cal, got);
        SearchStream ref(paths);
        CHECK(got == ref.read_samples<float>(4));
    }

    SECTION("eager stream reports raw_supported false on ZERO_OFF or TDIM "
            "mismatch") {
        const TempPath first("raw_mm_a.sf");
        const TempPath diff_zero("raw_mm_zero.sf");
        const TempPath diff_tdim("raw_mm_tdim.sf");
        write_custom(first.path(), 0.0, 0, 0.0, 0, 8, "'(4,1,2)'", kA);
        write_custom(diff_zero.path(), 2.0, 1, 5.0, 0, 8, "'(4,1,2)'", kB);
        write_custom(diff_tdim.path(), 2.0, 1, 0.0, 0, 8, "'(2,1,4)'", kB);

        for (const auto& second_path : {diff_zero.path(), diff_tdim.path()}) {
            const std::array<std::filesystem::path, 2> paths = {first.path(),
                                                                second_path};
            SearchStream stream(paths);
            CHECK_FALSE(stream.raw_supported());
            std::vector<std::byte> raw(16);
            RawCalibration cal;
            CHECK_THROWS_AS(stream.read_raw(4, raw, cal), psrio::FormatError);
            // Even after seeking directly into file 1, read_raw still refuses.
            stream.seek(2);
            CHECK_THROWS_AS(stream.read_raw(2, raw, cal), psrio::FormatError);
            // Host decoded fallback still works cleanly.
            stream.rewind();
            CHECK(stream.read_samples<float>(4).size() == 16U);
        }
    }

    SECTION(
        "lazy stream throws FormatError on mismatch and rolls back cleanly") {
        const TempPath first("raw_lazy_mm_a.sf");
        const TempPath diff_tdim("raw_lazy_mm_tdim.sf");
        write_custom(first.path(), 0.0, 0, 0.0, 0, 8, "'(4,1,2)'", kA);
        write_custom(diff_tdim.path(), 2.0, 1, 0.0, 0, 8, "'(2,1,4)'", kB);
        const std::array<std::filesystem::path, 2> paths = {first.path(),
                                                            diff_tdim.path()};

        SearchStream stream(paths, DecodeOptions{}, {}, false, true);
        REQUIRE(stream.raw_supported());
        stream.seek(1);
        std::vector<std::byte> raw(12);
        RawCalibration cal;
        CHECK_THROWS_AS(stream.read_raw(3, raw, cal), psrio::FormatError);
        CHECK(cal.segments.empty());
        CHECK(stream.tell() == 1U);
        // The mismatch latches, as on an eager stream.
        CHECK_FALSE(stream.raw_supported());
        CHECK_THROWS_AS(stream.read_raw(0, raw, cal), psrio::FormatError);
        // Fallback read_samples after rolled-back lazy error matches reference.
        SearchStream ref(paths);
        ref.seek(1);
        CHECK(stream.read_samples<float>(3) == ref.read_samples<float>(3));
    }

    SECTION(
        "packed 1, 2, and 4-bit streams read raw across files and mid-row") {
        const auto write_packed =
            [](const std::filesystem::path& path, double offs_s, int nsuboffs,
               int nbits, int npol, int nchan, int nsblk, double zero_off,
               std::string_view tdim, std::span<const std::uint8_t> data) {
                FitsFileBytes file;
                file.begin_hdu();
                file.key("SIMPLE", "T");
                file.key("BITPIX", "8");
                file.key("NAXIS", "0");
                file.key("EXTEND", "T");
                file.key("FITSTYPE", "'PSRFITS'");
                file.key("OBS_MODE", "'SEARCH'");
                file.key("TELESCOP", "'Parkes'");
                file.key("SRC_NAME", "'PackedRaw'");
                file.key("STT_IMJD", "50000");
                file.key("STT_SMJD", "0");
                file.key("STT_OFFS", std::to_string(offs_s));
                file.end_header();

                std::vector<std::byte> row;
                append_be(row, static_cast<double>(nsblk));
                append_be(row, 0.5 * static_cast<double>(nsblk));
                for (int c = 0; c < nchan; ++c) {
                    append_be(row, 1400.0 - static_cast<double>(c));
                }
                for (int c = 0; c < nchan; ++c) {
                    append_be(row, c % 3 == 0 ? 0.5F : 1.0F);
                }
                for (int i = 0; i < npol * nchan; ++i) {
                    append_be(row, 0.25F * static_cast<float>(i % 4));
                }
                for (int i = 0; i < npol * nchan; ++i) {
                    append_be(row, 1.0F + (0.125F * static_cast<float>(i % 5)));
                }
                for (const auto b : data) {
                    append_be(row, b);
                }

                file.begin_hdu();
                file.key("XTENSION", "'BINTABLE'");
                file.key("BITPIX", "8");
                file.key("NAXIS", "2");
                file.key("NAXIS1", std::to_string(row.size()));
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
                file.key("TFORM3", std::to_string(nchan) + "D");
                file.key("TTYPE4", "'DAT_WTS'");
                file.key("TFORM4", std::to_string(nchan) + "E");
                file.key("TTYPE5", "'DAT_OFFS'");
                file.key("TFORM5", std::to_string(npol * nchan) + "E");
                file.key("TTYPE6", "'DAT_SCL'");
                file.key("TFORM6", std::to_string(npol * nchan) + "E");
                file.key("TTYPE7", "'DATA'");
                file.key("TFORM7", std::to_string(data.size()) + "B");
                file.key("TDIM7", tdim);
                file.key("NPOL", std::to_string(npol));
                file.key("NCHAN", std::to_string(nchan));
                file.key("NBITS", std::to_string(nbits));
                file.key("NSBLK", std::to_string(nsblk));
                file.key("TBIN", "1.0");
                file.key("POL_TYPE", npol == 2 ? "'AABB'" : "'INTEN'");
                file.key("ZERO_OFF", std::to_string(zero_off));
                file.key("SIGNINT", "0");
                file.key("NSUBOFFS", std::to_string(nsuboffs));
                file.end_header();
                file.raw(row);
                file.pad_data();
                file.write(path);
            };

        struct StreamCase {
            int nbits;
            int npol;
            bool grouped_tdim;
            bool calibrated;
            double zero_off;
        };
        const std::array<StreamCase, 7> cases{{
            {.nbits        = 1,
             .npol         = 1,
             .grouped_tdim = false,
             .calibrated   = true,
             .zero_off     = 0.5},
            {.nbits        = 1,
             .npol         = 2,
             .grouped_tdim = false,
             .calibrated   = false,
             .zero_off     = 0.5},
            {.nbits        = 2,
             .npol         = 1,
             .grouped_tdim = true,
             .calibrated   = true,
             .zero_off     = 1.5},
            {.nbits        = 2,
             .npol         = 2,
             .grouped_tdim = false,
             .calibrated   = true,
             .zero_off     = 1.5},
            {.nbits        = 2,
             .npol         = 2,
             .grouped_tdim = true,
             .calibrated   = true,
             .zero_off     = 1.5},
            {.nbits        = 4,
             .npol         = 1,
             .grouped_tdim = false,
             .calibrated   = true,
             .zero_off     = 7.5},
            {.nbits        = 4,
             .npol         = 2,
             .grouped_tdim = false,
             .calibrated   = false,
             .zero_off     = 7.5},
        }};

        for (const auto& tc : cases) {
            CAPTURE(tc.nbits, tc.npol, tc.grouped_tdim, tc.calibrated);
            constexpr int kNchan = 8;
            constexpr int kNsblk = 8;
            const int spb        = 8 / tc.nbits;
            const int chan_bytes = kNchan / spb;
            const auto row_bytes = static_cast<std::size_t>(kNsblk) *
                                   static_cast<std::size_t>(tc.npol) *
                                   static_cast<std::size_t>(chan_bytes);
            const std::string tdim =
                tc.grouped_tdim ? ("'(" + std::to_string(kNchan) + "," +
                                   std::to_string(tc.npol) + "," +
                                   std::to_string(kNsblk / spb) + ")'")
                                : ("'(" + std::to_string(chan_bytes) + "," +
                                   std::to_string(tc.npol) + "," +
                                   std::to_string(kNsblk) + ")'");

            std::vector<std::uint8_t> data_a(row_bytes);
            std::vector<std::uint8_t> data_b(row_bytes);
            for (std::size_t i = 0; i < row_bytes; ++i) {
                data_a[i] =
                    static_cast<std::uint8_t>(((i * 37U) + 11U) & 0xFFU);
                data_b[i] =
                    static_cast<std::uint8_t>(((i * 53U) + 29U) & 0xFFU);
            }

            const TempPath first("raw_packed_stream_a.sf");
            const TempPath second("raw_packed_stream_b.sf");
            write_packed(first.path(), 0.0, 0, tc.nbits, tc.npol, kNchan,
                         kNsblk, tc.zero_off, tdim, data_a);
            write_packed(second.path(), static_cast<double>(kNsblk), 1,
                         tc.nbits, tc.npol, kNchan, kNsblk, tc.zero_off, tdim,
                         data_b);
            const std::array<std::filesystem::path, 2> paths = {first.path(),
                                                                second.path()};

            const DecodeOptions opts{.scloffs = tc.calibrated,
                                     .weights = tc.calibrated};
            SearchStream ref(paths, opts);
            ref.seek(3);
            const auto expected = ref.read_samples<float>(10);

            for (const bool lazy : {false, true}) {
                SearchStream stream(paths, opts, {}, !lazy, lazy);
                REQUIRE(stream.raw_supported());
                const auto layout = stream.raw_layout();
                const auto expected_stride =
                    static_cast<std::uint64_t>(tc.npol) *
                    static_cast<std::uint64_t>(chan_bytes);
                CHECK(layout.sample_bytes == expected_stride);
                stream.seek(3);
                std::vector<std::byte> raw(
                    static_cast<std::size_t>(10U * layout.sample_bytes));
                RawCalibration cal;
                REQUIRE(stream.read_raw(10, raw, cal) == 10U);
                REQUIRE(cal.segments.size() == 2U);
                CHECK(cal.segments[0].count == 5U);
                CHECK(cal.segments[1].count == 5U);
                std::vector<float> got(std::size_t{10} * kNchan);
                decode_raw(layout, raw, cal, got);
                CHECK(got == expected);
            }
        }

        // Packed channel-major TDIM is rejected, including zero count.
        const std::vector<std::uint8_t> chan_major(8, 0x5AU);
        const TempPath bad_file("raw_packed_chan_major.sf");
        write_packed(bad_file.path(), 0.0, 0, 4, 1, 8, 2, 7.5, "'(2,1,4)'",
                     chan_major);
        const std::array<std::filesystem::path, 1> bad_paths = {
            bad_file.path()};
        SearchStream bad_stream(bad_paths);
        CHECK_FALSE(bad_stream.raw_supported());
        std::vector<std::byte> raw(64);
        RawCalibration cal;
        CHECK_THROWS_AS(bad_stream.read_raw(0, raw, cal),
                        psrio::ValidationError);
        CHECK_THROWS_AS(bad_stream.read_raw(1, raw, cal),
                        psrio::ValidationError);
        CHECK(bad_stream.read_samples<float>(2).size() == 16U);

        // 4-bit ZERO_OFF mismatch disables read_raw; 2-bit ignores ZERO_OFF.
        std::vector<std::uint8_t> z4_a(32, 0x3AU);
        std::vector<std::uint8_t> z4_b(32, 0x4BU);
        const TempPath f4a("raw_4bit_zero_a.sf");
        const TempPath f4b("raw_4bit_zero_b.sf");
        write_packed(f4a.path(), 0.0, 0, 4, 1, 8, 8, 7.5, "'(4,1,8)'", z4_a);
        write_packed(f4b.path(), 8.0, 1, 4, 1, 8, 8, 6.5, "'(4,1,8)'", z4_b);
        const std::array<std::filesystem::path, 2> z4_paths = {f4a.path(),
                                                               f4b.path()};
        SearchStream z4_stream(z4_paths);
        CHECK_FALSE(z4_stream.raw_supported());
        CHECK_THROWS_AS(z4_stream.read_raw(16, raw, cal), psrio::FormatError);

        std::vector<std::uint8_t> z2_a(16, 0x1BU);
        std::vector<std::uint8_t> z2_b(16, 0xE4U);
        const TempPath f2a("raw_2bit_zero_a.sf");
        const TempPath f2b("raw_2bit_zero_b.sf");
        write_packed(f2a.path(), 0.0, 0, 2, 1, 8, 8, 1.5, "'(2,1,8)'", z2_a);
        write_packed(f2b.path(), 8.0, 1, 2, 1, 8, 8, 3.0, "'(2,1,8)'", z2_b);
        const std::array<std::filesystem::path, 2> z2_paths = {f2a.path(),
                                                               f2b.path()};
        SearchStream z2_stream(z2_paths);
        REQUIRE(z2_stream.raw_supported());
        CHECK(z2_stream.raw_layout().zero == 0.0F);
    }

    SECTION("SearchStream handles non-NSBLK chunks without losing read-ahead") {
        const TempPath first("raw_chunk_a.sf");
        const TempPath second("raw_chunk_b.sf");
        write_custom(first.path(), 0.0, 0, 1.0, 0, 8, "'(4,1,2)'", kA);
        write_custom(second.path(), 2.0, 1, 1.0, 0, 8, "'(4,1,2)'", kB);
        const std::array<std::filesystem::path, 2> paths = {first.path(),
                                                            second.path()};
        SearchStream ref(paths);
        const auto expected = ref.read_samples<float>(4);

        SearchStream stream(paths);
        std::vector<float> got;
        while (got.size() < expected.size()) {
            const auto part = stream.read_samples<float>(1);
            REQUIRE(part.size() == 4U);
            got.insert(got.end(), part.begin(), part.end());
        }
        CHECK(got == expected);
    }
}

TEST_CASE("SearchStream rejects a gap, a header change, and a bad NSUBOFFS",
          "[psrfits][stream]") {
    const TempPath first("a.sf");
    const TempPath second("b.sf");
    constexpr std::array<std::uint8_t, 4> kData = {1, 2, 3, 4};
    write_search(first.path(), 0.0, 0, "Join", kData);
    write_search(second.path(), 3.0, 1, "Join", kData);
    const std::array<std::filesystem::path, 2> gapped = {first.path(),
                                                         second.path()};
    CHECK_THROWS_WITH(SearchStream(gapped),
                      ContainsSubstring("not contiguous"));

    write_search(second.path(), 2.0, 5, "Join", kData);
    const std::array<std::filesystem::path, 2> shifted = {first.path(),
                                                          second.path()};
    CHECK_THROWS_WITH(SearchStream(shifted), ContainsSubstring("NSUBOFFS"));

    write_search(second.path(), 2.0, std::nullopt, "Join", kData);
    const std::array<std::filesystem::path, 2> partial = {first.path(),
                                                          second.path()};
    CHECK_THROWS_WITH(SearchStream(partial), ContainsSubstring("NSUBOFFS"));

    write_search(first.path(), 0.0, std::nullopt, "Join", kData);
    write_search(second.path(), 2.0, std::nullopt, "Other", kData);
    const std::array<std::filesystem::path, 2> renamed = {first.path(),
                                                          second.path()};
    CHECK_THROWS_WITH(SearchStream(renamed),
                      ContainsSubstring("observing setup"));

    write_search(second.path(), 2.0, std::nullopt, "Join", kData);
    SearchStream open{std::span<const std::filesystem::path>(renamed)};
    CHECK(open.nsamples() == 4U);
}

TEST_CASE("SearchStream sorts unpadded files by start time and closes idle FDs",
          "[psrfits][stream]") {
    constexpr std::size_t kFiles = 24;
    std::deque<TempPath> temps;
    std::vector<std::filesystem::path> paths;
    paths.reserve(kFiles);
    for (std::size_t i = 0; i < kFiles; ++i) {
        temps.emplace_back("chunk_" + std::to_string(i + 1U) + ".sf");
        const auto base = static_cast<std::uint8_t>((i * 4U) % 200U);
        const std::array<std::uint8_t, 4> data{
            base, static_cast<std::uint8_t>(base + 1U),
            static_cast<std::uint8_t>(base + 2U),
            static_cast<std::uint8_t>(base + 3U)};
        write_search(temps.back().path(), static_cast<double>(i) * 2.0,
                     static_cast<std::int64_t>(i), "SortTest", data);
        paths.push_back(temps.back().path());
    }
    // Deliberately pass paths in lexicographical order (chunk_1, chunk_10,
    // ...).
    std::ranges::sort(paths, [](const auto& a, const auto& b) {
        return a.filename().string() < b.filename().string();
    });

    std::size_t scan_calls = 0;
    SearchStream stream(paths, psrio::formats::psrfits::DecodeOptions{},
                        [&](std::size_t done, std::size_t total) {
                            CHECK(total == kFiles);
                            CHECK(done <= total);
                            ++scan_calls;
                        });
    CHECK(scan_calls == kFiles);
    CHECK(stream.reordered());
    CHECK(stream.nfiles() == kFiles);
    CHECK(stream.nsamples() == kFiles * 2U);
    // All FDs must be closed after header parsing.
    for (std::size_t i = 0; i < kFiles; ++i) {
        CHECK_FALSE(stream.file(i).is_open());
    }

    const auto all = stream.read_samples<float>(stream.nsamples());
    REQUIRE(all.size() == kFiles * 4U);
    for (std::size_t i = 0; i < kFiles; ++i) {
        const auto base = static_cast<float>((i * 4U) % 200U);
        CHECK(all[(i * 4U) + 0U] == base);
        CHECK(all[(i * 4U) + 3U] == base + 3.0F);
        // Finished files close their FDs.
        CHECK_FALSE(stream.file(i).is_open());
    }
}

TEST_CASE("SearchStream handles fine tsamp split-MJD, zero NSUBOFFS, and "
          "duplicate rejection",
          "[psrfits][stream]") {
    const auto write_fine = [](const std::filesystem::path& path,
                               std::int64_t imjd, std::int64_t smjd,
                               double offs, std::string_view ra, double f0) {
        FitsFileBytes file;
        file.begin_hdu();
        file.key("SIMPLE", "T");
        file.key("BITPIX", "8");
        file.key("NAXIS", "0");
        file.key("EXTEND", "T");
        file.key("FITSTYPE", "'PSRFITS'");
        file.key("OBS_MODE", "'SEARCH'");
        file.key("TELESCOP", "'Parkes'");
        file.key("SRC_NAME", "'FineTsamp'");
        file.key("RA", std::string("'") + std::string(ra) + "'");
        file.key("DEC", "'+00:00:00.0'");
        file.key("STT_IMJD", std::to_string(imjd));
        file.key("STT_SMJD", std::to_string(smjd));
        file.key("STT_OFFS", fmt::format("{:.15f}", offs));
        file.end_header();

        file.begin_hdu();
        file.key("XTENSION", "'BINTABLE'");
        file.key("BITPIX", "8");
        file.key("NAXIS", "2");
        file.key("NAXIS1", "60");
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
        file.key("TFORM3", "'2D'");
        file.key("TTYPE4", "'DAT_WTS'");
        file.key("TFORM4", "'2E'");
        file.key("TTYPE5", "'DAT_OFFS'");
        file.key("TFORM5", "'2E'");
        file.key("TTYPE6", "'DAT_SCL'");
        file.key("TFORM6", "'2E'");
        file.key("TTYPE7", "'DATA'");
        file.key("TFORM7", "'4B'");
        file.key("NPOL", "1");
        file.key("NCHAN", "2");
        file.key("NBITS", "8");
        file.key("NSBLK", "2");
        file.key("TBIN", "1.0e-5");
        file.key("POL_TYPE", "'INTEN'");
        file.key("NSUBOFFS", "0");
        file.end_header();

        std::vector<std::byte> row;
        append_be(row, 2.0e-5);
        append_be(row, 1.0e-5);
        append_be(row, f0);
        append_be(row, f0 - 1.0);
        append_be(row, 1.0F);
        append_be(row, 1.0F);
        append_be(row, 0.0F);
        append_be(row, 0.0F);
        append_be(row, 1.0F);
        append_be(row, 1.0F);
        for (const std::uint8_t value : {1, 2, 3, 4}) {
            append_be(row, value);
        }
        file.raw(row);
        file.pad_data();
        file.write(path);
    };

    const TempPath a("fine_a.sf");
    const TempPath b("fine_b.sf");
    // 10 us sampling at MJD 60000: double MJD loses ~0.63 us/ULP, while split
    // MJD stays exact. Also exercise slight RA drift, 1e-6 MHz freq tolerance,
    // and NSUBOFFS=0 in every split file.
    write_fine(a.path(), 60000, 12345, 0.0, "05:08:03.508", 1400.0);
    write_fine(b.path(), 60000, 12345, 2.0e-5, "05:08:03.509", 1400.000001);

    const std::array<std::filesystem::path, 2> pair = {a.path(), b.path()};
    SearchStream stream(pair);
    CHECK(stream.nsamples() == 4U);

    const std::array<std::filesystem::path, 2> dup = {a.path(), a.path()};
    CHECK_THROWS_WITH(SearchStream(dup), ContainsSubstring("duplicate"));
}

TEST_CASE("Streams support check_contiguity=false (--cont) while checking "
          "observing setup",
          "[psrfits][sigproc][stream]") {
    const TempPath first("cont_a.sf");
    const TempPath second("cont_b.sf");
    const std::array<std::uint8_t, 4> data_a{10, 11, 12, 13};
    const std::array<std::uint8_t, 4> data_b{20, 21, 22, 23};
    // Deliberate 10-second gap and mismatched NSUBOFFS.
    write_search(first.path(), 0.0, 0, "Cont", data_a);
    write_search(second.path(), 12.0, 99, "Cont", data_b);

    // Order is preserved when check_contiguity is false (second then first).
    const std::array<std::filesystem::path, 2> rev = {second.path(),
                                                      first.path()};
    CHECK_THROWS_WITH(SearchStream(rev), ContainsSubstring("NSUBOFFS"));

    SearchStream forced(rev, psrio::formats::psrfits::DecodeOptions{}, {},
                        false);
    CHECK_FALSE(forced.reordered());
    CHECK(forced.nsamples() == 4U);
    const auto vals = forced.read_samples<float>(4U);
    REQUIRE(vals.size() == 8U);
    CHECK(vals[0] == 20.0F);
    CHECK(vals[4] == 10.0F);

    // Observing setup mismatch is still rejected even with --cont.
    const TempPath other("cont_other.sf");
    write_search(other.path(), 12.0, 99, "DifferentSource", data_b);
    const std::array<std::filesystem::path, 2> mismatched = {first.path(),
                                                             other.path()};
    CHECK_THROWS_WITH(SearchStream(mismatched,
                                   psrio::formats::psrfits::DecodeOptions{}, {},
                                   false),
                      ContainsSubstring("observing setup"));

    // FilterbankStream also honours check_contiguity=false in caller order.
    const TempPath fil_a("cont_a.fil");
    const TempPath fil_b("cont_b.fil");
    auto hdr = fil_header(50000.0);
    {
        FilterbankWriter wa(fil_a.path(), hdr);
        const std::array<std::byte, 4> ba{std::byte{1}, std::byte{2},
                                          std::byte{3}, std::byte{4}};
        wa.write_block(2, ba);
        wa.close();
        hdr.tstart = 50001.0; // 1-day gap
        FilterbankWriter wb(fil_b.path(), hdr);
        const std::array<std::byte, 4> bb{std::byte{5}, std::byte{6},
                                          std::byte{7}, std::byte{8}};
        wb.write_block(2, bb);
        wb.close();
    }
    const std::array<std::filesystem::path, 2> fil_rev = {fil_b.path(),
                                                          fil_a.path()};
    CHECK_THROWS_WITH(FilterbankStream(fil_rev),
                      ContainsSubstring("not contiguous"));
    FilterbankStream fil_forced(fil_rev, psrio::BitOrder::kLsbFirst, {}, false);
    CHECK_FALSE(fil_forced.reordered());
    CHECK(fil_forced.nsamples() == 4U);
    const auto fil_vals = fil_forced.read_samples<float>(4U);
    REQUIRE(fil_vals.size() == 8U);
    CHECK(fil_vals[0] == 5.0F);
    CHECK(fil_vals[4] == 1.0F);

    // Lazy --cont streaming opens only file 0 at construction and streams
    // remaining files one by one while still catching setup mismatches.
    const auto progress = std::make_shared<psrio::detail::StreamProgress>();
    SearchStream lazy_sf(rev, psrio::formats::psrfits::DecodeOptions{}, {},
                         false, true, progress);
    CHECK_FALSE(lazy_sf.has_nsamples());
    CHECK(lazy_sf.nfiles() == 2U);
    CHECK(progress->file_index == 0U);
    const auto lazy_sf_vals = lazy_sf.read_samples<float>(4U);
    REQUIRE(lazy_sf_vals.size() == 8U);
    CHECK(lazy_sf_vals[0] == 20.0F);
    CHECK(lazy_sf_vals[4] == 10.0F);
    CHECK(lazy_sf.has_nsamples());
    CHECK(lazy_sf.nsamples() == 4U);

    SearchStream lazy_bad(mismatched, psrio::formats::psrfits::DecodeOptions{},
                          {}, false, true);
    CHECK_FALSE(lazy_bad.has_nsamples());
    CHECK_THROWS_WITH(lazy_bad.read_samples<float>(4U),
                      ContainsSubstring("observing setup"));

    FilterbankStream lazy_fil(fil_rev, psrio::BitOrder::kLsbFirst, {}, false,
                              true);
    CHECK_FALSE(lazy_fil.has_nsamples());
    const auto lazy_fil_vals = lazy_fil.read_samples<float>(4U);
    REQUIRE(lazy_fil_vals.size() == 8U);
    CHECK(lazy_fil_vals[0] == 5.0F);
    CHECK(lazy_fil_vals[4] == 1.0F);
    CHECK(lazy_fil.has_nsamples());
}

namespace {

/// Seeks, skips and reads a lazy stream over every pair of positions and
/// compares it with an eager stream of the same files.
template <typename Open> void check_lazy_navigation(const Open& open) {
    auto eager       = open(false);
    const auto total = eager.nsamples();
    REQUIRE(total == 6U);
    const auto expected = eager.template read_samples<float>(total);
    const auto at       = [&](std::uint64_t sample) {
        const auto first =
            expected.begin() + static_cast<std::ptrdiff_t>(sample * 2U);
        return sample < total ? std::vector<float>(first, first + 2)
                              : std::vector<float>{};
    };
    for (std::uint64_t first = 0; first <= total; ++first) {
        for (std::uint64_t second = 0; second <= total; ++second) {
            CAPTURE(first, second);
            auto seeker = open(true);
            seeker.seek(first);
            CHECK(seeker.template read_samples<float>(1) == at(first));
            seeker.seek(second);
            CHECK(seeker.template read_samples<float>(1) == at(second));

            auto skipper = open(true);
            skipper.skip(static_cast<std::int64_t>(first));
            CHECK(skipper.template read_samples<float>(1) == at(first));
            skipper.skip(static_cast<std::int64_t>(second) -
                         static_cast<std::int64_t>(skipper.tell()));
            CHECK(skipper.tell() == second);
            CHECK(skipper.template read_samples<float>(1) == at(second));
        }
    }
    auto past = open(true);
    CHECK_THROWS_AS(past.seek(total + 1U), psrio::ValidationError);
    CHECK_THROWS_AS(past.skip(static_cast<std::int64_t>(total) + 1),
                    psrio::ValidationError);
    CHECK_THROWS_AS(past.skip(-1), psrio::ValidationError);
    CHECK(past.tell() == 0U);
    CHECK(past.template read_samples<float>(1) == at(0));
}

} // namespace

TEST_CASE("Lazy streams seek and skip like eager ones", "[stream][lazy]") {
    SECTION("SIGPROC") {
        const TempPath a("lazy_nav_a.fil");
        const TempPath b("lazy_nav_b.fil");
        const TempPath c("lazy_nav_c.fil");
        write_fil(a.path(), 50000.0, std::array<std::uint8_t, 4>{1, 2, 3, 4});
        write_fil(b.path(), 50001.0, std::array<std::uint8_t, 4>{5, 6, 7, 8});
        write_fil(c.path(), 50002.0,
                  std::array<std::uint8_t, 4>{9, 10, 11, 12});
        const std::array<std::filesystem::path, 3> paths{a.path(), b.path(),
                                                         c.path()};
        check_lazy_navigation([&](bool lazy) {
            return FilterbankStream(paths, psrio::BitOrder::kLsbFirst, {},
                                    false, lazy);
        });
    }
    SECTION("PSRFITS") {
        const TempPath a("lazy_nav_a.sf");
        const TempPath b("lazy_nav_b.sf");
        const TempPath c("lazy_nav_c.sf");
        write_search(a.path(), 0.0, 0, "Nav",
                     std::array<std::uint8_t, 4>{1, 2, 3, 4});
        write_search(b.path(), 10.0, 1, "Nav",
                     std::array<std::uint8_t, 4>{5, 6, 7, 8});
        write_search(c.path(), 20.0, 2, "Nav",
                     std::array<std::uint8_t, 4>{9, 10, 11, 12});
        const std::array<std::filesystem::path, 3> paths{a.path(), b.path(),
                                                         c.path()};
        check_lazy_navigation([&](bool lazy) {
            return SearchStream(paths, psrio::formats::psrfits::DecodeOptions{},
                                {}, false, lazy);
        });
    }
}

TEST_CASE("A lazy stream reads bytes across unopened files",
          "[sigproc][stream][lazy]") {
    const TempPath a("lazy_bytes_a.fil");
    const TempPath b("lazy_bytes_b.fil");
    const TempPath c("lazy_bytes_c.fil");
    write_fil(a.path(), 50000.0, std::array<std::uint8_t, 4>{1, 2, 3, 4});
    write_fil(b.path(), 50001.0, std::array<std::uint8_t, 4>{5, 6, 7, 8});
    write_fil(c.path(), 50002.0, std::array<std::uint8_t, 4>{9, 10, 11, 12});
    const std::array<std::filesystem::path, 3> paths{a.path(), b.path(),
                                                     c.path()};
    std::vector<std::byte> expected(12);
    for (std::size_t i = 0; i < expected.size(); ++i) {
        expected[i] = static_cast<std::byte>(i + 1U);
    }
    std::vector<std::byte> out(12);
    FilterbankStream stream(paths, psrio::BitOrder::kLsbFirst, {}, false, true);
    CHECK(stream.read_bytes(12, out) == 12U);
    CHECK(out == expected);
    CHECK(stream.tell() == 6U);

    FilterbankStream past(paths, psrio::BitOrder::kLsbFirst, {}, false, true);
    out.resize(14);
    CHECK_THROWS_AS(past.read_bytes(14, out), psrio::ValidationError);
    CHECK(past.tell() == 0U);
    out.resize(12);
    CHECK(past.read_bytes(12, out) == 12U);
    CHECK(out == expected);
}

#if defined(__linux__)
TEST_CASE("A lazy seek closes the files it leaves", "[stream][lazy]") {
    const auto descriptors = [] {
        const std::filesystem::directory_iterator fds("/proc/self/fd");
        return std::distance(begin(fds), end(fds));
    };
    const auto check = [&](auto stream) {
        stream.set_prefetch_files(1);
        const auto before = descriptors();
        for (const std::uint64_t sample : {4U, 2U, 0U}) {
            stream.seek(sample);
            CHECK(stream.template read_samples<float>(1).size() == 2U);
        }
        const auto held = descriptors() - before;
        stream.seek(5);
        stream.seek(0);
        CHECK(stream.template read_samples<float>(1).size() == 2U);
        CHECK(descriptors() - before == held);
        // One file: its reader and its read-ahead.
        CHECK(held <= 2);
    };
    SECTION("SIGPROC") {
        const TempPath a("lazy_fds_a.fil");
        const TempPath b("lazy_fds_b.fil");
        const TempPath c("lazy_fds_c.fil");
        const std::array<std::filesystem::path, 3> paths{a.path(), b.path(),
                                                         c.path()};
        for (std::size_t i = 0; i < paths.size(); ++i) {
            write_fil(paths[i], 50000.0 + static_cast<double>(i),
                      std::array<std::uint8_t, 4>{1, 2, 3, 4});
        }
        check(FilterbankStream(paths, psrio::BitOrder::kLsbFirst, {}, false,
                               true));
    }
    SECTION("PSRFITS") {
        const TempPath a("lazy_fds_a.sf");
        const TempPath b("lazy_fds_b.sf");
        const TempPath c("lazy_fds_c.sf");
        const std::array<std::filesystem::path, 3> paths{a.path(), b.path(),
                                                         c.path()};
        for (std::size_t i = 0; i < paths.size(); ++i) {
            write_search(paths[i], 10.0 * static_cast<double>(i),
                         static_cast<std::int64_t>(i), "Fds",
                         std::array<std::uint8_t, 4>{1, 2, 3, 4});
        }
        check(SearchStream(paths, psrio::formats::psrfits::DecodeOptions{}, {},
                           false, true));
    }
}
#endif

TEST_CASE("A failed lazy read leaves the stream where it was",
          "[sigproc][stream][lazy]") {
    const TempPath a("lazy_fail_a.fil");
    const TempPath b("lazy_fail_b.fil");
    const TempPath c("lazy_fail_c.fil");
    write_fil(a.path(), 50000.0, std::array<std::uint8_t, 4>{1, 2, 3, 4});
    write_fil(b.path(), 50001.0, std::array<std::uint8_t, 4>{5, 6, 7, 8});
    write_fil(c.path(), 50002.0, std::array<std::uint8_t, 4>{9, 10, 11, 12},
              "other source");
    const std::array<std::filesystem::path, 3> paths{a.path(), b.path(),
                                                     c.path()};
    FilterbankStream stream(paths, psrio::BitOrder::kLsbFirst, {}, false, true);
    stream.set_prefetch_files(1);
    CHECK_THROWS_WITH(stream.read_samples<float>(6),
                      ContainsSubstring("source_name"));
    CHECK(stream.tell() == 0U);
    CHECK(stream.read_samples<float>(2) ==
          std::vector<float>{1.0F, 2.0F, 3.0F, 4.0F});
}

TEST_CASE("Files are contiguous within the resolution of their start times",
          "[sigproc][stream]") {
    using psrio::detail::require_sample_gap;
    constexpr std::uint64_t kSamples = 1'000'003;
    for (const double tsamp : {1.0e-6, 2.0e-6, 64.0e-6}) {
        CAPTURE(tsamp);
        std::size_t rejected = 0;
        std::size_t missed   = 0;
        for (int i = 0; i < 1000; ++i) {
            // Rounded once, when the day is added, as a recorder does.
            const double day   = static_cast<double>(i) * 0.000123456789;
            const double start = 60000.0 + day;
            const auto after   = [&](std::uint64_t samples) {
                return 60000.0 +
                       (day + (static_cast<double>(samples) * tsamp / 86400.0));
            };
            const auto fits = [&](double next) {
                try {
                    require_sample_gap(start, kSamples, tsamp, next,
                                       "next.fil");
                    return true;
                } catch (const psrio::FormatError&) {
                    return false;
                }
            };
            rejected += fits(after(kSamples)) ? 0U : 1U;
            missed += fits(after(kSamples + 3U)) ? 1U : 0U;
            missed += fits(after(kSamples - 3U)) ? 1U : 0U;
        }
        CHECK(rejected == 0U);
        CHECK(missed == 0U);
    }
}

TEST_CASE("Read-ahead starts at the sample asked for", "[sigproc][stream]") {
    // Bytes this process has read, from any thread.
    const auto bytes_read = [] {
        std::ifstream io("/proc/self/io");
        std::string key;
        std::uint64_t value = 0;
        io >> key >> value;
        return value;
    };
    if (bytes_read() == 0U) {
        SKIP("needs /proc/self/io");
    }
    constexpr std::uint64_t kMiB     = 1U << 20U;
    constexpr std::uint64_t kSamples = 48U * kMiB; // 96 MiB, all zero, sparse
    const TempPath first("ahead-a.fil");
    const TempPath second("ahead-b.fil");
    constexpr std::array<std::uint8_t, 2> kOne       = {0, 0};
    const std::array<std::filesystem::path, 2> paths = {first.path(),
                                                        second.path()};
    for (std::size_t i = 0; i < paths.size(); ++i) {
        write_fil(paths[i], mjd_after(50000.0, i * kSamples, 1.0), kOne);
        std::filesystem::resize_file(paths[i],
                                     std::filesystem::file_size(paths[i]) - 2U +
                                         (2U * kSamples));
    }
    std::vector<std::uint8_t> out(2000);
    // One block of 16 MiB may be buffered and another one in progress.
    constexpr std::uint64_t kLimit = 40U * kMiB;

    auto before = bytes_read();
    {
        psrio::formats::sigproc::FilterbankReader reader(paths[0]);
        reader.set_read_ahead_blocks(1);
        reader.prefetch_start(kSamples - 5000U);
        reader.seek(kSamples - 5000U);
        CHECK(reader.read_samples(1000, std::span<std::uint8_t>(out)) == 1000U);
    }
    CHECK(bytes_read() - before < kLimit);

    // A long jump forward restarts the stream instead of reading up to it.
    before = bytes_read();
    {
        psrio::formats::sigproc::FilterbankReader reader(paths[0]);
        reader.set_read_ahead_blocks(1);
        reader.prefetch_start();
        CHECK(reader.read_samples(1000, std::span<std::uint8_t>(out)) == 1000U);
        reader.seek(kSamples - 5000U);
        CHECK(reader.read_samples(1000, std::span<std::uint8_t>(out)) == 1000U);
    }
    CHECK(bytes_read() - before < 2U * kLimit);

    for (const bool lazy : {false, true}) {
        CAPTURE(lazy);
        before = bytes_read();
        {
            FilterbankStream stream(paths, psrio::BitOrder::kLsbFirst, {},
                                    !lazy, lazy);
            stream.set_read_ahead_blocks(1);
            stream.set_prefetch_files(1);
            stream.seek(kSamples - 5000U);
            CHECK(stream.read_samples(1000, std::span<std::uint8_t>(out)) ==
                  1000U);
        }
        CHECK(bytes_read() - before < kLimit);
    }

    // There is nothing to read ahead at the end of a file, here 8 MiB into a
    // block.
    std::filesystem::resize_file(
        paths[0], std::filesystem::file_size(paths[0]) - (8U * kMiB));
    before = bytes_read();
    {
        psrio::formats::sigproc::FilterbankReader reader(paths[0]);
        reader.prefetch_start(reader.nsamples());
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
    }
    CHECK(bytes_read() - before < kMiB);
}
