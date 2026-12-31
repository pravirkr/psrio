#include "psrfits_bytes.hpp"
#include "psrio/astro.hpp"
#include "psrio/block_source.hpp"
#include "psrio/common/types.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/digifil.hpp"
#include "psrio/formats/psrfits.hpp"
#include "psrio/formats/psrfits/table.hpp"
#include "psrio/packed.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using Catch::Matchers::ContainsSubstring;
using psrio::formats::psrfits::SearchFile;
using psrio::test::append_be;
using psrio::test::FitsFileBytes;

namespace {

class TempPath {
public:
    explicit TempPath(std::string_view name) {
        m_path = std::filesystem::temp_directory_path() / name;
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

void primary_cards(FitsFileBytes& file, std::string_view mode = "SEARCH") {
    file.begin_hdu();
    file.key("SIMPLE", "T");
    file.key("BITPIX", "8");
    file.key("NAXIS", "0");
    file.key("EXTEND", "T");
    file.key("FITSTYPE", "'PSRFITS'");
    file.key("OBS_MODE", std::string("'") + std::string(mode) + "'");
    file.key("TELESCOP", "'Parkes'");
    file.key("SRC_NAME", "'Test'");
    file.key("RA", "'01:02:03.5'");
    file.key("DEC", "'+04:05:06.7'");
    file.key("STT_IMJD", "50000");
    file.key("STT_SMJD", "3600");
    file.key("STT_OFFS", "0.5");
    file.key("CHAN_DM", "12.5");
    file.key("IBEAM", "2");
    file.end_header();
}

struct Geometry {
    int nchan{2};
    int npol{4};
    int nbits{8};
    int nsblk{2};
    int nsub{1};
    std::string pol{"AABBCRCI"};
    double tbin{1.0e-3};
    double zero{0.0};
    int signint{0};
    std::string tdim;
    bool freq32{false};
    /// 16-bit samples stored little-endian in a byte column.
    bool data_bytes{false};
    /// TFORM of DAT_WTS when it is not NCHAN floats.
    std::string wts_form;
    std::size_t heap_bytes{0};
};

void subint_header(FitsFileBytes& file,
                   const Geometry& geo,
                   std::uint64_t row_bytes,
                   std::string_view extra_tdim = {}) {
    file.begin_hdu();
    file.key("XTENSION", "'BINTABLE'");
    file.key("BITPIX", "8");
    file.key("NAXIS", "2");
    file.key("NAXIS1", std::to_string(row_bytes));
    file.key("NAXIS2", std::to_string(geo.nsub));
    file.key("PCOUNT", std::to_string(geo.heap_bytes));
    file.key("GCOUNT", "1");
    file.key("TFIELDS", "7");
    file.key("EXTNAME", "'SUBINT'");
    file.key("TTYPE1", "'TSUBINT'");
    file.key("TFORM1", "'1D'");
    file.key("TTYPE2", "'OFFS_SUB'");
    file.key("TFORM2", "'1D'");
    file.key("TTYPE3", "'DAT_FREQ'");
    file.key("TFORM3", std::to_string(geo.nchan) + (geo.freq32 ? "E" : "D"));
    file.key("TTYPE4", "'DAT_WTS'");
    file.key("TFORM4", geo.wts_form.empty() ? std::to_string(geo.nchan) + "E"
                                            : geo.wts_form);
    file.key("TTYPE5", "'DAT_OFFS'");
    file.key("TFORM5", std::to_string(geo.npol * geo.nchan) + "E");
    file.key("TTYPE6", "'DAT_SCL'");
    file.key("TFORM6", std::to_string(geo.npol * geo.nchan) + "E");
    const auto elements =
        static_cast<std::uint64_t>(geo.nchan) * geo.npol * geo.nsblk;
    const bool words = geo.nbits == 16 && !geo.data_bytes;
    const auto data_count =
        words ? elements : (elements * static_cast<unsigned>(geo.nbits)) / 8U;
    const char* data_code = words ? "I" : "B";
    file.key("TTYPE7", "'DATA'");
    file.key("TFORM7", std::to_string(data_count) + data_code);
    if (!extra_tdim.empty()) {
        file.key("TDIM7", extra_tdim);
    }
    file.key("NPOL", std::to_string(geo.npol));
    file.key("NCHAN", std::to_string(geo.nchan));
    file.key("NBITS", std::to_string(geo.nbits));
    file.key("NSBLK", std::to_string(geo.nsblk));
    file.key("TBIN", std::to_string(geo.tbin));
    file.key("POL_TYPE", std::string("'") + geo.pol + "'");
    file.key("ZERO_OFF", std::to_string(geo.zero));
    file.key("SIGNINT", std::to_string(geo.signint));
    file.end_header();
}

void push_row_prefix(std::vector<std::byte>& row,
                     const Geometry& geo,
                     std::span<const double> freqs,
                     std::span<const float> weights,
                     std::span<const float> offsets,
                     std::span<const float> scales,
                     double tsubint,
                     double offs_sub) {
    append_be(row, tsubint);
    append_be(row, offs_sub);
    for (const double freq : freqs) {
        if (geo.freq32) {
            append_be(row, static_cast<float>(freq));
        } else {
            append_be(row, freq);
        }
    }
    for (const float weight : weights) {
        append_be(row, weight);
    }
    for (const float offset : offsets) {
        append_be(row, offset);
    }
    for (const float scale : scales) {
        append_be(row, scale);
    }
    REQUIRE(freqs.size() == static_cast<std::size_t>(geo.nchan));
    REQUIRE(weights.size() == static_cast<std::size_t>(geo.nchan));
    REQUIRE(offsets.size() == static_cast<std::size_t>(geo.npol) * geo.nchan);
    REQUIRE(scales.size() == static_cast<std::size_t>(geo.npol) * geo.nchan);
}

} // namespace

TEST_CASE("SearchFile streams calibrated Stokes I", "[psrfits]") {
    static_assert(psrio::concepts::BlockReader<SearchFile>);

    Geometry geo;
    geo.zero = 10.0;
    const std::vector<double> freqs{100.0, 100.5};
    const std::vector<float> weights{1.0F, 0.5F};
    const std::vector<float> offsets(8, 0.0F);
    const std::vector<float> scales(8, 1.0F);
    // Two samples, four products, two channels. Only the first two products
    // form Stokes I. Layout is time, pol, channel.
    const std::array<std::uint8_t, 16> row0{
        12, 14, 18, 20, 0, 0, 0, 0, // sample 0
        11, 11, 11, 11, 9, 9, 9, 9, // sample 1
    };
    const std::vector<float> row1_scales{2, 2, 2, 2, 0, 0, 0, 0};
    const std::array<std::uint8_t, 16> row1{
        15, 15, 15, 15, 7, 7, 7, 7, 15, 15, 15, 15, 7, 7, 7, 7,
    };

    std::vector<std::byte> table;
    push_row_prefix(table, geo, freqs, weights, offsets, scales, 0.002, 0.001);
    for (const auto byte : row0) {
        append_be(table, byte);
    }
    push_row_prefix(table, geo, freqs, weights, offsets, row1_scales, 0.002,
                    0.003);
    for (const auto byte : row1) {
        append_be(table, byte);
    }
    geo.nsub = 2;

    FitsFileBytes file;
    primary_cards(file);
    subint_header(file, geo, table.size() / 2U, "'(2,4,2)'");
    file.raw(table);
    file.pad_data();

    const TempPath path("psrio-psrfits-8.sf");
    file.write(path.path());
    SearchFile reader(path.path());

    CHECK(reader.nchans() == 2U);
    CHECK(reader.nifs() == 1U);
    CHECK(reader.nbits() == 32);
    CHECK(reader.input_nbits() == 8);
    CHECK(reader.sample_type() == psrio::SampleType::kFloat32);
    CHECK(reader.nsamples() == 4U);
    CHECK(reader.pol_type() == "AABBCRCI");
    CHECK(reader.source_name() == "Test");
    CHECK(reader.telescope() == "Parkes");
    CHECK(reader.beam() == 2);
    CHECK(reader.fch1() == Catch::Approx(100.0));
    CHECK(reader.foff() == Catch::Approx(0.5));
    CHECK(reader.tsamp() == Catch::Approx(1.0e-3));
    CHECK(reader.tstart() == Catch::Approx(50000.0 + (3600.5 / 86400.0)));
    CHECK(reader.raj() == Catch::Approx(psrio::astro::string_to_packed(
                              "01:02:03.5", "right ascension")));
    CHECK(reader.dej() == Catch::Approx(psrio::astro::string_to_packed(
                              "+04:05:06.7", "declination")));
    CHECK(reader.sigproc_header().refdm == Catch::Approx(12.5));
    CHECK(reader.sigproc_header().telescope_id == 4);
    CHECK(reader.bytes_per_sample() == 8U);

    const auto samples = reader.read_samples<float>(3);
    REQUIRE(samples.size() == 6U);
    // (12 - 10) + (18 - 10) = 10; channel 1 weight 0.5.
    CHECK(samples[0] == 10.0F);
    CHECK(samples[1] == 7.0F);
    CHECK(samples[2] == 2.0F);
    CHECK(samples[3] == 1.0F);
    // Row 1 scale is 2: (15 - 10) * 2, summed, then the weight.
    CHECK(samples[4] == 20.0F);
    CHECK(samples[5] == 10.0F);
    CHECK(reader.tell() == 3U);

    reader.seek(0);
    reader.set_fswap(true);
    const auto swapped = reader.read_samples<float>(1);
    CHECK(swapped[0] == 7.0F);
    CHECK(swapped[1] == 10.0F);
    reader.set_fswap(false);

    reader.seek(0);
    auto block = reader.read_block(1);
    REQUIRE(block.size() == 8U);
    float first = 0.0F;
    std::memcpy(&first, block.data(), sizeof(first));
    CHECK(first == 10.0F);

    reader.seek(4);
    CHECK(reader.read_samples<float>(2).empty());
    CHECK_THROWS_AS(reader.read_bytes(8, std::span<std::byte>{}),
                    psrio::ValidationError);
    reader.seek(3);
    std::vector<std::byte> too_far(16);
    CHECK_THROWS_AS(reader.read_bytes(16, too_far), psrio::ValidationError);
    CHECK_THROWS_AS(reader.read_samples(1, std::span<std::uint8_t>{}),
                    psrio::ValidationError);
}

TEST_CASE("SearchFile unpacks 2-bit samples with dspsr levels", "[psrfits]") {
    Geometry geo;
    geo.nchan = 4;
    geo.npol  = 2;
    geo.nbits = 2;
    geo.nsblk = 4;
    geo.pol   = "AABB";
    geo.zero  = 127.5;
    geo.tbin  = 1.0;
    const std::vector<double> freqs{400.0, 399.0, 398.0, 397.0};
    const std::vector<float> weights(4, 1.0F);
    const std::vector<float> offsets(8, 0.0F);
    const std::vector<float> scales(8, 1.0F);
    // One byte holds four 2-bit channels, MSB first: 3, 2, 1, 0.
    const std::uint8_t packed = 0xE4;
    std::vector<std::byte> table;
    push_row_prefix(table, geo, freqs, weights, offsets, scales, 4.0, 2.0);
    for (int sample = 0; sample < 4; ++sample) {
        append_be(table, packed);
    }
    for (int sample = 0; sample < 4; ++sample) {
        append_be(table, packed);
    }

    FitsFileBytes file;
    primary_cards(file);
    subint_header(file, geo, table.size(), "'(4,2,1)'");
    file.raw(table);
    file.pad_data();
    const TempPath path("psrio-psrfits-2bit.sf");
    file.write(path.path());

    SearchFile reader(path.path());
    CHECK(reader.input_nbits() == 2);
    CHECK(reader.foff() == Catch::Approx(-1.0));
    const auto samples = reader.read_samples<float>(4);
    REQUIRE(samples.size() == 16U);
    const std::array<float, 4> expected{4.0F, 1.0F, -1.0F, -4.0F};
    for (int sample = 0; sample < 4; ++sample) {
        for (int chan = 0; chan < 4; ++chan) {
            CHECK(samples[static_cast<std::size_t>((sample * 4) + chan)] ==
                  expected[static_cast<std::size_t>(chan)]);
        }
    }
}

TEST_CASE("SearchFile keeps an irregular frequency table", "[psrfits]") {
    Geometry geo;
    geo.nchan = 3;
    geo.npol  = 1;
    geo.pol   = "AA+BB";
    geo.nsblk = 1;
    const std::vector<double> freqs{100.0, 101.0, 103.0};
    const std::vector<float> weights{1.0F, 1.0F, 1.0F};
    const std::vector<float> offsets{0.0F, 0.0F, 0.0F};
    const std::vector<float> scales{1.0F, 1.0F, 1.0F};
    std::vector<std::byte> table;
    push_row_prefix(table, geo, freqs, weights, offsets, scales, 1.0e-3,
                    5.0e-4);
    append_be(table, std::uint8_t{5});
    append_be(table, std::uint8_t{6});
    append_be(table, std::uint8_t{7});

    FitsFileBytes file;
    primary_cards(file);
    subint_header(file, geo, table.size());
    file.raw(table);
    file.pad_data();
    const TempPath path("psrio-psrfits-irregular.sf");
    file.write(path.path());

    SearchFile reader(path.path());
    CHECK(reader.foff() == 0.0);
    CHECK(reader.fch1() == Catch::Approx(100.0));
    const auto& header = reader.sigproc_header();
    REQUIRE(header.frequency_table.size() == 3U);
    CHECK(header.frequency_table[2] == Catch::Approx(103.0));
    CHECK_FALSE(header.foff.has_value());
    const auto samples = reader.read_samples<float>(1);
    CHECK(samples == std::vector<float>{5.0F, 6.0F, 7.0F});
}

TEST_CASE("SearchFile honours SIGNINT and a transposed DATA axis",
          "[psrfits]") {
    Geometry geo;
    geo.nchan   = 3;
    geo.npol    = 4;
    geo.nsblk   = 5;
    geo.signint = 1;
    geo.tbin    = 1.0;
    geo.pol     = "AABBCRCI";
    const std::vector<double> freqs{10.0, 11.0, 12.0};
    const std::vector<float> weights(3, 1.0F);
    const std::vector<float> offsets(12, 0.0F);
    const std::vector<float> scales(12, 1.0F);
    std::vector<std::uint8_t> data(60, 0);
    // Fortran TDIM (5, 4, 3) is C order (chan, pol, time) with time fastest.
    const auto at = [](int chan, int pol, int sample) {
        return (((chan * 4) + pol) * 5) + sample;
    };
    data[static_cast<std::size_t>(at(0, 0, 0))] = 200;
    data[static_cast<std::size_t>(at(0, 1, 0))] = 10;
    data[static_cast<std::size_t>(at(2, 0, 1))] = 3;
    data[static_cast<std::size_t>(at(2, 1, 1))] = 4;

    std::vector<std::byte> table;
    push_row_prefix(table, geo, freqs, weights, offsets, scales, 5.0, 2.5);
    for (const auto byte : data) {
        append_be(table, byte);
    }
    FitsFileBytes file;
    primary_cards(file);
    subint_header(file, geo, table.size(), "'(5,4,3)'");
    file.raw(table);
    file.pad_data();
    const TempPath path("psrio-psrfits-transpose.sf");
    file.write(path.path());

    SearchFile reader(path.path());
    const auto samples = reader.read_samples<float>(2);
    REQUIRE(samples.size() == 6U);
    CHECK(samples[0] == (200.0F - 256.0F) + 10.0F);
    CHECK(samples[1] == 0.0F);
    CHECK(samples[2] == 0.0F);
    CHECK(samples[5] == 7.0F);
}

TEST_CASE("SearchFile trims a short final sub-integration", "[psrfits]") {
    Geometry geo;
    geo.npol  = 1;
    geo.pol   = "INTEN";
    geo.nsblk = 4;
    geo.nsub  = 2;
    geo.tbin  = 1.0;
    const std::vector<double> freqs{1.0, 2.0};
    const std::vector<float> weights{1.0F, 1.0F};
    const std::vector<float> offsets{0.0F, 0.0F};
    const std::vector<float> scales{1.0F, 1.0F};
    std::vector<std::byte> table;
    push_row_prefix(table, geo, freqs, weights, offsets, scales, 4.0, 2.0);
    for (int i = 0; i < 8; ++i) {
        append_be(table, std::uint8_t{1});
    }
    push_row_prefix(table, geo, freqs, weights, offsets, scales, 2.0, 5.0);
    for (int i = 0; i < 8; ++i) {
        append_be(table, std::uint8_t{2});
    }
    FitsFileBytes file;
    primary_cards(file);
    subint_header(file, geo, table.size() / 2U);
    file.raw(table);
    file.pad_data();
    const TempPath path("psrio-psrfits-short.sf");
    file.write(path.path());

    SearchFile reader(path.path());
    CHECK(reader.nsamples() == 6U);
    const auto samples = reader.read_samples<float>(10);
    CHECK(samples.size() == 12U);
    CHECK(samples[8] == 2.0F);
    CHECK(samples[10] == 2.0F);
}

TEST_CASE("digifil sizes a search file from the stored sub-integration",
          "[psrfits][digifil]") {
    CHECK(psrio::digifil::psrfits_block_samples(8, 4, 6656, 8192, true, 1, 1) ==
          8192U);
}

TEST_CASE("SearchFile reads DATA and DAT_FREQ from the FITS heap",
          "[psrfits]") {
    FitsFileBytes file;
    primary_cards(file);
    file.begin_hdu();
    file.key("XTENSION", "'BINTABLE'");
    file.key("BITPIX", "8");
    file.key("NAXIS", "2");
    file.key("NAXIS1", "56");
    file.key("NAXIS2", "1");
    file.key("PCOUNT", "20");
    file.key("GCOUNT", "1");
    file.key("TFIELDS", "7");
    file.key("EXTNAME", "'SUBINT'");
    file.key("TTYPE1", "'TSUBINT'");
    file.key("TFORM1", "'1D'");
    file.key("TTYPE2", "'OFFS_SUB'");
    file.key("TFORM2", "'1D'");
    file.key("TTYPE3", "'DAT_FREQ'");
    file.key("TFORM3", "'1PD'");
    file.key("TTYPE4", "'DAT_WTS'");
    file.key("TFORM4", "'2E'");
    file.key("TTYPE5", "'DAT_OFFS'");
    file.key("TFORM5", "'2E'");
    file.key("TTYPE6", "'DAT_SCL'");
    file.key("TFORM6", "'2E'");
    file.key("TTYPE7", "'DATA'");
    file.key("TFORM7", "'1PB'");
    file.key("NPOL", "1");
    file.key("NCHAN", "2");
    file.key("NBITS", "8");
    file.key("NSBLK", "2");
    file.key("TBIN", "1.0");
    file.key("POL_TYPE", "'INTEN'");
    file.key("ZERO_OFF", "0.0");
    file.key("SIGNINT", "0");
    file.end_header();

    std::vector<std::byte> row;
    append_be(row, 2.0);
    append_be(row, 1.0);
    append_be(row, std::int32_t{2});
    append_be(row, std::int32_t{0});
    append_be(row, 1.0F);
    append_be(row, 1.0F);
    append_be(row, 0.0F);
    append_be(row, 0.0F);
    append_be(row, 1.0F);
    append_be(row, 1.0F);
    append_be(row, std::int32_t{4});
    append_be(row, std::int32_t{16});
    REQUIRE(row.size() == 56U);
    file.raw(row);
    std::vector<std::byte> heap;
    append_be(heap, 100.0);
    append_be(heap, 101.0);
    heap.push_back(std::byte{10});
    heap.push_back(std::byte{20});
    heap.push_back(std::byte{30});
    heap.push_back(std::byte{40});
    REQUIRE(heap.size() == 20U);
    file.raw(heap);
    file.pad_data();
    const TempPath path("psrio-psrfits-heap.sf");
    file.write(path.path());

    SearchFile reader(path.path());
    CHECK(reader.subint_samples() == 2U);
    CHECK(reader.input_npol() == 1U);
    CHECK(reader.fch1() == Catch::Approx(100.0));
    CHECK(reader.foff() == Catch::Approx(1.0));
    CHECK_FALSE(reader.sums_polarisations());
    const auto samples = reader.read_samples<float>(2);
    CHECK(samples == std::vector<float>{10.0F, 20.0F, 30.0F, 40.0F});
}

TEST_CASE("SearchFile rejects fold mode and a missing table", "[psrfits]") {
    {
        FitsFileBytes file;
        primary_cards(file, "PSR");
        file.begin_hdu();
        file.key("XTENSION", "'BINTABLE'");
        file.key("BITPIX", "8");
        file.key("NAXIS", "2");
        file.key("NAXIS1", "1");
        file.key("NAXIS2", "1");
        file.key("PCOUNT", "0");
        file.key("GCOUNT", "1");
        file.key("TFIELDS", "1");
        file.key("EXTNAME", "'SUBINT'");
        file.key("TTYPE1", "'DATA'");
        file.key("TFORM1", "'1B'");
        file.end_header();
        file.raw(std::vector<std::byte>{std::byte{0}});
        file.pad_data();
        const TempPath path("psrio-psrfits-fold.sf");
        file.write(path.path());
        CHECK_THROWS_WITH(SearchFile(path.path()), ContainsSubstring("SEARCH"));
    }
    {
        FitsFileBytes file;
        primary_cards(file);
        const TempPath path("psrio-psrfits-empty.sf");
        file.write(path.path());
        CHECK_THROWS_WITH(SearchFile(path.path()), ContainsSubstring("SUBINT"));
    }
}

TEST_CASE("Parkes UWL search file matches sigpyproc Stokes I",
          "[psrfits][uwl]") {
    const std::filesystem::path path =
        std::filesystem::path(PSRIO_SOURCE_DIR) /
        "tmp_files/test_data/uwl_210405_055326_60.sf";
    if (!std::filesystem::exists(path)) {
        SKIP("UWL PSRFITS file is not in tmp_files/test_data");
    }
    SearchFile reader(path);
    CHECK(reader.input_nbits() == 8);
    CHECK(reader.nchans() == 6656U);
    CHECK(reader.nifs() == 1U);
    CHECK(reader.pol_type() == "AABBCRCI");
    CHECK(reader.nsamples() == std::uint64_t{9} * 8192U);
    CHECK(reader.tsamp() == Catch::Approx(6.4e-5));
    CHECK(reader.fch1() == Catch::Approx(704.25));
    CHECK(reader.foff() == Catch::Approx(0.5));
    CHECK(reader.source_name() == "FRB20201124A");
    CHECK(reader.telescope() == "Parkes");
    CHECK(reader.beam() == 1);
    CHECK(reader.sigproc_header().refdm == Catch::Approx(412.0));
    const double tstart = 59309.0 + ((22999.0 + 0.169855999999901) / 86400.0);
    CHECK(reader.tstart() == Catch::Approx(tstart).epsilon(1.0e-12));

    const auto same_bits = [](float value, std::uint32_t bits) {
        return std::bit_cast<std::uint32_t>(value) == bits;
    };
    auto first = reader.read_samples<float>(32);
    REQUIRE(first.size() == std::size_t{32} * 6656U);
    CHECK(same_bits(first[0], 0x46b5e20c));
    CHECK(same_bits(first[1], 0x46b0c942));
    CHECK(same_bits(first[100], 0x479d814f));
    CHECK(same_bits(first[6655], 0x472baf84));
    CHECK(same_bits(first[6656], 0x46bcd85a));
    CHECK(same_bits(first[10UL * 6656UL], 0x46c468bc));
    std::uint32_t fold = 0;
    for (std::size_t index = 0; index < first.size(); index += 997U) {
        const auto bits = std::bit_cast<std::uint32_t>(first[index]);
        fold            = static_cast<std::uint32_t>(
            (static_cast<std::uint64_t>(fold) * 1315423911U) + bits);
    }
    CHECK(fold == 911571271U);

    reader.seek(8191);
    auto edge = reader.read_samples<float>(2);
    REQUIRE(edge.size() == std::size_t{2} * 6656U);
    CHECK(same_bits(edge[0], 0x46abbd9e));
    CHECK(same_bits(edge[6656], 0x46aa5978));
    CHECK(same_bits(edge[6657], 0x46a6b188));
}

TEST_CASE("SearchFile reads the same samples with and without read-ahead",
          "[psrfits][readahead]") {
    Geometry geo;
    geo.nchan = 8;
    geo.npol  = 4;
    geo.nsblk = 64;
    geo.nsub  = 6;
    std::vector<double> freqs;
    freqs.reserve(static_cast<std::size_t>(geo.nchan));
    for (int chan = 0; chan < geo.nchan; ++chan) {
        freqs.push_back(100.0 + (0.5 * chan));
    }
    const std::vector<float> weights(8, 1.0F);
    const std::vector<float> offsets(32, 0.5F);
    std::vector<std::byte> table;
    for (int row = 0; row < geo.nsub; ++row) {
        const std::vector<float> scales(
            32, 1.0F + (0.25F * static_cast<float>(row)));
        push_row_prefix(table, geo, freqs, weights, offsets, scales,
                        geo.nsblk * geo.tbin,
                        (row + 0.5) * geo.nsblk * geo.tbin);
        for (int samp = 0; samp < geo.nsblk; ++samp) {
            for (int pol = 0; pol < geo.npol; ++pol) {
                for (int chan = 0; chan < geo.nchan; ++chan) {
                    append_be(table, static_cast<std::uint8_t>(
                                         ((row * 131) + (samp * 7) + (pol * 3) +
                                          chan) %
                                         251));
                }
            }
        }
    }
    FitsFileBytes file;
    primary_cards(file);
    subint_header(file, geo, table.size() / static_cast<std::size_t>(geo.nsub));
    file.raw(table);
    file.pad_data();
    const TempPath path("psrio-psrfits-readahead.sf");
    file.write(path.path());

    SearchFile direct(path.path());
    direct.set_prefetch(false);
    const auto total = direct.nsamples();
    REQUIRE(total == 384U);
    const auto expected = direct.read_samples<float>(total);
    const auto slice    = [&](std::uint64_t first, std::uint64_t count) {
        return std::vector<float>(
            expected.begin() + static_cast<std::ptrdiff_t>(first * 8U),
            expected.begin() +
                static_cast<std::ptrdiff_t>((first + count) * 8U));
    };

    SearchFile streamed(path.path());
    std::vector<float> got;
    while (got.size() < expected.size()) {
        const auto piece = streamed.read_samples<float>(13);
        REQUIRE_FALSE(piece.empty());
        got.insert(got.end(), piece.begin(), piece.end());
    }
    CHECK(got == expected);

    // A jump back stops the read-ahead; reads still land on the right bytes.
    streamed.seek(100);
    CHECK(streamed.read_samples<float>(50) == slice(100, 50));
    streamed.seek(10);
    CHECK(streamed.read_samples<float>(300) == slice(10, 300));
    streamed.release_buffers();
    streamed.prefetch_start(200);
    streamed.seek(200);
    CHECK(streamed.read_samples<float>(64) == slice(200, 64));
    streamed.release_buffers();
    streamed.seek(0);
    CHECK(streamed.read_samples<float>(total) == expected);

    CHECK(streamed.refdm() == std::optional<double>(12.5));
    const psrio::BlockSource source(SearchFile(path.path()));
    CHECK(source.refdm() == std::optional<double>(12.5));
    const auto header = source.sigproc_header();
    REQUIRE(header.has_value());
    CHECK(header->nchans == 8);
    CHECK(header->refdm == std::optional<double>(12.5));
}

// Write a file whose every row has its own DAT_WTS, DAT_OFFS and DAT_SCL, so
// a stale or misplaced metadata row changes the decoded values. @p data gets
// the stored DATA bytes of every row, in file order.
static void write_row_calibrated(const std::filesystem::path& path,
                                 const Geometry& geo,
                                 std::vector<std::byte>& data) {
    const auto nchan = static_cast<std::size_t>(geo.nchan);
    const auto nval  = static_cast<std::size_t>(geo.npol) * nchan;
    std::vector<double> freqs;
    freqs.reserve(nchan);
    for (int chan = 0; chan < geo.nchan; ++chan) {
        freqs.push_back(100.0 + (0.5 * chan));
    }
    std::vector<std::byte> table;
    for (int row = 0; row < geo.nsub; ++row) {
        std::vector<float> weights(nchan);
        std::vector<float> offsets(nval);
        std::vector<float> scales(nval);
        const auto shift = static_cast<std::size_t>(row);
        for (std::size_t index = 0; index < weights.size(); ++index) {
            const bool zapped = (index + shift) % 5U == 0U;
            weights[index] =
                zapped ? 0.0F : 0.5F + (0.125F * static_cast<float>(row));
        }
        for (std::size_t index = 0; index < scales.size(); ++index) {
            const auto step = (shift * 3U) + (index % 7U);
            offsets[index]  = static_cast<float>(row) -
                              (0.25F * static_cast<float>(index % 4U));
            scales[index]   = 1.0F + (0.0625F * static_cast<float>(step));
        }
        push_row_prefix(table, geo, freqs, weights, offsets, scales,
                        geo.nsblk * geo.tbin,
                        (row + 0.5) * geo.nsblk * geo.tbin);
        const auto before = table.size();
        for (int samp = 0; samp < geo.nsblk; ++samp) {
            for (int pol = 0; pol < geo.npol; ++pol) {
                for (int chan = 0; chan < geo.nchan; ++chan) {
                    const int value =
                        ((row * 37) + (samp * 11) + (pol * 5) + chan) % 253;
                    if (geo.nbits == 16) {
                        append_be(table, static_cast<std::int16_t>(
                                             (value * 97) - 9000));
                    } else {
                        append_be(table, static_cast<std::uint8_t>(value));
                    }
                }
            }
        }
        data.insert(data.end(),
                    table.begin() + static_cast<std::ptrdiff_t>(before),
                    table.end());
    }
    FitsFileBytes file;
    primary_cards(file);
    subint_header(file, geo, table.size() / static_cast<std::size_t>(geo.nsub));
    file.raw(table);
    file.pad_data();
    file.write(path);
}

TEST_CASE("SearchFile streams per-row calibration with the data",
          "[psrfits][readahead]") {
    Geometry geo;
    geo.nchan = 8;
    geo.npol  = 4;
    geo.nsblk = 64;
    geo.nsub  = 7;
    const TempPath path("psrio-psrfits-meta-stream.sf");
    std::vector<std::byte> data;
    write_row_calibrated(path.path(), geo, data);

    SearchFile direct(path.path());
    direct.set_prefetch(false);
    const auto total    = direct.nsamples();
    const auto expected = direct.read_samples<float>(total);

    for (const std::uint64_t piece :
         {std::uint64_t{1}, std::uint64_t{64}, std::uint64_t{100}, total}) {
        SearchFile streamed(path.path());
        std::vector<float> got;
        while (got.size() < expected.size()) {
            const auto part = streamed.read_samples<float>(piece);
            REQUIRE_FALSE(part.empty());
            got.insert(got.end(), part.begin(), part.end());
        }
        CHECK(got == expected);
    }

    // A forward seek into a later row, then reading on across rows.
    SearchFile streamed(path.path());
    streamed.seek(130);
    const auto rest    = streamed.read_samples<float>(total - 130U);
    const auto skipped = static_cast<std::ptrdiff_t>(130U * 8U);
    CHECK(rest ==
          std::vector<float>(expected.begin() + skipped, expected.end()));
}

TEST_CASE("SearchFile read_raw returns stored samples that decode like "
          "read_samples",
          "[psrfits][raw]") {
    using psrio::formats::psrfits::decode_raw;
    using psrio::formats::psrfits::DecodeOptions;
    using psrio::formats::psrfits::RawCalibration;
    struct Case {
        int nbits{8};
        int signint{0};
        double zero{0.0};
        DecodeOptions options;
    };
    const std::array<Case, 7> cases{{
        {.nbits = 8, .signint = 0, .zero = 10.0, .options = {}},
        {.nbits = 8, .signint = 1, .zero = 0.0, .options = {}},
        {.nbits   = 8,
         .signint = 0,
         .zero    = 10.0,
         .options = {.scloffs = false, .weights = false}},
        {.nbits   = 8,
         .signint = 0,
         .zero    = 10.0,
         .options = {.scloffs = true, .weights = false}},
        {.nbits   = 8,
         .signint = 0,
         .zero    = 10.0,
         .options = {.scloffs = false, .weights = true}},
        {.nbits = 8, .signint = 0, .zero = 10.0, .options = {.product = 2}},
        {.nbits = 16, .signint = 0, .zero = 0.0, .options = {}},
    }};
    for (const auto& test : cases) {
        CAPTURE(test.nbits, test.signint, test.options.scloffs,
                test.options.product);
        Geometry geo;
        geo.nchan   = 8;
        geo.npol    = 4;
        geo.nsblk   = 64;
        geo.nsub    = 5;
        geo.nbits   = test.nbits;
        geo.signint = test.signint;
        geo.zero    = test.zero;
        const TempPath path("psrio-psrfits-raw.sf");
        std::vector<std::byte> data;
        write_row_calibrated(path.path(), geo, data);

        SearchFile direct(path.path(), test.options);
        direct.set_prefetch(false);
        const auto total    = direct.nsamples();
        const auto expected = direct.read_samples<float>(total);

        SearchFile reader(path.path(), test.options);
        REQUIRE(reader.raw_supported());
        const auto layout = reader.raw_layout();
        const auto stride = static_cast<std::size_t>(layout.sample_bytes);
        CHECK(stride == 32U * static_cast<std::size_t>(test.nbits / 8));
        CHECK(layout.calibrated ==
              (test.options.scloffs || test.options.weights));
        CHECK(layout.sum == (test.options.product < 0));

        std::vector<std::byte> raw;
        std::vector<float> decoded;
        std::vector<std::byte> buffer(100U * stride);
        RawCalibration cal;
        std::uint64_t done = 0;
        while (true) {
            // read_raw replaces cal on every call (no manual cal.clear()).
            const auto got = reader.read_raw(100, buffer, cal);
            if (got == 0U) {
                CHECK(cal.segments.empty());
                break;
            }
            CHECK(cal.nsamples() == got);
            for (const auto& segment : cal.segments) {
                // A segment never crosses a row.
                const auto first = done + segment.first;
                CHECK(first / 64U == (first + segment.count - 1U) / 64U);
            }
            if (!layout.calibrated) {
                CHECK(cal.scales.empty());
            }
            std::vector<float> part(static_cast<std::size_t>(got) * 8U);
            decode_raw(layout, buffer, cal, part);
            decoded.insert(decoded.end(), part.begin(), part.end());
            raw.insert(raw.end(), buffer.begin(),
                       buffer.begin() +
                           static_cast<std::ptrdiff_t>(got * stride));
            done += got;
        }
        CHECK(done == total);
        CHECK(raw == data);
        CHECK(decoded == expected);
    }
}

TEST_CASE("SearchFile mixes raw and decoded reads", "[psrfits][raw]") {
    using psrio::formats::psrfits::decode_raw;
    using psrio::formats::psrfits::RawCalibration;
    Geometry geo;
    geo.nchan = 8;
    geo.npol  = 4;
    geo.nsblk = 64;
    geo.nsub  = 4;
    geo.zero  = 3.0;
    const TempPath path("psrio-psrfits-raw-mixed.sf");
    std::vector<std::byte> data;
    write_row_calibrated(path.path(), geo, data);
    SearchFile direct(path.path());
    direct.set_prefetch(false);
    const auto expected = direct.read_samples<float>(direct.nsamples());

    SearchFile reader(path.path());
    auto got = reader.read_samples<float>(10);
    RawCalibration cal;
    std::vector<std::byte> buffer(std::size_t{90} * 32U);
    REQUIRE(reader.read_raw(90, buffer, cal) == 90U);
    CHECK(cal.segments.size() == 2U);
    std::vector<float> part(std::size_t{90} * 8U);
    decode_raw(reader.raw_layout(), buffer, cal, part);
    got.insert(got.end(), part.begin(), part.end());
    const auto rest = reader.read_samples<float>(reader.nsamples() - 100U);
    got.insert(got.end(), rest.begin(), rest.end());
    CHECK(got == expected);
}

TEST_CASE("SearchFile read_raw handles short last rows, little-endian 16-bit, "
          "and fswap",
          "[psrfits][raw]") {
    using psrio::formats::psrfits::decode_raw;
    using psrio::formats::psrfits::RawCalibration;

    SECTION("short last row via NSTOT and TSUBINT") {
        Geometry geo;
        geo.nchan = 4;
        geo.npol  = 2;
        geo.nsblk = 16;
        geo.nsub  = 3;
        geo.pol   = "AABB";
        geo.zero  = 5.0;
        const std::vector<double> freqs{100.0, 100.5, 101.0, 101.5};
        const std::vector<float> weights{1.0F, 0.5F, 1.0F, 0.25F};
        std::vector<float> offsets(8, 0.25F);
        std::vector<float> scales(8, 1.5F);
        std::vector<std::byte> table;
        for (int row = 0; row < geo.nsub; ++row) {
            const int valid_samps = row == geo.nsub - 1 ? 7 : geo.nsblk;
            const double tsub     = valid_samps * geo.tbin;
            const double offs     = (row * geo.nsblk * geo.tbin) + (0.5 * tsub);
            push_row_prefix(table, geo, freqs, weights, offsets, scales, tsub,
                            offs);
            for (int i = 0; i < geo.nsblk * geo.npol * geo.nchan; ++i) {
                append_be(table,
                          static_cast<std::uint8_t>(((row * 29) + i) % 251));
            }
        }
        FitsFileBytes file;
        primary_cards(file);
        subint_header(file, geo,
                      table.size() / static_cast<std::size_t>(geo.nsub));
        file.raw(table);
        file.pad_data();
        const TempPath path("psrio-psrfits-raw-short.sf");
        file.write(path.path());

        SearchFile ref(path.path());
        REQUIRE(ref.nsamples() == 39U);
        const auto expected = ref.read_samples<float>(ref.nsamples());

        SearchFile raw_reader(path.path());
        REQUIRE(raw_reader.raw_supported());
        const auto layout = raw_reader.raw_layout();
        std::vector<std::byte> buf(
            static_cast<std::size_t>(50U * layout.sample_bytes));
        RawCalibration cal;
        const auto got = raw_reader.read_raw(50, buf, cal);
        REQUIRE(got == 39U);
        CHECK(cal.nsamples() == 39U);
        REQUIRE(cal.segments.size() == 3U);
        CHECK(cal.segments[2].count == 7U);
        std::vector<float> decoded(std::size_t{39} * 4U);
        decode_raw(layout, buf, cal, decoded);
        CHECK(decoded == expected);
    }

    SECTION("little-endian 16-bit raw byte column") {
        const std::vector<double> freqs{100.0, 100.5, 101.0, 101.5};
        const std::vector<float> weights{1.0F, 0.5F, 2.0F, 0.0F};
        std::vector<float> offsets(8);
        std::vector<float> scales(8);
        for (std::size_t i = 0; i < 8U; ++i) {
            offsets[i] = static_cast<float>(i) * 0.5F;
            scales[i]  = 1.0F + (static_cast<float>(i) * 0.125F);
        }
        std::vector<std::byte> table;
        for (int row = 0; row < 2; ++row) {
            append_be(table, 4.0e-3);
            append_be(table, (row + 0.5) * 4.0e-3);
            for (const double f : freqs) {
                append_be(table, f);
            }
            for (const float w : weights) {
                append_be(table, w);
            }
            for (const float o : offsets) {
                append_be(table, o);
            }
            for (const float s : scales) {
                append_be(table, s);
            }
            for (int i = 0; i < 4 * 2 * 4; ++i) {
                const auto val =
                    static_cast<std::int16_t>((row * 1000) + (i * 113) - 2000);
                const auto u16 =
                    static_cast<unsigned>(static_cast<std::uint16_t>(val));
                table.push_back(static_cast<std::byte>(u16 & 0xFFU));
                table.push_back(static_cast<std::byte>((u16 >> 8U) & 0xFFU));
            }
        }
        FitsFileBytes file;
        primary_cards(file);
        file.begin_hdu();
        file.key("XTENSION", "'BINTABLE'");
        file.key("BITPIX", "8");
        file.key("NAXIS", "2");
        file.key("NAXIS1", std::to_string(table.size() / 2U));
        file.key("NAXIS2", "2");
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
        file.key("TFORM5", "'8E'");
        file.key("TTYPE6", "'DAT_SCL'");
        file.key("TFORM6", "'8E'");
        file.key("TTYPE7", "'DATA'");
        file.key("TFORM7", "'64B'");
        file.key("TDIM7", "'(8,2,4)'");
        file.key("NPOL", "2");
        file.key("NCHAN", "4");
        file.key("NBITS", "16");
        file.key("NSBLK", "4");
        file.key("TBIN", "1.0e-3");
        file.key("POL_TYPE", "'AABB'");
        file.end_header();
        file.raw(table);
        file.pad_data();
        const TempPath path("psrio-psrfits-raw-i16le.sf");
        file.write(path.path());

        SearchFile ref(path.path());
        const auto expected = ref.read_samples<float>(8);

        SearchFile raw_reader(path.path());
        REQUIRE(raw_reader.raw_supported());
        const auto layout = raw_reader.raw_layout();
        CHECK(layout.nbits == 16);
        CHECK(layout.little_endian);
        CHECK(layout.sample_bytes == 16U);
        std::vector<std::byte> buf(std::size_t{8} * 16U);
        RawCalibration cal;
        REQUIRE(raw_reader.read_raw(8, buf, cal) == 8U);
        std::vector<float> decoded(std::size_t{8} * 4U);
        decode_raw(layout, buf, cal, decoded);
        CHECK(decoded == expected);
    }

    SECTION("fswap does not alter read_raw or decode_raw stored order") {
        Geometry geo;
        geo.nchan = 8;
        geo.npol  = 4;
        geo.nsblk = 16;
        geo.nsub  = 2;
        geo.zero  = 4.0;
        const TempPath path("psrio-psrfits-raw-fswap.sf");
        std::vector<std::byte> stored;
        write_row_calibrated(path.path(), geo, stored);

        SearchFile reader(path.path());
        reader.set_fswap(true);
        const auto swapped_ref = reader.read_samples<float>(32);

        reader.rewind();
        REQUIRE(reader.fswap_enabled());
        const auto layout = reader.raw_layout();
        std::vector<std::byte> raw(
            static_cast<std::size_t>(32U * layout.sample_bytes));
        RawCalibration cal;
        REQUIRE(reader.read_raw(32, raw, cal) == 32U);
        CHECK(raw == stored);
        std::vector<float> decoded(std::size_t{32} * 8U);
        decode_raw(layout, raw, cal, decoded);
        psrio::reverse_unpacked_channels(std::span<float>(decoded), 32U, 8U,
                                         1U);
        CHECK(decoded == swapped_ref);
    }
}

TEST_CASE("SearchFile read_raw rejects unsupported layouts and decode_raw "
          "validates inputs",
          "[psrfits][raw]") {
    using psrio::formats::psrfits::decode_raw;
    using psrio::formats::psrfits::RawCalibration;
    using psrio::formats::psrfits::RawLayout;
    using psrio::formats::psrfits::RawSegment;

    SECTION("packed 1, 2, and 4-bit files decode identically via read_raw") {
        using psrio::formats::psrfits::DecodeOptions;
        using psrio::formats::psrfits::kTwoBit;
        CHECK(kTwoBit == std::array<float, 4>{-2.0F, -0.5F, 0.5F, 2.0F});

        struct PackedCase {
            int nbits{2};
            int npol{1};
            std::string pol{"INTEN"};
            double zero{1.5};
            bool grouped_tdim{false};
            DecodeOptions options{};
        };
        const std::array<PackedCase, 10> cases{{
            {.nbits = 1, .npol = 1, .pol = "INTEN", .zero = 0.5},
            {.nbits = 1, .npol = 2, .pol = "AABB", .zero = 0.5},
            {.nbits        = 1,
             .npol         = 1,
             .pol          = "INTEN",
             .zero         = 0.5,
             .grouped_tdim = true},
            {.nbits   = 1,
             .npol    = 2,
             .pol     = "AABB",
             .zero    = 0.5,
             .options = {.scloffs = false, .weights = false}},
            {.nbits        = 2,
             .npol         = 1,
             .pol          = "INTEN",
             .zero         = 1.5,
             .grouped_tdim = true},
            {.nbits = 2, .npol = 2, .pol = "AABB", .zero = 1.5},
            {.nbits   = 2,
             .npol    = 2,
             .pol     = "AABB",
             .zero    = 1.5,
             .options = {.scloffs = false, .weights = false}},
            {.nbits = 4, .npol = 1, .pol = "INTEN", .zero = 7.5},
            {.nbits = 4, .npol = 2, .pol = "AABB", .zero = 7.5},
            {.nbits   = 4,
             .npol    = 2,
             .pol     = "AABB",
             .zero    = 7.5,
             .options = {.scloffs = false, .weights = true, .product = 1}},
        }};

        for (const auto& test : cases) {
            CAPTURE(test.nbits, test.npol, test.grouped_tdim,
                    test.options.scloffs, test.options.weights,
                    test.options.product);
            Geometry geo;
            geo.nchan = 16;
            geo.npol  = test.npol;
            geo.nbits = test.nbits;
            geo.nsblk = 16;
            geo.nsub  = 4;
            geo.pol   = test.pol;
            geo.zero  = test.zero;

            const int spb         = 8 / geo.nbits;
            const int packed_chan = geo.nchan / spb;
            const std::string tdim =
                test.grouped_tdim ? ("'(" + std::to_string(geo.nchan) + "," +
                                     std::to_string(geo.npol) + "," +
                                     std::to_string(geo.nsblk / spb) + ")'")
                                  : ("'(" + std::to_string(packed_chan) + "," +
                                     std::to_string(geo.npol) + "," +
                                     std::to_string(geo.nsblk) + ")'");

            std::vector<double> freqs;
            freqs.reserve(static_cast<std::size_t>(geo.nchan));
            for (int c = 0; c < geo.nchan; ++c) {
                freqs.push_back(1400.0 - (0.5 * c));
            }
            std::vector<std::byte> table;
            std::vector<std::byte> stored;
            for (int row = 0; row < geo.nsub; ++row) {
                std::vector<float> weights(static_cast<std::size_t>(geo.nchan));
                std::vector<float> offsets(static_cast<std::size_t>(geo.npol) *
                                           geo.nchan);
                std::vector<float> scales(static_cast<std::size_t>(geo.npol) *
                                          geo.nchan);
                for (std::size_t i = 0; i < weights.size(); ++i) {
                    weights[i] =
                        (i + static_cast<std::size_t>(row)) % 5U == 0U
                            ? 0.0F
                            : 0.75F + (0.125F * static_cast<float>(row));
                }
                for (std::size_t i = 0; i < scales.size(); ++i) {
                    offsets[i] = static_cast<float>(row) -
                                 (0.25F * static_cast<float>(i % 4U));
                    scales[i] =
                        1.0F + (0.125F * static_cast<float>((i + row) % 5U));
                }
                push_row_prefix(table, geo, freqs, weights, offsets, scales,
                                geo.nsblk * geo.tbin,
                                (row + 0.5) * geo.nsblk * geo.tbin);
                const auto before = table.size();
                for (int samp = 0; samp < geo.nsblk; ++samp) {
                    for (int pol = 0; pol < geo.npol; ++pol) {
                        for (int b = 0; b < packed_chan; ++b) {
                            const auto byte = static_cast<std::uint8_t>(
                                ((row * 41) + (samp * 17) + (pol * 7) +
                                 (b * 29)) %
                                256);
                            append_be(table, byte);
                        }
                    }
                }
                stored.insert(stored.end(),
                              table.begin() +
                                  static_cast<std::ptrdiff_t>(before),
                              table.end());
            }
            FitsFileBytes file;
            primary_cards(file);
            subint_header(file, geo,
                          table.size() / static_cast<std::size_t>(geo.nsub),
                          tdim);
            file.raw(table);
            file.pad_data();
            const TempPath path("psrio-psrfits-raw-packed.sf");
            file.write(path.path());

            SearchFile direct(path.path(), test.options);
            direct.set_prefetch(false);
            const auto expected = direct.read_samples<float>(direct.nsamples());

            SearchFile reader(path.path(), test.options);
            REQUIRE(reader.raw_supported());
            const auto layout = reader.raw_layout();
            CHECK(layout.nbits == test.nbits);
            const auto expected_stride =
                static_cast<std::uint64_t>(geo.npol) *
                static_cast<std::uint64_t>(packed_chan);
            CHECK(layout.sample_bytes == expected_stride);
            const float want_zero = (test.nbits == 2 || !test.options.scloffs)
                                        ? 0.0F
                                        : static_cast<float>(test.zero);
            CHECK(layout.zero == want_zero);

            // Read in chunks that start and end mid-row.
            std::vector<std::byte> raw;
            std::vector<float> decoded;
            std::vector<std::byte> buf(
                static_cast<std::size_t>(21U * layout.sample_bytes));
            RawCalibration cal;
            while (true) {
                const auto got = reader.read_raw(21, buf, cal);
                if (got == 0U) {
                    break;
                }
                std::vector<float> part(
                    static_cast<std::size_t>(got * geo.nchan));
                decode_raw(layout, buf, cal, part);
                decoded.insert(decoded.end(), part.begin(), part.end());
                raw.insert(raw.end(), buf.begin(),
                           buf.begin() + static_cast<std::ptrdiff_t>(
                                             got * layout.sample_bytes));
            }
            CHECK(raw == stored);
            CHECK(decoded == expected);

            // Mid-row seek then read_raw across remaining rows.
            reader.seek(9);
            const auto tail_n = reader.nsamples() - 9U;
            std::vector<std::byte> tail_buf(
                static_cast<std::size_t>(tail_n * layout.sample_bytes));
            REQUIRE(reader.read_raw(tail_n, tail_buf, cal) == tail_n);
            std::vector<float> tail_decoded(
                static_cast<std::size_t>(tail_n * geo.nchan));
            decode_raw(layout, tail_buf, cal, tail_decoded);
            CHECK(tail_decoded ==
                  std::vector<float>(
                      expected.begin() +
                          static_cast<std::ptrdiff_t>(9U * geo.nchan),
                      expected.end()));
        }
    }

    SECTION("packed multi-pol samples keep [time][pol][chan] order for both "
            "TDIM forms") {
        using psrio::formats::psrfits::DecodeOptions;
        constexpr int kNchan = 8;
        constexpr int kNsblk = 8;
        // Stored digit of one (sample, pol, chan), before masking to nbits.
        const auto digit_of = [](int samp, int pol, int chan) {
            return static_cast<unsigned>((samp * samp) + (5 * pol) +
                                         (3 * chan * (pol + 1)) +
                                         ((samp * pol) / 2));
        };
        for (const int nbits : {1, 2, 4}) {
            for (const int npol : {2, 4}) {
                Geometry geo;
                geo.nchan = kNchan;
                geo.npol  = npol;
                geo.nbits = nbits;
                geo.nsblk = kNsblk;
                geo.nsub  = 1;
                geo.pol   = npol == 2 ? "AABB" : "IQUV";
                geo.zero  = 0.5;

                const int spb        = 8 / nbits;
                const int chan_bytes = kNchan / spb;
                const unsigned mask = (1U << static_cast<unsigned>(nbits)) - 1U;
                const auto level_of = [&](int samp, int pol, int chan) {
                    const unsigned digit = digit_of(samp, pol, chan) & mask;
                    if (nbits == 2) {
                        constexpr std::array<float, 4> kLevels{-2.0F, -0.5F,
                                                               0.5F, 2.0F};
                        return kLevels[digit];
                    }
                    return static_cast<float>(digit) - 0.5F;
                };

                std::vector<std::byte> stored;
                for (int samp = 0; samp < kNsblk; ++samp) {
                    for (int pol = 0; pol < npol; ++pol) {
                        for (int first = 0; first < kNchan; first += spb) {
                            unsigned byte = 0U;
                            for (int chan = first; chan < first + spb; ++chan) {
                                byte = (byte << static_cast<unsigned>(nbits)) |
                                       (digit_of(samp, pol, chan) & mask);
                            }
                            append_be(stored, static_cast<std::uint8_t>(byte));
                        }
                    }
                }
                // DAT_SCL is 2 and DAT_OFFS is 10 * pol: distinct per product.
                const auto nvalues = static_cast<std::size_t>(npol) * kNchan;
                std::vector<float> offsets(nvalues);
                std::vector<float> products;
                for (std::size_t i = 0; i < nvalues; ++i) {
                    const std::size_t pol = i / kNchan;
                    offsets[i]            = 10.0F * static_cast<float>(pol);
                }
                for (int samp = 0; samp < kNsblk; ++samp) {
                    for (int pol = 0; pol < npol; ++pol) {
                        for (int chan = 0; chan < kNchan; ++chan) {
                            products.push_back(
                                (2.0F * level_of(samp, pol, chan)) +
                                (10.0F * static_cast<float>(pol)));
                        }
                    }
                }
                // Stokes I (product -1) or one product of every sample.
                const auto expected = [&](int product) {
                    std::vector<float> out;
                    for (int samp = 0; samp < kNsblk; ++samp) {
                        for (int chan = 0; chan < kNchan; ++chan) {
                            const auto at = [&](int pol) {
                                return products
                                    [(((static_cast<std::size_t>(samp) * npol) +
                                       pol) *
                                      kNchan) +
                                     chan];
                            };
                            if (product >= 0) {
                                out.push_back(at(product));
                            } else {
                                out.push_back(npol == 2 ? at(0) + at(1)
                                                        : at(0));
                            }
                        }
                    }
                    return out;
                };

                for (const bool grouped : {false, true}) {
                    CAPTURE(nbits, npol, grouped);
                    const std::string tdim =
                        "'(" + std::to_string(grouped ? kNchan : chan_bytes) +
                        "," + std::to_string(npol) + "," +
                        std::to_string(grouped ? kNsblk / spb : kNsblk) + ")'";
                    std::vector<std::byte> table;
                    push_row_prefix(
                        table, geo, std::vector<double>{8, 7, 6, 5, 4, 3, 2, 1},
                        std::vector<float>(kNchan, 1.0F), offsets,
                        std::vector<float>(nvalues, 2.0F), 8.0e-3, 4.0e-3);
                    table.insert(table.end(), stored.begin(), stored.end());
                    FitsFileBytes file;
                    primary_cards(file);
                    subint_header(file, geo, table.size(), tdim);
                    file.raw(table);
                    file.pad_data();
                    const TempPath path("psrio-psrfits-packed-order.sf");
                    file.write(path.path());

                    SearchFile all(path.path());
                    std::vector<float> got_products(products.size());
                    REQUIRE(all.read_products(kNsblk, got_products) == kNsblk);
                    CHECK(got_products == products);

                    for (int product = -1; product < npol; ++product) {
                        CAPTURE(product);
                        const DecodeOptions options{.product = product};
                        const auto want = expected(product);
                        SearchFile host(path.path(), options);
                        CHECK(host.read_samples<float>(kNsblk) == want);

                        SearchFile reader(path.path(), options);
                        REQUIRE(reader.raw_supported());
                        std::vector<std::byte> raw(stored.size());
                        RawCalibration cal;
                        REQUIRE(reader.read_raw(kNsblk, raw, cal) == kNsblk);
                        CHECK(raw == stored);
                        std::vector<float> decoded(want.size());
                        decode_raw(reader.raw_layout(), raw, cal, decoded);
                        CHECK(decoded == want);
                    }
                }
            }
        }
    }

    SECTION("non-time-major packed TDIM is not raw_supported") {
        Geometry geo;
        geo.nchan = 8;
        geo.npol  = 1;
        geo.nbits = 4;
        geo.nsblk = 2;
        geo.nsub  = 1;
        geo.pol   = "INTEN";
        std::vector<std::byte> table;
        push_row_prefix(table, geo, std::vector<double>{1, 2, 3, 4, 5, 6, 7, 8},
                        std::vector<float>(8, 1.0F),
                        std::vector<float>(8, 0.0F),
                        std::vector<float>(8, 1.0F), 2.0e-3, 1.0e-3);
        table.resize(table.size() + 8U, std::byte{0x34});
        FitsFileBytes file;
        primary_cards(file);
        subint_header(file, geo, table.size(), "'(2,1,4)'");
        file.raw(table);
        file.pad_data();
        const TempPath path("psrio-psrfits-raw-4bit-chanmajor.sf");
        file.write(path.path());

        SearchFile reader(path.path());
        CHECK_FALSE(reader.raw_supported());
        RawCalibration cal;
        std::vector<std::byte> buf(16);
        CHECK_THROWS_AS(reader.read_raw(1, buf, cal), psrio::ValidationError);
    }

    SECTION("non-time-major 8-bit TDIM is not raw_supported") {
        Geometry geo;
        geo.nchan = 4;
        geo.npol  = 1;
        geo.nbits = 8;
        geo.nsblk = 2;
        geo.nsub  = 1;
        geo.pol   = "INTEN";
        std::vector<std::byte> table;
        push_row_prefix(table, geo, std::vector<double>{1, 2, 3, 4},
                        std::vector<float>(4, 1.0F),
                        std::vector<float>(4, 0.0F),
                        std::vector<float>(4, 1.0F), 2.0e-3, 1.0e-3);
        table.resize(table.size() + 8U, std::byte{7});
        FitsFileBytes file;
        primary_cards(file);
        subint_header(file, geo, table.size(), "'(2,1,4)'");
        file.raw(table);
        file.pad_data();
        const TempPath path("psrio-psrfits-raw-chanmajor.sf");
        file.write(path.path());

        SearchFile reader(path.path());
        CHECK_FALSE(reader.raw_supported());
        RawCalibration cal;
        std::vector<std::byte> buf(16);
        CHECK_THROWS_AS(reader.read_raw(1, buf, cal), psrio::ValidationError);
    }

    SECTION("decode_raw rejects invalid layouts and out-of-bounds segments") {
        RawLayout good{
            .nchan        = 4,
            .npol         = 2,
            .nbits        = 8,
            .sample_bytes = 8,
            .pol0         = 0,
            .sum          = true,
            .calibrated   = false,
        };
        std::vector<std::byte> raw(16);
        std::vector<float> out(8);
        RawCalibration cal;
        cal.segments.push_back(RawSegment{.first = 0, .count = 2});

        auto bad_bits  = good;
        bad_bits.nbits = 3;
        CHECK_THROWS_AS(decode_raw(bad_bits, raw, cal, out),
                        psrio::ValidationError);

        RawLayout bad_packed_nchan{
            .nchan        = 6,
            .npol         = 1,
            .nbits        = 2,
            .sample_bytes = 2,
            .pol0         = 0,
            .sum          = false,
            .calibrated   = false,
        };
        CHECK_THROWS_AS(decode_raw(bad_packed_nchan, raw, cal, out),
                        psrio::ValidationError);

        auto bad_stride         = good;
        bad_stride.sample_bytes = 7;
        CHECK_THROWS_AS(decode_raw(bad_stride, raw, cal, out),
                        psrio::ValidationError);

        auto bad_pol = good;
        bad_pol.pol0 = 1;
        bad_pol.sum  = true;
        CHECK_THROWS_AS(decode_raw(bad_pol, raw, cal, out),
                        psrio::ValidationError);

        auto wrap_pol = good;
        wrap_pol.pol0 = std::numeric_limits<std::uint64_t>::max();
        wrap_pol.sum  = true;
        CHECK_THROWS_AS(decode_raw(wrap_pol, raw, cal, out),
                        psrio::ValidationError);

        // Earlier segment exceeds buffer even though segments.back() fits.
        RawCalibration oob_cal;
        oob_cal.segments.push_back(RawSegment{.first = 10, .count = 1});
        oob_cal.segments.push_back(RawSegment{.first = 0, .count = 1});
        CHECK_THROWS_AS(decode_raw(good, raw, oob_cal, out),
                        psrio::ValidationError);

        // Overflowing segment range.
        RawCalibration overflow_cal;
        overflow_cal.segments.push_back(RawSegment{
            .first = std::numeric_limits<std::uint64_t>::max() - 1U,
            .count = 5,
        });
        CHECK_THROWS_AS(decode_raw(good, raw, overflow_cal, out),
                        psrio::ValidationError);

        // Missing calibration arrays when calibrated == true.
        auto cal_layout       = good;
        cal_layout.calibrated = true;
        CHECK_THROWS_AS(decode_raw(cal_layout, raw, cal, out),
                        psrio::ValidationError);
    }
}

TEST_CASE("SearchFile decode options select products and calibration",
          "[psrfits][decode]") {
    using psrio::formats::psrfits::DecodeOptions;
    using psrio::formats::psrfits::SearchStream;
    Geometry geo;
    geo.nchan = 4;
    geo.npol  = 4;
    geo.nsblk = 3;
    geo.nsub  = 2;
    geo.zero  = 10.0;
    const std::vector<double> freqs{100.0, 100.5, 101.0, 101.5};
    const std::vector<float> weights{1.0F, 0.5F, 2.0F, 0.25F};
    std::vector<float> scales;
    std::vector<float> offsets;
    for (int index = 0; index < 16; ++index) {
        scales.push_back(1.0F + (0.125F * static_cast<float>(index)));
        offsets.push_back(static_cast<float>(index) - 4.0F);
    }
    const auto raw = [](int row, int samp, int pol, int chan) {
        return (row * 50) + (samp * 13) + (pol * 5) + chan;
    };
    std::vector<std::byte> table;
    for (int row = 0; row < geo.nsub; ++row) {
        push_row_prefix(table, geo, freqs, weights, offsets, scales,
                        geo.nsblk * geo.tbin,
                        (row + 0.5) * geo.nsblk * geo.tbin);
        for (int samp = 0; samp < geo.nsblk; ++samp) {
            for (int pol = 0; pol < geo.npol; ++pol) {
                for (int chan = 0; chan < geo.nchan; ++chan) {
                    append_be(table, static_cast<std::uint8_t>(
                                         raw(row, samp, pol, chan)));
                }
            }
        }
    }
    FitsFileBytes file;
    primary_cards(file);
    subint_header(file, geo, table.size() / static_cast<std::size_t>(geo.nsub));
    file.raw(table);
    file.pad_data();
    const TempPath path("psrio-psrfits-decode.sf");
    file.write(path.path());

    const auto calibrated = [&](int row, int samp, int pol, int chan) {
        const auto index = (static_cast<std::size_t>(pol) * 4U) +
                           static_cast<std::size_t>(chan);
        return ((static_cast<float>(raw(row, samp, pol, chan)) - 10.0F) *
                scales[index]) +
               offsets[index];
    };
    const auto check = [&](const DecodeOptions& options, auto&& expected) {
        SearchFile reader(path.path(), options);
        REQUIRE(reader.nsamples() == 6U);
        const auto got = reader.read_samples<float>(6);
        for (int sample = 0; sample < 6; ++sample) {
            for (int chan = 0; chan < 4; ++chan) {
                INFO("sample " << sample << " chan " << chan);
                CHECK(got[static_cast<std::size_t>((sample * 4) + chan)] ==
                      Catch::Approx(expected(sample / 3, sample % 3, chan)));
            }
        }
    };

    SECTION("default: calibrated, weighted AA+BB") {
        check(DecodeOptions{}, [&](int row, int samp, int chan) {
            return (calibrated(row, samp, 0, chan) +
                    calibrated(row, samp, 1, chan)) *
                   weights[static_cast<std::size_t>(chan)];
        });
    }
    SECTION("raw stored products, as dspsr without --scloffs") {
        for (int pol = 0; pol < 4; ++pol) {
            INFO("product " << pol);
            check(DecodeOptions{.scloffs = false,
                                .weights = false,
                                .product = pol},
                  [&](int row, int samp, int chan) {
                      return static_cast<float>(raw(row, samp, pol, chan));
                  });
        }
    }
    SECTION("one calibrated product") {
        check(DecodeOptions{.scloffs = true, .weights = false, .product = 2},
              [&](int row, int samp, int chan) {
                  return calibrated(row, samp, 2, chan);
              });
    }
    SECTION("raw Stokes I with weights") {
        check(DecodeOptions{.scloffs = false, .weights = true, .product = -1},
              [&](int row, int samp, int chan) {
                  return static_cast<float>(raw(row, samp, 0, chan) +
                                            raw(row, samp, 1, chan)) *
                         weights[static_cast<std::size_t>(chan)];
              });
    }
    SECTION("a stream passes the options to every file") {
        const std::vector<std::filesystem::path> paths{path.path()};
        SearchStream stream(
            paths,
            DecodeOptions{.scloffs = false, .weights = false, .product = 1});
        const auto got = stream.read_samples<float>(1);
        CHECK(got[3] == static_cast<float>(raw(0, 0, 1, 3)));
    }
    SECTION("products past NPOL are rejected") {
        CHECK_THROWS_AS(SearchFile(path.path(), DecodeOptions{.product = 4}),
                        psrio::ValidationError);
        CHECK_THROWS_AS(SearchFile(path.path(), DecodeOptions{.product = -2}),
                        psrio::ValidationError);
    }
}

TEST_CASE("SearchFile handles placeholder headers, negative ZERO_OFF, and "
          "unused calibration columns",
          "[psrfits][robustness]") {
    using psrio::formats::psrfits::DecodeOptions;

    FitsFileBytes file;
    file.begin_hdu();
    file.key("SIMPLE", "T");
    file.key("BITPIX", "8");
    file.key("NAXIS", "0");
    file.key("EXTEND", "T");
    file.key("FITSTYPE", "'PSRFITS'");
    file.key("OBS_MODE", "'SEARCH'");
    file.key("TELESCOP", "'Parkes'");
    file.key("BACKEND", "'BPSR'");
    file.key("SRC_NAME", "'Robust'");
    file.key("STT_IMJD", "59000");
    file.key("STT_SMJD", "100");
    file.key("STT_OFFS", "0.0");
    file.key("IBEAM", "'*'");
    file.key("CHAN_DM", "'*'");
    file.end_header();

    file.begin_hdu();
    file.key("XTENSION", "'BINTABLE'");
    file.key("BITPIX", "8");
    file.key("NAXIS", "2");
    file.key("NAXIS1", "76");
    file.key("NAXIS2", "1");
    file.key("PCOUNT", "0");
    file.key("GCOUNT", "1");
    file.key("TFIELDS", "9");
    file.key("EXTNAME", "'SUBINT'");
    file.key("TTYPE1", "'TSUBINT'");
    file.key("TFORM1", "'1D'");
    file.key("TTYPE2", "'OFFS_SUB'");
    file.key("TFORM2", "'1D'");
    file.key("TTYPE3", "'TEL_AZ'");
    file.key("TFORM3", "'1D'");
    file.key("TTYPE4", "'TEL_ZEN'");
    file.key("TFORM4", "'1D'");
    file.key("TTYPE5", "'DAT_FREQ'");
    file.key("TFORM5", "'2D'");
    file.key("TTYPE6", "'DAT_WTS'");
    file.key("TFORM6", "'2E'");
    file.key("TTYPE7", "'DAT_OFFS'");
    file.key("TFORM7", "'2E'");
    file.key("TTYPE8", "'DAT_SCL'");
    file.key("TFORM8", "'2E'");
    file.key("TTYPE9", "'DATA'");
    file.key("TFORM9", "'4B'");
    file.key("NPOL", "1");
    file.key("NCHAN", "2");
    file.key("NBITS", "8");
    file.key("NSBLK", "2");
    file.key("TBIN", "0.001");
    file.key("POL_TYPE", "'INTEN'");
    file.key("ZERO_OFF", "-10.0");
    file.key("SIGNINT", "0");
    file.key("NSTOT", "0");
    file.end_header();

    std::vector<std::byte> row;
    append_be(row, 0.002);
    append_be(row, 0.001);
    append_be(row, 123.5);
    append_be(row, 45.25);
    append_be(row, 1400.0);
    append_be(row, 1399.0);
    // Deliberately put NaN into DAT_WTS: ignored when weights=false.
    append_be(row, std::numeric_limits<float>::quiet_NaN());
    append_be(row, std::numeric_limits<float>::quiet_NaN());
    append_be(row, 0.0F);
    append_be(row, 0.0F);
    append_be(row, 1.0F);
    append_be(row, 1.0F);
    for (const std::uint8_t value : {20, 30, 40, 50}) {
        append_be(row, value);
    }
    REQUIRE(row.size() == 76U);
    file.raw(row);
    file.pad_data();

    const TempPath path("psrio-psrfits-robust.sf");
    file.write(path.path());

    // Raw mode skips DAT_WTS (no NaN failure) and keeps full trimmed nsamples
    // despite NSTOT=0.
    SearchFile raw(path.path(),
                   DecodeOptions{.scloffs = false, .weights = false});
    CHECK(raw.nsamples() == 2U);
    CHECK(raw.beam() == 0);
    CHECK_FALSE(raw.refdm().has_value());
    const auto hdr = raw.sigproc_header();
    CHECK(hdr.machine_id == 10);
    CHECK(hdr.rawdatafile == path.path().filename().string());
    CHECK(hdr.az_start == Catch::Approx(123.5));
    CHECK(hdr.za_start == Catch::Approx(45.25));
    CHECK(raw.read_samples<float>(2) ==
          std::vector<float>{20.0F, 30.0F, 40.0F, 50.0F});

    // Negative ZERO_OFF (-10.0) subtracts 10.0, matching dspsr.
    SearchFile scaled(path.path(),
                      DecodeOptions{.scloffs = true, .weights = false});
    CHECK(scaled.read_samples<float>(2) ==
          std::vector<float>{10.0F, 20.0F, 30.0F, 40.0F});
}

TEST_CASE("SearchFile rejects transposed 16-bit samples in a byte column",
          "[psrfits]") {
    Geometry geo;
    geo.nchan      = 4;
    geo.npol       = 2;
    geo.nbits      = 16;
    geo.nsblk      = 6;
    geo.pol        = "AABB";
    geo.data_bytes = true;
    const std::vector<double> freqs{100.0, 100.5, 101.0, 101.5};
    std::vector<std::byte> table;
    push_row_prefix(table, geo, freqs, std::vector<float>(4, 1.0F),
                    std::vector<float>(8, 0.0F), std::vector<float>(8, 1.0F),
                    6.0e-3, 3.0e-3);
    table.insert(table.end(), std::size_t{4} * 2U * 6U * 2U, std::byte{1});

    const auto open_with = [&](std::string_view tdim) {
        FitsFileBytes file;
        primary_cards(file);
        subint_header(file, geo, table.size(), tdim);
        file.raw(table);
        file.pad_data();
        const TempPath path("psrio-psrfits-i16le-transpose.sf");
        file.write(path.path());
        const SearchFile reader(path.path());
        return reader.nsamples();
    };
    CHECK(open_with("'(8,2,6)'") == 6U);
    CHECK_THROWS_AS(open_with("'(6,2,8)'"), psrio::FormatError);
    CHECK_THROWS_AS(open_with("'(8,6,2)'"), psrio::FormatError);
}

TEST_CASE("SearchFile fits the channel width of a float32 DAT_FREQ",
          "[psrfits]") {
    const auto open_grid = [](const std::vector<double>& freqs, bool freq32) {
        Geometry geo;
        geo.nchan  = static_cast<int>(freqs.size());
        geo.npol   = 1;
        geo.nsblk  = 1;
        geo.pol    = "INTEN";
        geo.freq32 = freq32;
        std::vector<std::byte> table;
        const std::vector<float> ones(freqs.size(), 1.0F);
        push_row_prefix(table, geo, freqs, ones,
                        std::vector<float>(freqs.size(), 0.0F), ones, 1.0e-3,
                        5.0e-4);
        table.insert(table.end(), freqs.size(), std::byte{1});
        FitsFileBytes file;
        primary_cards(file);
        subint_header(file, geo, table.size());
        file.raw(table);
        file.pad_data();
        const TempPath path("psrio-psrfits-freq32.sf");
        file.write(path.path());
        return SearchFile(path.path());
    };
    const auto grid = [](double first, double step) {
        std::vector<double> freqs(1024);
        for (std::size_t chan = 0; chan < freqs.size(); ++chan) {
            freqs[chan] = first + (step * static_cast<double>(chan));
        }
        return freqs;
    };
    for (const auto& [first, step] : {
             std::pair{1400.0, -0.1},
             std::pair{800.0, -0.05},
             std::pair{4032.1, 0.0123},
         }) {
        CAPTURE(first, step);
        const auto freqs  = grid(first, step);
        const auto reader = open_grid(freqs, true);
        REQUIRE(reader.foff() != 0.0);
        const double last = reader.fch1() + (reader.foff() * 1023.0);
        CHECK(std::abs(last - freqs.back()) < 5.0e-4);
        CHECK(reader.sigproc_header().frequency_table.empty());

        // A 64-bit table still gives the first difference, bit for bit.
        const auto wide = open_grid(freqs, false);
        CHECK(wide.fch1() == freqs[0]);
        CHECK(wide.foff() == freqs[1] - freqs[0]);
    }

    // A real gap is still irregular.
    auto gapped = grid(1400.0, -0.1);
    for (std::size_t chan = 512; chan < gapped.size(); ++chan) {
        gapped[chan] -= 0.05;
    }
    CHECK(open_grid(gapped, true).foff() == 0.0);
}

TEST_CASE("SearchFile rereads a row after a failed read", "[psrfits]") {
    Geometry geo;
    geo.npol  = 1;
    geo.pol   = "INTEN";
    geo.nsblk = 64;
    geo.nsub  = 2;
    const std::vector<double> freqs{100.0, 100.5};
    const std::vector<float> ones(2, 1.0F);
    const std::vector<float> zeros(2, 0.0F);
    const TempPath path("psrio-psrfits-failed-read.sf");

    SECTION("damaged file") {
        std::vector<std::byte> table;
        for (int row = 0; row < 2; ++row) {
            const std::vector<float> scales(2, static_cast<float>(row + 1));
            push_row_prefix(table, geo, freqs, ones, zeros, scales, 0.064,
                            0.032 + (0.064 * row));
            table.insert(table.end(), 128, static_cast<std::byte>(row + 1));
        }
        const auto row_bytes = table.size() / 2U;
        FitsFileBytes file;
        primary_cards(file);
        subint_header(file, geo, row_bytes);
        const auto data_start = file.bytes().size();
        file.raw(table);
        file.pad_data();
        file.write(path.path());

        SearchFile reader(path.path());
        reader.set_prefetch(false);
        const std::vector<float> first(2, 1.0F);
        const std::vector<float> second(2, 4.0F);

        SECTION("in the samples") {
            CHECK(reader.read_samples<float>(1) == first);
            std::filesystem::resize_file(path.path(),
                                         data_start + (2U * row_bytes) - 10U);
            reader.seek(64);
            CHECK_THROWS_AS(reader.read_samples<float>(1), psrio::IoError);
            reader.seek(0);
            CHECK(reader.read_samples<float>(1) == first);
        }
        SECTION("in the row metadata") {
            // Opening leaves the metadata of the last row loaded.
            std::filesystem::resize_file(path.path(),
                                         data_start + row_bytes - 130U);
            CHECK_THROWS_AS(reader.read_samples<float>(1), psrio::IoError);
            file.write(path.path());
            reader.seek(64);
            CHECK(reader.read_samples<float>(1) == second);
        }
    }

    SECTION("bad weights in the heap") {
        geo.wts_form   = "'1PE'";
        geo.heap_bytes = 8;
        std::vector<std::byte> table;
        for (int row = 0; row < 2; ++row) {
            append_be(table, 0.064);
            append_be(table, 0.032 + (0.064 * row));
            append_be(table, freqs[0]);
            append_be(table, freqs[1]);
            append_be(table, std::int32_t{2});
            // The second row points past the heap.
            append_be(table, std::int32_t{row * 4096});
            append_be(table, 0.0F);
            append_be(table, 0.0F);
            append_be(table, static_cast<float>(row + 1));
            append_be(table, static_cast<float>(row + 1));
            table.insert(table.end(), 128, std::byte{1});
        }
        FitsFileBytes file;
        primary_cards(file);
        subint_header(file, geo, table.size() / 2U);
        append_be(table, 1.0F);
        append_be(table, 1.0F);
        file.raw(table);
        file.pad_data();
        file.write(path.path());

        SearchFile reader(path.path());
        CHECK(reader.read_samples<float>(1) == ones);
        reader.seek(64);
        CHECK_THROWS_AS(reader.read_samples<float>(1), psrio::FormatError);
        reader.seek(0);
        CHECK(reader.read_samples<float>(1) == ones);
    }
}

TEST_CASE("FITS integers and sizes at the edge of their range are rejected",
          "[psrfits]") {
    using psrio::formats::psrfits::detail::Cards;
    using psrio::formats::psrfits::detail::Column;
    using psrio::formats::psrfits::detail::data_bytes;
    using psrio::formats::psrfits::detail::make_layout;

    Cards cards;
    cards.add("BIG", "9223372036854775808");
    cards.add("LOW", "-9223372036854775808");
    CHECK_THROWS_AS(cards.integer("BIG"), psrio::FormatError);
    CHECK(cards.integer("LOW") == std::numeric_limits<std::int64_t>::min());

    const auto size_with = [](std::string_view bitpix, std::string_view heap) {
        Cards header;
        header.add("NAXIS", "1");
        header.add("NAXIS1", "16");
        header.add("BITPIX", std::string(bitpix));
        header.add("PCOUNT", std::string(heap));
        return data_bytes(header);
    };
    CHECK(size_with("8", "4") == 20U);
    CHECK(size_with("-32", "0") == 64U);
    CHECK_THROWS_AS(size_with("-9223372036854775808", "0"), psrio::FormatError);
    CHECK_THROWS_AS(size_with("24", "0"), psrio::FormatError);
    CHECK_THROWS_AS(size_with("8", "-8"), psrio::FormatError);

    // 2^30 channels of 4 bits overflow an int, to a layout of 0 bytes.
    constexpr int kChannels = 1'073'741'824;
    Column data;
    data.element_bytes = 1;
    for (const int nbits : {4, 8, 16}) {
        CAPTURE(nbits);
        CHECK_THROWS_WITH(make_layout(Cards{}, data, 1, kChannels, 1, nbits, 2),
                          ContainsSubstring("NCHAN"));
    }
}
