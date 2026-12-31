#include "psrio/baseband.hpp"
#include "psrio/block_source.hpp"
#include "psrio/common/types.hpp"
#include "psrio/detail/baseband_layout.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/formats/dada.hpp"
#include "psrio/formats/guppi.hpp"

#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <ios>
#include <iosfwd>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

using psrio::BasebandSource;
using psrio::FrequencyStitch;
using psrio::MemoryBaseband;
using psrio::formats::dada::DadaReader;
using psrio::formats::guppi::GuppiReader;
using psrio::formats::guppi::GuppiSet;

namespace {

class TempFile {
public:
    explicit TempFile(std::span<const std::byte> bytes) {
        static int sequence = 0;
        m_path =
            std::filesystem::temp_directory_path() /
            ("psrio-baseband-" + std::to_string(++sequence) + "-" +
             std::to_string(
                 std::chrono::steady_clock::now().time_since_epoch().count()));
        std::ofstream stream(m_path, std::ios::binary);
        REQUIRE(stream.good());
        stream.write(reinterpret_cast<const char*>(bytes.data()),
                     static_cast<std::streamsize>(bytes.size()));
        REQUIRE(stream.good());
    }

    ~TempFile() noexcept {
        std::error_code ec;
        std::filesystem::remove(m_path, ec);
    }

    TempFile(const TempFile&)            = delete;
    TempFile& operator=(const TempFile&) = delete;
    TempFile(TempFile&&)                 = delete;
    TempFile& operator=(TempFile&&)      = delete;

    [[nodiscard]] const std::filesystem::path& path() const { return m_path; }

private:
    std::filesystem::path m_path;
};

void append_text(std::vector<std::byte>& out, std::string_view text) {
    const auto offset = out.size();
    out.resize(offset + text.size());
    std::memcpy(out.data() + offset, text.data(), text.size());
}

void append_record(std::vector<std::byte>& out, std::string_view text) {
    std::string record{text};
    if (record.size() < psrio::formats::guppi::kRecordBytes) {
        record.resize(psrio::formats::guppi::kRecordBytes, ' ');
    }
    append_text(out, record);
}

/// Adds a sample time unless a card mentions TBIN.
std::vector<std::byte> guppi_block(std::span<const std::string_view> cards,
                                   std::span<const std::byte> payload) {
    std::vector<std::byte> out;
    bool has_tbin = false;
    for (const auto card : cards) {
        append_record(out, card);
        has_tbin = has_tbin || card.find("TBIN") != std::string_view::npos;
    }
    if (!has_tbin) {
        append_record(out, "TBIN    = 1.0e-6");
    }
    append_record(out, "END");
    out.insert(out.end(), payload.begin(), payload.end());
    return out;
}

std::vector<std::byte> make_dada(std::span<const std::string_view> lines,
                                 std::span<const std::byte> payload,
                                 std::uint64_t header_bytes = 256) {
    std::string text =
        "HEADER DADA\nHDR_SIZE " + std::to_string(header_bytes) + "\n";
    for (const auto line : lines) {
        text.append(line);
        text.push_back('\n');
    }
    text += "# end of header\n";
    REQUIRE(text.size() <= header_bytes);
    std::vector<std::byte> out(
        static_cast<std::size_t>(header_bytes + payload.size()));
    std::memcpy(out.data(), text.data(), text.size());
    if (!payload.empty()) {
        std::memcpy(out.data() + header_bytes, payload.data(), payload.size());
    }
    return out;
}

template <std::size_t N>
std::vector<std::byte> guppi_block(const std::array<std::string_view, N>& cards,
                                   std::span<const std::byte> payload) {
    return guppi_block(
        std::span<const std::string_view>(cards.data(), cards.size()), payload);
}

template <std::size_t N>
std::vector<std::byte> make_dada(const std::array<std::string_view, N>& lines,
                                 std::span<const std::byte> payload,
                                 std::uint64_t header_bytes = 256) {
    return make_dada(
        std::span<const std::string_view>(lines.data(), lines.size()), payload,
        header_bytes);
}

// Fixtures whose bands are not adjacent in frequency, for tests about
// ordering and layout rather than contiguity.
psrio::BasebandOpenOptions gapped_options() {
    psrio::BasebandOpenOptions options;
    options.require_contiguous = false;
    return options;
}
const psrio::BasebandOpenOptions kGapped = gapped_options();

psrio::BasebandHeader complex_header(std::uint64_t nchan, int nbit) {
    psrio::BasebandHeader header;
    header.npol           = 1;
    header.nchan          = nchan;
    header.nants          = 1;
    header.nbit           = nbit;
    header.ndim           = 2;
    header.samples_signed = true;
    header.tsamp          = 1.0e-6;
    header.foff           = 1.0;
    header.fch1           = 1000.0;
    return header;
}

} // namespace

static_assert(psrio::concepts::BasebandReader<MemoryBaseband>);
static_assert(psrio::concepts::BasebandReader<FrequencyStitch>);
static_assert(psrio::concepts::BasebandReader<GuppiReader>);
static_assert(psrio::concepts::BasebandReader<GuppiSet>);
static_assert(psrio::concepts::BasebandReader<DadaReader>);
static_assert(psrio::concepts::BasebandReader<BasebandSource>);
static_assert(!psrio::concepts::BlockReader<GuppiReader>);
static_assert(!psrio::concepts::BlockReader<DadaReader>);
static_assert(!std::is_constructible_v<psrio::BlockSource, GuppiReader>);

TEST_CASE("MemoryBaseband unpacks canonical complex bytes", "[baseband]") {
    const std::vector<std::byte> packed{
        std::byte{1},
        std::byte{2},
        std::byte{3},
        std::byte{4},
    };
    MemoryBaseband memory(complex_header(2, 8), packed);
    BasebandSource source(std::move(memory));
    CHECK(source.nchan() == 2U);
    CHECK(source.ndim() == 2);
    CHECK(source.bytes_per_sample() == 4U);
    auto samples = source.read_samples<std::complex<std::int8_t>>(1);
    REQUIRE(samples.size() == 2U);
    CHECK(samples[0] == std::complex<std::int8_t>(1, 2));
    CHECK(samples[1] == std::complex<std::int8_t>(3, 4));
    CHECK(source.read_block(1).empty());
}

TEST_CASE("FrequencyStitch orders bands by lowest channel frequency",
          "[baseband]") {
    psrio::BasebandHeader low  = complex_header(1, 8);
    low.fch1                   = 1000.0;
    psrio::BasebandHeader high = complex_header(1, 8);
    high.fch1                  = 2000.0;
    std::vector<psrio::BasebandSource> bands;
    bands.emplace_back(MemoryBaseband(
        high, std::vector<std::byte>{std::byte{3}, std::byte{4}}));
    bands.emplace_back(MemoryBaseband(
        low, std::vector<std::byte>{std::byte{1}, std::byte{2}}));
    psrio::StitchOptions gapped;
    gapped.require_contiguous = false; // the fixture bands are 1 GHz apart
    FrequencyStitch stitch(std::move(bands), gapped);
    CHECK(stitch.nchan() == 2U);
    CHECK(stitch.fch1() == 1000.0);
    auto samples = stitch.read_samples<std::complex<std::int8_t>>(1);
    REQUIRE(samples.size() == 2U);
    CHECK(samples[0] == std::complex<std::int8_t>(1, 2));
    CHECK(samples[1] == std::complex<std::int8_t>(3, 4));
}

TEST_CASE("GuppiReader transposes channel-major blocks", "[baseband][guppi]") {
    const std::vector<std::byte> payload{
        std::byte{1}, std::byte{2}, std::byte{3}, std::byte{4},
        std::byte{5}, std::byte{6}, std::byte{7}, std::byte{8}};
    const std::array<std::string_view, 8> cards = {
        "OBSNCHAN= 2",      "NPOL    = 1",   "NBITS   = 8",      "BLOCSIZE= 8",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0"};
    const TempFile file(guppi_block(cards, payload));
    GuppiReader reader(file.path());
    CHECK(reader.nsamples() == 2U);
    CHECK(reader.view_native(0) == payload);
    CHECK(reader.header().order == psrio::BasebandOrder::kChannelMajor);
    std::vector<std::byte> block(8);
    REQUIRE(reader.read_block(2, block) == 2U);
    const std::vector<std::byte> expected{
        std::byte{1}, std::byte{2}, std::byte{5}, std::byte{6},
        std::byte{3}, std::byte{4}, std::byte{7}, std::byte{8}};
    CHECK(block == expected);
    reader.seek(0);
    auto samples = reader.read_samples<std::complex<std::int8_t>>(2);
    REQUIRE(samples.size() == 4U);
    CHECK(samples[0] == std::complex<std::int8_t>(1, 2));
    CHECK(samples[1] == std::complex<std::int8_t>(5, 6));
    CHECK(samples[2] == std::complex<std::int8_t>(3, 4));
    CHECK(samples[3] == std::complex<std::int8_t>(7, 8));
    CHECK_THROWS_AS(reader.read_samples<float>(1), psrio::ValidationError);
}

TEST_CASE("GuppiReader drops overlap and continues at the next block",
          "[baseband][guppi]") {
    const std::vector<std::byte> first{
        std::byte{1},
        std::byte{2},
        std::byte{3},
        std::byte{4},
    };
    const std::vector<std::byte> second{
        std::byte{5},
        std::byte{6},
        std::byte{7},
        std::byte{8},
    };
    const std::array<std::string_view, 8> head = {
        "OBSNCHAN= 1", "NPOL    = 1",      "NBITS   = 8",   "BLOCSIZE= 4",
        "OVERLAP = 1", "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 8> next = {
        "OBSNCHAN= 1", "NPOL    = 1",      "NBITS   = 8",   "BLOCSIZE= 4",
        "OVERLAP = 1", "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTIDX  = 1",
    };
    auto bytes      = guppi_block(head, first);
    const auto more = guppi_block(next, second);
    bytes.insert(bytes.end(), more.begin(), more.end());
    const TempFile file(bytes);
    GuppiReader reader(file.path());
    CHECK(reader.nsamples() == 2U);
    auto samples = reader.read_samples<std::complex<std::int8_t>>(2);
    REQUIRE(samples.size() == 2U);
    CHECK(samples[0] == std::complex<std::int8_t>(1, 2));
    CHECK(samples[1] == std::complex<std::int8_t>(5, 6));
}

TEST_CASE("GuppiReader unpacks 16-bit, 4-bit, and 2-bit voltages",
          "[baseband][guppi]") {
    const std::vector<std::byte> wide{
        std::byte{0x02},
        std::byte{0x01},
        std::byte{0x04},
        std::byte{0x03},
    };
    const std::array<std::string_view, 7> wide_cards = {
        "OBSNCHAN= 1",     "NPOL    = 1",   "NBITS   = 16", "BLOCSIZE= 4",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile wide_file(guppi_block(wide_cards, wide));
    auto wide_samples = GuppiReader(wide_file.path())
                            .read_samples<std::complex<std::int16_t>>(1);
    REQUIRE(wide_samples.size() == 1U);
    CHECK(wide_samples[0] == std::complex<std::int16_t>(0x0102, 0x0304));

    const std::vector<std::byte> nibbles{
        std::byte{0x21},
    };
    const std::array<std::string_view, 7> nibble_cards = {
        "OBSNCHAN= 1",     "NPOL    = 1",   "NBITS   = 4", "BLOCSIZE= 1",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile nibble_file(guppi_block(nibble_cards, nibbles));
    auto nibble_samples = GuppiReader(nibble_file.path())
                              .read_samples<std::complex<std::int8_t>>(1);
    REQUIRE(nibble_samples.size() == 1U);
    CHECK(nibble_samples[0] == std::complex<std::int8_t>(2, 1));

    const std::vector<std::byte> packed{
        std::byte{0x14},
        std::byte{0xBE},
    };
    const std::array<std::string_view, 7> packed_cards = {
        "OBSNCHAN= 2",     "NPOL    = 1",   "NBITS   = 2", "BLOCSIZE= 2",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile packed_file(guppi_block(packed_cards, packed));
    auto packed_samples = GuppiReader(packed_file.path())
                              .read_samples<std::complex<std::int8_t>>(2);
    REQUIRE(packed_samples.size() == 4U);
    CHECK(packed_samples[0] == std::complex<std::int8_t>(0, 1));
    CHECK(packed_samples[1] == std::complex<std::int8_t>(-2, -1));
    CHECK(packed_samples[2] == std::complex<std::int8_t>(1, 0));
    CHECK(packed_samples[3] == std::complex<std::int8_t>(-1, -2));
}

TEST_CASE("GuppiReader applies VDIF offset-binary bytes", "[baseband][guppi]") {
    const std::vector<std::byte> payload{
        std::byte{0x00},
        std::byte{0x01},
    };
    const std::array<std::string_view, 8> cards = {
        "OBSNCHAN= 1",     "NPOL    = 1",   "NBITS   = 8",      "BLOCSIZE= 2",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTFMT  = 'VDIF'", "PKTIDX  = 0",
    };
    const TempFile file(guppi_block(cards, payload));
    auto samples =
        GuppiReader(file.path()).read_samples<std::complex<std::int8_t>>(1);
    REQUIRE(samples.size() == 1U);
    CHECK(samples[0] == std::complex<std::int8_t>(
                            0, static_cast<std::int8_t>(0x01U ^ 0x80U)));
}

TEST_CASE("NPOL 4 and NPOL 2 describe the same complex block",
          "[baseband][guppi]") {
    const std::vector<std::byte> payload{
        std::byte{1},
        std::byte{2},
        std::byte{3},
        std::byte{4},
    };
    const std::array<std::string_view, 7> two = {
        "OBSNCHAN= 1",     "NPOL    = 2",   "NBITS   = 8", "BLOCSIZE= 4",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 7> four = {
        "OBSNCHAN= 1",     "NPOL    = 4",   "NBITS   = 8", "BLOCSIZE= 4",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile two_file(guppi_block(two, payload));
    const TempFile four_file(guppi_block(four, payload));
    CHECK(GuppiReader(two_file.path()).nsamples() ==
          GuppiReader(four_file.path()).nsamples());
    CHECK(GuppiReader(four_file.path()).npol() == 2U);
}

TEST_CASE("GuppiReader joins time-split files and handles PKTIDX jumps with "
          "zero-fill",
          "[baseband][guppi]") {
    const std::vector<std::byte> first{std::byte{1}, std::byte{2}};
    const std::vector<std::byte> second{std::byte{3}, std::byte{4}};
    const std::array<std::string_view, 7> head = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8", "BLOCSIZE= 2",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 7> next = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8", "BLOCSIZE= 2",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTIDX  = 1",
    };
    const TempFile file0(guppi_block(head, first));
    const TempFile file1(guppi_block(next, second));
    const std::array<std::filesystem::path, 2> paths = {file0.path(),
                                                        file1.path()};
    GuppiReader reader(paths);
    auto samples = reader.read_samples<std::complex<std::int8_t>>(2);
    REQUIRE(samples.size() == 2U);
    CHECK(samples[0] == std::complex<std::int8_t>(1, 2));
    CHECK(samples[1] == std::complex<std::int8_t>(3, 4));

    const std::array<std::string_view, 7> jumped = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8", "BLOCSIZE= 2",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTIDX  = 5",
    };
    const TempFile gap(guppi_block(jumped, second));
    const std::array<std::filesystem::path, 2> broken = {file0.path(),
                                                         gap.path()};
    GuppiReader gap_reader(broken);
    CHECK(gap_reader.dropped_packets() == 4U);
    CHECK(gap_reader.dropped_samples() == 4U);
    CHECK(gap_reader.nsamples() == 6U);
    auto all_samps = gap_reader.read_samples<std::complex<std::int8_t>>(6);
    REQUIRE(all_samps.size() == 6U);
    CHECK(all_samps[0] == std::complex<std::int8_t>(1, 2));
    CHECK(all_samps[1] == std::complex<std::int8_t>(0, 0));
    CHECK(all_samps[2] == std::complex<std::int8_t>(0, 0));
    CHECK(all_samps[3] == std::complex<std::int8_t>(0, 0));
    CHECK(all_samps[4] == std::complex<std::int8_t>(0, 0));
    CHECK(all_samps[5] == std::complex<std::int8_t>(3, 4));

    // Non-monotonic backwards PKTIDX should throw FormatError
    const std::array<std::string_view, 7> backwards = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8", "BLOCSIZE= 2",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile back(guppi_block(backwards, second));
    const std::array<std::filesystem::path, 2> bad_order = {file1.path(),
                                                            back.path()};
    CHECK_THROWS_AS(GuppiReader(bad_order), psrio::FormatError);
}

TEST_CASE("GuppiReader stitches subbands in frequency order",
          "[baseband][guppi]") {
    const std::vector<std::byte> low_payload{std::byte{1}, std::byte{2}};
    const std::vector<std::byte> high_payload{std::byte{3}, std::byte{4}};
    const std::array<std::string_view, 8> low_cards = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8",      "BLOCSIZE= 2",
        "OBSFREQ = 1000.0", "CHAN_BW = 1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 8> high_cards = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8",      "BLOCSIZE= 2",
        "OBSFREQ = 2000.0", "CHAN_BW = 1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };
    const TempFile high(guppi_block(high_cards, high_payload));
    const TempFile low(guppi_block(low_cards, low_payload));
    const std::array<std::filesystem::path, 2> paths = {high.path(),
                                                        low.path()};
    auto opened = GuppiReader::open(paths, kGapped);
    CHECK(opened.nchan() == 2U);
    CHECK(opened.fch1() == 1000.0);
    CHECK(opened.foff() == 1.0);
    auto samples = opened.read_samples<std::complex<std::int8_t>>(1);
    REQUIRE(samples.size() == 2U);
    CHECK(samples[0] == std::complex<std::int8_t>(1, 2));
    CHECK(samples[1] == std::complex<std::int8_t>(3, 4));

    const std::vector<std::byte> low_band{
        std::byte{11},
        std::byte{1},
        std::byte{22},
        std::byte{2},
    };
    const std::vector<std::byte> high_band{
        std::byte{33},
        std::byte{3},
        std::byte{44},
        std::byte{4},
    };
    const std::array<std::string_view, 8> low_neg = {
        "OBSNCHAN= 2",      "NPOL    = 1",    "NBITS   = 8",      "BLOCSIZE= 4",
        "OBSFREQ = 1000.0", "CHAN_BW = -1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 8> high_neg = {
        "OBSNCHAN= 2",      "NPOL    = 1",    "NBITS   = 8",      "BLOCSIZE= 4",
        "OBSFREQ = 1004.0", "CHAN_BW = -1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };
    const TempFile low_file(guppi_block(low_neg, low_band));
    const TempFile high_file(guppi_block(high_neg, high_band));
    const std::array<std::filesystem::path, 2> negative = {high_file.path(),
                                                           low_file.path()};
    auto reversed = GuppiReader::open(negative, kGapped);
    CHECK(reversed.foff() == -1.0);
    auto native = reversed.read_samples<std::complex<std::int8_t>>(1);
    REQUIRE(native.size() == 4U);
    CHECK(native[0] == std::complex<std::int8_t>(33, 3));
    CHECK(native[1] == std::complex<std::int8_t>(44, 4));
    CHECK(native[2] == std::complex<std::int8_t>(11, 1));
    CHECK(native[3] == std::complex<std::int8_t>(22, 2));

    const std::array<std::string_view, 8> mismatched = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8",      "BLOCSIZE= 2",
        "OBSFREQ = 3000.0", "CHAN_BW = 1.0", "TBIN    = 2.0e-6", "PKTIDX  = 0",
    };
    const TempFile other(guppi_block(mismatched, low_payload));
    const std::array<std::filesystem::path, 2> bad = {low.path(), other.path()};
    CHECK_THROWS_AS(GuppiReader::open(bad, kGapped), psrio::ValidationError);
}

TEST_CASE(
    "DadaReader parses a text header and unpacks real and complex samples",
    "[baseband][dada]") {
    const std::array<std::string_view, 11> lines = {
        "NBIT 8",
        "NDIM 1",
        "NPOL 1",
        "NCHAN 2",
        "TSAMP 1.0",
        "FREQ 1400.0",
        "BW 2.0",
        "SOURCE J1234",
        "UTC_START 2020-01-01-00:00:00",
        "# a comment",
        "TELESCOPE GBT # ignored",
    };
    const std::vector<std::byte> payload{
        std::byte{10},
        std::byte{200},
    };
    const TempFile file(make_dada(lines, payload));
    DadaReader reader(file.path());
    CHECK(reader.tsamp() == 1.0e-6);
    CHECK(reader.fch1() == 1399.5);
    CHECK(reader.foff() == 1.0);
    CHECK(reader.source_name() == "J1234");
    CHECK(reader.telescope() == "GBT");
    CHECK(reader.sample_type() == psrio::SampleType::kUInt8);
    auto samples = reader.read_samples<float>(1);
    REQUIRE(samples.size() == 2U);
    CHECK(samples[0] == 10.0F);
    CHECK(samples[1] == 200.0F);
    CHECK_THROWS_AS(reader.read_samples<std::complex<float>>(1),
                    psrio::ValidationError);

    const std::array<std::string_view, 5> complex_lines = {
        "NBIT 8", "NDIM 2", "NPOL 1", "NCHAN 1", "TSAMP 64.0",
    };
    const std::vector<std::byte> complex_payload{
        std::byte{1},
        std::byte{2},
    };
    const TempFile complex_file(make_dada(complex_lines, complex_payload));
    auto complex_samples = DadaReader(complex_file.path())
                               .read_samples<std::complex<std::int8_t>>(1);
    REQUIRE(complex_samples.size() == 1U);
    CHECK(complex_samples[0] == std::complex<std::int8_t>(1, 2));

    const std::vector<std::byte> wide{
        std::byte{0x02},
        std::byte{0x01},
        std::byte{0x04},
        std::byte{0x03},
    };
    const std::array<std::string_view, 5> wide_lines = {
        "NBIT 16", "NDIM 2", "NPOL 1", "NCHAN 1", "TSAMP 1.0",
    };
    const TempFile wide_file(make_dada(wide_lines, wide));
    auto wide_samples = DadaReader(wide_file.path())
                            .read_samples<std::complex<std::int16_t>>(1);
    REQUIRE(wide_samples.size() == 1U);
    CHECK(wide_samples[0] == std::complex<std::int16_t>(0x0102, 0x0304));

    const std::vector<std::byte> two_bit{std::byte{0xE4}};
    const std::array<std::string_view, 5> two_lines = {
        "NBIT 2", "NDIM 1", "NPOL 1", "NCHAN 4", "TSAMP 1.0",
    };
    const TempFile two_file(make_dada(two_lines, two_bit));
    auto two_samples = DadaReader(two_file.path()).read_samples<std::int8_t>(1);
    REQUIRE(two_samples.size() == 4U);
    CHECK(two_samples[0] == 0);
    CHECK(two_samples[1] == 1);
    CHECK(two_samples[2] == 2);
    CHECK(two_samples[3] == 3);

    const std::vector<std::byte> four_bit{
        std::byte{0x21},
    };
    const std::array<std::string_view, 5> four_lines = {
        "NBIT 4", "NDIM 1", "NPOL 1", "NCHAN 2", "TSAMP 1.0",
    };
    const TempFile four_file(make_dada(four_lines, four_bit));
    auto four_samples =
        DadaReader(four_file.path()).read_samples<std::int8_t>(1);
    REQUIRE(four_samples.size() == 2U);
    CHECK(four_samples[0] == 1);
    CHECK(four_samples[1] == 2);

    const std::vector<std::byte> one_bit{
        std::byte{0xB2},
    };
    const std::array<std::string_view, 5> one_lines = {
        "NBIT 1", "NDIM 1", "NPOL 1", "NCHAN 8", "TSAMP 1.0",
    };
    const TempFile one_file(make_dada(one_lines, one_bit));
    auto one_samples = DadaReader(one_file.path()).read_samples<std::int8_t>(1);
    REQUIRE(one_samples.size() == 8U);
    CHECK(one_samples[0] == 0);
    CHECK(one_samples[1] == 1);
    CHECK(one_samples[4] == 1);
    CHECK(one_samples[7] == 1);
}

TEST_CASE("DadaReader transposes polarization and channel",
          "[baseband][dada]") {
    const std::vector<std::byte> payload{
        std::byte{1},
        std::byte{2},
        std::byte{3},
        std::byte{4},
    };
    const std::array<std::string_view, 6> lines = {
        "NBIT 8", "NDIM 1", "NPOL 2", "NCHAN 2", "TSAMP 1.0", "ORDER TF",
    };
    const TempFile file(make_dada(lines, payload));
    std::vector<std::byte> block(4);
    DadaReader reader(file.path());
    REQUIRE(reader.read_block(1, block) == 1U);
    const std::vector<std::byte> expected{
        std::byte{1},
        std::byte{3},
        std::byte{2},
        std::byte{4},
    };
    CHECK(block == expected);
}

TEST_CASE("DadaReader joins files on OBS_OFFSET and skips OBS_OVERLAP",
          "[baseband][dada]") {
    const std::array<std::string_view, 7> first_lines = {
        "NBIT 8",    "NDIM 1",       "NPOL 1",      "NCHAN 1",
        "TSAMP 1.0", "OBS_OFFSET 0", "FILE_SIZE 4",
    };
    const std::array<std::string_view, 8> second_lines = {
        "NBIT 8",    "NDIM 1",       "NPOL 1",        "NCHAN 1",
        "TSAMP 1.0", "OBS_OFFSET 2", "OBS_OVERLAP 2", "FILE_SIZE 4",
    };
    const std::vector<std::byte> first{
        std::byte{1},
        std::byte{2},
        std::byte{3},
        std::byte{4},
    };
    const std::vector<std::byte> second{
        std::byte{3},
        std::byte{4},
        std::byte{5},
        std::byte{6},
    };
    const TempFile file0(make_dada(first_lines, first));
    const TempFile file1(make_dada(second_lines, second));
    const std::array<std::filesystem::path, 2> paths = {file1.path(),
                                                        file0.path()};
    DadaReader reader(paths);
    auto samples = reader.read_samples<std::int8_t>(6);
    REQUIRE(samples.size() == 6U);
    CHECK(samples[0] == 1);
    CHECK(samples[3] == 4);
    CHECK(samples[4] == 5);
    CHECK(samples[5] == 6);
}

TEST_CASE(
    "DadaReader defaults optional NDIM and NCHAN and supports total FILE_SIZE",
    "[baseband][dada]") {
    // Missing NDIM and NCHAN should default to 1.
    // In make_dada, header_bytes = 256, payload = 4 bytes -> total file size =
    // 260.
    const std::array<std::string_view, 4> lines = {
        "NBIT 8",
        "NPOL 1",
        "TSAMP 1.0",
        "FILE_SIZE 260",
    };
    const std::vector<std::byte> payload{
        std::byte{10},
        std::byte{20},
        std::byte{30},
        std::byte{40},
    };
    const TempFile file(make_dada(lines, payload));
    DadaReader reader(file.path());
    CHECK(reader.nchan() == 1U);
    CHECK(reader.ndim() == 1);
    CHECK(reader.nsamples() == 4U);
    auto samples = reader.read_samples<std::int8_t>(4);
    REQUIRE(samples.size() == 4U);
    CHECK(samples[0] == 10);
    CHECK(samples[3] == 40);
}

TEST_CASE("DadaReader rejects a bad header", "[baseband][dada]") {
    const std::vector<std::byte> tiny(16);
    const TempFile truncated(tiny);
    CHECK_THROWS_AS(DadaReader(truncated.path()), psrio::FormatError);

    std::string text = "HEADER FOO\nHDR_SIZE 64\n# end of header\n";
    std::vector<std::byte> bytes(64);
    std::memcpy(bytes.data(), text.data(), text.size());
    const TempFile wrong(bytes);
    CHECK_THROWS_AS(DadaReader(wrong.path()), psrio::FormatError);

    const std::array<std::string_view, 6> lines = {
        "NBIT 8", "NDIM 1", "NPOL 1", "NCHAN 1", "TSAMP 1.0", "ORDER FT",
    };
    const std::vector<std::byte> payload{std::byte{1}};
    const TempFile ft(make_dada(lines, payload));
    CHECK_THROWS_AS(DadaReader(ft.path()), psrio::FormatError);
}

TEST_CASE("BasebandSource erases GUPPI and DADA readers", "[baseband]") {
    const std::vector<std::byte> guppi_payload{std::byte{9}, std::byte{8}};
    const std::array<std::string_view, 7> cards = {
        "OBSNCHAN= 1",     "NPOL    = 1",   "NBITS   = 8", "BLOCSIZE= 2",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile guppi_file(guppi_block(cards, guppi_payload));
    BasebandSource guppi(GuppiReader(guppi_file.path()));
    auto guppi_samples = guppi.read_samples<std::complex<std::int8_t>>(1);
    REQUIRE(guppi_samples.size() == 1U);
    CHECK(guppi_samples[0] == std::complex<std::int8_t>(9, 8));

    const std::array<std::string_view, 5> lines = {
        "NBIT 8", "NDIM 2", "NPOL 1", "NCHAN 1", "TSAMP 1.0",
    };
    const std::vector<std::byte> dada_payload{std::byte{4}, std::byte{5}};
    const TempFile dada_path(make_dada(lines, dada_payload));
    BasebandSource dada(DadaReader(dada_path.path()));
    auto dada_samples = dada.read_samples<std::complex<float>>(1);
    REQUIRE(dada_samples.size() == 1U);
    CHECK(dada_samples[0] == std::complex<float>(4.0F, 5.0F));
}

TEST_CASE("read_voltages matches FTPRI strides and ascending frequency",
          "[baseband][guppi]") {
    // Two channels, two times, two polarisations. On disk is FTPRI.
    // chan0 times: 10, 11. chan1 times: 20, 21. Each sample is 4 bytes.
    const std::vector<std::byte> payload{
        std::byte{10}, std::byte{1}, std::byte{2}, std::byte{3},
        std::byte{11}, std::byte{1}, std::byte{2}, std::byte{3},
        std::byte{20}, std::byte{1}, std::byte{2}, std::byte{3},
        std::byte{21}, std::byte{1}, std::byte{2}, std::byte{3},
    };
    const std::array<std::string_view, 7> rising = {
        "OBSNCHAN= 2",      "NPOL    = 2",   "NBITS   = 8", "BLOCSIZE= 16",
        "OBSFREQ = 1000.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile rising_file(guppi_block(rising, payload));
    GuppiReader rising_reader(rising_file.path());
    std::vector<std::byte> time_major(16);
    std::vector<std::byte> freq_major(16);
    REQUIRE(rising_reader.read_block(2, time_major) == 2U);
    rising_reader.seek(0);
    REQUIRE(rising_reader.read_voltages(
                2, {.order = psrio::VoltageOrder::kTimeMajor}, time_major) ==
            2U);
    const std::vector<std::byte> time_expected{
        std::byte{10}, std::byte{1}, std::byte{2}, std::byte{3},
        std::byte{20}, std::byte{1}, std::byte{2}, std::byte{3},
        std::byte{11}, std::byte{1}, std::byte{2}, std::byte{3},
        std::byte{21}, std::byte{1}, std::byte{2}, std::byte{3},
    };
    CHECK(time_major == time_expected);
    rising_reader.seek(0);
    REQUIRE(rising_reader.read_voltages(2, {}, freq_major) == 2U);
    CHECK(freq_major == payload);
    // FTPRI: channel stride is 4 elements * nsamps, time stride is 4.
    CHECK(freq_major[0] == std::byte{10});
    CHECK(freq_major[4] == std::byte{11});
    CHECK(freq_major[8] == std::byte{20});

    const std::array<std::string_view, 7> falling = {
        "OBSNCHAN= 2",      "NPOL    = 2",    "NBITS   = 8", "BLOCSIZE= 16",
        "OBSFREQ = 1000.0", "CHAN_BW = -1.0", "PKTIDX  = 0",
    };
    const TempFile falling_file(guppi_block(falling, payload));
    GuppiReader falling_reader(falling_file.path());
    std::vector<std::byte> reversed(16);
    REQUIRE(falling_reader.read_voltages(2, {}, reversed) == 2U);
    const std::vector<std::byte> reversed_expected{
        std::byte{20}, std::byte{1}, std::byte{2}, std::byte{3},
        std::byte{21}, std::byte{1}, std::byte{2}, std::byte{3},
        std::byte{10}, std::byte{1}, std::byte{2}, std::byte{3},
        std::byte{11}, std::byte{1}, std::byte{2}, std::byte{3},
    };
    CHECK(reversed == reversed_expected);
    CHECK(reversed[0] == std::byte{20});
    CHECK(reversed[8] == std::byte{10});

    // Two subbands, one time, negative spacing. Ascending sky frequency is
    // 999.5, 1000.5, 1003.5, 1004.5.
    const std::vector<std::byte> low_payload{
        std::byte{11}, std::byte{0}, std::byte{0}, std::byte{0},
        std::byte{22}, std::byte{0}, std::byte{0}, std::byte{0},
    };
    const std::vector<std::byte> high_payload{
        std::byte{33}, std::byte{0}, std::byte{0}, std::byte{0},
        std::byte{44}, std::byte{0}, std::byte{0}, std::byte{0},
    };
    const std::array<std::string_view, 8> low_cards = {
        "OBSNCHAN= 2",      "NPOL    = 2",    "NBITS   = 8",      "BLOCSIZE= 8",
        "OBSFREQ = 1000.0", "CHAN_BW = -1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 8> high_cards = {
        "OBSNCHAN= 2",      "NPOL    = 2",    "NBITS   = 8",      "BLOCSIZE= 8",
        "OBSFREQ = 1004.0", "CHAN_BW = -1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };
    const TempFile low_file(guppi_block(low_cards, low_payload));
    const TempFile high_file(guppi_block(high_cards, high_payload));
    const std::array<std::filesystem::path, 2> paths = {high_file.path(),
                                                        low_file.path()};
    auto stitched = GuppiReader::open(paths, kGapped);
    std::vector<std::byte> joined(16);
    REQUIRE(stitched.read_voltages(1, {}, joined) == 1U);
    const std::vector<std::byte> joined_expected{
        std::byte{22}, std::byte{0}, std::byte{0}, std::byte{0},
        std::byte{11}, std::byte{0}, std::byte{0}, std::byte{0},
        std::byte{44}, std::byte{0}, std::byte{0}, std::byte{0},
        std::byte{33}, std::byte{0}, std::byte{0}, std::byte{0},
    };
    CHECK(joined == joined_expected);

    const std::array<std::string_view, 7> single = {
        "OBSNCHAN= 1",     "NPOL    = 1",   "NBITS   = 8", "BLOCSIZE= 2",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile one_pol(guppi_block(
        single, std::vector<std::byte>{std::byte{1}, std::byte{2}}));
    std::vector<std::byte> one_dest(2);
    CHECK_THROWS_AS(GuppiReader(one_pol.path()).read_voltages(1, {}, one_dest),
                    psrio::ValidationError);

    const std::array<std::string_view, 7> wide = {
        "OBSNCHAN= 1",     "NPOL    = 2",   "NBITS   = 16", "BLOCSIZE= 8",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const std::vector<std::byte> wide_payload(8);
    const TempFile wide_file(guppi_block(wide, wide_payload));
    std::vector<std::byte> wide_dest(8);
    CHECK_THROWS_AS(
        GuppiReader(wide_file.path()).read_voltages(1, {}, wide_dest),
        psrio::ValidationError);

    const std::array<std::string_view, 8> antennas = {
        "OBSNCHAN= 2", "NANTS   = 2",     "NPOL    = 2",   "NBITS   = 8",
        "BLOCSIZE= 8", "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile antenna_file(guppi_block(antennas, wide_payload));
    CHECK_THROWS_AS(
        GuppiReader(antenna_file.path()).read_voltages(1, {}, wide_dest),
        psrio::ValidationError);
}

TEST_CASE("GuppiReader and FrequencyStitch stream native FTPRI layouts and "
          "subband groups",
          "[baseband][guppi]") {
    // 2 channels, 1 pol (complex -> 2 components per time), 8-bit, 2 time
    // samples Total blocksize = 2 chans * 2 times * 2 components * 1 byte = 8
    // bytes. In GUPPI on-disk FTPRI: chan 0: t0(r,i), t1(r,i) -> 4 bytes chan
    // 1: t0(r,i), t1(r,i) -> 4 bytes
    const std::vector<std::byte> payload_low{
        std::byte{10}, std::byte{11}, std::byte{12}, std::byte{13},
        std::byte{20}, std::byte{21}, std::byte{22}, std::byte{23},
    };
    const std::vector<std::byte> payload_high{
        std::byte{30}, std::byte{31}, std::byte{32}, std::byte{33},
        std::byte{40}, std::byte{41}, std::byte{42}, std::byte{43},
    };

    const std::array<std::string_view, 8> low_cards = {
        "OBSNCHAN= 2",      "NPOL    = 1",   "NBITS   = 8",      "BLOCSIZE= 8",
        "OBSFREQ = 1000.0", "CHAN_BW = 1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 8> high_cards = {
        "OBSNCHAN= 2",      "NPOL    = 1",   "NBITS   = 8",      "BLOCSIZE= 8",
        "OBSFREQ = 1002.0", "CHAN_BW = 1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };

    const TempFile low_file(guppi_block(low_cards, payload_low));
    const TempFile high_file(guppi_block(high_cards, payload_high));

    // 1. Single reader read_native
    GuppiReader single_reader(low_file.path());
    CHECK(single_reader.num_groups() == 1U);
    std::vector<std::byte> native_buf(8);
    REQUIRE(single_reader.read_native(2, native_buf) == 2U);
    CHECK(native_buf == payload_low);

    // 2. Multi-band FrequencyStitch read_groups
    const std::array<std::filesystem::path, 2> paths = {
        high_file.path(),
        low_file.path(),
    };
    auto stitched = GuppiReader::open(paths);
    CHECK(stitched.num_groups() == 2U);
    CHECK(stitched.nchan() == 4U);

    std::vector<std::byte> group0(8);
    std::vector<std::byte> group1(8);
    std::array<std::span<std::byte>, 2> group_spans = {group0, group1};
    REQUIRE(stitched.read_groups(2, group_spans) == 2U);
    CHECK(group0 == payload_low);
    CHECK(group1 == payload_high);

    // Test convenience allocating overload
    stitched.seek(0);
    auto alloc_groups = stitched.read_groups(2);
    REQUIRE(alloc_groups.size() == 2U);
    CHECK(alloc_groups[0] == payload_low);
    CHECK(alloc_groups[1] == payload_high);
}

TEST_CASE("FrequencyStitch orders subband groups in ascending frequency for "
          "negative foff",
          "[baseband][guppi]") {
    // low freq subband: OBSFREQ = 1000.0, CHAN_BW = -1.0, NCHAN = 2
    // channels: 1000.5 MHz (chan 0), 999.5 MHz (chan 1) -> sky freq 999.0 -
    // 1001.0 high freq subband: OBSFREQ = 1004.0, CHAN_BW = -1.0, NCHAN = 2
    // channels: 1004.5 MHz (chan 0), 1003.5 MHz (chan 1) -> sky freq 1003.0 -
    // 1005.0
    const std::vector<std::byte> payload_low{
        std::byte{1},
        std::byte{2},
        std::byte{3},
        std::byte{4},
    };
    const std::vector<std::byte> payload_high{
        std::byte{5},
        std::byte{6},
        std::byte{7},
        std::byte{8},
    };
    const std::array<std::string_view, 8> low_cards = {
        "OBSNCHAN= 2",      "NPOL    = 1",    "NBITS   = 8",      "BLOCSIZE= 4",
        "OBSFREQ = 1000.0", "CHAN_BW = -1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 8> high_cards = {
        "OBSNCHAN= 2",      "NPOL    = 1",    "NBITS   = 8",      "BLOCSIZE= 4",
        "OBSFREQ = 1004.0", "CHAN_BW = -1.0", "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };

    const TempFile low_file(guppi_block(low_cards, payload_low));
    const TempFile high_file(guppi_block(high_cards, payload_high));

    const std::array<std::filesystem::path, 2> paths = {
        high_file.path(),
        low_file.path(),
    };
    auto stitched = GuppiReader::open(paths, kGapped);
    CHECK(stitched.num_groups() == 2U);

    // read_groups should order groups in ascending sky frequency order:
    // group 0 is the 1000 MHz subband, group 1 is the 1004 MHz subband.
    // Within each group, channels must also be in ascending frequency order:
    // payload_low has chan 0 (1000.5 MHz) as {1, 2} and chan 1 (999.5 MHz) as
    // {3, 4}. Ascending order places 999.5 MHz first ({3, 4}) then 1000.5 MHz
    // ({1, 2}).
    const std::vector<std::byte> expected_group0{
        std::byte{3},
        std::byte{4},
        std::byte{1},
        std::byte{2},
    };
    const std::vector<std::byte> expected_group1{
        std::byte{7},
        std::byte{8},
        std::byte{5},
        std::byte{6},
    };
    auto groups = stitched.read_groups(1);
    REQUIRE(groups.size() == 2U);
    CHECK(groups[0] == expected_group0);
    CHECK(groups[1] == expected_group1);
}

TEST_CASE(
    "Baseband readers unpack full range of signed 4-bit and 2-bit voltages",
    "[baseband][signed]") {
    // 4-bit two's complement range is -8 (0x8) to +7 (0x7).
    // GUPPI 4-bit is MSB-first: high nibble is first component, low nibble is
    // second component.
    const std::vector<std::byte> payload4{
        std::byte{0x89},
        std::byte{0xFE},
        std::byte{0x07},
        std::byte{0x16},
    };
    const std::array<std::string_view, 7> cards4 = {
        "OBSNCHAN= 1",     "NPOL    = 1",   "NBITS   = 4", "BLOCSIZE= 4",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile file4(guppi_block(cards4, payload4));
    GuppiReader reader4(file4.path());
    CHECK(reader4.msb_first());
    auto samps4 = reader4.read_samples<std::complex<std::int8_t>>(4);
    REQUIRE(samps4.size() == 4U);
    CHECK(samps4[0] == std::complex<std::int8_t>(-8, -7));
    CHECK(samps4[1] == std::complex<std::int8_t>(-1, -2));
    CHECK(samps4[2] == std::complex<std::int8_t>(0, 7));
    CHECK(samps4[3] == std::complex<std::int8_t>(1, 6));

    // 2-bit two's complement:
    // 00 -> 0, 01 -> 1, 10 -> -2, 11 -> -1
    // With 2 channels and 2 time samples, blocsize is 2 bytes (1 byte per
    // channel): Channel 0 byte (0x4E = 0b01001110):
    //   t0: bits 1..0: 10 (-2), bits 3..2: 11 (-1) -> (-2, -1)
    //   t1: bits 5..4: 00 (0),  bits 7..6: 01 (+1) -> (0, 1)
    // Channel 1 byte (0x39 = 0b00111001):
    //   t0: bits 1..0: 01 (+1), bits 3..2: 10 (-2) -> (1, -2)
    //   t1: bits 5..4: 11 (-1), bits 7..6: 00 (0)  -> (-1, 0)
    const std::vector<std::byte> payload2{
        std::byte{0x4E},
        std::byte{0x39},
    };
    const std::array<std::string_view, 7> cards2 = {
        "OBSNCHAN= 2",     "NPOL    = 1",   "NBITS   = 2", "BLOCSIZE= 2",
        "OBSFREQ = 100.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const TempFile file2(guppi_block(cards2, payload2));
    GuppiReader reader2(file2.path());
    CHECK_FALSE(reader2.msb_first());
    auto samps2 = reader2.read_samples<std::complex<std::int8_t>>(2);
    REQUIRE(samps2.size() == 4U);
    CHECK(samps2[0] == std::complex<std::int8_t>(-2, -1));
    CHECK(samps2[1] == std::complex<std::int8_t>(1, -2));
    CHECK(samps2[2] == std::complex<std::int8_t>(0, 1));
    CHECK(samps2[3] == std::complex<std::int8_t>(-1, 0));
}

TEST_CASE("GuppiReader read_native zero-fills dropped packets",
          "[baseband][guppi]") {
    const std::vector<std::byte> first{
        std::byte{0xAA},
        std::byte{0xBB},
    };
    const std::vector<std::byte> second{
        std::byte{0xCC},
        std::byte{0xDD},
    };
    const std::array<std::string_view, 7> head = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8", "BLOCSIZE= 2",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 7> jumped = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8", "BLOCSIZE= 2",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTIDX  = 3",
    };
    const TempFile file0(guppi_block(head, first));
    const TempFile gap(guppi_block(jumped, second));
    const std::array<std::filesystem::path, 2> paths = {
        file0.path(),
        gap.path(),
    };
    GuppiReader reader(paths);
    CHECK(reader.dropped_packets() == 2U);
    CHECK(reader.dropped_samples() == 2U);
    CHECK(reader.nsamples() == 4U);

    std::vector<std::byte> dest(8);
    REQUIRE(reader.read_native(4, dest) == 4U);
    CHECK(dest[0] == std::byte{0xAA});
    CHECK(dest[1] == std::byte{0xBB});
    CHECK(dest[2] == std::byte{0x00});
    CHECK(dest[3] == std::byte{0x00});
    CHECK(dest[4] == std::byte{0x00});
    CHECK(dest[5] == std::byte{0x00});
    CHECK(dest[6] == std::byte{0xCC});
    CHECK(dest[7] == std::byte{0xDD});
}

TEST_CASE("GuppiReader fills VDIF packet gaps with zero voltage",
          "[baseband][guppi]") {
    // In VDIF offset-binary, on-disk 0x80 is 0 voltage, 0x00 is -128.
    // Gaps must be filled with signed 0 (0x00), NOT 0x80 (-128).
    const std::vector<std::byte> first{
        std::byte{0x80},
        std::byte{0x81},
    };
    const std::vector<std::byte> second{
        std::byte{0x82},
        std::byte{0x83},
    };
    const std::array<std::string_view, 8> head = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8",      "BLOCSIZE= 2",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTFMT  = 'VDIF'", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 8> jumped = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8",      "BLOCSIZE= 2",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTFMT  = 'VDIF'", "PKTIDX  = 2",
    };
    const TempFile file0(guppi_block(head, first));
    const TempFile gap(guppi_block(jumped, second));
    const std::array<std::filesystem::path, 2> paths = {
        file0.path(),
        gap.path(),
    };
    GuppiReader reader(paths);
    CHECK(reader.dropped_packets() == 1U);
    CHECK(reader.nsamples() == 3U);

    auto samps = reader.read_samples<std::complex<std::int8_t>>(3);
    REQUIRE(samps.size() == 3U);
    // 0x80 ^ 0x80 = 0, 0x81 ^ 0x80 = 1
    CHECK(samps[0] == std::complex<std::int8_t>(0, 1));
    // Gap sample must be signed 0, NOT -128!
    CHECK(samps[1] == std::complex<std::int8_t>(0, 0));
    // 0x82 ^ 0x80 = 2, 0x83 ^ 0x80 = 3
    CHECK(samps[2] == std::complex<std::int8_t>(2, 3));
}

TEST_CASE("GuppiReader rejects absurdly large PKTIDX jumps",
          "[baseband][guppi]") {
    const std::vector<std::byte> payload{
        std::byte{1},
        std::byte{2},
    };
    const std::array<std::string_view, 7> head = {
        "OBSNCHAN= 1",      "NPOL    = 1",   "NBITS   = 8", "BLOCSIZE= 2",
        "OBSFREQ = 1400.0", "CHAN_BW = 1.0", "PKTIDX  = 0",
    };
    const std::array<std::string_view, 7> absurd = {
        "OBSNCHAN= 1",        "NPOL    = 1",      "NBITS   = 8",
        "BLOCSIZE= 2",        "OBSFREQ = 1400.0", "CHAN_BW = 1.0",
        "PKTIDX  = 50000000",
    };
    const TempFile file0(guppi_block(head, payload));
    const TempFile gap(guppi_block(absurd, payload));
    const std::array<std::filesystem::path, 2> paths = {
        file0.path(),
        gap.path(),
    };
    CHECK_THROWS_AS(GuppiReader(paths), psrio::FormatError);
}

namespace {

// Two dual-pol 8-bit complex channels: 4 bytes per channel and sample.
constexpr std::uint64_t kSlot = 4;

std::vector<std::byte> counting_bytes(std::size_t count, int first) {
    std::vector<std::byte> out(count);
    for (std::size_t index = 0; index < count; ++index) {
        out[index] = static_cast<std::byte>(first + static_cast<int>(index));
    }
    return out;
}

// `packed` holds `got` samples per channel (FTPRI). The group read laid out
// for `nsamps` must hold the same bytes per channel and zeros after them.
void check_spread(std::span<const std::byte> group,
                  std::span<const std::byte> packed,
                  std::uint64_t nchan,
                  std::uint64_t got,
                  std::uint64_t nsamps) {
    REQUIRE(group.size() == nchan * nsamps * kSlot);
    for (std::uint64_t channel = 0; channel < nchan; ++channel) {
        for (std::uint64_t index = 0; index < nsamps * kSlot; ++index) {
            const auto value = group[(channel * nsamps * kSlot) + index];
            if (index < got * kSlot) {
                CHECK(value == packed[(channel * got * kSlot) + index]);
            } else {
                CHECK(value == std::byte{0});
            }
        }
    }
}

std::array<std::string_view, 8> dual_pol_cards(std::string_view obsfreq,
                                               std::string_view chan_bw) {
    return {"OBSNCHAN= 2", "NPOL    = 2", "NBITS   = 8",      "BLOCSIZE= 24",
            obsfreq,       chan_bw,       "TBIN    = 1.0e-6", "PKTIDX  = 0"};
}

} // namespace

TEST_CASE("read_groups keeps the nsamps channel stride on a short read",
          "[baseband][groups]") {
    // 3 samples are left; 4 are asked for in FTPRI order.
    const psrio::VoltageRead how{.order = psrio::VoltageOrder::kFreqMajor,
                                 .frequency_ascending = false};

    SECTION("GUPPI") {
        const auto payload = counting_bytes(24, 1);
        const TempFile file(guppi_block(
            dual_pol_cards("OBSFREQ = 1000.0", "CHAN_BW = 1.0"), payload));
        GuppiReader reader(file.path());
        CHECK(reader.native_block_nsamps() == 3U);
        CHECK(reader.group_nchans(how) == std::vector<std::uint64_t>{2});

        std::vector<std::byte> group(32, std::byte{0xFF});
        std::array<std::span<std::byte>, 1> spans{group};
        REQUIRE(reader.read_groups(4, how, spans) == 3U);
        check_spread(group, payload, 2, 3, 4);

        // A buffer sized for the samples left, not for nsamps, is refused
        // rather than written past its end.
        reader.rewind();
        std::vector<std::byte> small(24);
        std::array<std::span<std::byte>, 1> small_spans{small};
        CHECK_THROWS_AS(reader.read_groups(4, how, small_spans),
                        psrio::ValidationError);
        CHECK(reader.tell() == 0U);

        // At the end, the whole buffer is zeroed.
        reader.seek(3);
        std::ranges::fill(group, std::byte{0xFF});
        CHECK(reader.read_groups(4, how, spans) == 0U);
        CHECK(std::ranges::all_of(
            group, [](std::byte b) { return b == std::byte{0}; }));
    }

    SECTION("Memory") {
        auto header          = complex_header(2, 8);
        header.npol          = 2;
        const auto canonical = counting_bytes(24, 1);
        MemoryBaseband reference(header, canonical);
        std::vector<std::byte> packed(24);
        REQUIRE(reference.read_voltages(3, how, packed) == 3U);

        MemoryBaseband reader(header, canonical);
        CHECK(reader.native_block_nsamps() == 0U);
        // A larger buffer is accepted; only the first nsamps * stride bytes
        // are written.
        std::vector<std::byte> group(40, std::byte{0xFF});
        std::array<std::span<std::byte>, 1> spans{group};
        REQUIRE(reader.read_groups(4, how, spans) == 3U);
        check_spread(std::span<const std::byte>(group).first(32), packed, 2, 3,
                     4);
        CHECK(group[32] == std::byte{0xFF});
    }

    SECTION("DADA") {
        const std::array<std::string_view, 5> lines = {
            "NBIT 8", "NDIM 2", "NPOL 2", "NCHAN 2", "TSAMP 1.0",
        };
        const auto payload = counting_bytes(24, 1);
        const TempFile file(make_dada(lines, payload));
        DadaReader reference(file.path());
        std::vector<std::byte> packed(24);
        REQUIRE(reference.read_voltages(3, how, packed) == 3U);

        DadaReader reader(file.path());
        CHECK(reader.native_block_nsamps() == 0U);
        std::vector<std::byte> group(32, std::byte{0xFF});
        std::array<std::span<std::byte>, 1> spans{group};
        REQUIRE(reader.read_groups(4, how, spans) == 3U);
        check_spread(group, packed, 2, 3, 4);
    }
}

TEST_CASE("FrequencyStitch reads groups in recorded or ascending order",
          "[baseband][groups][guppi]") {
    // Descending adjacent bands: high band 1002 MHz, low band 1000 MHz, 2
    // channels each, 3 samples. Channel c of a band is payload bytes
    // [12c, 12c + 12).
    const auto low  = counting_bytes(24, 1);
    const auto high = counting_bytes(24, 101);
    const TempFile low_file(
        guppi_block(dual_pol_cards("OBSFREQ = 1000.0", "CHAN_BW = -1.0"), low));
    const TempFile high_file(guppi_block(
        dual_pol_cards("OBSFREQ = 1002.0", "CHAN_BW = -1.0"), high));
    const std::array<std::filesystem::path, 2> paths = {low_file.path(),
                                                        high_file.path()};
    auto stitched                                    = GuppiReader::open(paths);
    CHECK(stitched.native_block_nsamps() == 3U);

    const auto reversed = [](std::span<const std::byte> band) {
        std::vector<std::byte> out(band.begin() + 12, band.end());
        out.insert(out.end(), band.begin(), band.begin() + 12);
        return out;
    };

    SECTION("recorded order needs no reordering") {
        const psrio::VoltageRead native{.frequency_ascending = false};
        CHECK(stitched.group_nchans(native) ==
              std::vector<std::uint64_t>{2, 2});
        const auto groups = stitched.read_groups(3, native);
        REQUIRE(groups.size() == 2U);
        CHECK(groups[0] == high);
        CHECK(groups[1] == low);
    }

    SECTION("ascending order reverses bands and channels") {
        const auto groups = stitched.read_groups(3);
        REQUIRE(groups.size() == 2U);
        CHECK(groups[0] == reversed(low));
        CHECK(groups[1] == reversed(high));
    }

    SECTION("a short read keeps the nsamps stride in every group") {
        const psrio::VoltageRead native{.frequency_ascending = false};
        stitched.seek(1);
        std::vector<std::byte> group0(32, std::byte{0xFF});
        std::vector<std::byte> group1(32, std::byte{0xFF});
        std::array<std::span<std::byte>, 2> spans{group0, group1};
        REQUIRE(stitched.read_groups(4, native, spans) == 2U);
        CHECK(stitched.tell() == 3U);

        // Samples 1 and 2 of each channel.
        const auto tail = [](std::span<const std::byte> band) {
            std::vector<std::byte> out;
            for (std::size_t channel = 0; channel < 2; ++channel) {
                const auto from = band.begin() + static_cast<std::ptrdiff_t>(
                                                     (channel * 12) + 4);
                out.insert(out.end(), from, from + 8);
            }
            return out;
        };
        check_spread(group0, tail(high), 2, 2, 4);
        check_spread(group1, tail(low), 2, 2, 4);
    }
}

namespace {

// One dual-pol 8-bit channel, 4 samples (16 bytes) per block, 2 samples per
// packet, so PKTIDX advances by 2 per block. Block k of a band holds bytes
// first + 16k .. first + 16k + 15.
std::vector<std::byte> counted_band(std::string_view obsfreq,
                                    std::string_view stt_smjd,
                                    std::int64_t first_pktidx,
                                    std::size_t nblocks,
                                    int first) {
    std::vector<std::byte> out;
    for (std::size_t block = 0; block < nblocks; ++block) {
        const auto pktidx =
            "PKTIDX  = " +
            std::to_string(first_pktidx +
                           (2 * static_cast<std::int64_t>(block)));
        const std::array<std::string_view, 12> cards = {
            "OBSNCHAN= 1",   "NPOL    = 2",      "NBITS   = 8",
            "BLOCSIZE= 16",  "PKTSIZE = 8",      obsfreq,
            "CHAN_BW = 1.0", "TBIN    = 1.0e-6", "STT_IMJD= 60534",
            stt_smjd,        "STT_OFFS= 0.0",    pktidx,
        };
        const auto bytes = guppi_block(
            cards, counting_bytes(16, first + (16 * static_cast<int>(block))));
        out.insert(out.end(), bytes.begin(), bytes.end());
    }
    return out;
}

} // namespace

TEST_CASE("FrequencyStitch aligns GUPPI bands on their packet counters",
          "[baseband][stitch][guppi]") {
    const std::string_view smjd = "STT_SMJD= 37311";

    SECTION("a late start and an early end trim to the common span") {
        // Band A: PKTIDX 0, 2, 4 (samples 0..11). Band B: PKTIDX 2, 4, 6
        // (samples 4..15). Common span: samples 4..11.
        const TempFile a(counted_band("OBSFREQ = 1000.0", smjd, 0, 3, 1));
        const TempFile b(counted_band("OBSFREQ = 1001.0", smjd, 2, 3, 101));
        const std::array<std::filesystem::path, 2> paths = {b.path(), a.path()};
        auto stitched = GuppiReader::open(paths);
        CHECK(stitched.nsamples() == 8U);
        CHECK(stitched.nchan() == 2U);
        GuppiReader band_b(b.path());
        CHECK(stitched.tstart() == band_b.tstart());

        auto groups = stitched.read_groups(10);
        REQUIRE(groups.size() == 2U);
        // Asked for 10, got 8: samples 8 and 9 of each group are zero.
        auto expected_a = counting_bytes(32, 1 + 16);
        auto expected_b = counting_bytes(32, 101);
        expected_a.resize(40);
        expected_b.resize(40);
        CHECK(groups[0] == expected_a);
        CHECK(groups[1] == expected_b);

        stitched.seek(5);
        const auto later = stitched.read_groups(1);
        CHECK(later[0] == counting_bytes(4, 1 + 16 + 20));
        CHECK(later[1] == counting_bytes(4, 101 + 20));
    }

    SECTION("an uneven end alone trims the longer band") {
        const TempFile a(counted_band("OBSFREQ = 1000.0", smjd, 0, 3, 1));
        const TempFile b(counted_band("OBSFREQ = 1001.0", smjd, 0, 2, 101));
        const std::array<std::filesystem::path, 2> paths = {a.path(), b.path()};
        const auto stitched = GuppiReader::open(paths);
        CHECK(stitched.nsamples() == 8U);
        GuppiReader band_a(a.path());
        CHECK(stitched.tstart() == band_a.tstart());
    }

    SECTION("bands that never overlap in time are refused") {
        const TempFile a(counted_band("OBSFREQ = 1000.0", smjd, 0, 2, 1));
        const TempFile b(counted_band("OBSFREQ = 1001.0", smjd, 4, 2, 101));
        const std::array<std::filesystem::path, 2> paths = {a.path(), b.path()};
        CHECK_THROWS_AS(GuppiReader::open(paths), psrio::ValidationError);
    }

    SECTION("counters that disagree with the start times are refused") {
        const TempFile a(counted_band("OBSFREQ = 1000.0", smjd, 0, 2, 1));
        const TempFile b(
            counted_band("OBSFREQ = 1001.0", "STT_SMJD= 37312", 0, 2, 101));
        const std::array<std::filesystem::path, 2> paths = {a.path(), b.path()};
        CHECK_THROWS_AS(GuppiReader::open(paths), psrio::ValidationError);
    }
}

TEST_CASE("FrequencyStitch requires bands that meet in frequency",
          "[baseband][stitch][guppi]") {
    const std::string_view smjd = "STT_SMJD= 37311";
    const TempFile low(counted_band("OBSFREQ = 1000.0", smjd, 0, 1, 1));
    const TempFile gap(counted_band("OBSFREQ = 1002.0", smjd, 0, 1, 101));
    const TempFile overlap(counted_band("OBSFREQ = 1000.5", smjd, 0, 1, 101));
    const std::array<std::filesystem::path, 2> gapped     = {low.path(),
                                                             gap.path()};
    const std::array<std::filesystem::path, 2> overlapped = {low.path(),
                                                             overlap.path()};
    CHECK_THROWS_AS(GuppiReader::open(gapped), psrio::ValidationError);
    CHECK_THROWS_AS(GuppiReader::open(overlapped), psrio::ValidationError);
    CHECK(GuppiReader::open(gapped, kGapped).nchan() == 2U);
}

TEST_CASE("FrequencyStitch aligns bands without counters on tstart",
          "[baseband][stitch]") {
    // Two adjacent single-channel bands, 6 samples each; band B starts two
    // samples after band A.
    auto header_a   = complex_header(1, 8);
    auto header_b   = complex_header(1, 8);
    header_b.fch1   = 1001.0;
    header_a.tstart = 1.0;
    header_b.tstart = 1.0 + (2.0 * header_a.tsamp / 86400.0);

    std::vector<BasebandSource> bands;
    bands.emplace_back(MemoryBaseband(header_a, counting_bytes(12, 1)));
    bands.emplace_back(MemoryBaseband(header_b, counting_bytes(12, 101)));
    FrequencyStitch stitch(std::move(bands));
    CHECK(stitch.band_offsets() == std::vector<std::uint64_t>{2, 0});
    CHECK(stitch.nsamples() == 4U);
    CHECK(stitch.tstart() == header_b.tstart);
    const auto samples = stitch.read_samples<std::complex<std::int8_t>>(1);
    REQUIRE(samples.size() == 2U);
    CHECK(samples[0] == std::complex<std::int8_t>(5, 6));
    CHECK(samples[1] == std::complex<std::int8_t>(101, 102));

    // Half a sample apart is not on a common grid.
    header_b.tstart = 1.0 + (2.5 * header_a.tsamp / 86400.0);
    std::vector<BasebandSource> uneven;
    uneven.emplace_back(MemoryBaseband(header_a, counting_bytes(12, 1)));
    uneven.emplace_back(MemoryBaseband(header_b, counting_bytes(12, 101)));
    CHECK_THROWS_AS(FrequencyStitch(std::move(uneven)), psrio::ValidationError);
}

TEST_CASE("GuppiReader selects a channel range without reading the rest",
          "[baseband][select][guppi]") {
    // Four dual-pol 8-bit channels, 3 samples: channel c is bytes
    // [12c, 12c + 12) on disk.
    const std::array<std::string_view, 8> cards = {
        "OBSNCHAN= 4",      "NPOL    = 2",      "NBITS   = 8",
        "BLOCSIZE= 48",     "OBSFREQ = 1000.0", "CHAN_BW = -1.0",
        "TBIN    = 1.0e-6", "PKTIDX  = 0",
    };
    const auto payload = counting_bytes(48, 1);
    const TempFile file(guppi_block(cards, payload));
    GuppiReader full(file.path());
    std::vector<std::byte> canonical(48);
    REQUIRE(full.read_block(3, canonical) == 3U);

    GuppiReader reader(file.path());
    reader.select_channels(1, 3);
    CHECK(reader.nchan() == 2U);
    CHECK(reader.fch1() == full.fch1() - 1.0);
    CHECK(reader.foff() == -1.0);
    CHECK(reader.bandwidth() == 2.0);
    CHECK(reader.center_frequency() == full.fch1() - 1.5);
    CHECK(reader.bytes_per_sample() == 8U);
    CHECK(reader.nsamples() == 3U);

    const psrio::VoltageRead native{.frequency_ascending = false};
    const auto groups = reader.read_groups(3, native);
    CHECK(groups[0] ==
          std::vector<std::byte>(payload.begin() + 12, payload.begin() + 36));

    // Time-major reads see the same two channels.
    reader.rewind();
    std::vector<std::byte> sliced(24);
    REQUIRE(reader.read_block(3, sliced) == 3U);
    for (std::size_t time = 0; time < 3; ++time) {
        for (std::size_t index = 0; index < 8; ++index) {
            CHECK(sliced[(time * 8) + index] ==
                  canonical[(time * 16) + 4 + index]);
        }
    }

    // A second selection is relative to the first.
    reader.select_channels(1, 2);
    CHECK(reader.fch1() == full.fch1() - 2.0);
    CHECK(reader.read_groups(3, native)[0] ==
          std::vector<std::byte>(payload.begin() + 24, payload.begin() + 36));

    CHECK_THROWS_AS(reader.select_channels(0, 2), psrio::ValidationError);
    CHECK_THROWS_AS(reader.select_channels(1, 1), psrio::ValidationError);
}

TEST_CASE("Selected channels keep packet-gap zero fill",
          "[baseband][select][guppi]") {
    // One dual-pol 8-bit channel per band would leave nothing to drop, so
    // use two channels and keep the second. Blocks of 4 samples, PKTIDX
    // 0 then 4 (one block lost).
    const auto block = [](std::string_view pktidx, int first) {
        const std::array<std::string_view, 9> cards = {
            "OBSNCHAN= 2",   "NPOL    = 2",      "NBITS   = 8",
            "BLOCSIZE= 32",  "PKTSIZE = 16",     "OBSFREQ = 1000.0",
            "CHAN_BW = 1.0", "TBIN    = 1.0e-6", pktidx,
        };
        return guppi_block(cards, counting_bytes(32, first));
    };
    auto bytes        = block("PKTIDX  = 0", 1);
    const auto second = block("PKTIDX  = 4", 101);
    bytes.insert(bytes.end(), second.begin(), second.end());
    const TempFile file(bytes);
    GuppiReader reader(file.path());
    REQUIRE(reader.nsamples() == 12U);
    reader.select_channels(1, 2);
    const auto group =
        reader.read_groups(12, {.frequency_ascending = false})[0];
    REQUIRE(group.size() == 48U);
    auto expected = counting_bytes(16, 1 + 16);
    expected.resize(32);
    const auto last = counting_bytes(16, 101 + 16);
    expected.insert(expected.end(), last.begin(), last.end());
    CHECK(group == expected);
}

TEST_CASE("MemoryBaseband selects channels", "[baseband][select]") {
    const auto header = complex_header(3, 8);
    // Canonical time-major: 2 samples x 3 channels x 2 bytes.
    MemoryBaseband reader(header, counting_bytes(12, 1));
    reader.select_channels(1, 3);
    CHECK(reader.nchan() == 2U);
    CHECK(reader.fch1() == 1001.0);
    CHECK(reader.nsamples() == 2U);
    const auto samples = reader.read_samples<std::complex<std::int8_t>>(2);
    REQUIRE(samples.size() == 4U);
    CHECK(samples[0] == std::complex<std::int8_t>(3, 4));
    CHECK(samples[1] == std::complex<std::int8_t>(5, 6));
    CHECK(samples[2] == std::complex<std::int8_t>(9, 10));
    CHECK(samples[3] == std::complex<std::int8_t>(11, 12));
}

TEST_CASE("FrequencyStitch selects channels across bands",
          "[baseband][select][stitch]") {
    // Two adjacent descending bands of two channels: stitched recorded order
    // is high band (1002) then low band (1000).
    const auto low  = counting_bytes(24, 1);
    const auto high = counting_bytes(24, 101);
    const TempFile low_file(
        guppi_block(dual_pol_cards("OBSFREQ = 1000.0", "CHAN_BW = -1.0"), low));
    const TempFile high_file(guppi_block(
        dual_pol_cards("OBSFREQ = 1002.0", "CHAN_BW = -1.0"), high));
    const std::array<std::filesystem::path, 2> paths = {low_file.path(),
                                                        high_file.path()};
    const psrio::VoltageRead native{.frequency_ascending = false};

    SECTION("a range across the join keeps one channel of each band") {
        auto stitched   = GuppiReader::open(paths);
        const auto fch1 = stitched.fch1();
        stitched.select_channels(1, 3);
        CHECK(stitched.nchan() == 2U);
        CHECK(stitched.num_groups() == 2U);
        CHECK(stitched.fch1() == fch1 - 1.0);
        const auto groups = stitched.read_groups(3, native);
        CHECK(groups[0] ==
              std::vector<std::byte>(high.begin() + 12, high.end()));
        CHECK(groups[1] ==
              std::vector<std::byte>(low.begin(), low.begin() + 12));
    }

    SECTION("a range inside one band drops the other") {
        auto stitched = GuppiReader::open(paths);
        stitched.select_channels(2, 4);
        CHECK(stitched.num_groups() == 1U);
        CHECK(stitched.read_groups(3, native)[0] == low);
    }

    SECTION("open keeps channels whose centre is in a frequency range") {
        // Channel centres: 1002.5, 1001.5 (high band); 1000.5, 999.5 (low).
        psrio::BasebandOpenOptions options;
        options.freq_range_mhz = std::pair{1000.0, 1002.0};
        const auto stitched    = GuppiReader::open(paths, options);
        CHECK(stitched.nchan() == 2U);
        CHECK(stitched.fch1() == 1001.5);
        CHECK(stitched.group_nchans(native) ==
              std::vector<std::uint64_t>{1, 1});

        options.freq_range_mhz = std::pair{999.0, 1001.0};
        const auto low_only    = GuppiReader::open(paths, options);
        CHECK(low_only.num_groups() == 1U);
        CHECK(low_only.nchan() == 2U);

        options.freq_range_mhz = std::pair{500.0, 600.0};
        CHECK_THROWS_AS(GuppiReader::open(paths, options),
                        psrio::ValidationError);
    }
}

TEST_CASE("DadaReader reports channel selection as unsupported",
          "[baseband][select][dada]") {
    const std::array<std::string_view, 5> lines = {
        "NBIT 8", "NDIM 2", "NPOL 2", "NCHAN 2", "TSAMP 1.0",
    };
    const TempFile file(make_dada(lines, counting_bytes(24, 1)));
    DadaReader reader(file.path());
    CHECK_THROWS_AS(reader.select_channels(0, 1), psrio::ValidationError);
}

namespace {

// Like counted_band, with an explicit PKTIDX per recorded block.
std::vector<std::byte> band_with_packets(std::string_view obsfreq,
                                         std::span<const std::int64_t> pktidx,
                                         int first) {
    std::vector<std::byte> out;
    for (std::size_t block = 0; block < pktidx.size(); ++block) {
        const auto card = "PKTIDX  = " + std::to_string(pktidx[block]);
        const std::array<std::string_view, 12> cards = {
            "OBSNCHAN= 1",     "NPOL    = 2",      "NBITS   = 8",
            "BLOCSIZE= 16",    "PKTSIZE = 8",      obsfreq,
            "CHAN_BW = 1.0",   "TBIN    = 1.0e-6", "STT_IMJD= 60534",
            "STT_SMJD= 37311", "STT_OFFS= 0.0",    card,
        };
        const auto bytes = guppi_block(
            cards, counting_bytes(16, first + (16 * static_cast<int>(block))));
        out.insert(out.end(), bytes.begin(), bytes.end());
    }
    return out;
}

} // namespace

TEST_CASE("gap_spans reports zero-filled packet gaps",
          "[baseband][gaps][guppi]") {
    SECTION("one band") {
        // Blocks at PKTIDX 0, 2, 6: the block at 4 (samples 8..11) is lost.
        const std::array<std::int64_t, 3> packets = {0, 2, 6};
        const TempFile file(band_with_packets("OBSFREQ = 1000.0", packets, 1));
        const GuppiReader reader(file.path());
        REQUIRE(reader.nsamples() == 16U);
        using Spans = std::vector<psrio::SampleSpan>;
        CHECK(reader.gap_spans(0, 16) == Spans{{8, 4}});
        CHECK(reader.gap_spans(9, 2) == Spans{{9, 2}});
        CHECK(reader.gap_spans(10, 100) == Spans{{10, 2}});
        CHECK(reader.gap_spans(0, 8).empty());
        CHECK(reader.gap_spans(12, 4).empty());
        CHECK(reader.gap_spans(40, 4).empty());
    }

    SECTION("stitched bands report the union in stitched samples") {
        // Band A covers samples 0..15 and loses 8..11. Band B covers 4..19
        // and loses 12..15. The common span is 4..15, so stitched sample s
        // is absolute sample s + 4.
        const std::array<std::int64_t, 3> a_packets = {0, 2, 6};
        const std::array<std::int64_t, 3> b_packets = {2, 4, 8};
        const TempFile a(band_with_packets("OBSFREQ = 1000.0", a_packets, 1));
        const TempFile b(band_with_packets("OBSFREQ = 1001.0", b_packets, 101));
        const std::array<std::filesystem::path, 2> paths = {a.path(), b.path()};
        auto stitched = GuppiReader::open(paths);
        REQUIRE(stitched.nsamples() == 12U);
        using Spans = std::vector<psrio::SampleSpan>;
        CHECK(stitched.gap_spans(0, 12) == Spans{{4, 8}});
        CHECK(stitched.gap_spans(0, 6) == Spans{{4, 2}});
        CHECK(stitched.gap_spans(9, 3) == Spans{{9, 3}});
        CHECK(stitched.dropped_samples() == 8U);

        // The reported spans read back as zeros in the gapped band.
        const auto groups = stitched.read_groups(12);
        for (std::size_t sample = 4; sample < 8; ++sample) {
            for (std::size_t byte = 0; byte < 4; ++byte) {
                CHECK(groups[0][(sample * 4) + byte] == std::byte{0});
            }
        }
    }

    SECTION("gaps past the common span are not reported") {
        // Band B ends early, so band A's lost block (samples 8..11) lies past
        // the stitched end at sample 8.
        const std::array<std::int64_t, 3> a_packets = {0, 2, 6};
        const std::array<std::int64_t, 2> b_packets = {0, 2};
        const TempFile a(band_with_packets("OBSFREQ = 1000.0", a_packets, 1));
        const TempFile b(band_with_packets("OBSFREQ = 1001.0", b_packets, 101));
        const std::array<std::filesystem::path, 2> paths = {a.path(), b.path()};
        const auto stitched = GuppiReader::open(paths);
        REQUIRE(stitched.nsamples() == 8U);
        CHECK(stitched.gap_spans(0, 100).empty());
        CHECK(stitched.gap_spans(20, 4).empty());
        CHECK(stitched.dropped_samples() == 0U);
        CHECK(stitched.dropped_packets() == 2U);
    }

    SECTION("readers without packets report none") {
        const MemoryBaseband memory(complex_header(1, 8), counting_bytes(8, 1));
        CHECK(memory.gap_spans(0, 4).empty());
    }
}

namespace {

#if defined(__linux__)
std::size_t open_descriptors() {
    std::size_t count = 0;
    for ([[maybe_unused]] const auto& entry :
         std::filesystem::directory_iterator("/proc/self/fd")) {
        ++count;
    }
    return count;
}
#endif

} // namespace

TEST_CASE("GuppiReader rejects a start sample that overflows",
          "[baseband][guppi]") {
    // Two samples per packet.
    const std::array<std::int64_t, 1> usual = {1000};
    const TempFile file(band_with_packets("OBSFREQ = 1000.0", usual, 1));
    CHECK(GuppiReader(file.path()).packet_start_sample() == 2000);
    constexpr std::int64_t kLarge = 4'611'686'018'427'387'904; // 2^62
    for (const std::int64_t packet : {kLarge, -kLarge}) {
        const std::array<std::int64_t, 1> packets = {packet};
        const TempFile bad(band_with_packets("OBSFREQ = 1000.0", packets, 1));
        const GuppiReader reader(bad.path());
        CHECK_THROWS_AS(reader.packet_start_sample(), psrio::FormatError);
    }
}

TEST_CASE("GuppiReader streams many files with few open descriptors",
          "[baseband][guppi][files]") {
    // 64 files of two blocks each: PKTIDX runs 0, 2, ..., 254.
    std::vector<std::unique_ptr<TempFile>> files;
    std::vector<std::filesystem::path> paths;
    for (std::int64_t file = 0; file < 64; ++file) {
        const std::array<std::int64_t, 2> packets = {4 * file, (4 * file) + 2};
        files.push_back(std::make_unique<TempFile>(band_with_packets(
            "OBSFREQ = 1000.0", packets, static_cast<int>(file % 7))));
        paths.push_back(files.back()->path());
    }
#if defined(__linux__)
    const auto before = open_descriptors();
#endif
    GuppiReader reader(paths);
    CHECK(reader.open_files() == 0U);
    CHECK(reader.nsamples() == std::uint64_t{512});
#if defined(__linux__)
    CHECK(open_descriptors() == before);
#endif
    std::vector<std::byte> block(12);
    std::size_t most_open = 0;
    while (reader.read_native(3, block) > 0U) {
        most_open = std::max(most_open, reader.open_files());
#if defined(__linux__)
        CHECK(open_descriptors() <= before + 2U);
#endif
    }
    CHECK(most_open == 2U);
    CHECK(reader.tell() == std::uint64_t{512});
}

TEST_CASE("GuppiReader checks headers it indexed from a file's ends",
          "[baseband][guppi][files]") {
    // Equal blocks whose first and last headers agree, but the middle
    // block's PKTIDX is wrong: opening succeeds; reading that block fails.
    const std::array<std::int64_t, 3> packets = {0, 3, 4};
    const TempFile file(band_with_packets("OBSFREQ = 1000.0", packets, 1));
    GuppiReader reader(file.path());
    CHECK(reader.nsamples() == 12U);
    std::vector<std::byte> first(16);
    REQUIRE(reader.read_native(4, first) == 4U);
    CHECK(first == counting_bytes(16, 1));
    std::vector<std::byte> middle(16);
    CHECK_THROWS_AS(reader.read_native(4, middle), psrio::FormatError);
}

TEST_CASE("GuppiReader walks every header when blocks differ in size",
          "[baseband][guppi][files]") {
    // The first header is one card longer, so the file is not a whole
    // number of equal blocks and every header is read at open.
    const std::array<std::int64_t, 2> rest = {2, 4};
    std::vector<std::byte> bytes;
    {
        const std::array<std::string_view, 13> cards = {
            "OBSNCHAN= 1",
            "NPOL    = 2",
            "NBITS   = 8",
            "BLOCSIZE= 16",
            "PKTSIZE = 8",
            "OBSFREQ = 1000.0",
            "CHAN_BW = 1.0",
            "TBIN    = 1.0e-6",
            "STT_IMJD= 60534",
            "STT_SMJD= 37311",
            "STT_OFFS= 0.0",
            "PKTIDX  = 0",
            "COMMENT = longer first header",
        };
        bytes = guppi_block(cards, counting_bytes(16, 201));
    }
    const auto tail = band_with_packets("OBSFREQ = 1000.0", rest, 1);
    bytes.insert(bytes.end(), tail.begin(), tail.end());
    const TempFile file(bytes);
    GuppiReader reader(file.path());
    CHECK(reader.nsamples() == 12U);
    CHECK(reader.dropped_samples() == 0U);
    std::vector<std::byte> all(48);
    REQUIRE(reader.read_native(12, all) == 12U);
    for (std::size_t index = 0; index < 4; ++index) {
        CHECK(all[index * 4] == static_cast<std::byte>(201 + (index * 4)));
        CHECK(all[16 + (index * 4)] == static_cast<std::byte>(1 + (index * 4)));
    }
}

// Hidden ("[.]"): tests ask for one thread; run by hand with
// `psrio_tests "[threads]"`.
TEST_CASE("FrequencyStitch reads bands on several threads",
          "[.][baseband][stitch][threads]") {
    const std::array<std::int64_t, 3> packets = {0, 2, 4};
    const TempFile a(band_with_packets("OBSFREQ = 1000.0", packets, 1));
    const TempFile b(band_with_packets("OBSFREQ = 1001.0", packets, 101));
    const TempFile c(band_with_packets("OBSFREQ = 1002.0", packets, 201));
    const std::array<std::filesystem::path, 3> paths = {a.path(), b.path(),
                                                        c.path()};
    auto serial                                      = GuppiReader::open(paths);
    psrio::BasebandOpenOptions options;
    options.nthreads = 2;
    auto threaded    = GuppiReader::open(paths, options);
    CHECK(threaded.read_groups(0) == serial.read_groups(0));
    for (int pass = 0; pass < 3; ++pass) {
        CHECK(threaded.read_groups(4) == serial.read_groups(4));
    }
    CHECK(threaded.tell() == 12U);
    // A band whose middle header is wrong fails on one thread; every band
    // goes back to where the read started.
    const std::array<std::int64_t, 3> bad_packets = {0, 3, 4};
    const TempFile d(band_with_packets("OBSFREQ = 1001.0", bad_packets, 101));
    const std::array<std::filesystem::path, 3> broken_paths = {
        a.path(), d.path(), c.path()};
    auto broken = GuppiReader::open(broken_paths, options);
    CHECK(broken.read_groups(4).size() == 3U);
    CHECK_THROWS_AS(broken.read_groups(4), psrio::FormatError);
    CHECK(broken.tell() == 4U);
    broken.seek(0);
    CHECK(broken.read_groups(4) == GuppiReader::open(paths).read_groups(4));
}

namespace {

// One GUPPI block with a header of `cards` and a counting payload.
std::vector<std::byte> block_of(std::span<const std::string_view> cards,
                                std::size_t payload_bytes,
                                int first) {
    return guppi_block(cards, counting_bytes(payload_bytes, first));
}

// band_with_packets' cards for one block, plus `extra` cards.
std::vector<std::byte> packet_block(std::int64_t pktidx,
                                    std::span<const std::string_view> extra,
                                    int first) {
    const auto card                     = "PKTIDX  = " + std::to_string(pktidx);
    std::vector<std::string_view> cards = {
        "OBSNCHAN= 1",     "NPOL    = 2",      "NBITS   = 8",
        "BLOCSIZE= 16",    "PKTSIZE = 8",      "OBSFREQ = 1000.0",
        "CHAN_BW = 1.0",   "TBIN    = 1.0e-6", "STT_IMJD= 60534",
        "STT_SMJD= 37311", "STT_OFFS= 0.0",    card,
    };
    cards.insert(cards.end(), extra.begin(), extra.end());
    return block_of(cards, 16, first);
}

void append_bytes(std::vector<std::byte>& out,
                  std::span<const std::byte> bytes) {
    out.insert(out.end(), bytes.begin(), bytes.end());
}

} // namespace

TEST_CASE("GuppiReader keeps NANTS > 1 blocks in their native layout",
          "[baseband][guppi]") {
    // 2 antennas x 2 channels, 1 pol, 8-bit complex: 4 rows of 2 bytes per
    // sample, 4 samples per block. PKTIDX 0 then 8 leaves a 4-sample gap.
    constexpr std::uint64_t kRows = 4;
    constexpr std::uint64_t kRow  = 2;
    constexpr std::uint64_t kTime = 4;
    std::vector<std::byte> bytes;
    std::array<std::vector<std::byte>, 2> payloads;
    for (std::size_t block = 0; block < 2; ++block) {
        const auto card = "PKTIDX  = " + std::to_string(block * 8);
        const std::array<std::string_view, 9> cards = {
            "OBSNCHAN= 4",   "NANTS   = 2",      "NPOL    = 1",
            "NBITS   = 8",   "BLOCSIZE= 32",     "OBSFREQ = 1000.0",
            "CHAN_BW = 1.0", "TBIN    = 1.0e-6", card,
        };
        payloads[block] =
            counting_bytes(32, 1 + (100 * static_cast<int>(block)));
        append_bytes(bytes, guppi_block(cards, payloads[block]));
    }
    const TempFile file(bytes);
    // Row `row` of the native timeline at sample `s`, component `k`.
    const auto timeline = [&](std::uint64_t row, std::uint64_t s,
                              std::uint64_t k) {
        if (s >= kTime && s < 2 * kTime) {
            return std::byte{0};
        }
        const std::size_t block = s < kTime ? 0U : 1U;
        const auto t            = s - (block * 2U * kTime);
        return payloads[block][(((row * kTime) + t) * kRow) + k];
    };
    const std::array<std::uint64_t, 3> chunks = {3, 6, 3};

    SECTION("read_native returns antenna-channel rows") {
        GuppiReader reader(file.path());
        REQUIRE(reader.nsamples() == 12U);
        std::uint64_t start = 0;
        for (const auto count : chunks) {
            std::vector<std::byte> dest(count * kRows * kRow);
            REQUIRE(reader.read_native(count, dest) == count);
            for (std::uint64_t row = 0; row < kRows; ++row) {
                for (std::uint64_t j = 0; j < count; ++j) {
                    for (std::uint64_t k = 0; k < kRow; ++k) {
                        CHECK(dest[(((row * count) + j) * kRow) + k] ==
                              timeline(row, start + j, k));
                    }
                }
            }
            start += count;
        }
    }

    SECTION("read_block matches a whole-block transpose") {
        psrio::detail::BasebandLayout layout;
        layout.nants         = 2;
        layout.nchan         = 2;
        layout.npol          = 1;
        layout.nbit          = 8;
        layout.ndim          = 2;
        layout.channel_major = true;
        std::vector<std::byte> canonical(12 * kRows * kRow);
        const auto block_bytes = kTime * kRows * kRow;
        psrio::detail::copy_to_canonical(
            payloads[0], kTime, 0, kTime, layout,
            std::span(canonical).first(block_bytes));
        psrio::detail::copy_to_canonical(
            payloads[1], kTime, 0, kTime, layout,
            std::span(canonical).last(block_bytes));
        GuppiReader reader(file.path());
        std::uint64_t start = 0;
        for (const auto count : chunks) {
            std::vector<std::byte> dest(count * kRows * kRow);
            REQUIRE(reader.read_block(count, dest) == count);
            CHECK(dest == std::vector<std::byte>(
                              canonical.begin() +
                                  static_cast<std::ptrdiff_t>(start * 8U),
                              canonical.begin() + static_cast<std::ptrdiff_t>(
                                                      (start + count) * 8U)));
            start += count;
        }
    }

    SECTION("group reads refuse more than one antenna") {
        GuppiReader reader(file.path());
        const psrio::VoltageRead how{.order = psrio::VoltageOrder::kFreqMajor,
                                     .frequency_ascending = false};
        CHECK_THROWS_AS(reader.read_groups(4, how), psrio::ValidationError);
        CHECK_THROWS_AS(reader.select_channels(0, 1), psrio::ValidationError);
    }
}

TEST_CASE("GuppiReader checks the geometry of headers it indexed lazily",
          "[baseband][guppi][files]") {
    // Equal header sizes and PKTIDX run, but the middle block has OVERLAP 1.
    const std::array<std::string_view, 1> plain   = {"OVERLAP = 0"};
    const std::array<std::string_view, 1> overlap = {"OVERLAP = 1"};
    std::vector<std::byte> bytes;
    append_bytes(bytes, packet_block(0, plain, 1));
    append_bytes(bytes, packet_block(2, overlap, 17));
    append_bytes(bytes, packet_block(4, plain, 33));
    const TempFile file(bytes);
    GuppiReader reader(file.path());
    CHECK(reader.nsamples() == 12U);
    std::vector<std::byte> dest(16);
    REQUIRE(reader.read_native(4, dest) == 4U);
    CHECK_THROWS_AS(reader.read_native(4, dest), psrio::FormatError);
}

TEST_CASE("GuppiReader walks headers when the last-header probe misses",
          "[baseband][guppi][files]") {
    // Header sizes 13, 14 and 12 cards: the file is three times the first
    // block's size, but the third header does not start where a uniform
    // layout would put it.
    const std::array<std::string_view, 1> one = {"COMMENT = one"};
    const std::array<std::string_view, 2> two = {"COMMENT = one",
                                                 "COMMENT = two"};
    std::vector<std::byte> bytes;
    append_bytes(bytes, packet_block(0, one, 1));
    append_bytes(bytes, packet_block(2, two, 17));
    append_bytes(bytes, packet_block(4, {}, 33));
    const auto first_block = packet_block(0, one, 1).size();
    REQUIRE(bytes.size() == 3U * first_block);
    const TempFile file(bytes);
    GuppiReader reader(file.path());
    CHECK(reader.nsamples() == 12U);
    std::vector<std::byte> all(48);
    REQUIRE(reader.read_native(12, all) == 12U);
    CHECK(all == counting_bytes(48, 1));
}

TEST_CASE("GuppiSet::open does not open bands outside the frequency range",
          "[baseband][guppi][select]") {
    const std::array<std::int64_t, 2> packets = {0, 2};
    const TempFile in_range(band_with_packets("OBSFREQ = 1000.0", packets, 1));
    const TempFile far(band_with_packets("OBSFREQ = 1010.0", packets, 1));
    // The far band's second file has a truncated payload.
    const std::array<std::int64_t, 1> later = {4};
    auto broken = band_with_packets("OBSFREQ = 1010.0", later, 1);
    broken.resize(broken.size() - 8U);
    const TempFile far_broken(broken);
    const std::array<std::filesystem::path, 3> paths = {
        in_range.path(), far.path(), far_broken.path()};
    psrio::BasebandOpenOptions options;
    options.freq_range_mhz = std::pair{999.0, 1001.0};
    const auto set         = GuppiReader::open(paths, options);
    CHECK(set.num_groups() == 1U);
    CHECK(set.nsamples() == 8U);
}

TEST_CASE("GuppiReader leaves the cursor in place when a read fails",
          "[baseband][guppi][files]") {
    // The middle block's PKTIDX is wrong; it is only checked when read.
    const std::array<std::int64_t, 3> packets = {0, 3, 4};
    const TempFile file(band_with_packets("OBSFREQ = 1000.0", packets, 1));
    GuppiReader reader(file.path());
    std::vector<std::byte> dest(32);
    CHECK_THROWS_AS(reader.read_native(8, dest), psrio::FormatError);
    CHECK(reader.tell() == 0U);
    CHECK_THROWS_AS(reader.read_block(8, dest), psrio::FormatError);
    CHECK(reader.tell() == 0U);
    const psrio::VoltageRead how{.order = psrio::VoltageOrder::kFreqMajor,
                                 .frequency_ascending = false};
    CHECK_THROWS_AS(reader.read_groups(8, how), psrio::FormatError);
    CHECK(reader.tell() == 0U);
    std::vector<std::byte> first(16);
    REQUIRE(reader.read_native(4, first) == 4U);
    CHECK(first == counting_bytes(16, 1));
}

TEST_CASE("GUPPI start times follow the packet counter's width",
          "[baseband][guppi]") {
    // Two blocks PKTIDX 0 and 2 continue each other (no gap), so the second
    // block's start time is one block of samples after the first's.
    const auto check = [](std::string_view format, std::string_view nbits,
                          std::string_view blocsize, std::string_view pktsize,
                          std::size_t payload, double block_seconds) {
        std::array<std::vector<std::byte>, 2> blocks;
        for (std::size_t block = 0; block < 2; ++block) {
            const auto card = "PKTIDX  = " + std::to_string(2 * block);
            const std::array<std::string_view, 12> cards = {
                "OBSNCHAN= 1",      "NPOL    = 2",   nbits,
                blocsize,           pktsize,         format,
                "OBSFREQ = 1000.0", "CHAN_BW = 1.0", "TBIN    = 1.0e-6",
                "STT_IMJD= 1",      "STT_SMJD= 0",   card,
            };
            blocks[block] = block_of(cards, payload, 1);
        }
        std::vector<std::byte> joined = blocks[0];
        append_bytes(joined, blocks[1]);
        const TempFile both(joined);
        const TempFile first(blocks[0]);
        const TempFile second(blocks[1]);
        const GuppiReader reader(both.path());
        CHECK(reader.dropped_samples() == 0U);
        const auto seconds = (GuppiReader(second.path()).tstart() -
                              GuppiReader(first.path()).tstart()) *
                             86400.0;
        CHECK(std::abs(seconds - block_seconds) < 1e-9);
    };
    SECTION("dual-pol VDIF") {
        check("PKTFMT  = 'VDIF'", "NBITS   = 8", "BLOCSIZE= 16", "PKTSIZE = 4",
              16, 4.0e-6);
    }
    SECTION("2-bit 1SFA") {
        check("PKTFMT  = '1SFA'", "NBITS   = 2", "BLOCSIZE= 8", "PKTSIZE = 16",
              8, 8.0e-6);
    }
}

TEST_CASE("FrequencyStitch rejects start times it cannot place on a grid",
          "[baseband][stitch]") {
    const auto stitch_with = [](double low_start, double high_start) {
        auto low    = complex_header(1, 8);
        low.tstart  = low_start;
        auto high   = complex_header(1, 8);
        high.fch1   = 1001.0;
        high.tstart = high_start;
        std::vector<BasebandSource> bands;
        bands.emplace_back(MemoryBaseband(low, counting_bytes(8, 1)));
        bands.emplace_back(MemoryBaseband(high, counting_bytes(8, 11)));
        return FrequencyStitch(std::move(bands));
    };
    CHECK(stitch_with(60000.0, 60000.0).nsamples() == 4U);
    CHECK_THROWS_AS(
        stitch_with(60000.0, std::numeric_limits<double>::quiet_NaN()),
        psrio::ValidationError);
    CHECK_THROWS_AS(stitch_with(60000.0, 1.0e12), psrio::ValidationError);
}

TEST_CASE("FrequencyStitch stays usable when a band refuses a selection",
          "[baseband][select][stitch]") {
    // Descending bands: the high band (channel-major) is narrowed first,
    // then the time-major low band refuses channel selection.
    const auto high = counting_bytes(24, 101);
    const TempFile high_file(guppi_block(
        dual_pol_cards("OBSFREQ = 1002.0", "CHAN_BW = -1.0"), high));
    const std::array<std::string_view, 9> simple = {
        "OBSNCHAN= 2",      "NPOL    = 2",      "NBITS   = 8",
        "BLOCSIZE= 24",     "OBSFREQ = 1000.0", "CHAN_BW = -1.0",
        "TBIN    = 1.0e-6", "PKTIDX  = 0",      "PKTFMT  = 'SIMPLE'",
    };
    const TempFile low_file(guppi_block(simple, counting_bytes(24, 1)));
    const std::array<std::filesystem::path, 2> paths = {low_file.path(),
                                                        high_file.path()};
    auto stitched                                    = GuppiReader::open(paths);
    const psrio::VoltageRead native{.frequency_ascending = false};
    CHECK_THROWS_AS(stitched.select_channels(1, 3), psrio::ValidationError);
    CHECK(stitched.num_groups() == 2U);
    CHECK(stitched.nchan() == 3U);
    CHECK(stitched.group_nchans(native) == std::vector<std::uint64_t>{1, 2});
    CHECK(stitched.tell() == 0U);
    const auto groups = stitched.read_groups(3, native);
    REQUIRE(groups.size() == 2U);
    CHECK(groups[0] == std::vector<std::byte>(high.begin() + 12, high.end()));
    CHECK(groups[1].size() == 24U);
}

TEST_CASE("DadaReader rejects a FILE_SIZE smaller than its header",
          "[baseband][dada]") {
    // The payload was cut short after FILE_SIZE bytes had been promised.
    const std::array<std::string_view, 6> lines = {
        "NBIT 8", "NDIM 2", "NPOL 2", "NCHAN 1", "TSAMP 1.0", "FILE_SIZE 1000",
    };
    const TempFile whole(make_dada(lines, std::vector<std::byte>(1000), 4096));
    CHECK(DadaReader(whole.path()).nsamples() == 250U);
    const TempFile cut(make_dada(lines, std::vector<std::byte>(900), 4096));
    CHECK_THROWS_AS(DadaReader(cut.path()), psrio::FormatError);
}

TEST_CASE("DadaHeader reads whole numbers only", "[baseband][dada]") {
    const auto open_with = [](std::string_view nbit, std::string_view tsamp) {
        const std::array<std::string_view, 5> lines = {
            nbit, "NDIM 1", "NPOL +1", "NCHAN 1", tsamp,
        };
        const TempFile file(make_dada(lines, std::vector<std::byte>(16)));
        return DadaReader(file.path()).header();
    };
    CHECK(open_with("NBIT 8", "TSAMP 64").nbit == 8);
    CHECK(open_with("NBIT 8.0 # bits", "TSAMP 6.4e1 us").nbit == 8);
    CHECK(open_with("NBIT 8\r", "TSAMP 64\r").nbit == 8);
    CHECK(open_with("NBIT 8 bits", "TSAMP 64").tsamp == 64.0 * 1.0e-6);
    for (const std::string_view nbit :
         {"NBIT 8.9junk", "NBIT +-8", "NBIT 8.5", "NBIT 8x", "NBIT",
          "NBIT 1e300", "NBIT 4294967304", "NBIT 99999999999999999999"}) {
        CAPTURE(nbit);
        CHECK_THROWS_AS(open_with(nbit, "TSAMP 64"), psrio::FormatError);
    }
    CHECK_THROWS_AS(open_with("NBIT 8", "TSAMP 64us"), psrio::FormatError);
}

TEST_CASE("Baseband geometry that overflows is rejected", "[baseband]") {
    psrio::BasebandHeader header = complex_header(1, 8);
    CHECK(header.bytes_per_sample() == 2U);
    header.nchan = std::uint64_t{1} << 61U;
    CHECK_THROWS_AS(header.bytes_per_sample(), psrio::ValidationError);
    CHECK(header.values_per_sample() == header.nchan);
    header.npol = 8;
    CHECK_THROWS_AS(header.values_per_sample(), psrio::ValidationError);

    // 2^61 one-byte channels wrap to a stride of 0, 2^61 + 8 to 8 bytes.
    for (const std::string_view nchan :
         {"NCHAN 2305843009213693952", "NCHAN 2305843009213693960"}) {
        const std::array<std::string_view, 6> lines = {
            "NBIT 8", "NDIM 1", "NPOL 1", nchan, "TSAMP 1", "FILE_SIZE 300",
        };
        const TempFile file(make_dada(lines, std::vector<std::byte>(512)));
        CHECK_THROWS_AS(DadaReader(file.path()), psrio::ValidationError);
    }
}

TEST_CASE("GUPPI geometry and counters are bounded", "[baseband][guppi]") {
    const std::vector<std::byte> payload(1024);
    const auto write = [&](std::string_view nchan, std::string_view bloc,
                           std::string_view pktidx) {
        const std::array<std::string_view, 9> cards = {
            nchan,
            "NPOL    = 4",
            "NBITS   = 8",
            bloc,
            "OBSFREQ = 1400.0",
            "CHAN_BW = -1.0",
            "TBIN    = 1.0E-6",
            pktidx,
            "PKTFMT  = 'SIMPLE'",
        };
        return guppi_block(cards, payload);
    };
    constexpr std::string_view kBloc = "BLOCSIZE= 1024";
    constexpr std::string_view kZero = "PKTIDX  = 0";
    const TempFile good(write("OBSNCHAN= 16", kBloc, kZero));
    CHECK(GuppiReader(good.path()).nsamples() == 16U);

    // 2^59 + 16 channels wrap to the geometry of 16.
    const TempFile wraps(write("OBSNCHAN= 576460752303423504", kBloc, kZero));
    CHECK_THROWS_AS(GuppiReader(wraps.path()), psrio::ValidationError);

    const TempFile bloc(write("OBSNCHAN= 16", "BLOCSIZE= 1.0E300", kZero));
    CHECK_THROWS_AS(GuppiReader(bloc.path()), psrio::FormatError);

    auto twice = write("OBSNCHAN= 16", kBloc, "PKTIDX  = 9223372036854775807");
    const auto block = twice;
    twice.insert(twice.end(), block.begin(), block.end());
    const TempFile counter(twice);
    CHECK_THROWS_AS(GuppiReader(counter.path()), psrio::FormatError);

    // Looking for channels in range must not visit 2^50 of them.
    psrio::BasebandOpenOptions options;
    options.freq_range_mhz = std::pair{1300.0, 1500.0};
    const TempFile many(write("OBSNCHAN= 1125899906842624", kBloc, kZero));
    const TempFile both(write("OBSNCHAN= 1125899906842624",
                              "BLOCSIZE= 4503599627370496", kZero));
    for (const auto* file : {&many, &both}) {
        const std::array<std::filesystem::path, 1> paths = {file->path()};
        CHECK_THROWS_AS(GuppiSet::open(paths, options), psrio::Error);
    }
}

TEST_CASE("A baseband reader needs a positive sample time",
          "[baseband][guppi][dada]") {
    const auto guppi = [](std::string_view tbin) {
        const std::array<std::string_view, 7> cards = {
            "OBSNCHAN= 1",      "NPOL    = 1",    "NBITS   = 8", "BLOCSIZE= 8",
            "OBSFREQ = 1000.0", "CHAN_BW = -1.0", tbin,
        };
        return guppi_block(cards, counting_bytes(8, 1));
    };
    const TempFile good(guppi("TBIN    = 1.0e-6"));
    CHECK(GuppiReader(good.path()).tsamp() == 1.0e-6);
    for (const std::string_view tbin :
         {"BACKEND = 'NOTBIN'", "TBIN    = 0.0", "TBIN    = -1.0e-6"}) {
        CAPTURE(tbin);
        const TempFile file(guppi(tbin));
        CHECK_THROWS_AS(GuppiReader(file.path()), psrio::FormatError);
        CHECK(
            GuppiReader::first_header(file.path()).to_baseband_header().tsamp <=
            0.0);
    }
    for (const std::string_view tsamp : {"TSAMP 0", "TSAMP -64"}) {
        CAPTURE(tsamp);
        const std::array<std::string_view, 4> lines = {"NBIT 8", "NDIM 1",
                                                       "NPOL 1", tsamp};
        const TempFile file(make_dada(lines, counting_bytes(8, 1)));
        CHECK_THROWS_AS(DadaReader(file.path()), psrio::FormatError);
    }
    auto header  = complex_header(1, 8);
    header.tsamp = 0.0;
    CHECK_THROWS_AS(MemoryBaseband(header, counting_bytes(8, 1)),
                    psrio::ValidationError);
}
