#include "psrio/common/types.hpp"
#include "psrio/detail/endian.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/detail/packed_bits.hpp"
#include "psrio/detail/readahead.hpp"
#include "psrio/detail/rfile.hpp"
#include "psrio/formats/sigproc/header.hpp"
#include "psrio/formats/sigproc/reader.hpp"
#include "sigproc_bytes.hpp"

#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <ios>
#include <span>
#include <string>
#include <system_error>
#include <vector>

using Catch::Matchers::ContainsSubstring;
using psrio::formats::sigproc::FilterbankReader;
using psrio::test::SigprocBytes;

namespace {

class TempFile {
public:
    explicit TempFile(std::span<const std::byte> bytes) {
        m_path =
            std::filesystem::temp_directory_path() /
            ("psrio-fil-" + std::to_string(++m_sequence) + "-" +
             std::to_string(
                 std::chrono::steady_clock::now().time_since_epoch().count()));
        std::ofstream stream(m_path, std::ios::binary);
        REQUIRE(stream.good());
        if (!bytes.empty()) {
            stream.write(reinterpret_cast<const char*>(bytes.data()),
                         static_cast<std::streamsize>(bytes.size()));
        }
        REQUIRE(stream.good());
    }

    TempFile(const TempFile&)            = delete;
    TempFile& operator=(const TempFile&) = delete;
    TempFile(TempFile&&)                 = delete;
    TempFile& operator=(TempFile&&)      = delete;

    ~TempFile() {
        std::error_code error;
        std::filesystem::remove(m_path, error);
    }

    [[nodiscard]] const std::filesystem::path& path() const { return m_path; }

private:
    std::filesystem::path m_path;
    static inline int m_sequence{0};
};

SigprocBytes file_8bit(std::span<const std::uint8_t> samples,
                       std::int32_t nchans    = 1,
                       std::uint32_t declared = 0xFFFFFFFFU) {
    SigprocBytes bytes;
    bytes.string("HEADER_START");
    bytes.key_i32("nchans", nchans);
    bytes.key_i32("nbits", 8);
    bytes.key_f64("tsamp", 1.0);
    bytes.key_f64("fch1", 1400.0);
    bytes.key_f64("foff", -1.0);
    if (declared != 0xFFFFFFFFU) {
        bytes.key_u32("nsamples", declared);
    }
    bytes.string("HEADER_END");
    for (const std::uint8_t sample : samples) {
        bytes.u8(sample);
    }
    return bytes;
}

} // namespace

TEST_CASE("reader streams samples and stops at the end", "[sigproc][reader]") {
    const std::array<std::uint8_t, 8> samples{10, 11, 12, 13, 14, 15, 16, 17};
    const TempFile file(file_8bit(samples).out);
    FilterbankReader reader(file.path());

    std::array<std::uint8_t, 3> first{0, 0, 0};
    REQUIRE(reader.read(3, std::span<std::uint8_t>{first}) == 3U);
    REQUIRE(first == std::array<std::uint8_t, 3>{10, 11, 12});
    REQUIRE(reader.tell() == 3U);

    std::array<std::uint8_t, 3> second{};
    REQUIRE(reader.read(3, std::span<std::uint8_t>{second}) == 3U);
    REQUIRE(second == std::array<std::uint8_t, 3>{13, 14, 15});

    std::array<std::uint8_t, 3> tail{9, 9, 9};
    REQUIRE(reader.read(3, std::span<std::uint8_t>{tail}) == 2U);
    REQUIRE(tail.at(0) == 16);
    REQUIRE(tail.at(1) == 17);
    REQUIRE(tail.at(2) == 9);
    REQUIRE(reader.read(3, std::span<std::uint8_t>{tail}) == 0U);

    reader.seek(reader.header().nsamples());
    REQUIRE(reader.tell() == 8U);
    REQUIRE_THROWS_AS(reader.seek(9), psrio::ValidationError);
    reader.rewind();
    REQUIRE(reader.tell() == 0U);
}

TEST_CASE("reader rejects a destination of the wrong length",
          "[sigproc][reader]") {
    const std::array<std::uint8_t, 2> samples{1, 2};
    const TempFile file(file_8bit(samples).out);
    FilterbankReader reader(file.path());
    std::array<std::uint8_t, 1> dest{};
    REQUIRE_THROWS_AS(reader.read(2, std::span<std::uint8_t>{dest}),
                      psrio::ValidationError);
    std::array<std::uint16_t, 2> wrong_type{};
    REQUIRE_THROWS_AS(reader.read(2, std::span<std::uint16_t>{wrong_type}),
                      psrio::ValidationError);
}

TEST_CASE("raw byte reads match a zero-copy view", "[sigproc][reader]") {
    const std::array<std::uint8_t, 4> samples{1, 2, 3, 4};
    const TempFile file(file_8bit(samples, 4).out);
    FilterbankReader reader(file.path());
    REQUIRE(reader.header().bytes_per_sample() == 4U);
    REQUIRE(reader.header().nsamples() == 1U);

    const auto viewed = reader.view(4);
    REQUIRE(viewed.size() == 4U);
    REQUIRE(std::to_integer<unsigned char>(viewed[0]) == 1);
    REQUIRE(std::to_integer<unsigned char>(viewed[3]) == 4);
    REQUIRE(reader.tell() == 1U);

    reader.rewind();
    std::array<std::byte, 4> copied{};
    REQUIRE(reader.read_bytes(4, copied) == 4U);
    REQUIRE(std::equal(viewed.begin(), viewed.end(), copied.begin()));

    reader.rewind();
    REQUIRE_THROWS_AS(
        reader.read_bytes(3, std::span<std::byte>{copied}.first(3)),
        psrio::ValidationError);
    REQUIRE_THROWS_AS(reader.view(8), psrio::ValidationError);
    REQUIRE(reader.tell() == 0U);
}

TEST_CASE("4-bit byte 0xAB unpacks low nibble first", "[sigproc][reader]") {
    SigprocBytes bytes;
    bytes.string("HEADER_START");
    bytes.key_i32("nchans", 2);
    bytes.key_i32("nbits", 4);
    bytes.key_f64("tsamp", 1.0);
    bytes.key_f64("fch1", 1400.0);
    bytes.key_f64("foff", -1.0);
    bytes.string("HEADER_END");
    bytes.u8(0xAB);
    const TempFile file(bytes.out);
    FilterbankReader reader(file.path());
    std::array<float, 2> samples{};
    REQUIRE(reader.read(1, std::span<float>{samples}) == 1U);
    REQUIRE(samples.at(0) == 11.0F);
    REQUIRE(samples.at(1) == 10.0F);
}

TEST_CASE("signed 8-bit samples cast through int8", "[sigproc][reader]") {
    SigprocBytes bytes;
    bytes.string("HEADER_START");
    bytes.key_i32("nchans", 2);
    bytes.key_i32("nbits", 8);
    bytes.key_i8("signed", -1);
    bytes.key_f64("tsamp", 1.0);
    bytes.key_f64("fch1", 1400.0);
    bytes.key_f64("foff", -1.0);
    bytes.string("HEADER_END");
    bytes.u8(0xFF);
    bytes.u8(0x05);
    const TempFile file(bytes.out);
    FilterbankReader reader(file.path());
    REQUIRE(reader.header().samples_are_signed());
    std::array<float, 2> samples{};
    REQUIRE(reader.read(1, std::span<float>{samples}) == 1U);
    REQUIRE(samples.at(0) == -1.0F);
    REQUIRE(samples.at(1) == 5.0F);
}

TEST_CASE("16-bit and 32-bit samples unpack little-endian",
          "[sigproc][reader]") {
    SigprocBytes bits16;
    bits16.string("HEADER_START");
    bits16.key_i32("nchans", 1);
    bits16.key_i32("nbits", 16);
    bits16.key_f64("tsamp", 1.0);
    bits16.key_f64("fch1", 1400.0);
    bits16.key_f64("foff", -1.0);
    bits16.string("HEADER_END");
    bits16.u8(0x02);
    bits16.u8(0x01);
    const TempFile file16(bits16.out);
    FilterbankReader reader16(file16.path());
    std::array<std::uint16_t, 1> as_int{};
    REQUIRE(reader16.read(1, std::span<std::uint16_t>{as_int}) == 1U);
    REQUIRE(as_int.at(0) == 0x0102U);

    SigprocBytes bits32;
    bits32.string("HEADER_START");
    bits32.key_i32("nchans", 1);
    bits32.key_i32("nbits", 32);
    bits32.key_f64("tsamp", 1.0);
    bits32.key_f64("fch1", 1400.0);
    bits32.key_f64("foff", -1.0);
    bits32.string("HEADER_END");
    const float sample = 1.5F;
    const auto sample_bits =
        psrio::detail::from_little_endian(std::bit_cast<std::uint32_t>(sample));
    bits32.u8(static_cast<std::uint8_t>(sample_bits & 0xFFU));
    bits32.u8(static_cast<std::uint8_t>((sample_bits >> 8U) & 0xFFU));
    bits32.u8(static_cast<std::uint8_t>((sample_bits >> 16U) & 0xFFU));
    bits32.u8(static_cast<std::uint8_t>((sample_bits >> 24U) & 0xFFU));
    const TempFile file32(bits32.out);
    FilterbankReader reader32(file32.path());
    std::array<float, 1> as_float{};
    REQUIRE(reader32.read(1, std::span<float>{as_float}) == 1U);
    REQUIRE(as_float.at(0) == 1.5F);
    reader32.rewind();
    std::array<std::uint8_t, 1> as_byte{};
    REQUIRE_THROWS_AS(reader32.read(1, std::span<std::uint8_t>{as_byte}),
                      psrio::ValidationError);
}

TEST_CASE("multi-if samples stay in file order", "[sigproc][reader]") {
    SigprocBytes bytes;
    bytes.string("HEADER_START");
    bytes.key_i32("nchans", 2);
    bytes.key_i32("nifs", 2);
    bytes.key_i32("nbits", 8);
    bytes.key_f64("tsamp", 1.0);
    bytes.key_f64("fch1", 1400.0);
    bytes.key_f64("foff", -1.0);
    bytes.string("HEADER_END");
    for (std::uint8_t value = 1; value <= 8; ++value) {
        bytes.u8(value);
    }
    const TempFile file(bytes.out);
    FilterbankReader reader(file.path());
    REQUIRE(reader.header().bytes_per_sample() == 4U);
    REQUIRE(reader.header().nsamples() == 2U);
    std::array<float, 4> first{};
    REQUIRE(reader.read(1, std::span<float>{first}) == 1U);
    REQUIRE(first == std::array<float, 4>{1.0F, 2.0F, 3.0F, 4.0F});
}

TEST_CASE("a smaller declared nsamples limits the reader",
          "[sigproc][reader]") {
    const std::array<std::uint8_t, 10> samples{1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
    const TempFile file(file_8bit(samples, 1, 3).out);
    FilterbankReader reader(file.path());
    REQUIRE(reader.header().nsamples() == 3U);
    REQUIRE(reader.header().warnings().size() == 1U);
    REQUIRE_THAT(reader.header().warnings().front(),
                 ContainsSubstring("disagrees"));

    std::array<std::uint8_t, 10> dest{};
    dest.fill(0);
    REQUIRE(reader.read(10, std::span<std::uint8_t>{dest}) == 3U);
    REQUIRE(dest.at(0) == 1);
    REQUIRE(dest.at(1) == 2);
    REQUIRE(dest.at(2) == 3);
    REQUIRE(dest.at(3) == 0);
    REQUIRE_THROWS_AS(reader.seek(4), psrio::ValidationError);
}

TEST_CASE("missing and empty files fail with the matching error",
          "[sigproc][reader]") {
    REQUIRE_THROWS_AS(FilterbankReader("/no/such/psrio-filterbank.fil"),
                      psrio::IoError);
    const TempFile empty({});
    REQUIRE_THROWS_WITH(FilterbankReader(empty.path()),
                        ContainsSubstring("empty"));
}

TEST_CASE("a time-series data_type is rejected by the filterbank reader",
          "[sigproc][reader]") {
    SigprocBytes bytes;
    bytes.string("HEADER_START");
    bytes.key_i32("data_type", 2);
    bytes.key_i32("nchans", 1);
    bytes.key_i32("nbits", 32);
    bytes.key_f64("tsamp", 1.0);
    bytes.key_f64("fch1", 1400.0);
    bytes.key_f64("foff", -1.0);
    bytes.string("HEADER_END");
    const TempFile file(bytes.out);
    REQUIRE_THROWS_AS(FilterbankReader(file.path()), psrio::ValidationError);
}

TEST_CASE("reader respects BitOrder in constructor, setter, and read overload",
          "[sigproc][reader]") {
    // 2 channels, 4-bit, 1 sample. 2 chans * 4-bit = 8 bits = 1 byte.
    // Byte value 0xAB: high nibble 10, low nibble 11.
    SigprocBytes bytes;
    bytes.string("HEADER_START");
    bytes.key_i32("nchans", 2);
    bytes.key_i32("nbits", 4);
    bytes.key_f64("tsamp", 1.0);
    bytes.key_f64("fch1", 1400.0);
    bytes.key_f64("foff", -1.0);
    bytes.string("HEADER_END");
    bytes.u8(0xAB);
    const TempFile file(bytes.out);

    // Default reader is LSB first: {11, 10}
    FilterbankReader reader(file.path());
    REQUIRE(reader.bit_order() == psrio::BitOrder::kLsbFirst);
    std::array<std::uint8_t, 2> lsb_out{};
    REQUIRE(reader.read(1, std::span<std::uint8_t>{lsb_out}) == 1U);
    REQUIRE(lsb_out == std::array<std::uint8_t, 2>{11, 10});

    // Rewind and use set_bit_order(kMsbFirst): {10, 11}
    reader.rewind();
    reader.set_bit_order(psrio::BitOrder::kMsbFirst);
    REQUIRE(reader.bit_order() == psrio::BitOrder::kMsbFirst);
    std::array<std::uint8_t, 2> msb_out{};
    REQUIRE(reader.read(1, std::span<std::uint8_t>{msb_out}) == 1U);
    REQUIRE(msb_out == std::array<std::uint8_t, 2>{10, 11});

    // Rewind and use per-read overload override
    reader.rewind();
    std::array<float, 2> lsb_floats{};
    REQUIRE(reader.read(1, std::span<float>{lsb_floats},
                        psrio::BitOrder::kLsbFirst) == 1U);
    REQUIRE(lsb_floats == std::array<float, 2>{11.0F, 10.0F});
}

TEST_CASE("reader convenience allocating methods read_samples and read_bytes",
          "[sigproc][reader]") {
    const std::array<std::uint8_t, 6> samples{10, 20, 30, 40, 50, 60};
    const TempFile file(
        file_8bit(samples, 2).out); // 2 chans, 8-bit => 3 samples
    FilterbankReader reader(file.path());
    REQUIRE(reader.header().nsamples() == 3U);

    // Convenience read_samples<float>
    const auto floats = reader.read_samples<float>(2);
    REQUIRE(floats.size() == 4U); // 2 samples * 2 chans
    REQUIRE(floats == std::vector<float>{10.0F, 20.0F, 30.0F, 40.0F});
    REQUIRE(reader.tell() == 2U);

    // Convenience read_bytes
    reader.rewind();
    const auto raw_bytes = reader.read_bytes(4);
    REQUIRE(raw_bytes.size() == 4U);
    REQUIRE(std::to_integer<unsigned char>(raw_bytes[0]) == 10);
    REQUIRE(std::to_integer<unsigned char>(raw_bytes[3]) == 40);
    REQUIRE(reader.tell() == 2U);
}

namespace {

/// 8 channels, 2 IFs, 5 samples of deterministic payload at @p nbits.
SigprocBytes fswap_file(std::int32_t nbits) {
    constexpr std::int32_t kChans = 8;
    constexpr std::int32_t kIfs   = 2;
    constexpr std::size_t kSamps  = 5;
    SigprocBytes bytes;
    bytes.string("HEADER_START");
    bytes.key_i32("nchans", kChans);
    bytes.key_i32("nifs", kIfs);
    bytes.key_i32("nbits", nbits);
    bytes.key_f64("tsamp", 1.0);
    bytes.key_f64("fch1", 1400.0);
    bytes.key_f64("foff", -1.0);
    bytes.string("HEADER_END");
    const std::size_t values = kSamps * kChans * kIfs;
    if (nbits == 32) {
        for (std::size_t i = 0; i < values; ++i) {
            bytes.u32(std::bit_cast<std::uint32_t>(
                (static_cast<float>(i) * 1.5F) - 7.0F));
        }
    } else {
        const auto nbytes = values * static_cast<std::size_t>(nbits) / 8U;
        for (std::size_t i = 0; i < nbytes; ++i) {
            bytes.u8(static_cast<std::uint8_t>(((i * 37U) + 11U) & 0xFFU));
        }
    }
    return bytes;
}

template <typename T> void check_fswap_read_samples(std::int32_t nbits) {
    const TempFile file(fswap_file(nbits).out);
    FilterbankReader reader(file.path());
    const auto nchans = reader.nchans();
    const auto rows   = reader.nsamples() * reader.nifs();
    REQUIRE(reader.nsamples() == 5U);

    for (const auto order :
         {psrio::BitOrder::kLsbFirst, psrio::BitOrder::kMsbFirst}) {
        reader.rewind();
        reader.set_fswap(false);
        const auto plain = reader.read_samples<T>(reader.nsamples(), order);
        reader.rewind();
        reader.set_fswap(true);
        // Two reads, so reversal must be applied per call and per row.
        auto swapped      = reader.read_samples<T>(2, order);
        const auto second = reader.read_samples<T>(3, order);
        swapped.insert(swapped.end(), second.begin(), second.end());
        REQUIRE(plain.size() == rows * nchans);
        REQUIRE(swapped.size() == plain.size());
        for (std::uint64_t row = 0; row < rows; ++row) {
            for (std::uint64_t chan = 0; chan < nchans; ++chan) {
                REQUIRE(swapped[(row * nchans) + chan] ==
                        plain[(row * nchans) + (nchans - 1U - chan)]);
            }
        }
    }
}

} // namespace

TEST_CASE("read_samples honours set_fswap for every bit depth",
          "[sigproc][reader][fswap]") {
    for (const std::int32_t nbits : {1, 2, 4, 8, 16, 32}) {
        CAPTURE(nbits);
        check_fswap_read_samples<float>(nbits);
        if (nbits <= 8) {
            check_fswap_read_samples<std::uint8_t>(nbits);
        }
        if (nbits == 16) {
            check_fswap_read_samples<std::uint16_t>(nbits);
        }
    }
}

TEST_CASE("read_samples fswap agrees with read_block fswap",
          "[sigproc][reader][fswap]") {
    for (const std::int32_t nbits : {1, 2, 4, 8, 16, 32}) {
        CAPTURE(nbits);
        const TempFile file(fswap_file(nbits).out);
        FilterbankReader reader(file.path());
        reader.set_fswap(true);
        const auto unpacked = reader.read_samples<float>(reader.nsamples());
        reader.rewind();
        const auto packed = reader.read_block(reader.nsamples());
        std::vector<float> expected(unpacked.size());
        const auto view = std::span<const std::byte>(packed);
        if (nbits <= 4) {
            psrio::detail::unpack_sub_byte(view, std::span<float>(expected),
                                           nbits);
        } else if (nbits == 8) {
            psrio::detail::unpack_8bit(view, std::span<float>(expected), false);
        } else if (nbits == 16) {
            psrio::detail::unpack_16le(view, std::span<float>(expected));
        } else {
            psrio::detail::unpack_32le(view, std::span<float>(expected));
        }
        REQUIRE(unpacked == expected);
    }
}

TEST_CASE("forward reads stream ahead and match direct reads",
          "[sigproc][reader][readahead]") {
    std::vector<std::uint8_t> samples(std::size_t{64} * 997U);
    for (std::size_t i = 0; i < samples.size(); ++i) {
        samples[i] = static_cast<std::uint8_t>((i * 37U) % 251U);
    }
    const auto bytes = file_8bit(samples, 64);
    const TempFile file(bytes.out);

    FilterbankReader direct(file.path());
    direct.set_prefetch(false);
    const auto expected = direct.read_samples<std::uint8_t>(997);

    FilterbankReader streamed(file.path());
    std::vector<std::uint8_t> got;
    while (true) {
        const auto piece = streamed.read_samples<std::uint8_t>(31);
        got.insert(got.end(), piece.begin(), piece.end());
        if (piece.size() < std::size_t{31} * 64U) {
            break;
        }
    }
    CHECK(got == expected);

    // Backward and forward jumps after streaming.
    streamed.seek(5);
    auto part = streamed.read_samples<std::uint8_t>(10);
    CHECK(std::equal(part.begin(), part.end(), expected.begin() + 320));
    streamed.seek(900);
    part = streamed.read_samples<std::uint8_t>(97);
    CHECK(std::equal(part.begin(), part.end(), expected.begin() + 57600));
    streamed.release_buffers();
    streamed.seek(0);
    CHECK(streamed.read_samples<std::uint8_t>(997) == expected);
    CHECK_FALSE(streamed.refdm().has_value());
}

TEST_CASE("ReadAhead serves forward ranges across aligned blocks",
          "[readahead]") {
    std::vector<std::byte> content(100000);
    for (std::size_t i = 0; i < content.size(); ++i) {
        content[i] = static_cast<std::byte>((i * 13U) % 256U);
    }
    const TempFile file(content);
    const psrio::detail::ReadFile source(file.path());
    const auto view = [&](std::uint64_t at, std::uint64_t n) {
        return std::vector<std::byte>(
            content.begin() + static_cast<std::ptrdiff_t>(at),
            content.begin() + static_cast<std::ptrdiff_t>(at + n));
    };

    psrio::detail::ReadAhead ahead(source.duplicate(), 1000, 90000, 3, 4096);
    std::vector<std::byte> out(5000);
    ahead.read(1000, out);
    CHECK(out == view(1000, 5000));
    // Skipping forward drops whole blocks.
    out.resize(7000);
    ahead.read(30001, out);
    CHECK(out == view(30001, 7000));
    out.resize(1);
    ahead.read(37001, out);
    CHECK(out == view(37001, 1));
    CHECK_FALSE(ahead.covers(100, 10));
    CHECK_FALSE(ahead.covers(89995, 10));
    CHECK_THROWS_AS(ahead.read(100, out), psrio::ValidationError);
    out.resize(52998);
    ahead.read(37002, out);
    CHECK(out == view(37002, 52998));
    CHECK_FALSE(ahead.covers(37002, 1));
}

TEST_CASE("A failed read-ahead does not affect later reads",
          "[sigproc][reader][readahead]") {
    const std::vector<std::uint8_t> samples(3000, 7);
    const TempFile file(file_8bit(samples, 3).out);
    const auto size = std::filesystem::file_size(file.path());
    FilterbankReader reader(file.path());
    // The file is short for a while, as if the disk had failed.
    std::filesystem::resize_file(file.path(), size - 2000U);
    reader.prefetch_start();
    CHECK_THROWS_AS(reader.read_samples<float>(1000), psrio::IoError);
    CHECK(reader.tell() == 0U);
    std::filesystem::resize_file(file.path(), size);
    CHECK(reader.read_samples<float>(1000).size() == 3000U);
}

TEST_CASE("a header is read from a prefix of the file", "[sigproc][reader]") {
    std::vector<std::uint8_t> samples(3000, 7);
    const auto bytes = file_8bit(samples, 3);
    const TempFile file(bytes.out);
    const psrio::detail::ReadFile source(file.path());
    const auto header = psrio::formats::sigproc::FilterbankHeader::read(source);
    CHECK(header.nchans == 3);
    CHECK(header.file_bytes == bytes.out.size());
    CHECK(header.nsamples() == 1000U);
    const auto truncated =
        std::span<const std::byte>(bytes.out).first(header.header_bytes - 3U);
    const TempFile short_file(truncated);
    const psrio::detail::ReadFile cut(short_file.path());
    CHECK_THROWS_AS(psrio::formats::sigproc::FilterbankHeader::read(cut),
                    psrio::FormatError);
}

TEST_CASE("read_samples stages a large request in bounded chunks",
          "[sigproc][reader]") {
    // About 20 MB of 8-bit samples: more than one kStageBytes chunk, with
    // a chunk boundary that does not fall on a 16 MiB file block.
    constexpr std::int32_t kChans = 4099;
    constexpr std::size_t kRows   = 5000;
    static_assert(kRows * kChans > FilterbankReader::kStageBytes);
    std::vector<std::uint8_t> samples(kRows * kChans);
    for (std::size_t index = 0; index < samples.size(); ++index) {
        samples[index] = static_cast<std::uint8_t>((index * 7U) % 251U);
    }
    const TempFile file(file_8bit(samples, kChans).out);
    FilterbankReader reader(file.path());
    std::vector<std::uint8_t> got(samples.size());
    REQUIRE(reader.read(kRows, std::span<std::uint8_t>{got}) == kRows);
    CHECK(got == samples);
    CHECK(reader.tell() == kRows);
}
