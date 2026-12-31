#include "psrio/block_source.hpp"
#include "psrio/common/types.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/formats/memory.hpp"
#include "psrio/formats/sigproc/reader.hpp"
#include "sigproc_bytes.hpp"

#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>

#include <array>
#include <chrono>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <ios>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace {

class TempFile {
public:
    explicit TempFile(std::span<const std::byte> bytes) {
        m_path =
            std::filesystem::temp_directory_path() /
            ("psrio-mem-" +
             std::to_string(
                 std::chrono::steady_clock::now().time_since_epoch().count()));
        std::ofstream stream(m_path, std::ios::binary);
        REQUIRE(stream.good());
        stream.write(reinterpret_cast<const char*>(bytes.data()),
                     static_cast<std::streamsize>(bytes.size()));
        REQUIRE(stream.good());
    }

    ~TempFile() { std::filesystem::remove(m_path); }

    TempFile(const TempFile&)            = delete;
    TempFile& operator=(const TempFile&) = delete;
    TempFile(TempFile&&)                 = delete;
    TempFile& operator=(TempFile&&)      = delete;

    [[nodiscard]] const std::filesystem::path& path() const { return m_path; }

private:
    std::filesystem::path m_path;
};

} // namespace

TEST_CASE("MemoryBlock rejects an incomplete stride", "[memory]") {
    const psrio::MemoryInfo empty;
    REQUIRE_THROWS_AS(psrio::MemoryBlock(empty, {}), psrio::ValidationError);

    psrio::MemoryInfo odd_bits;
    odd_bits.nchans = 3;
    odd_bits.nbits  = 1;
    REQUIRE_THROWS_AS(psrio::MemoryBlock(odd_bits, std::vector<std::byte>(1)),
                      psrio::ValidationError);

    psrio::MemoryInfo partial;
    partial.nchans = 2;
    partial.nbits  = 8;
    REQUIRE_THROWS_AS(psrio::MemoryBlock(partial, std::vector<std::byte>(3)),
                      psrio::ValidationError);
}

TEST_CASE("MemoryBlock matches FilterbankReader packed bytes and floats",
          "[memory]") {
    auto bytes = psrio::test::minimal_filterbank(4, 8, 6.4e-5, 1400.0, -1.0);
    constexpr std::array<std::uint8_t, 8> kPayload = {9, 8, 7, 6, 5, 4, 3, 2};
    for (const auto value : kPayload) {
        bytes.u8(value);
    }
    const auto header_bytes = bytes.out.size() - kPayload.size();
    const std::vector<std::byte> packed(
        bytes.out.begin() + static_cast<std::ptrdiff_t>(header_bytes),
        bytes.out.end());

    const TempFile file(bytes.out);
    psrio::formats::sigproc::FilterbankReader file_reader(file.path());
    psrio::MemoryInfo info;
    info.nchans = file_reader.nchans();
    info.nifs   = file_reader.nifs();
    info.nbits  = file_reader.nbits();
    info.tsamp  = file_reader.tsamp();
    info.tstart = file_reader.tstart();
    info.fch1   = file_reader.fch1();
    info.foff   = file_reader.foff();
    info.beam   = file_reader.beam();
    psrio::MemoryBlock memory(info, packed);

    std::vector<std::byte> from_file(8);
    std::vector<std::byte> from_memory(8);
    REQUIRE(file_reader.read_block(2, from_file) == 2U);
    REQUIRE(memory.read_block(2, from_memory) == 2U);
    REQUIRE(from_file == from_memory);

    file_reader.skip(-2);
    memory.skip(-2);
    std::vector<float> file_floats(8);
    std::vector<float> memory_floats(8);
    REQUIRE(file_reader.read_samples(2, std::span<float>{file_floats}) == 2U);
    REQUIRE(memory.read_samples(2, std::span<float>{memory_floats}) == 2U);
    REQUIRE(file_floats == memory_floats);
    REQUIRE(memory.fch1() == 1400.0);
    REQUIRE(memory.foff() == -1.0);
    REQUIRE(memory.spectra_rate() == 1.0 / 6.4e-5);

    psrio::BlockSource source{std::move(memory)};
    REQUIRE(source.tell() == 2U);
    REQUIRE(source.read_block(1, std::span<std::byte>{from_memory}.first(4)) ==
            0U);
}

TEST_CASE("MemoryBlock supports non-owning spans, zero-copy views, fswap, and "
          "metadata",
          "[memory]") {
    const std::array<std::uint8_t, 8> raw = {1, 2, 3, 4, 5, 6, 7, 8};
    const std::span<const std::byte> byte_view{
        reinterpret_cast<const std::byte*>(raw.data()), raw.size()};

    psrio::MemoryInfo info;
    info.nchans    = 4;
    info.nifs      = 1;
    info.nbits     = 8;
    info.tsamp     = 0.002;
    info.fch1      = 1420.0;
    info.foff      = -0.25;
    info.source    = "B1937+21";
    info.telescope = "Arecibo";
    info.raj       = 193700.0;
    info.dej       = 210000.0;

    // Non-owning span constructor
    psrio::MemoryBlock mem(info, byte_view);
    REQUIRE(mem.nchans() == 4U);
    REQUIRE(mem.nsamples() == 2U);
    REQUIRE(mem.source_name() == "B1937+21");
    REQUIRE(mem.telescope() == "Arecibo");
    REQUIRE(mem.raj() == 193700.0);
    REQUIRE(mem.dej() == 210000.0);
    REQUIRE(mem.bandwidth() == 1.0);
    REQUIRE(mem.center_frequency() == 1420.0 + (-0.25 * 3.0 / 2.0));
    REQUIRE_FALSE(mem.fswap_enabled());

    // Zero-copy view_block
    const auto v0 = mem.view_block(1);
    REQUIRE(v0.data() == byte_view.data());
    REQUIRE(v0.size() == 4U);
    REQUIRE(mem.tell() == 1U);

    // Zero-copy view_bytes
    const auto v1 = mem.view_bytes(4);
    REQUIRE(v1.data() == byte_view.data() + 4);
    REQUIRE(v1.size() == 4U);
    REQUIRE(mem.tell() == 2U);

    // Rewind and fswap
    mem.rewind();
    mem.set_fswap(true);
    REQUIRE(mem.fswap_enabled());
    std::vector<std::byte> reversed(4);
    REQUIRE(mem.read_block(1, reversed) == 1U);
    REQUIRE(reversed[0] == std::byte{4});
    REQUIRE(reversed[1] == std::byte{3});
    REQUIRE(reversed[2] == std::byte{2});
    REQUIRE(reversed[3] == std::byte{1});

    // Multi-type unpacking (fswap still enabled: channels per sample reversed)
    mem.rewind();
    std::vector<std::uint8_t> u8_out(8);
    REQUIRE(mem.read_samples(2, std::span<std::uint8_t>{u8_out}) == 2U);
    REQUIRE(u8_out == std::vector<std::uint8_t>{4, 3, 2, 1, 8, 7, 6, 5});

    // Allocating read_samples<float> in file order
    mem.rewind();
    mem.set_fswap(false);
    const auto float_out = mem.read_samples<float>(2);
    REQUIRE(float_out.size() == 8U);
    REQUIRE(float_out[0] == 1.0F);
    REQUIRE(float_out[7] == 8.0F);
}

namespace {

template <typename T>
void check_memory_fswap(int nbits, psrio::BitOrder order) {
    psrio::MemoryInfo info;
    info.nchans                    = 8;
    info.nifs                      = 2;
    info.nbits                     = nbits;
    info.bit_order                 = order;
    info.tsamp                     = 1.0e-3;
    constexpr std::uint64_t kSamps = 4;
    const auto values              = kSamps * info.nchans * info.nifs;
    std::vector<std::byte> payload;
    if (nbits == 32) {
        for (std::uint64_t i = 0; i < values; ++i) {
            const auto value = (static_cast<float>(i) * 0.75F) - 3.0F;
            const auto* raw  = reinterpret_cast<const std::byte*>(&value);
            payload.insert(payload.end(), raw, raw + sizeof(float));
        }
    } else {
        payload.resize(values * static_cast<std::uint64_t>(nbits) / 8U);
        for (std::size_t i = 0; i < payload.size(); ++i) {
            payload[i] = std::byte{static_cast<unsigned char>((i * 53U) + 7U)};
        }
    }
    psrio::MemoryBlock block(info, payload);
    const auto plain = block.read_samples<T>(kSamps);
    block.rewind();
    block.set_fswap(true);
    const auto swapped = block.read_samples<T>(kSamps);
    REQUIRE(swapped.size() == plain.size());
    const auto rows = kSamps * info.nifs;
    for (std::uint64_t row = 0; row < rows; ++row) {
        for (std::uint64_t chan = 0; chan < info.nchans; ++chan) {
            REQUIRE(swapped[(row * info.nchans) + chan] ==
                    plain[(row * info.nchans) + (info.nchans - 1U - chan)]);
        }
    }

    // read_block reverses every IF row of a packed sample the same way.
    if constexpr (std::same_as<T, float>) {
        block.rewind();
        const auto packed = block.read_block(kSamps);
        psrio::MemoryBlock reread(info, packed);
        REQUIRE(reread.read_samples<float>(kSamps) == swapped);
    }
}

} // namespace

TEST_CASE("MemoryBlock read_samples honours set_fswap for every bit depth",
          "[memory][fswap]") {
    for (const int nbits : {1, 2, 4, 8, 16, 32}) {
        for (const auto order :
             {psrio::BitOrder::kLsbFirst, psrio::BitOrder::kMsbFirst}) {
            CAPTURE(nbits);
            check_memory_fswap<float>(nbits, order);
            if (nbits <= 8) {
                check_memory_fswap<std::uint8_t>(nbits, order);
            }
            if (nbits == 16) {
                check_memory_fswap<std::uint16_t>(nbits, order);
            }
        }
    }
}

TEST_CASE("A copied MemoryBlock owns its samples", "[memory]") {
    psrio::MemoryInfo info;
    info.nchans = 2;
    info.tsamp  = 1.0e-3;
    auto original =
        std::make_unique<psrio::MemoryBlock>(info, std::vector<std::byte>{
                                                       std::byte{1},
                                                       std::byte{2},
                                                       std::byte{3},
                                                       std::byte{4},
                                                   });
    original->seek(1);
    const auto* source = original->view_block(1).data();
    original->seek(1);

    psrio::MemoryBlock copied(*original);
    psrio::MemoryBlock assigned(info, std::vector<std::byte>(2));
    assigned = *original;
    original.reset();

    for (auto* block : {&copied, &assigned}) {
        CHECK(block->tell() == 1U);
        CHECK(block->nsamples() == 2U);
        const auto view = block->view_block(1);
        CHECK(view.data() != source);
        CHECK(view[0] == std::byte{3});
        CHECK(view[1] == std::byte{4});
    }

    const psrio::MemoryBlock moved(std::move(copied));
    auto again = moved;
    again.rewind();
    CHECK(again.read_samples<float>(2) ==
          std::vector<float>{1.0F, 2.0F, 3.0F, 4.0F});

    // A copy of a view still looks at the caller's bytes.
    const std::vector<std::byte> bytes(4, std::byte{7});
    const psrio::MemoryBlock view(info, std::span<const std::byte>(bytes));
    auto shared = view;
    CHECK(shared.view_block(1).data() == bytes.data());
}

TEST_CASE("An int8 MemoryBlock keeps its sign in a SIGPROC header",
          "[memory][block]") {
    psrio::MemoryInfo info;
    info.nchans         = 2;
    info.tsamp          = 1.0e-3;
    info.fch1           = 1400.0;
    info.foff           = -1.0;
    info.samples_signed = true;
    const std::vector<std::byte> bytes{std::byte{0xFF}, std::byte{0x02}};
    const auto header = psrio::sigproc_header_of(
        psrio::BlockSource(psrio::MemoryBlock(info, bytes)));
    CHECK(header.samples_are_signed());

    auto file = header.to_bytes();
    file.insert(file.end(), bytes.begin(), bytes.end());
    const TempFile path(file);
    psrio::formats::sigproc::FilterbankReader reader(path.path());
    CHECK(reader.read_samples<float>(1) == std::vector<float>{-1.0F, 2.0F});

    info.samples_signed = false;
    CHECK_FALSE(psrio::sigproc_header_of(
                    psrio::BlockSource(psrio::MemoryBlock(info, bytes)))
                    .signed_data.has_value());
}
