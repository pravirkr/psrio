#include "psrio/astro.hpp"
#include "psrio/block_source.hpp"
#include "psrio/common/types.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/formats/psrdada.hpp"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <ascii_header.h>
#include <atomic>
#include <chrono>
#include <csignal>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <fmt/format.h>
#include <functional>
#include <future>
#include <ipcbuf.h>
#include <ipcio.h>
#include <memory>
#include <optional>
#include <pthread.h>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sys/types.h> // IWYU pragma: keep (key_t on glibc)
#include <thread>
#include <type_traits>
#include <unistd.h>
#include <utility>
#include <vector>

using psrio::BlockSource;
using psrio::FormatError;
using psrio::IoError;
using psrio::SampleType;
using psrio::ValidationError;
using psrio::formats::psrdada::AxisOrder;
using psrio::formats::psrdada::HeaderDialect;
using psrio::formats::psrdada::PageLease;
using psrio::formats::psrdada::RingHeader;
using psrio::formats::psrdada::RingOpenOptions;
using psrio::formats::psrdada::RingReader;
using psrio::formats::psrdada::RingStream;
using psrio::formats::psrdada::WaitStatus;

namespace {

void set_header(char* header, const char* key, const char* fmt, auto value) {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg): PSRDADA C API
    if (ascii_header_set(header, key, fmt, value) < 0) {
        throw std::runtime_error(std::string("ascii_header_set failed for ") +
                                 key);
    }
}

class RingPair {
public:
    RingPair(const RingPair&)            = delete;
    RingPair& operator=(const RingPair&) = delete;

    RingPair(RingPair&& other) noexcept
        : m_key(other.m_key),
          m_header(other.m_header),
          m_data(other.m_data),
          m_header_bufsz(other.m_header_bufsz),
          m_live(other.m_live) {
        other.m_live = false;
    }

    RingPair& operator=(RingPair&&) = delete;

    ~RingPair() {
        if (!m_live) {
            return;
        }
        ipcio_destroy(&m_data);
        ipcbuf_destroy(&m_header);
    }

    static RingPair create(std::uint64_t data_bytes) {
        const auto page = static_cast<std::uint64_t>(sysconf(_SC_PAGESIZE));
        return create(data_bytes == 0U ? 4U
                                       : ((data_bytes + page - 1U) / page) + 2U,
                      page, 1U);
    }

    static RingPair
    create(std::uint64_t nbufs, std::uint64_t bufsz, unsigned nreaders) {
        const std::uint64_t header_bufsz = 4096;
        std::mt19937 rng{std::random_device{}()};
        std::uniform_int_distribution<unsigned> dist(0x1000U, 0x7ffeU);
        for (int attempt = 0; attempt < 32; ++attempt) {
            const auto key  = static_cast<key_t>(dist(rng) & ~1U);
            ipcbuf_t header = IPCBUF_INIT;
            ipcio_t data    = IPCIO_INIT;
            if (ipcbuf_create(&header, key + 1, 4, header_bufsz, nreaders) <
                0) {
                continue;
            }
            if (ipcio_create(&data, key, nbufs, bufsz, nreaders) < 0) {
                ipcbuf_destroy(&header);
                continue;
            }
            return {key, header, data, header_bufsz};
        }
        throw std::runtime_error("could not create a PSRDADA ring");
    }

    [[nodiscard]] key_t key() const { return m_key; }

    void write_header(const std::function<void(char*)>& fill) const {
        ipcbuf_t writer = IPCBUF_INIT;
        if (ipcbuf_connect(&writer, m_key + 1) < 0) {
            throw std::runtime_error("header connect failed");
        }
        const std::unique_ptr<ipcbuf_t, decltype(&ipcbuf_disconnect)> connected(
            &writer, &ipcbuf_disconnect);

        if (ipcbuf_lock_write(&writer) < 0) {
            throw std::runtime_error("header lock_write failed");
        }
        char* buf = ipcbuf_get_next_write(&writer);
        if (buf == nullptr) {
            throw std::runtime_error("header get_next_write failed");
        }
        std::memset(buf, 0, static_cast<std::size_t>(m_header_bufsz));
        fill(buf);
        if (ipcbuf_mark_filled(&writer, m_header_bufsz) < 0) {
            throw std::runtime_error("header mark_filled failed");
        }
        if (ipcbuf_unlock_write(&writer) < 0) {
            throw std::runtime_error("header unlock_write failed");
        }
    }

    void write_data(std::span<const std::uint8_t> bytes) const {
        ipcio_t writer = IPCIO_INIT;
        if (ipcio_connect(&writer, m_key) < 0) {
            throw std::runtime_error("data connect failed");
        }
        const std::unique_ptr<ipcio_t, decltype(&ipcio_disconnect)> connected(
            &writer, &ipcio_disconnect);

        // 'W' raises start-of-data on the first buffer. 'w' leaves the ring
        // inactive, so a reader blocks forever on a partial buffer.
        if (ipcio_open(&writer, 'W') < 0) {
            throw std::runtime_error("data open failed");
        }
        // Declared after `connected`, so the ring closes before it disconnects.
        const std::unique_ptr<ipcio_t, decltype(&ipcio_close)> opened(
            &writer, &ipcio_close);
        if (!bytes.empty()) {
            // ipcio_write takes char* but does not modify the buffer.
            const auto wrote = ipcio_write(
                &writer,
                // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
                const_cast<char*>(reinterpret_cast<const char*>(bytes.data())),
                bytes.size());
            if (std::cmp_not_equal(wrote, bytes.size())) {
                throw std::runtime_error("data write failed");
            }
        }
        if (ipcio_stop(&writer) < 0) {
            throw std::runtime_error("data stop failed");
        }
    }

private:
    RingPair(key_t key,
             ipcbuf_t header,
             ipcio_t data,
             std::uint64_t header_bufsz)
        : m_key(key),
          m_header(header),
          m_data(data),
          m_header_bufsz(header_bufsz) {}

    key_t m_key;
    ipcbuf_t m_header{};
    ipcio_t m_data{};
    std::uint64_t m_header_bufsz;
    bool m_live = true;
};

void fill_base(char* header, int nchan, int nbit) {
    set_header(header, "NCHAN", "%d", nchan);
    set_header(header, "NBIT", "%d", nbit);
    set_header(header, "NPOL", "%d", 1);
    set_header(header, "NDIM", "%d", 1);
    set_header(header, "ORDER", "%s", "TF");
    set_header(header, "CFREQ", "%f", 1400.0);
    set_header(header, "BANDWIDTH", "%f", -200.0);
    set_header(header, "TSAMP", "%f", 64.0);
    set_header(header, "UTC_START", "%s", "2020-01-02-03:04:05");
    set_header(header, "BEAM", "%d", 7);
}

std::time_t expected_utc() {
    std::tm broken{};
    // NOLINTNEXTLINE(misc-include-cleaner): POSIX, declared by <ctime> on glibc
    if (strptime("2020-01-02-03:04:05", "%Y-%m-%d-%H:%M:%S", &broken) ==
        nullptr) {
        throw std::runtime_error("strptime failed");
    }
    return timegm(&broken); // NOLINT(misc-include-cleaner): POSIX
}

std::vector<std::byte> as_bytes(const std::vector<std::uint8_t>& bytes) {
    std::vector<std::byte> out(bytes.size());
    for (std::size_t index = 0; index < bytes.size(); ++index) {
        out[index] = std::byte{bytes[index]};
    }
    return out;
}

} // namespace

static_assert(psrio::concepts::BlockReader<RingReader>);
static_assert(std::is_constructible_v<BlockSource, RingReader>);

TEST_CASE("PSRDADA header sets frequency, sampling and beam", "[psrdada]") {
    const auto ring = RingPair::create(0);
    ring.write_header([](char* header) { fill_base(header, 4, 8); });
    ring.write_data({});

    RingReader source(static_cast<std::uint32_t>(ring.key()));
    CHECK(source.nchans() == 4U);
    CHECK(source.nifs() == 1U);
    CHECK(source.nbits() == 8);
    CHECK(source.sample_type() == SampleType::kUInt8);
    CHECK(source.bytes_per_sample() == 4U);
    CHECK(source.fch1() == 1475.0);
    CHECK(source.foff() == -50.0);
    CHECK(source.spectra_rate() == 1.0e6 / 64.0);
    CHECK(source.tsamp() == 64.0 / 1.0e6);
    CHECK(source.utc_start() == expected_utc());
    CHECK(source.beam() == 7);
    CHECK(source.tstart() == 0.0);
    CHECK_FALSE(source.has_nsamples());
    CHECK(source.nsamples() == 0U);
    CHECK(source.tell() == 0U);

    std::vector<std::byte> dest(4);
    CHECK(source.read_block(1, dest) == 0U);
    CHECK(source.has_nsamples());
    CHECK(source.nsamples() == 0U);
}

TEST_CASE("PSRDADA read returns the byte pattern then end of data",
          "[psrdada]") {
    constexpr int kNChan            = 4;
    constexpr std::uint64_t kNSamps = 16;
    const auto ring                 = RingPair::create(kNChan * kNSamps);
    ring.write_header([](char* header) { fill_base(header, kNChan, 8); });
    std::vector<std::uint8_t> bytes(kNChan * kNSamps);
    for (std::size_t index = 0; index < bytes.size(); ++index) {
        bytes[index] = static_cast<std::uint8_t>(index);
    }
    ring.write_data(bytes);

    RingReader source(static_cast<std::uint32_t>(ring.key()));
    const auto expected = as_bytes(bytes);
    std::vector<std::byte> got(expected.size());
    CHECK(source.read_block(kNSamps, got) == kNSamps);
    CHECK(got == expected);
    CHECK(source.tell() == kNSamps);

    std::vector<std::byte> extra(expected.size(), std::byte{7});
    CHECK(source.read_block(kNSamps, extra) == 0U);
    CHECK(source.has_nsamples());
    CHECK(source.nsamples() == kNSamps);

    source.rewind();
    CHECK(source.tell() == 0U);
    std::vector<float> floats(kNSamps * static_cast<std::uint64_t>(kNChan));
    CHECK(source.read_samples(kNSamps, floats) == kNSamps);
    for (std::size_t index = 0; index < floats.size(); ++index) {
        CHECK(floats[index] == static_cast<float>(index));
    }

    BlockSource front(std::move(source));
    CHECK(front.nchans() == 4U);
    CHECK(front.sample_type() == SampleType::kUInt8);
    std::vector<std::byte> tail(4);
    CHECK(front.read_block(1, tail) == 0U);
}

TEST_CASE("PSRDADA 4-bit samples use a packed stride", "[psrdada]") {
    constexpr int kNChan            = 8;
    constexpr std::uint64_t kStride = 4;
    constexpr std::uint64_t kNSamps = 10;
    const auto ring                 = RingPair::create(kStride * kNSamps);
    ring.write_header([](char* header) { fill_base(header, kNChan, 4); });
    std::vector<std::uint8_t> bytes(kStride * kNSamps);
    for (std::size_t index = 0; index < bytes.size(); ++index) {
        bytes[index] = static_cast<std::uint8_t>(0xA0 + index);
    }
    ring.write_data(bytes);

    RingReader source(static_cast<std::uint32_t>(ring.key()));
    CHECK(source.sample_type() == SampleType::kUInt4);
    CHECK(source.bytes_per_sample() == kStride);
    const auto expected = as_bytes(bytes);
    std::vector<std::byte> got(expected.size());
    CHECK(source.read_block(kNSamps, got) == kNSamps);
    CHECK(got == expected);
}

TEST_CASE("PSRDADA skip moves back inside the current page", "[psrdada]") {
    constexpr int kNChan            = 4;
    constexpr std::uint64_t kNSamps = 16;
    const auto ring                 = RingPair::create(kNChan * kNSamps);
    ring.write_header([](char* header) { fill_base(header, kNChan, 8); });
    std::vector<std::uint8_t> bytes(kNChan * kNSamps);
    for (std::size_t index = 0; index < bytes.size(); ++index) {
        bytes[index] = static_cast<std::uint8_t>(index);
    }
    ring.write_data(bytes);

    RingReader source(static_cast<std::uint32_t>(ring.key()));
    CHECK_THROWS_AS(source.skip(-1), ValidationError);

    std::vector<std::byte> first(16);
    REQUIRE(source.read_block(4, first) == 4U);
    CHECK(source.tell() == 4U);
    source.skip(-2);
    CHECK(source.tell() == 2U);

    std::vector<std::byte> again(16);
    REQUIRE(source.read_block(4, again) == 4U);
    const auto expected = as_bytes(bytes);
    CHECK(std::vector<std::byte>(expected.begin() + 8, expected.begin() + 24) ==
          again);
    CHECK(source.tell() == 6U);
}

TEST_CASE("PSRDADA rejects non-intensity headers and a missing ring",
          "[psrdada]") {
    const auto expect_invalid = [](const std::function<void(char*)>& fill) {
        const auto ring = RingPair::create(0);
        ring.write_header(fill);
        REQUIRE_THROWS_AS(RingReader(static_cast<std::uint32_t>(ring.key())),
                          ValidationError);
    };

    expect_invalid([](char* header) {
        fill_base(header, 4, 8);
        set_header(header, "NPOL", "%d", 2);
    });
    expect_invalid([](char* header) {
        fill_base(header, 4, 8);
        set_header(header, "ORDER", "%s", "FT");
    });
    expect_invalid([](char* header) {
        fill_base(header, 4, 8);
        set_header(header, "NDIM", "%d", 2);
    });
    expect_invalid([](char* header) {
        set_header(header, "NBIT", "%d", 8);
        set_header(header, "NPOL", "%d", 1);
        set_header(header, "TSAMP", "%f", 64.0);
        set_header(header, "CFREQ", "%f", 1400.0);
        set_header(header, "BANDWIDTH", "%f", -200.0);
        set_header(header, "UTC_START", "%s", "2020-01-02-03:04:05");
    });

    std::mt19937 rng{std::random_device{}()};
    std::uniform_int_distribution<unsigned> dist(0x1000U, 0x7ffeU);
    bool threw = false;
    for (int attempt = 0; attempt < 32; ++attempt) {
        const auto key = static_cast<key_t>(dist(rng) & ~1U);
        ipcio_t probe  = IPCIO_INIT;
        if (ipcio_connect(&probe, key) == 0) {
            ipcio_disconnect(&probe);
            continue;
        }
        REQUIRE_THROWS_AS(RingReader(static_cast<std::uint32_t>(key)), IoError);
        threw = true;
        break;
    }
    REQUIRE(threw);
}

namespace {

using std::chrono::milliseconds;
using Bytes = std::vector<std::uint8_t>;

/// Long enough never to expire unless a ring is stuck.
constexpr milliseconds kPatience{5000};

/// How a writer locks the ring and ends its header transfers.
enum class WriterStyle : std::uint8_t {
    kLockPerScan, ///< Locks per observation, header transfer never ends
    kPersistent,  ///< Locks once, header transfer never ends
    kClient,      ///< As dada_client: end-of-data on every header
};

/// Writes observations page by page. Throws where PSRDADA would block for
/// good, so that a broken reader fails a test instead of hanging it.
class ScanWriter {
public:
    ScanWriter(key_t key, WriterStyle style) : m_style(style) {
        if (ipcbuf_connect(&m_header, key + 1) < 0 ||
            ipcbuf_connect(&m_data, key) < 0) {
            throw std::runtime_error("writer connect failed");
        }
        if (m_style == WriterStyle::kPersistent) {
            lock();
        }
    }

    ScanWriter(const ScanWriter&)            = delete;
    ScanWriter& operator=(const ScanWriter&) = delete;
    ScanWriter(ScanWriter&&)                 = delete;
    ScanWriter& operator=(ScanWriter&&)      = delete;

    ~ScanWriter() {
        if (ipcbuf_is_writer(&m_header) != 0) {
            ipcbuf_unlock_write(&m_header);
        }
        if (ipcbuf_is_writer(&m_data) != 0) {
            ipcbuf_unlock_write(&m_data);
        }
        ipcbuf_disconnect(&m_header);
        ipcbuf_disconnect(&m_data);
    }

    void header(std::string_view text) {
        if (m_style != WriterStyle::kPersistent) {
            lock();
        } else if (m_scans++ > 0) {
            check(ipcbuf_relock_write(&m_data), "relock");
        }
        const auto bufsz = ipcbuf_get_bufsz(&m_header);
        char* buf        = next_buffer(m_header);
        std::memset(buf, 0, static_cast<std::size_t>(bufsz));
        std::memcpy(buf, text.data(), text.size());
        if (m_style == WriterStyle::kClient) {
            check(ipcbuf_enable_eod(&m_header), "header end-of-data");
        }
        check(ipcbuf_mark_filled(&m_header, bufsz), "header mark_filled");
    }

    void page(const Bytes& bytes) { put(bytes, false); }

    /// Write the final page, which may be short, full or empty.
    void last_page(const Bytes& bytes) {
        put(bytes, true);
        if (m_style != WriterStyle::kPersistent) {
            check(ipcbuf_unlock_write(&m_header), "header unlock");
            check(ipcbuf_unlock_write(&m_data), "data unlock");
        }
    }

    void scan(std::string_view text, const std::vector<Bytes>& pages) {
        header(text);
        for (std::size_t index = 0; index + 1U < pages.size(); ++index) {
            page(pages[index]);
        }
        last_page(pages.back());
    }

private:
    static void check(int status, const char* what) {
        if (status < 0) {
            throw std::runtime_error(std::string("writer failed: ") + what);
        }
    }

    static void until(const std::function<bool()>& ready, const char* what) {
        const auto deadline = std::chrono::steady_clock::now() + kPatience;
        while (!ready()) {
            if (std::chrono::steady_clock::now() > deadline) {
                throw std::runtime_error(std::string("writer blocked: ") +
                                         what);
            }
            std::this_thread::sleep_for(std::chrono::microseconds(100));
        }
    }

    void lock() {
        check(ipcbuf_lock_write(&m_header), "header lock");
        check(ipcbuf_lock_write(&m_data), "data lock");
    }

    static void wait_writable(ipcbuf_t& ring) {
        const auto each_reader = [&ring](auto&& enough) {
            const auto readers = static_cast<int>(ring.sync->n_readers);
            for (int reader = 0; reader < readers; ++reader) {
                if (!enough(reader)) {
                    return false;
                }
            }
            return true;
        };
        if (ipcbuf_is_wchange(&ring) != 0) {
            until(
                [&] {
                    return each_reader([&ring](int reader) {
                        return ipcbuf_get_sodack_iread(&ring, reader) > 0U;
                    });
                },
                "start of data not acknowledged");
        }
        const auto slot = ring.sync->w_buf_next % ring.sync->nbufs;
        if (ring.count[slot] != 0) {
            until(
                [&] {
                    return each_reader([&ring](int reader) {
                        return ipcbuf_get_nclear_iread(&ring, reader) > 0U;
                    });
                },
                "ring full");
        }
    }

    static char* next_buffer(ipcbuf_t& ring) {
        wait_writable(ring);
        char* buf = ipcbuf_get_next_write(&ring);
        if (buf == nullptr) {
            throw std::runtime_error("get_next_write failed");
        }
        return buf;
    }

    void put(const Bytes& bytes, bool last) {
        if (bytes.empty()) {
            if (ipcbuf_is_wchange(&m_data) != 0) {
                next_buffer(m_data);
            }
            // For an empty page ipcbuf_mark_filled opens the buffer itself.
            // As ipcio_close does, step back if that was one too many.
            wait_writable(m_data);
            check(ipcbuf_mark_filled(&m_data, 0), "data end-of-data");
            m_data.sync->w_buf_next = m_data.sync->w_buf_curr;
            return;
        }
        char* buf = next_buffer(m_data);
        std::memcpy(buf, bytes.data(), bytes.size());
        if (last && bytes.size() == ipcbuf_get_bufsz(&m_data)) {
            check(ipcbuf_enable_eod(&m_data), "data end-of-data");
        }
        check(ipcbuf_mark_filled(&m_data, bytes.size()), "data mark_filled");
    }

    ipcbuf_t m_header = IPCBUF_INIT;
    ipcbuf_t m_data   = IPCBUF_INIT;
    WriterStyle m_style;
    int m_scans = 0;
};

Bytes pattern(std::size_t size, std::size_t scan, std::size_t page) {
    Bytes out(size);
    for (std::size_t index = 0; index < size; ++index) {
        out[index] =
            static_cast<std::uint8_t>(((scan * 31U) + (page * 7U) + index));
    }
    return out;
}

std::string standard_header(int nchan, int scan) {
    return fmt::format("NCHAN {}\nNBIT 8\nNPOL 1\nNDIM 1\nORDER TF\n"
                       "CFREQ 1400\nBANDWIDTH -200\nTSAMP 64\n"
                       "UTC_START 2020-01-02-03:04:05\nBEAM {}\n",
                       nchan, scan);
}

std::string
craft_header(std::string_view order, int nbeam, int npol, int nchan, int nbit) {
    return fmt::format("DORDER {}\nNBEAM {}\nNPOL {}\nNCHAN {}\nNBIT {}\n"
                       "TSAMP 0.001\nFREQ 1400.0\nBW -1.0\n"
                       "MJD_START 60000.5\n",
                       order, nbeam, npol, nchan, nbit);
}

constexpr RingOpenOptions kCraftOptions{.dialect = HeaderDialect::kCraft};

std::uint32_t key_of(const RingPair& ring) {
    return static_cast<std::uint32_t>(ring.key());
}

Bytes copy_of(std::span<const std::byte> bytes) {
    Bytes out(bytes.size());
    std::ranges::transform(bytes, out.begin(), [](std::byte b) {
        return std::to_integer<std::uint8_t>(b);
    });
    return out;
}

/// Read the open observation to its end.
Bytes read_scan(RingStream& stream) {
    Bytes out;
    PageLease page;
    auto status = stream.next_page(page, kPatience);
    while (status == WaitStatus::kReady) {
        const auto bytes = copy_of(page.bytes());
        out.insert(out.end(), bytes.begin(), bytes.end());
        status = stream.next_page(page, kPatience);
    }
    REQUIRE(status == WaitStatus::kEndOfData);
    return out;
}

Bytes joined(const std::vector<Bytes>& pages) {
    Bytes out;
    for (const auto& page : pages) {
        out.insert(out.end(), page.begin(), page.end());
    }
    return out;
}

void on_signal(int /*signal*/) {}

} // namespace

TEST_CASE("RingHeader reads the CRAFT dialect", "[psrdada][header]") {
    const auto text   = craft_header("TFBP", 4, 2, 16, 32) +
                        "RA 187.5\nDEC -45.25\nBEAM_ID 5,7,9,11\n"
                        "OBS_ID sb123   # comment\nSOURCE PSR J1752-2806\n"
                        "# end of header\nBEAM 9\n";
    const auto header = RingHeader::parse(text, kCraftOptions);
    CHECK(header.dialect() == HeaderDialect::kCraft);
    CHECK(header.axis_order() == AxisOrder::kTFBP);
    CHECK(header.nbeams() == 4U);
    CHECK(header.npol() == 2U);
    CHECK(header.nchans() == 16U);
    CHECK(header.nbits() == 32);
    CHECK(header.sample_type() == SampleType::kFloat32);
    CHECK(header.bytes_per_beam_spectrum() == 64U);
    CHECK(header.bytes_per_time_slice() == 512U);
    CHECK(header.tsamp() == 0.001);
    CHECK(header.spectra_rate() == 1000.0);
    CHECK(header.fch1() == 1400.0);
    CHECK(header.foff() == -1.0);
    CHECK(header.bandwidth() == 16.0);
    CHECK(header.center_frequency() == 1392.5);
    CHECK(header.tstart() == 60000.5);
    CHECK(header.utc_start() == psrio::astro::mjd_to_time(60000.5));
    CHECK(header.raj() == Catch::Approx(123000.0));
    CHECK(header.dej() == Catch::Approx(-451500.0));
    CHECK(psrio::astro::ra_to_degrees(header.raj()) == Catch::Approx(187.5));
    CHECK(header.source_name() == "PSR J1752-2806");
    CHECK(header.telescope() == "Unknown");
    CHECK(header.header_string("BEAM_ID") == "5,7,9,11");
    CHECK(header.header_string("obs_id") == "sb123");
    CHECK(header.header_int("nbeam") == 4);
    CHECK(header.header_real("TSAMP") == 0.001);
    CHECK_FALSE(header.has_key("INT_TIME"));
    CHECK_FALSE(header.header_int("INT_TIME").has_value());
    CHECK(header.beam() == 0);
    CHECK(header.raw_header() == text);
    CHECK_THROWS_AS(header.header_int("OBS_ID"), FormatError);
    CHECK_THROWS_AS(header.header_real("OBS_ID"), FormatError);

    // SRC_RAJ and SRC_DEJ are packed in either dialect.
    const auto packed =
        RingHeader::parse(craft_header("TFBP", 4, 2, 16, 32) +
                              "SRC_RAJ 123000\nSRC_DEJ -451500\n",
                          kCraftOptions);
    CHECK(packed.raj() == 123000.0);
    CHECK(packed.dej() == -451500.0);

    auto plural = craft_header("BPFT", 4, 1, 16, 8);
    plural.replace(plural.find("NBEAM "), 6, "NBEAMS ");
    CHECK(RingHeader::parse(plural, kCraftOptions).nbeams() == 4U);

    const auto fallback = RingHeader::parse(
        "ORDER bptf\nNBEAM 1\nNPOL 1\nNCHAN 8\nNBIT 2\nTSAMP 1e-3\n"
        "FREQ 1400\nBW 1\nUTC_START 2020-01-02-03:04:05\n",
        kCraftOptions);
    CHECK(fallback.axis_order() == AxisOrder::kBPTF);
    CHECK(fallback.sample_type() == SampleType::kUInt2);
    CHECK(fallback.utc_start() == expected_utc());
}

TEST_CASE("RingHeader reads the standard dialect", "[psrdada][header]") {
    const std::string base = "NCHAN 8\nNPOL 1\nTSAMP 100.0\nCFREQ 1400.0\n"
                             "BANDWIDTH -8.0\nMJD_START 60000.5\n";
    const auto offset      = base + "NBIT -32\nOBS_OFFSET 320\n"
                                    "RA 12:30:00.0\nDEC -45:15:00.0\n";
    const auto header      = RingHeader::parse(offset);
    CHECK(header.sample_type() == SampleType::kFloat32);
    CHECK(header.nbits() == 32);
    CHECK(header.axis_order() == AxisOrder::kTF);
    CHECK(header.tsamp() == Catch::Approx(1.0e-4));
    CHECK(header.fch1() == 1403.5);
    CHECK(header.foff() == -1.0);
    CHECK(header.obs_offset_bytes() == 320U);
    CHECK((header.tstart() - 60000.5) * 86400.0 ==
          Catch::Approx(1.0e-3).margin(1.0e-6));
    CHECK(header.raj() == 123000.0);
    CHECK(header.dej() == -451500.0);
    CHECK(RingHeader::parse(offset, {.apply_obs_offset = false}).tstart() ==
          60000.5);

    CHECK(RingHeader::parse(base + "NBIT 32\n").sample_type() ==
          SampleType::kUInt32);
    CHECK(RingHeader::parse(base + "NBIT 32\nDTYPE <f4\n").sample_type() ==
          SampleType::kFloat32);
    // The first occurrence wins, and text beyond HDR_SIZE is not a header.
    CHECK(RingHeader::parse(base + "NBIT 8\nNBIT 16\n").nbits() == 8);
    const auto sized = "HDR_SIZE 00000\n" + base + "NBIT 8\n";
    auto clipped     = sized + "BEAM 3\n";
    clipped.replace(9, 5, fmt::format("{:05}", sized.size()));
    CHECK(RingHeader::parse(clipped).beam() == 0);

    // UTC_START alone gives an MJD that converts back to the same second.
    const auto utc = RingHeader::parse(standard_header(4, 3));
    CHECK(utc.utc_start() == expected_utc());
    CHECK(psrio::astro::mjd_to_time(utc.tstart()) == expected_utc());
    CHECK(utc.beam() == 3);
    const auto unset =
        RingHeader::parse(standard_header(4, 3) + "MJD_START 0\n");
    CHECK(unset.tstart() == utc.tstart());
}

TEST_CASE("RingHeader rejects unusable headers", "[psrdada][header]") {
    const auto craft = craft_header("TFBP", 4, 2, 16, 32);
    CHECK_THROWS_AS(RingHeader::parse(craft), ValidationError);
    CHECK_THROWS_WITH(RingHeader::parse(craft),
                      Catch::Matchers::ContainsSubstring("DORDER") &&
                          Catch::Matchers::ContainsSubstring("kCraft"));
    CHECK_THROWS_AS(
        RingHeader::parse("NCHAN 8\nNPOL 1\nNBIT 8\nTSAMP 64\nCFREQ 1400\n"
                          "BANDWIDTH -8\nMJD_START 0\n"),
        ValidationError);
    CHECK_THROWS_AS(RingHeader::parse("", kCraftOptions), ValidationError);

    const auto rejects_craft = [](const std::string& text,
                                  RingOpenOptions options = kCraftOptions) {
        CHECK_THROWS_AS(RingHeader::parse(text, options), ValidationError);
    };
    rejects_craft(craft_header("FTBP", 1, 1, 16, 8));
    rejects_craft(craft_header("TF", 2, 1, 16, 8));
    rejects_craft(craft_header("TFBP", 2, 4, 16, 8));
    rejects_craft(craft_header("BPFT", 2, 1, 16, 4));
    rejects_craft(craft_header("TFBP", 8, 1, 3, 4));
    rejects_craft(craft_header("TFBP", 0, 1, 16, 8));
    rejects_craft(craft + "RA 400\n");
    rejects_craft(craft + "OBS_OFFSET 7\n");
    rejects_craft(craft,
                  {.dialect = HeaderDialect::kCraft, .allow_multibeam = false});
    rejects_craft(craft,
                  {.dialect = HeaderDialect::kCraft, .allow_multipol = false});

    const auto standard = standard_header(4, 0);
    const auto rejects  = [&standard](std::string_view from,
                                      std::string_view into) {
        auto text = standard;
        text.replace(text.find(from), from.size(), into);
        CHECK_THROWS_AS(RingHeader::parse(text), FormatError);
    };
    rejects("NCHAN 4", "NCHAN x");
    rejects("TSAMP 64", "TSAMP inf");
    rejects("CFREQ 1400", "CFREQ nan");
    rejects("BANDWIDTH -200", "BANDWIDTH -inf");
}

TEST_CASE("RingStream leases ring pages in place", "[psrdada][stream]") {
    constexpr std::size_t kBufsz = 4096;
    constexpr std::size_t kPages = 12;
    const auto ring              = RingPair::create(4, kBufsz, 1);
    auto writer = std::async(std::launch::async, [key = ring.key()] {
        ScanWriter out(key, WriterStyle::kLockPerScan);
        out.header(craft_header("TFBP", 2, 2, 16, 8));
        for (std::size_t page = 0; page < kPages; ++page) {
            out.page(pattern(kBufsz, 0, page));
        }
        out.last_page({});
    });

    RingStream stream(key_of(ring), kCraftOptions);
    PageLease page;
    CHECK_FALSE(stream.has_observation());
    CHECK_THROWS_AS(stream.header(), ValidationError);
    CHECK_THROWS_AS(stream.next_page(page), ValidationError);

    const auto slots = stream.data_slots();
    REQUIRE(slots.size() == 4U);
    CHECK(slots[0].bytes == kBufsz);
    REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
    CHECK(stream.has_observation());

    for (std::size_t index = 0; index < kPages; ++index) {
        REQUIRE(stream.next_page(page, kPatience) == WaitStatus::kReady);
        CHECK(page.page_index() == index);
        CHECK(page.nsamples() == kBufsz / 64U);
        CHECK_FALSE(page.is_last());
        REQUIRE(page.slot_index() < slots.size());
        CHECK(static_cast<const void*>(page.bytes().data()) ==
              slots[page.slot_index()].data);
        CHECK((copy_of(page.bytes()) == pattern(kBufsz, 0, index)));
    }

    PageLease other;
    CHECK_THROWS_AS(stream.next_page(other), ValidationError);
    CHECK_THROWS_AS(stream.next_observation(), ValidationError);
    CHECK_THROWS_AS(stream.finish_observation(), ValidationError);

    // A lease follows both its own move and the stream's.
    RingStream moved(std::move(stream));
    other              = std::move(page);
    const auto cleared = moved.occupancy().read_count;
    CHECK(other.active());
    other.release();
    CHECK_FALSE(other.active());
    other.release();
    CHECK(moved.occupancy().read_count == cleared + 1U);

    writer.get();
    CHECK(moved.occupancy().nfull == 1U);
    CHECK(moved.occupancy().nbufs == 4U);
    CHECK(moved.next_page(page, kPatience) == WaitStatus::kEndOfData);
    CHECK(moved.next_page(page, kPatience) == WaitStatus::kEndOfData);
    CHECK(moved.finish_observation() == WaitStatus::kReady);
    CHECK(moved.finish_observation() == WaitStatus::kReady);
    CHECK_FALSE(moved.has_observation());
}

TEST_CASE("RingStream checks that pages hold whole samples",
          "[psrdada][stream]") {
    const auto ring = RingPair::create(8, 2048, 1);
    ScanWriter out(ring.key(), WriterStyle::kLockPerScan);
    RingStream stream(key_of(ring), kCraftOptions);
    PageLease page;

    // 2 beams x 4 channels x 4 bytes = 32 bytes per sample.
    const auto atomic = craft_header("BPFT", 2, 1, 4, 32);
    out.scan(atomic, {Bytes(2048), Bytes(2048), Bytes(544)});
    REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
    for (int index = 0; index < 2; ++index) {
        REQUIRE(stream.next_page(page, kPatience) == WaitStatus::kReady);
        CHECK(page.nsamples() == 64U);
        CHECK_FALSE(page.is_last());
    }
    REQUIRE(stream.next_page(page, kPatience) == WaitStatus::kReady);
    CHECK(page.nsamples() == 17U);
    CHECK(page.is_last());
    CHECK(stream.next_page(page, kPatience) == WaitStatus::kEndOfData);

    out.scan(atomic, {Bytes(545)});
    REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
    CHECK_THROWS_AS(stream.next_page(page, kPatience), FormatError);
    CHECK(stream.next_page(page, kPatience) == WaitStatus::kEndOfData);

    // With time slowest, only the end of the observation may be ragged.
    out.scan(craft_header("TFBP", 2, 1, 4, 32), {Bytes(2048), Bytes(545)});
    REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
    REQUIRE(stream.next_page(page, kPatience) == WaitStatus::kReady);
    REQUIRE(stream.next_page(page, kPatience) == WaitStatus::kReady);
    CHECK(page.nsamples() == 17U);
    CHECK(page.bytes().size() == 544U);
    CHECK(stream.next_page(page, kPatience) == WaitStatus::kEndOfData);

    out.scan(craft_header("TFBP", 1, 1, 3, 32), {Bytes(2048), Bytes(12)});
    REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
    CHECK_THROWS_AS(stream.next_page(page, kPatience), FormatError);
    REQUIRE(stream.next_page(page, kPatience) == WaitStatus::kReady);
    CHECK(page.nsamples() == 1U);
}

TEST_CASE("RingStream reads many observations without detaching",
          "[psrdada][stream]") {
    const auto style = GENERATE(WriterStyle::kLockPerScan,
                                WriterStyle::kPersistent, WriterStyle::kClient);
    constexpr std::size_t kScans = 24; // three times IPCBUF_XFERS
    constexpr std::size_t kBufsz = 256;
    // The last page is in turn short, full and empty.
    const auto pages_of = [](std::size_t scan) {
        std::vector<Bytes> pages;
        pages.reserve(7);
        for (std::size_t page = 0; page < 1U + (scan % 6U); ++page) {
            pages.push_back(pattern(kBufsz, scan, page));
        }
        if (scan % 3U != 1U) {
            pages.push_back(pattern(scan % 3U == 0U ? 48U : 0U, scan, 99));
        }
        return pages;
    };
    const auto nchan_of = [](std::size_t scan) {
        return scan % 4U == 3U ? 16 : 8;
    };

    const auto ring = RingPair::create(4, kBufsz, 1);
    RingStream stream(key_of(ring));
    const auto slots = stream.data_slots();
    auto writer      = std::async(std::launch::async, [&] {
        ScanWriter out(ring.key(), style);
        for (std::size_t scan = 0; scan < kScans; ++scan) {
            out.scan(standard_header(nchan_of(scan), static_cast<int>(scan)),
                     pages_of(scan));
        }
    });
    for (std::size_t scan = 0; scan < kScans; ++scan) {
        REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
        CHECK(std::cmp_equal(stream.header().beam(), scan));
        CHECK(std::cmp_equal(stream.header().nchans(), nchan_of(scan)));
        REQUIRE((read_scan(stream) == joined(pages_of(scan))));
        if (scan % 2U == 0U) {
            CHECK(stream.finish_observation(kPatience) == WaitStatus::kReady);
        }
    }
    writer.get();
    CHECK(stream.next_observation(milliseconds(0)) == WaitStatus::kTimeout);
    const auto after = stream.data_slots();
    for (std::size_t slot = 0; slot < slots.size(); ++slot) {
        CHECK(after[slot].data == slots[slot].data);
    }
}

TEST_CASE("A new reader continues where the last one stopped",
          "[psrdada][stream]") {
    const auto style = GENERATE(WriterStyle::kLockPerScan,
                                WriterStyle::kPersistent, WriterStyle::kClient);
    constexpr std::size_t kBufsz = 256;
    const auto ring              = RingPair::create(16, kBufsz, 1);
    const auto key               = key_of(ring);
    ScanWriter out(ring.key(), style);
    std::size_t next_scan = 0;
    const auto write      = [&] {
        const auto scan = next_scan++;
        out.scan(standard_header(8, static_cast<int>(scan)),
                 {pattern(kBufsz, scan, 0), pattern(kBufsz, scan, 1),
                  pattern(40, scan, 2)});
    };
    const auto expected = [](std::size_t scan) {
        return joined({pattern(kBufsz, scan, 0), pattern(kBufsz, scan, 1),
                       pattern(40, scan, 2)});
    };

    std::size_t scan = 0;
    for (int restart = 0; restart < 12; ++restart) {
        // Two observations are queued before the reader attaches.
        write();
        write();
        {
            RingStream stream(key);
            REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
            CHECK(std::cmp_equal(stream.header().beam(), scan));
            REQUIRE((read_scan(stream) == expected(scan)));
        }
        ++scan;
        if (restart % 2 == 0) {
            RingReader reader(key);
            CHECK(std::cmp_equal(reader.beam(), scan));
            std::vector<std::byte> got(expected(scan).size());
            CHECK(reader.read_block(got.size() / 8U, got) == got.size() / 8U);
            CHECK((copy_of(got) == expected(scan)));
        } else {
            // Leave partway through.
            RingStream stream(key);
            PageLease page;
            REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
            CHECK(std::cmp_equal(stream.header().beam(), scan));
            REQUIRE(stream.next_page(page, kPatience) == WaitStatus::kReady);
            page.release();
        }
        ++scan;
    }

    // Attach to an idle ring, before the next observation is written.
    for (int restart = 0; restart < 12; ++restart) {
        RingStream stream(key);
        CHECK(stream.next_observation(milliseconds(0)) == WaitStatus::kTimeout);
        write();
        REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
        CHECK(std::cmp_equal(stream.header().beam(), scan));
        REQUIRE((read_scan(stream) == expected(scan)));
        ++scan;
    }

    // RingReader also skips the rest of a partly read observation.
    write();
    write();
    {
        RingReader reader(key);
        CHECK(std::cmp_equal(reader.beam(), scan));
        CHECK(reader.read_block(40).size() == 320U);
    }
    const RingReader reader(key);
    CHECK(std::cmp_equal(reader.beam(), scan + 1U));
}

TEST_CASE("RingStream resumes an interrupted drain", "[psrdada][stream]") {
    constexpr std::size_t kBufsz = 256;
    const auto ring              = RingPair::create(8, kBufsz, 1);
    ScanWriter out(ring.key(), WriterStyle::kPersistent);
    RingStream stream(key_of(ring));
    PageLease page;

    out.header(standard_header(8, 1));
    for (std::size_t index = 0; index < 3; ++index) {
        out.page(pattern(kBufsz, 1, index));
    }
    REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
    REQUIRE(stream.next_page(page, kPatience) == WaitStatus::kReady);
    page.release();
    CHECK(stream.finish_observation(milliseconds(5)) == WaitStatus::kTimeout);
    CHECK_FALSE(stream.has_observation());
    CHECK_THROWS_AS(stream.next_page(page), ValidationError);

    const std::atomic<bool> stop{true};
    out.page(pattern(kBufsz, 1, 3));
    CHECK(stream.next_observation(std::nullopt, &stop) ==
          WaitStatus::kInterrupted);
    CHECK(stream.next_observation(milliseconds(5)) == WaitStatus::kTimeout);

    out.last_page(pattern(kBufsz, 1, 4));
    CHECK(stream.finish_observation(kPatience) == WaitStatus::kReady);
    out.scan(standard_header(8, 2), {pattern(kBufsz, 2, 0)});
    REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
    CHECK(stream.header().beam() == 2);
    REQUIRE((read_scan(stream) == pattern(kBufsz, 2, 0)));

    // The data of a rejected header never reaches the next observation.
    out.scan("NCHAN 8\n", {pattern(kBufsz, 3, 0), pattern(kBufsz, 3, 1)});
    out.scan(standard_header(8, 4), {pattern(kBufsz, 4, 0)});
    CHECK_THROWS_AS(stream.next_observation(kPatience), ValidationError);
    CHECK_FALSE(stream.has_observation());
    REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
    CHECK(stream.header().beam() == 4);
    REQUIRE((read_scan(stream) == pattern(kBufsz, 4, 0)));
}

TEST_CASE("RingStream waits end on timeout, stop flag and signal",
          "[psrdada][stream]") {
    using Clock     = std::chrono::steady_clock;
    const auto ring = RingPair::create(4, 256, 1);
    {
        RingStream stream(key_of(ring));
        const auto begin = Clock::now();
        CHECK(stream.next_observation(milliseconds(50)) ==
              WaitStatus::kTimeout);
        const auto elapsed = Clock::now() - begin;
        CHECK(elapsed >= milliseconds(45));
        CHECK(elapsed < milliseconds(2000));
        CHECK(stream.next_observation(milliseconds::min()) ==
              WaitStatus::kTimeout);

        std::atomic<bool> stop{false};
        auto stopper = std::async(std::launch::async, [&stop] {
            std::this_thread::sleep_for(milliseconds(30));
            stop = true;
        });
        CHECK(stream.next_observation(std::nullopt, &stop) ==
              WaitStatus::kInterrupted);
        stopper.get();

        ScanWriter out(ring.key(), WriterStyle::kLockPerScan);
        out.header(standard_header(8, 1));
        REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);

        // NOLINTBEGIN(misc-include-cleaner): POSIX, declared by <csignal>
        struct sigaction action{};
        struct sigaction previous{};
        action.sa_handler = &on_signal;
        REQUIRE(sigaction(SIGUSR1, &action, &previous) == 0);
        std::atomic<bool> returned{false};
        std::future<void> sender;
        // Also runs if next_page throws: the sender would never end.
        const auto finish_signals = [&](const int* /*unused*/) {
            returned = true;
            sender.get();
            sigaction(SIGUSR1, &previous, nullptr);
        };
        const int armed = 0;
        std::unique_ptr<const int, decltype(finish_signals)> guard(
            &armed, finish_signals);
        // Repeated, since a signal sent before the wait starts is lost.
        sender = std::async(
            std::launch::async, [&returned, target = pthread_self()] {
                while (!returned) {
                    std::this_thread::sleep_for(milliseconds(10));
                    pthread_kill(target, SIGUSR1);
                }
            });
        PageLease page;
        const auto status = stream.next_page(page);
        guard.reset();
        // NOLINTEND(misc-include-cleaner)
        CHECK(status == WaitStatus::kInterrupted);
        out.last_page({});
    }
    // The lock is free again: attaching would block otherwise.
    auto attach = std::async(std::launch::async, [&ring] {
        const RingStream stream(key_of(ring));
        return stream.occupancy().nbufs;
    });
    REQUIRE(attach.wait_for(kPatience) == std::future_status::ready);
    CHECK(attach.get() == 4U);
}

TEST_CASE("Two readers share a ring", "[psrdada][stream]") {
    const auto style = GENERATE(WriterStyle::kLockPerScan,
                                WriterStyle::kPersistent, WriterStyle::kClient);
    constexpr std::size_t kBufsz = 256;
    constexpr int kScans         = 20;
    const auto ring              = RingPair::create(4, kBufsz, 2);
    const auto key               = key_of(ring);
    const auto pages_of          = [](int scan) {
        const auto tag = static_cast<std::size_t>(scan);
        return std::vector<Bytes>{pattern(kBufsz, tag, 0),
                                  pattern(kBufsz, tag, 1),
                                  pattern(kBufsz, tag, 2)};
    };
    RingStream fast(key);
    std::optional<RingStream> slow(std::in_place, key);
    ScanWriter out(ring.key(), style);

    // The other reader's unread pages must not look like our own.
    out.header(standard_header(8, 0));
    out.page(pages_of(0)[0]);
    REQUIRE(fast.next_observation(kPatience) == WaitStatus::kReady);
    PageLease page;
    REQUIRE(fast.next_page(page, kPatience) == WaitStatus::kReady);
    page.release();
    CHECK(fast.occupancy().nfull == 0U);
    CHECK(slow->occupancy().nfull == 1U);
    CHECK(fast.next_page(page, milliseconds(20)) == WaitStatus::kTimeout);
    out.page(pages_of(0)[1]);
    out.last_page(pages_of(0)[2]);

    for (int scan = 0; scan < kScans; ++scan) {
        if (scan > 0) {
            out.scan(standard_header(8, scan), pages_of(scan));
            REQUIRE(fast.next_observation(kPatience) == WaitStatus::kReady);
            CHECK(fast.header().beam() == scan);
            REQUIRE((read_scan(fast) == joined(pages_of(scan))));
        } else {
            CHECK(fast.finish_observation(kPatience) == WaitStatus::kReady);
        }
        if (scan % 5 == 4) {
            slow.reset();
            slow.emplace(key);
        }
        REQUIRE(slow->next_observation(kPatience) == WaitStatus::kReady);
        CHECK(slow->header().beam() == scan);
        REQUIRE((read_scan(*slow) == joined(pages_of(scan))));
    }
}

TEST_CASE("RingReader reports the start MJD and coordinates", "[psrdada]") {
    const auto open = [](const std::string& extra) {
        const auto ring = RingPair::create(0);
        ScanWriter out(ring.key(), WriterStyle::kLockPerScan);
        out.scan(standard_header(4, 0) + extra, {Bytes(8)});
        const RingReader source(key_of(ring));
        CHECK(source.utc_start() == expected_utc());
        return std::vector<double>{source.tstart(), source.raj(), source.dej()};
    };
    CHECK(open("") == std::vector<double>{0.0, 0.0, 0.0});
    CHECK(open("MJD_START 60000.5\nRA 12:30:00\nDEC -45:15:00\n") ==
          std::vector<double>{60000.5, 123000.0, -451500.0});
    CHECK(open("SRC_RAJ 123000\nSRC_DEJ -451500\n") ==
          std::vector<double>{0.0, 123000.0, -451500.0});
    // Rings that opened before still open with values that make no sense.
    CHECK(open("MJD_START unknown\nRA 99:99:99\nDEC none\nOBS_OFFSET x\n") ==
          std::vector<double>{0.0, 0.0, 0.0});
    // 4 bytes per sample: 625002 bytes are 156250.5 samples of 64 us.
    const auto shifted = open("MJD_START 60000.5\nOBS_OFFSET 625002\n")[0];
    CHECK((shifted - 60000.5) * 86400.0 ==
          Catch::Approx(10.000032).margin(2.0e-6));
}

TEST_CASE("A header being published does not hide the one before it",
          "[psrdada][stream]") {
    // ipcbuf_mark_filled counts a page before it posts it. A writer paused
    // in between leaves the page count one ahead of the full count.
    const auto style = GENERATE(WriterStyle::kLockPerScan,
                                WriterStyle::kPersistent, WriterStyle::kClient);
    const auto ring  = RingPair::create(8, 256, 1);
    ScanWriter out(ring.key(), style);
    RingStream stream(key_of(ring));
    ipcbuf_t view = IPCBUF_INIT;
    REQUIRE(ipcbuf_connect(&view, ring.key() + 1) == 0);
    for (int scan = 0; scan < 12; ++scan) {
        out.scan(standard_header(8, scan), {pattern(256, 0, 0)});
        ++view.sync->w_buf_curr;
        const auto status = stream.next_observation(kPatience);
        --view.sync->w_buf_curr;
        REQUIRE(status == WaitStatus::kReady);
        CHECK(stream.header().beam() == scan);
        REQUIRE((read_scan(stream) == pattern(256, 0, 0)));
    }
    ipcbuf_disconnect(&view);
}

TEST_CASE("RingReader skips an empty header page", "[psrdada]") {
    const auto ring = RingPair::create(0);
    const auto put  = [&ring](std::string_view text, std::uint64_t nbytes) {
        ipcbuf_t header = IPCBUF_INIT;
        REQUIRE(ipcbuf_connect(&header, ring.key() + 1) == 0);
        REQUIRE(ipcbuf_lock_write(&header) == 0);
        char* page = ipcbuf_get_next_write(&header);
        REQUIRE(page != nullptr);
        std::memset(page, 0, 4096);
        std::memcpy(page, text.data(), text.size());
        CHECK(ipcbuf_mark_filled(&header, nbytes) == 0);
        header.sync->w_buf_next = header.sync->w_buf_curr;
        CHECK(ipcbuf_unlock_write(&header) == 0);
        ipcbuf_disconnect(&header);
    };
    put("", 0);
    put(standard_header(4, 5), 4096);
    const RingReader source(key_of(ring));
    CHECK(source.beam() == 5);
}

TEST_CASE("RingStream corrects the position left by a plain PSRDADA reader",
          "[psrdada][stream]") {
    const auto ring = RingPair::create(8, 256, 1);
    ScanWriter out(ring.key(), WriterStyle::kPersistent);
    for (int scan = 0; scan < 3; ++scan) {
        out.scan(standard_header(8, scan), {pattern(256, 0, 0)});
    }
    // Attached again, PSRDADA returns the first header once more and stores
    // a position one short of the pages it has consumed.
    for (int attach = 0; attach < 2; ++attach) {
        ipcbuf_t reader = IPCBUF_INIT;
        REQUIRE(ipcbuf_connect(&reader, ring.key() + 1) == 0);
        REQUIRE(ipcbuf_lock_read(&reader) == 0);
        std::uint64_t nbytes = 0;
        const char* page     = ipcbuf_get_next_read(&reader, &nbytes);
        REQUIRE(page != nullptr);
        CHECK(RingHeader::parse(page).beam() == 0);
        CHECK(ipcbuf_mark_cleared(&reader) == 0);
        CHECK(ipcbuf_unlock_read(&reader) == 0);
        ipcbuf_disconnect(&reader);
    }
    RingStream stream(key_of(ring));
    REQUIRE(stream.next_observation(kPatience) == WaitStatus::kReady);
    CHECK(stream.header().beam() == 2);
}
