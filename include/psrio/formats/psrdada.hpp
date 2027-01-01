#pragma once

/// PSRDADA ring support. Opt in with this header; psrio.hpp does not include
/// it. Linking `psrio::psrdada` supplies the PSRDADA include path and library.
/// Linux only: it needs semtimedop(), as PSRDADA itself does.

#include "psrio/astro.hpp"
#include "psrio/common/types.hpp"
#include "psrio/detail/endian.hpp"
#include "psrio/detail/exceptions.hpp"
#include "psrio/detail/finite.hpp"
#include "psrio/detail/packed_bits.hpp"
#include "psrio/detail/skip.hpp"
#include "psrio/packed.hpp"

#include <algorithm>
#include <array>
#include <ascii_header.h>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <charconv>
#include <chrono>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <dada_hdu.h>
#include <exception>
#include <fmt/format.h>
#include <initializer_list>
#include <ipcbuf.h>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <sys/ipc.h>   // IWYU pragma: keep
#include <sys/sem.h>   // IWYU pragma: keep
#include <sys/types.h> // IWYU pragma: keep
#include <system_error>
#include <thread>
#include <utility>
#include <vector>

namespace psrio::formats::psrdada {

/// Header keyword convention. Never guessed from the values.
enum class HeaderDialect : std::uint8_t {
    /// PSRDADA/DSPSR: `TSAMP` in microseconds, `CFREQ`/`FREQ` is the band
    /// centre, `BANDWIDTH`/`BW` the total bandwidth, axis order in `ORDER`,
    /// `NBIT` 32 is uint32 (-32 is float32), sexagesimal `RA`/`DEC`.
    kStandard,
    /// CRAFT multi-beam: `TSAMP` in seconds, `FREQ` is the centre of channel
    /// 0, `BW` the channel spacing, axis order in `DORDER`, `NBIT` 32 is
    /// float32, `NBEAM` is required, `RA`/`DEC` in decimal degrees.
    kCraft,
};

/// Axes of a data page, slowest first.
enum class AxisOrder : std::uint8_t {
    kTF,   ///< [T, F]: one beam, one polarisation
    kTFBP, ///< [T, F, B, P]: time slowest, polarisation fastest
    kBPFT, ///< [B, P, F, T]: time fastest; each ring page is its own block
    kBPTF, ///< [B, P, T, F]: channel fastest; each ring page is its own block
};

/// Outcome of a RingStream call that can wait.
enum class WaitStatus : std::uint8_t {
    kReady,       ///< Header or page acquired, or the observation was finished
    kEndOfData,   ///< The observation has no more pages (next_page() only)
    kTimeout,     ///< The timeout expired; the call can be repeated
    kInterrupted, ///< A signal arrived or the stop flag is set; repeatable
};

/// How RingStream and RingHeader interpret and restrict a header.
struct RingOpenOptions {
    HeaderDialect dialect = HeaderDialect::kStandard;
    bool allow_multibeam  = true; ///< false: one beam in `TF` order only
    bool allow_multipol   = true; ///< false: `NPOL` must be 1
    bool apply_obs_offset = true; ///< Advance the start time by `OBS_OFFSET`
};

/// One data slot of the ring, e.g. to register with a GPU driver.
struct RingSlot {
    void* data          = nullptr; ///< Base address of the slot
    std::uint64_t bytes = 0;       ///< Slot size in bytes
};

/// Snapshot of the data ring as seen by this reader.
struct RingOccupancy {
    std::uint64_t nbufs       = 0; ///< Slots in the ring
    std::uint64_t bufsz       = 0; ///< Bytes per slot
    std::uint64_t nfull       = 0; ///< Full slots this reader has not opened
    std::uint64_t nclear      = 0; ///< Slots this reader has cleared
    std::uint64_t write_count = 0; ///< Pages written so far
    std::uint64_t read_count  = 0; ///< Pages this reader has cleared so far
};

namespace detail {

inline bool equal_ignore_case(std::string_view left, std::string_view right) {
    if (left.size() != right.size()) {
        return false;
    }
    for (std::size_t index = 0; index < left.size(); ++index) {
        const auto a = static_cast<unsigned char>(left[index]);
        const auto b = static_cast<unsigned char>(right[index]);
        if (std::tolower(a) != std::tolower(b)) {
            return false;
        }
    }
    return true;
}

inline int header_get_int(const char* header, const char* key, int& value) {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg): PSRDADA C API
    return ascii_header_get(header, key, "%d", &value);
}

inline int header_get_real(const char* header, const char* key, double& value) {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg): PSRDADA C API
    return ascii_header_get(header, key, "%lf", &value);
}

// NOLINTBEGIN(misc-const-correctness): ascii_header_get writes through dest
inline int header_get_str(const char* header,
                          const char* key,
                          const char* format,
                          char* dest) {
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg): PSRDADA C API
    return ascii_header_get(header, key, format, dest);
}
// NOLINTEND(misc-const-correctness)

inline int require_int(const char* header, const char* key) {
    int value = 0;
    if (header_get_int(header, key, value) < 0) {
        throw ValidationError(
            fmt::format("psrio: PSRDADA header missing {}", key));
    }
    return value;
}

inline double
require_real(const char* header, const char* key, const char* alternate) {
    double value = 0.0;
    if (header_get_real(header, key, value) < 0 &&
        (alternate == nullptr ||
         header_get_real(header, alternate, value) < 0)) {
        throw ValidationError(
            fmt::format("psrio: PSRDADA header missing {}", key));
    }
    return value;
}

inline std::time_t parse_utc_start(const char* text) {
    std::tm broken{};
    // NOLINTNEXTLINE(misc-include-cleaner): POSIX strptime is in <ctime>
    if (strptime(text, "%Y-%m-%d-%H:%M:%S", &broken) == nullptr) {
        throw ValidationError(
            "psrio: PSRDADA UTC_START must be YYYY-MM-DD-HH:MM:SS");
    }
    // NOLINTNEXTLINE(misc-include-cleaner): timegm is in <ctime>
    const auto utc = timegm(&broken);
    if (utc == static_cast<std::time_t>(-1)) {
        throw ValidationError("psrio: PSRDADA UTC_START is not a valid time");
    }
    return utc;
}

inline SampleType type_from_nbit(int nbit) {
    switch (nbit) {
    case 1:
        return SampleType::kUInt1;
    case 2:
        return SampleType::kUInt2;
    case 4:
        return SampleType::kUInt4;
    case 8:
        return SampleType::kUInt8;
    case 16:
        return SampleType::kUInt16;
    case 32:
        return SampleType::kUInt32;
    case -32:
        return SampleType::kFloat32;
    default:
        throw ValidationError(
            "psrio: PSRDADA NBIT is not a supported sample width");
    }
}

/// True when the page just opened by ipcbuf_get_next_read is the last one.
///
/// A last page can be completely full, so its byte count matches every other
/// page. The ring records that on the transfer. Checking ipcbuf_eod before
/// the read reports end-of-data while unread pages are still queued.
inline bool page_is_last(const ipcbuf_t* ring) {
    if (ring == nullptr || ring->sync == nullptr || ring->iread < 0 ||
        ring->xfer >= IPCBUF_XFERS) {
        return false;
    }
    const auto reader = static_cast<unsigned>(ring->iread);
    if (reader >= IPCBUF_READERS) {
        return false;
    }
    const auto slot  = static_cast<unsigned>(ring->xfer);
    const auto* sync = ring->sync;
    return sync->eod[slot] != 0 && sync->r_bufs[reader] == sync->e_buf[slot];
}

inline constexpr double kSecondsPerDay = 86400.0;

struct IgnoreCaseLess {
    // NOLINTNEXTLINE(readability-identifier-naming): name set by the standard
    using is_transparent = void;
    bool operator()(std::string_view left,
                    std::string_view right) const noexcept {
        return std::ranges::lexicographical_compare(
            left, right, [](unsigned char a, unsigned char b) {
                return std::toupper(a) < std::toupper(b);
            });
    }
};

using HeaderEntries = std::map<std::string, std::string, IgnoreCaseLess>;

inline std::string_view trim_blanks(std::string_view text) noexcept {
    constexpr std::string_view kBlanks = " \t\r";
    const auto first                   = text.find_first_not_of(kBlanks);
    if (first == std::string_view::npos) {
        return {};
    }
    return text.substr(first, text.find_last_not_of(kBlanks) - first + 1U);
}

/// Split an ASCII header into `KEY value` entries without modifying it.
/// `#` starts a comment, `# end of header` ends the header, and the first
/// occurrence of a repeated key wins, as in `ascii_header_get`.
inline HeaderEntries parse_ascii_entries(std::string_view text) {
    constexpr std::string_view kEnd = "end of header";
    HeaderEntries entries;
    while (!text.empty()) {
        const auto eol = text.find('\n');
        auto line      = text.substr(0, eol);
        text           = eol == std::string_view::npos ? std::string_view{}
                                                       : text.substr(eol + 1U);
        if (const auto hash = line.find('#'); hash != std::string_view::npos) {
            const auto comment = trim_blanks(line.substr(hash + 1U));
            if (equal_ignore_case(comment.substr(0, kEnd.size()), kEnd)) {
                break;
            }
            line = line.substr(0, hash);
        }
        line = trim_blanks(line);
        if (line.empty()) {
            continue;
        }
        const auto gap = line.find_first_of(" \t");
        std::string key(line.substr(0, gap));
        std::ranges::transform(key, key.begin(), [](unsigned char letter) {
            return static_cast<char>(std::toupper(letter));
        });
        entries.emplace(std::move(key),
                        gap == std::string_view::npos
                            ? std::string_view{}
                            : trim_blanks(line.substr(gap + 1U)));
    }
    return entries;
}

inline std::optional<std::int64_t> to_integer(std::string_view text) {
    std::int64_t value    = 0;
    const char* const end = text.data() + text.size();
    // NOLINTNEXTLINE(bugprone-suspicious-stringview-data-usage)
    const auto [ptr, code] = std::from_chars(text.data(), end, value);
    if (code != std::errc{} || ptr != end) {
        return std::nullopt;
    }
    return value;
}

inline std::optional<double> to_real(const std::string& text) {
    char* end          = nullptr;
    const double value = std::strtod(text.c_str(), &end);
    if (text.empty() || end != text.c_str() + text.size() ||
        !::psrio::detail::is_finite(value)) {
        return std::nullopt;
    }
    return value;
}

/// SIGPROC packed coordinate from `dd:mm:ss.s` text or a packed number.
inline std::optional<double> packed_coordinate(const std::string& text) {
    if (text.find(':') == std::string::npos) {
        return to_real(text);
    }
    try {
        return astro::string_to_packed(text);
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

/// Limits on a wait: neither, a deadline, a stop flag, or both.
struct WaitLimits {
    std::optional<std::chrono::steady_clock::time_point> deadline;
    const std::atomic<bool>* stop_flag = nullptr;

    static WaitLimits from(std::optional<std::chrono::milliseconds> timeout,
                           const std::atomic<bool>* stop_flag) {
        constexpr std::chrono::milliseconds kLongest = std::chrono::hours(8760);
        WaitLimits limits;
        limits.stop_flag = stop_flag;
        if (timeout) {
            limits.deadline =
                std::chrono::steady_clock::now() +
                std::clamp(*timeout, std::chrono::milliseconds::zero(),
                           kLongest);
        }
        return limits;
    }
};

/// Wait until this reader has a full page. Consumes nothing.
///
/// Subtracting then adding one in a single semop blocks while the count is
/// zero and otherwise leaves it unchanged. It works on this reader's own
/// count: ipcbuf_get_nfull() reports the largest count of all readers.
inline WaitStatus wait_full(const ipcbuf_t* ring, const WaitLimits& limits) {
    using std::chrono::nanoseconds;
    constexpr nanoseconds kStopPoll = std::chrono::milliseconds(5);
    constexpr std::int64_t kNano    = 1'000'000'000;
    while (true) {
        if (limits.stop_flag != nullptr &&
            limits.stop_flag->load(std::memory_order_relaxed)) {
            return WaitStatus::kInterrupted;
        }
        std::optional<nanoseconds> slice;
        bool reaches_deadline = false;
        if (limits.stop_flag != nullptr) {
            slice = kStopPoll;
        }
        if (limits.deadline) {
            const nanoseconds left = std::max<nanoseconds>(
                *limits.deadline - std::chrono::steady_clock::now(),
                nanoseconds::zero());
            if (!slice || left <= *slice) {
                slice            = left;
                reaches_deadline = true;
            }
        }
        std::timespec pause{};
        if (slice) {
            pause.tv_sec = static_cast<std::time_t>(slice->count() / kNano);
            pause.tv_nsec =
                static_cast<decltype(pause.tv_nsec)>(slice->count() % kNano);
        }
        constexpr sembuf kTake{
            .sem_num = IPCBUF_FULL,
            .sem_op  = -1,
            .sem_flg = 0,
        };
        constexpr sembuf kGiveBack{
            .sem_num = IPCBUF_FULL,
            .sem_op  = 1,
            .sem_flg = 0,
        };
        std::array peek{kTake, kGiveBack};
        if (semtimedop(ring->semid_data[ring->iread], peek.data(), peek.size(),
                       slice ? &pause : nullptr) == 0) {
            return WaitStatus::kReady;
        }
        if (errno == EINTR) {
            return WaitStatus::kInterrupted;
        }
        if (errno != EAGAIN) {
            throw IoError("psrio: PSRDADA ring is no longer available");
        }
        if (reaches_deadline) {
            return WaitStatus::kTimeout;
        }
    }
}

/// Set whether the next read continues the current transfer or starts one.
inline void set_mid_transfer(ipcbuf_t* ring, bool mid_transfer) {
    // IPCBUF_READER and IPCBUF_READING, which ipcbuf.h does not export.
    constexpr int kReaderState  = 5;
    constexpr int kReadingState = 6;
    ring->state                 = mid_transfer ? kReadingState : kReaderState;
    ring->sync->r_states[ring->iread] = ring->state;
    if (ipcbuf_is_reader(ring) == 0 ||
        (ipcbuf_sod(ring) != 0) != mid_transfer) {
        throw IoError("psrio: PSRDADA library has unknown reader states");
    }
}

/// Continue from the position the previous reader stored in the ring.
///
/// PSRDADA forgets on detach that a transfer was partly read, and a new
/// reader would start again at its first page. Returns true when the ring
/// is partway through a transfer.
inline bool resume_position(ipcbuf_t* ring) {
    const auto* sync = ring->sync;
    const auto next  = sync->r_bufs[ring->iread];
    const auto xfer  = sync->r_xfers[ring->iread];
    const auto start = sync->s_buf[xfer % IPCBUF_XFERS];
    // Until the writer starts this transfer, its slot holds an old start.
    const bool started =
        xfer == 0U || start > sync->e_buf[(xfer - 1U) % IPCBUF_XFERS];
    const bool mid_transfer = started && next > start;
    set_mid_transfer(ring, mid_transfer);
    return mid_transfer;
}

/// Open the next page. Call after wait_full() so that it does not block.
inline char* open_page(ipcbuf_t* ring, std::uint64_t& nbytes) {
    char* page = ipcbuf_get_next_read(ring, &nbytes);
    if (page == nullptr) {
        throw IoError("psrio: PSRDADA read failed");
    }
    return page;
}

inline void clear_page(ipcbuf_t* ring) {
    if (ipcbuf_mark_cleared(ring) < 0) {
        throw IoError("psrio: PSRDADA could not release a ring page");
    }
}

inline void reset_reader(ipcbuf_t* ring) {
    if (ipcbuf_reset(ring) < 0) {
        throw IoError("psrio: PSRDADA could not reset the ring reader");
    }
}

/// On attach, point the reader at its oldest unread header.
///
/// The stored position is wrong after another PSRDADA reader has attached
/// again and restarted at the recorded start of the transfer. The count of
/// unread pages gives the right one.
inline void seek_unread_header(ipcbuf_t* ring) {
    constexpr int kSamples = 20;
    auto* sync             = ring->sync;
    const auto reader      = ring->iread;
    if (sync->r_xfers[reader] != sync->w_xfer) {
        return;
    }
    const auto stored        = sync->r_bufs[reader];
    const auto oldest_unread = [&] {
        while (true) {
            const auto before = ipcbuf_get_nfull_iread(ring, reader);
            const auto wrote  = ipcbuf_get_write_count(ring);
            if (wrote < before) {
                return stored; // the ring is being reset or removed
            }
            if (ipcbuf_get_nfull_iread(ring, reader) == before) {
                return wrote - before;
            }
        }
    };
    // The writer counts a page just before posting it, which can make the
    // result one too large for a moment.
    auto next = oldest_unread();
    for (int i = 0; i < kSamples && next != stored; ++i) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
        next = std::min(next, oldest_unread());
    }
    sync->r_bufs[reader] = next;
}

/// Make the next read take the page after the last one read.
///
/// Most writers never end the header transfer. Its recorded start is then
/// either the first header ever written or, if the writer locks the ring for
/// each observation, the latest. ipcbuf_get_next_read() would jump there.
inline void continue_headers(ipcbuf_t* ring) {
    const auto* sync = ring->sync;
    if (sync->r_xfers[ring->iread] == sync->w_xfer) {
        ring->xfer = sync->w_xfer % IPCBUF_XFERS;
        set_mid_transfer(ring, true);
    }
}

/// Acknowledge start-of-data for every header read so far.
///
/// A writer that locks the ring for each observation raises start-of-data
/// each time, but ipcbuf_get_next_read() acknowledges it once per transfer.
/// The writer would block after IPCBUF_XFERS unacknowledged starts.
inline void acknowledge_starts(const ipcbuf_t* ring) {
    constexpr std::uint64_t kStarts = IPCBUF_XFERS;
    // ipcbuf_get_*_iread() take a non-const ring but only read it.
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
    auto* const query = const_cast<ipcbuf_t*>(ring);
    const auto unread = ipcbuf_get_nfull_iread(query, ring->iread);
    const auto wanted = kStarts - std::min(unread, kStarts);
    for (auto have = ipcbuf_get_sodack_iread(query, ring->iread); have < wanted;
         ++have) {
        sembuf add{.sem_num = IPCBUF_SODACK, .sem_op = 1, .sem_flg = 0};
        if (semop(ring->semid_data[ring->iread], &add, 1) < 0) {
            throw IoError("psrio: PSRDADA could not acknowledge a header");
        }
    }
}

/// Wait for the next header and copy it into @p text.
inline WaitStatus
read_header(ipcbuf_t* ring, const WaitLimits& limits, std::string& text) {
    // Allocated here so that nothing throws while the page is open.
    text.reserve(static_cast<std::size_t>(ipcbuf_get_bufsz(ring)));
    while (true) {
        if (ipcbuf_eod(ring) > 0) {
            reset_reader(ring);
        }
        const auto status = wait_full(ring, limits);
        if (status != WaitStatus::kReady) {
            return status;
        }
        continue_headers(ring);
        std::uint64_t nbytes = 0;
        const char* page     = open_page(ring, nbytes);
        const std::span<const char> header(page,
                                           static_cast<std::size_t>(nbytes));
        text.assign(header.begin(), std::ranges::find(header, '\0'));
        clear_page(ring);
        acknowledge_starts(ring);
        if (nbytes != 0U) {
            return WaitStatus::kReady;
        }
        // A writer can end the header transfer with an empty page.
        if (ipcbuf_eod(ring) == 0) {
            throw IoError("psrio: PSRDADA header page is empty");
        }
    }
}

/// Discard pages to the end of the transfer and make the ring ready for the
/// next one. A drain that stops early can be continued by calling again.
inline WaitStatus drain_transfer(ipcbuf_t* ring, const WaitLimits& limits) {
    while (ipcbuf_eod(ring) == 0) {
        const auto status = wait_full(ring, limits);
        if (status != WaitStatus::kReady) {
            return status;
        }
        std::uint64_t nbytes = 0;
        open_page(ring, nbytes);
        clear_page(ring);
    }
    reset_reader(ring);
    return WaitStatus::kReady;
}

/// Connection to a ring as its locked reader. Undone on destruction.
class HduGuard {
public:
    HduGuard()                           = default;
    HduGuard(const HduGuard&)            = delete;
    HduGuard& operator=(const HduGuard&) = delete;

    HduGuard(HduGuard&& other) noexcept
        : m_hdu(std::exchange(other.m_hdu, nullptr)),
          m_header(std::exchange(other.m_header, nullptr)),
          m_data(std::exchange(other.m_data, nullptr)),
          m_connected(std::exchange(other.m_connected, false)),
          m_locked(std::exchange(other.m_locked, false)),
          m_holding_page(std::exchange(other.m_holding_page, false)),
          m_resumed(std::exchange(other.m_resumed, false)) {}

    HduGuard& operator=(HduGuard&& other) noexcept {
        if (this != &other) {
            release();
            m_hdu          = std::exchange(other.m_hdu, nullptr);
            m_header       = std::exchange(other.m_header, nullptr);
            m_data         = std::exchange(other.m_data, nullptr);
            m_connected    = std::exchange(other.m_connected, false);
            m_locked       = std::exchange(other.m_locked, false);
            m_holding_page = std::exchange(other.m_holding_page, false);
            m_resumed      = std::exchange(other.m_resumed, false);
        }
        return *this;
    }

    ~HduGuard() { release(); }

    void open(std::uint32_t key) {
        m_hdu = dada_hdu_create(nullptr);
        if (m_hdu == nullptr) {
            throw IoError("psrio: failed to create a PSRDADA HDU");
        }
        // NOLINTNEXTLINE(misc-include-cleaner): POSIX key_t
        dada_hdu_set_key(m_hdu, static_cast<key_t>(key));
        if (dada_hdu_connect(m_hdu) < 0) {
            throw IoError(fmt::format(
                "psrio: failed to connect to PSRDADA ring {:#x}", key));
        }
        m_connected = true;
        if (dada_hdu_lock_read(m_hdu) < 0) {
            throw IoError(fmt::format(
                "psrio: failed to lock PSRDADA ring {:#x} for reading", key));
        }
        m_locked = true;
        m_header = m_hdu->header_block;
        m_data   = &m_hdu->data_block->buf;
        seek_unread_header(m_header);
        resume_position(m_header);
        m_resumed = resume_position(m_data);
    }

    void set_holding(bool holding) noexcept { m_holding_page = holding; }

    [[nodiscard]] ipcbuf_t* header() const noexcept { return m_header; }
    [[nodiscard]] ipcbuf_t* data() const noexcept { return m_data; }
    [[nodiscard]] bool holding() const noexcept { return m_holding_page; }

    /// An earlier reader left the data ring partway through an observation.
    [[nodiscard]] bool resumed_mid_transfer() const noexcept {
        return m_resumed;
    }

private:
    void release() noexcept {
        if (m_holding_page && m_data != nullptr) {
            ipcbuf_mark_cleared(m_data);
            m_holding_page = false;
        }
        if (m_hdu == nullptr) {
            return;
        }
        if (m_locked) {
            dada_hdu_unlock_read(m_hdu);
            m_locked = false;
        }
        if (m_connected) {
            dada_hdu_disconnect(m_hdu);
            m_connected = false;
        }
        dada_hdu_destroy(m_hdu);
        m_hdu    = nullptr;
        m_header = nullptr;
        m_data   = nullptr;
    }

    dada_hdu_t* m_hdu   = nullptr;
    ipcbuf_t* m_header  = nullptr;
    ipcbuf_t* m_data    = nullptr;
    bool m_connected    = false;
    bool m_locked       = false;
    bool m_holding_page = false;
    bool m_resumed      = false;
};

} // namespace detail

/// One PSRDADA observation, read as packed intensity samples.
///
/// The constructor connects as a reader and blocks until a header is
/// installed. `NPOL` must be 1, `NDIM` must be absent or 1, and `ORDER` must
/// be absent or `TF`. `NBIT` 32 is an unsigned integer. `NBIT` -32 is float.
/// Channels are not reversed.
///
/// If an earlier reader left partway through an observation, the constructor
/// first discards the rest of it, which can wait for the writer to end it.
///
/// A ring is not a file. A released page cannot be read again, so seek and
/// skip backward throw `ValidationError` when the target is before the oldest
/// byte still held (the current page, plus a carry of less than one sample
/// stride from the page before it). Forward skip discards bytes by reading
/// them. A forward skip that runs past end-of-data releases the pages it
/// crossed, then throws.
///
/// `has_nsamples()` stays false until a read sees end-of-data. `nsamples()`
/// stays 0 while the ring is live. `tell()` is the sample cursor.
class RingReader {
public:
    explicit RingReader(std::uint32_t key);

    RingReader(const RingReader&)                = delete;
    RingReader& operator=(const RingReader&)     = delete;
    RingReader(RingReader&&) noexcept            = default;
    RingReader& operator=(RingReader&&) noexcept = default;
    ~RingReader()                                = default;

    [[nodiscard]] std::uint64_t nchans() const noexcept { return m_nchans; }
    [[nodiscard]] static std::uint64_t nifs() noexcept { return 1U; }
    [[nodiscard]] int nbits() const noexcept { return m_nbits; }
    [[nodiscard]] SampleType sample_type() const noexcept { return m_type; }
    [[nodiscard]] std::uint64_t bytes_per_sample() const noexcept {
        return m_stride;
    }

    /// Samples observed once end-of-data has been seen. Zero while live.
    [[nodiscard]] std::uint64_t nsamples() const noexcept { return m_nsamples; }

    /// False until a read reaches end-of-data.
    [[nodiscard]] bool has_nsamples() const noexcept { return m_has_nsamples; }

    /// Sample interval in seconds. The header stores `TSAMP` in microseconds.
    [[nodiscard]] double tsamp() const noexcept { return m_tsamp; }

    /// `MJD_START` advanced by `OBS_OFFSET`, or 0 when `MJD_START` is absent.
    [[nodiscard]] double tstart() const noexcept { return m_tstart; }

    [[nodiscard]] std::string_view source_name() const noexcept {
        return m_source_name;
    }

    [[nodiscard]] std::string_view telescope() const noexcept {
        return m_telescope;
    }

    /// SIGPROC packed coordinates (hhmmss.ss, ddmmss.ss), or 0 when absent.
    [[nodiscard]] double raj() const noexcept { return m_raj; }
    [[nodiscard]] double dej() const noexcept { return m_dej; }

    /// Centre frequency of channel 0, in MHz.
    [[nodiscard]] double fch1() const noexcept { return m_fch1; }

    /// Signed channel spacing, in MHz.
    [[nodiscard]] double foff() const noexcept { return m_foff; }

    [[nodiscard]] double bandwidth() const noexcept {
        return std::abs(m_foff) * static_cast<double>(m_nchans);
    }

    [[nodiscard]] double center_frequency() const noexcept {
        return m_fch1 + (m_foff * (static_cast<double>(m_nchans) - 1.0) / 2.0);
    }

    /// Beam index from the header, or 0 when `BEAM` is absent.
    [[nodiscard]] int beam() const noexcept { return m_beam; }

    /// Spectra per second.
    [[nodiscard]] double spectra_rate() const noexcept {
        return m_spectra_rate;
    }

    /// `UTC_START` as POSIX seconds.
    [[nodiscard]] std::time_t utc_start() const noexcept { return m_utc; }

    [[nodiscard]] std::uint64_t tell() const noexcept {
        return m_stride == 0U ? 0U : m_byte / m_stride;
    }

    void set_fswap(bool enable) noexcept { m_apply_fswap = enable; }
    [[nodiscard]] bool fswap_enabled() const noexcept { return m_apply_fswap; }

    /// Move to @p sample. @p sample may equal nsamples() after end-of-data.
    /// @throws ValidationError if @p sample is outside the bytes still held,
    ///         or past the observation once its length is known.
    void seek(std::uint64_t sample);

    void rewind() { seek(0U); }

    /// Move the cursor by @p delta time samples. Negative moves backward.
    /// @throws ValidationError if the landing index is before the held bytes
    ///         or past the readable samples.
    void skip(std::int64_t delta);

    /// Copy up to @p count packed time samples into @p dest.
    ///
    /// @p dest must hold at least `count * bytes_per_sample()` bytes. The
    /// copy is raw ring order. Returns the number of time samples copied,
    /// which is short at end-of-data and zero when the cursor is already there.
    /// @throws ValidationError if @p dest is smaller than the requested block.
    std::uint64_t read_block(std::uint64_t count, std::span<std::byte> dest);

    /// Unpack the next @p count time samples into @p dest as float.
    ///
    /// @p dest must hold `count * nchans` values. Sub-byte samples are
    /// least-significant field first. 32-bit integer samples are not floats.
    /// A short read leaves the unused tail of @p dest untouched.
    /// @throws ValidationError if @p dest has the wrong size.
    std::uint64_t read_samples(std::uint64_t count, std::span<float> dest);

    /// Unpack next @p count time samples into uint8_t @p dest.
    std::uint64_t read_samples(std::uint64_t count,
                               std::span<std::uint8_t> dest);

    /// Unpack next @p count time samples into uint16_t @p dest.
    std::uint64_t read_samples(std::uint64_t count,
                               std::span<std::uint16_t> dest);

    /// Read raw packed bytes directly into caller storage.
    std::uint64_t read_bytes(std::uint64_t nbytes, std::span<std::byte> dest);

    /// Convenience allocating read: copy next @p count packed time samples.
    [[nodiscard]] std::vector<std::byte> read_block(std::uint64_t count);

    /// Convenience allocating read: unpack next @p count time samples into a
    /// new vector.
    template <typename T = float>
    [[nodiscard]] std::vector<T> read_samples(std::uint64_t count);

    /// Convenience allocating read: copy next @p nbytes payload bytes.
    [[nodiscard]] std::vector<std::byte> read_bytes(std::uint64_t nbytes);

private:
    void parse_header(const char* header);
    void parse_optional(std::string_view header);
    void seek_forward(std::uint64_t target);
    void fetch_page();
    void release_page();
    void retain_open_sample();
    void note_eod() noexcept;
    std::uint64_t pull(std::span<std::byte> dest);
    const std::byte* bytes_at_cursor(std::uint64_t& available) const;
    bool holds(std::uint64_t absolute) const noexcept;
    template <typename T>
    void unpack_to(std::span<const std::byte> packed, std::span<T> dest) const;
    template <typename T>
    std::uint64_t read_samples_impl(std::uint64_t count, std::span<T> dest);
    void copy_held(std::uint64_t begin,
                   std::uint64_t end,
                   std::vector<std::byte>& out) const;

    [[nodiscard]] std::uint64_t page_end() const noexcept {
        return m_page_origin + m_page_size;
    }

    static constexpr std::size_t kDiscardBytes = 4096U;

    ipcbuf_t* m_data             = nullptr;
    char* m_page                 = nullptr;
    std::uint64_t m_page_origin  = 0;
    std::uint64_t m_page_size    = 0;
    std::uint64_t m_next_origin  = 0;
    std::uint64_t m_carry_origin = 0;
    std::uint64_t m_byte         = 0;
    std::uint64_t m_nchans       = 0;
    std::uint64_t m_stride       = 0;
    double m_tsamp               = 0.0;
    double m_fch1                = 0.0;
    double m_foff                = 0.0;
    double m_spectra_rate        = 0.0;
    double m_tstart              = 0.0;
    double m_raj                 = 0.0;
    double m_dej                 = 0.0;
    std::time_t m_utc            = 0;
    std::uint64_t m_nsamples     = 0;
    std::vector<std::byte> m_carry;
    std::string m_source_name{"Unknown"};
    std::string m_telescope{"Unknown"};
    detail::HduGuard m_guard;
    int m_nbits         = 0;
    int m_beam          = 0;
    bool m_page_final   = false;
    bool m_apply_fswap  = false;
    SampleType m_type   = SampleType::kUInt8;
    bool m_has_nsamples = false;
    bool m_eod          = false;
};

inline RingReader::RingReader(std::uint32_t key) {
    m_guard.open(key);
    m_data = m_guard.data();
    if (m_guard.resumed_mid_transfer() &&
        detail::drain_transfer(m_data, {}) != WaitStatus::kReady) {
        throw IoError("psrio: interrupted while skipping the rest of a "
                      "PSRDADA observation");
    }
    std::string header;
    if (detail::read_header(m_guard.header(), {}, header) !=
        WaitStatus::kReady) {
        throw IoError(
            "psrio: PSRDADA ring closed before a header was available");
    }
    parse_header(header.c_str());
    parse_optional(header);
}

/// Start time and coordinates. These never reject a header.
inline void RingReader::parse_optional(std::string_view header) {
    const auto entries = detail::parse_ascii_entries(header);
    const auto text    = [&](std::string_view key) -> const std::string* {
        const auto found = entries.find(key);
        return found == entries.end() ? nullptr : &found->second;
    };
    const auto real = [&](std::string_view key) -> std::optional<double> {
        const auto* value = text(key);
        return value == nullptr ? std::nullopt : detail::to_real(*value);
    };
    if (const auto mjd = real("MJD_START"); mjd && *mjd > 0.0) {
        const auto offset = real("OBS_OFFSET").value_or(0.0);
        const auto samples =
            offset > 0.0 ? offset / static_cast<double>(m_stride) : 0.0;
        m_tstart = *mjd + (samples * m_tsamp / detail::kSecondsPerDay);
    }
    const auto coordinate = [&](std::string_view key,
                                std::string_view alternate) {
        const auto* value = text(key);
        if (value == nullptr) {
            value = text(alternate);
        }
        return value == nullptr
                   ? 0.0
                   : detail::packed_coordinate(*value).value_or(0.0);
    };
    m_raj = coordinate("RA", "SRC_RAJ");
    m_dej = coordinate("DEC", "SRC_DEJ");
}

inline void RingReader::parse_header(const char* header) {
    const int nchan = detail::require_int(header, "NCHAN");
    const int nbit  = detail::require_int(header, "NBIT");
    const int npol  = detail::require_int(header, "NPOL");
    if (nchan <= 0) {
        throw ValidationError("psrio: PSRDADA NCHAN must be positive");
    }
    if (npol != 1) {
        throw ValidationError(
            "psrio: PSRDADA NPOL must be 1 (detected intensity)");
    }
    int ndim = 1;
    if (detail::header_get_int(header, "NDIM", ndim) >= 0 && ndim != 1) {
        throw ValidationError(
            "psrio: PSRDADA NDIM must be 1 (real intensity samples)");
    }
    std::array<char, 16> order{};
    if (detail::header_get_str(header, "ORDER", "%15s", order.data()) >= 0 &&
        !detail::equal_ignore_case(order.data(), "TF")) {
        throw ValidationError(
            "psrio: PSRDADA ORDER must be TF (time then frequency)");
    }

    std::array<char, 64> src{};
    if (detail::header_get_str(header, "SRC_NAME", "%63s", src.data()) >= 0 ||
        detail::header_get_str(header, "SOURCE", "%63s", src.data()) >= 0) {
        m_source_name = src.data();
    } else {
        m_source_name = "Unknown";
    }
    std::array<char, 64> tel{};
    if (detail::header_get_str(header, "TELESCOPE", "%63s", tel.data()) >= 0) {
        m_telescope = tel.data();
    } else {
        m_telescope = "Unknown";
    }

    const double bandwidth = detail::require_real(header, "BANDWIDTH", "BW");
    const double cfreq     = detail::require_real(header, "CFREQ", "FREQ");
    if (!::psrio::detail::is_finite(bandwidth) ||
        !::psrio::detail::is_finite(cfreq)) {
        throw ValidationError(
            "psrio: PSRDADA frequency keywords must be finite");
    }
    double tsamp_us = 0.0;
    if (detail::header_get_real(header, "TSAMP", tsamp_us) < 0 ||
        !::psrio::detail::is_finite(tsamp_us) || !(tsamp_us > 0.0)) {
        throw ValidationError(
            "psrio: PSRDADA TSAMP must be positive microseconds");
    }
    std::array<char, 64> utc{};
    if (detail::header_get_str(header, "UTC_START", "%63s", utc.data()) < 0) {
        throw ValidationError("psrio: PSRDADA header missing UTC_START");
    }
    int beam = 0;
    if (detail::header_get_int(header, "BEAM", beam) < 0) {
        beam = 0;
    }
    if (beam < 0) {
        throw ValidationError("psrio: PSRDADA BEAM must be >= 0");
    }

    m_type           = detail::type_from_nbit(nbit);
    m_nbits          = nbit;
    m_nchans         = static_cast<std::uint64_t>(nchan);
    const auto width = static_cast<std::uint64_t>(bits_of(m_type));
    if (width == 0U ||
        m_nchans > std::numeric_limits<std::uint64_t>::max() / width) {
        throw ValidationError("psrio: PSRDADA channel geometry is too large");
    }
    const auto bits = m_nchans * width;
    if (bits % 8U != 0U) {
        throw ValidationError(
            "psrio: PSRDADA NCHAN * NBIT must be a positive multiple of 8");
    }
    m_stride = bits / 8U;
    if (m_stride == 0U) {
        throw ValidationError(
            "psrio: PSRDADA NCHAN * NBIT must be a positive multiple of 8");
    }

    const auto channels  = static_cast<double>(nchan);
    const double spacing = bandwidth / channels;
    const double start   = cfreq - (bandwidth / 2.0);
    m_fch1               = start + (spacing / 2.0);
    m_foff               = spacing;
    m_tsamp              = tsamp_us / 1.0e6;
    m_spectra_rate       = 1.0e6 / tsamp_us;
    m_utc                = detail::parse_utc_start(utc.data());
    m_beam               = beam;
}

inline void RingReader::note_eod() noexcept {
    m_eod = true;
    if (!m_has_nsamples) {
        m_has_nsamples = true;
        m_nsamples     = m_stride == 0U ? 0U : m_byte / m_stride;
    }
}

inline bool RingReader::holds(std::uint64_t absolute) const noexcept {
    if (!m_carry.empty() && absolute >= m_carry_origin &&
        absolute <= m_carry_origin + m_carry.size()) {
        return true;
    }
    if (m_page != nullptr && absolute >= m_page_origin &&
        absolute <= page_end()) {
        return true;
    }
    return absolute == m_byte && m_page == nullptr && m_carry.empty();
}

inline const std::byte*
RingReader::bytes_at_cursor(std::uint64_t& available) const {
    if (!m_carry.empty() && m_byte >= m_carry_origin &&
        m_byte < m_carry_origin + m_carry.size()) {
        const auto offset = static_cast<std::size_t>(m_byte - m_carry_origin);
        available         = m_carry.size() - offset;
        return m_carry.data() + offset;
    }
    if (m_page != nullptr && m_byte >= m_page_origin && m_byte < page_end()) {
        const auto offset = static_cast<std::size_t>(m_byte - m_page_origin);
        available         = m_page_size - offset;
        return reinterpret_cast<const std::byte*>(m_page) + offset;
    }
    available = 0;
    return nullptr;
}

inline void RingReader::copy_held(std::uint64_t begin,
                                  std::uint64_t end,
                                  std::vector<std::byte>& out) const {
    const auto append = [&](const std::byte* data, std::uint64_t origin,
                            std::uint64_t size) {
        if (data == nullptr || size == 0U || begin >= end) {
            return;
        }
        const auto region_end = origin + size;
        const auto lower      = std::max(begin, origin);
        const auto upper      = std::min(end, region_end);
        if (lower >= upper) {
            return;
        }
        const auto* source = data + static_cast<std::size_t>(lower - origin);
        const auto count   = static_cast<std::size_t>(upper - lower);
        out.insert(out.end(), source, source + count);
    };
    append(m_carry.empty() ? nullptr : m_carry.data(), m_carry_origin,
           m_carry.size());
    append(m_page == nullptr ? nullptr
                             : reinterpret_cast<const std::byte*>(m_page),
           m_page_origin, m_page_size);
}

inline void RingReader::retain_open_sample() {
    const auto end = page_end();
    if (m_stride == 0U || end % m_stride == 0U) {
        m_carry.clear();
        return;
    }
    const auto sample_start = end - (end % m_stride);
    const auto nbytes       = end - sample_start;
    std::vector<std::byte> kept;
    kept.reserve(static_cast<std::size_t>(nbytes));
    copy_held(sample_start, end, kept);
    if (kept.size() != nbytes) {
        throw FormatError("psrio: PSRDADA lost bytes at a page boundary");
    }
    m_carry        = std::move(kept);
    m_carry_origin = sample_start;
}

inline void RingReader::release_page() {
    if (m_page == nullptr) {
        return;
    }
    retain_open_sample();
    if (ipcbuf_mark_cleared(m_data) < 0) {
        throw IoError("psrio: PSRDADA could not release a ring page");
    }
    m_page       = nullptr;
    m_page_size  = 0;
    m_page_final = false;
    m_guard.set_holding(false);
}

inline void RingReader::fetch_page() {
    if (m_data == nullptr) {
        throw ValidationError("psrio: PSRDADA reader is empty");
    }
    if (m_eod || m_page != nullptr) {
        return;
    }
    std::uint64_t nbytes = 0;
    char* page           = ipcbuf_get_next_read(m_data, &nbytes);
    if (page == nullptr) {
        if (ipcbuf_eod(m_data) > 0) {
            note_eod();
            return;
        }
        throw IoError("psrio: PSRDADA read failed");
    }
    m_page        = page;
    m_page_origin = m_next_origin;
    m_page_size   = nbytes;
    m_next_origin += nbytes;
    m_page_final = detail::page_is_last(m_data);
    m_guard.set_holding(true);
    if (nbytes != 0U) {
        return;
    }
    if (ipcbuf_mark_cleared(m_data) < 0) {
        throw IoError("psrio: PSRDADA could not release a ring page");
    }
    m_page       = nullptr;
    m_page_size  = 0;
    m_page_final = false;
    m_guard.set_holding(false);
    note_eod();
}

inline std::uint64_t RingReader::pull(std::span<std::byte> dest) {
    std::uint64_t filled = 0;
    while (filled < dest.size()) {
        std::uint64_t have = 0;
        const auto* source = bytes_at_cursor(have);
        if (m_page_final && have > 0U && m_byte < page_end()) {
            const auto remaining = page_end() - m_byte;
            if (remaining < m_stride) {
                note_eod();
                break;
            }
            const auto whole = remaining - (remaining % m_stride);
            have             = std::min(have, whole);
        }
        if (have == 0U) {
            if (m_page != nullptr && m_byte >= page_end()) {
                if (m_page_final) {
                    note_eod();
                    break;
                }
                release_page();
            } else if (m_page != nullptr) {
                throw FormatError(
                    "psrio: PSRDADA cursor is outside the held page");
            }
            if (m_eod) {
                break;
            }
            fetch_page();
            if (m_eod || m_page == nullptr) {
                break;
            }
            continue;
        }
        const auto need  = static_cast<std::uint64_t>(dest.size()) - filled;
        const auto count = std::min(have, need);
        std::memcpy(dest.data() + filled, source,
                    static_cast<std::size_t>(count));
        m_byte += count;
        filled += count;
        if (m_page_final && m_page != nullptr && m_byte <= page_end() &&
            page_end() - m_byte < m_stride) {
            note_eod();
        }
    }
    return filled;
}

inline void RingReader::seek_forward(std::uint64_t target) {
    std::array<std::byte, kDiscardBytes> sink{};
    while (m_byte < target) {
        const auto chunk =
            std::min(target - m_byte, static_cast<std::uint64_t>(sink.size()));
        const auto got = pull(
            std::span<std::byte>(sink.data(), static_cast<std::size_t>(chunk)));
        if (got < chunk) {
            throw ValidationError("psrio: seek is past the readable samples");
        }
    }
}

inline void RingReader::seek(std::uint64_t sample) {
    if (m_stride == 0U) {
        throw ValidationError("psrio: PSRDADA reader is empty");
    }
    if (sample > std::numeric_limits<std::uint64_t>::max() / m_stride) {
        throw ValidationError("psrio: seek is past the readable samples");
    }
    if (m_has_nsamples && sample > m_nsamples) {
        throw ValidationError("psrio: seek is past the readable samples");
    }
    const auto target = sample * m_stride;
    if (target == m_byte) {
        return;
    }
    if (target < m_byte || holds(target)) {
        if (!holds(target)) {
            throw ValidationError(
                "psrio: seek lands before the oldest byte still held in the "
                "current page");
        }
        m_byte = target;
        return;
    }
    seek_forward(target);
}

inline void RingReader::skip(std::int64_t delta) {
    if (delta == 0) {
        return;
    }
    if (m_has_nsamples) {
        seek(::psrio::detail::apply_skip(tell(), delta, m_nsamples));
        return;
    }
    if (delta > 0) {
        const auto step = static_cast<std::uint64_t>(delta);
        if (step > std::numeric_limits<std::uint64_t>::max() - tell()) {
            throw ValidationError(
                "psrio: skip lands past the readable samples");
        }
        seek(tell() + step);
        return;
    }
    if (delta == std::numeric_limits<std::int64_t>::min() ||
        static_cast<std::uint64_t>(-delta) > tell()) {
        throw ValidationError("psrio: skip lands before the first sample");
    }
    seek(tell() - static_cast<std::uint64_t>(-delta));
}

inline std::uint64_t RingReader::read_block(std::uint64_t count,
                                            std::span<std::byte> dest) {
    if (m_stride == 0U) {
        throw ValidationError("psrio: PSRDADA reader is empty");
    }
    if (count > 0U &&
        m_stride > (std::numeric_limits<std::uint64_t>::max() / count)) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    const auto bytes_needed = count * m_stride;
    if (dest.size() < bytes_needed) {
        throw ValidationError(fmt::format(
            "psrio: destination has {} bytes but the block needs {}",
            dest.size(), bytes_needed));
    }
    if (count == 0U) {
        return 0U;
    }
    const auto got = pull(dest.first(static_cast<std::size_t>(bytes_needed)));
    if (got % m_stride != 0U) {
        throw FormatError("psrio: PSRDADA observation ended inside a sample");
    }
    const auto samples = got / m_stride;
    if (m_apply_fswap && samples > 0U) {
        reverse_channels(dest.first(static_cast<std::size_t>(got)), samples,
                         m_nchans, m_nbits);
    }
    return samples;
}

template <typename T>
inline void RingReader::unpack_to(std::span<const std::byte> packed,
                                  std::span<T> dest) const {
    if constexpr (std::same_as<T, std::uint8_t>) {
        if (m_nbits > 8) {
            throw ValidationError(
                "psrio: uint8_t output requires nbits of 8 or less");
        }
    } else if constexpr (std::same_as<T, std::uint16_t>) {
        if (m_nbits != 16) {
            throw ValidationError(
                "psrio: uint16_t output requires 16-bit samples");
        }
    }

    const auto samples = packed.size() / static_cast<std::size_t>(m_stride);
    const auto values  = samples * static_cast<std::size_t>(m_nchans);
    if (dest.size() < values) {
        throw ValidationError(
            "psrio: destination is smaller than the unpacked samples");
    }
    const auto output = dest.first(values);
    if (m_nbits <= 4) {
        if constexpr (std::same_as<T, std::uint16_t>) {
            throw ValidationError(
                "psrio: uint16_t output requires 16-bit samples");
        } else {
            ::psrio::detail::unpack_sub_byte(packed, output, m_nbits,
                                             BitOrder::kLsbFirst);
        }
    } else if (m_nbits == 8) {
        if constexpr (std::same_as<T, std::uint16_t>) {
            throw ValidationError(
                "psrio: uint16_t output requires 16-bit samples");
        } else {
            ::psrio::detail::unpack_8bit(packed, output, false);
        }
    } else if (m_nbits == 16) {
        if constexpr (std::same_as<T, std::uint8_t>) {
            throw ValidationError(
                "psrio: uint8_t output requires nbits of 8 or less");
        } else {
            ::psrio::detail::unpack_16le(packed, output);
        }
    } else if (m_type == SampleType::kUInt32) {
        if constexpr (std::same_as<T, float>) {
            for (std::size_t index = 0; index < values; ++index) {
                output[index] = static_cast<float>(
                    ::psrio::detail::load_little_endian<std::uint32_t>(
                        packed.data() + (index * sizeof(std::uint32_t))));
            }
        } else {
            throw ValidationError("psrio: 32-bit samples unpack to float");
        }
    } else if constexpr (std::same_as<T, float>) {
        ::psrio::detail::unpack_32le(packed, output);
    } else {
        throw FormatError("psrio: PSRDADA sample type cannot be unpacked");
    }
    if (m_apply_fswap) {
        reverse_unpacked_channels(output, samples, m_nchans);
    }
}

template <typename T>
inline std::uint64_t RingReader::read_samples_impl(std::uint64_t count,
                                                   std::span<T> dest) {
    if (m_stride == 0U || m_nchans == 0U) {
        throw ValidationError("psrio: PSRDADA reader is empty");
    }
    if (count > 0U &&
        m_nchans > (std::numeric_limits<std::uint64_t>::max() / count)) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    const auto expected = count * m_nchans;
    if (expected != dest.size()) {
        throw ValidationError(fmt::format(
            "psrio: destination has {} values but the request needs {}",
            dest.size(), expected));
    }
    if (count == 0U) {
        return 0U;
    }
    if (m_stride > std::numeric_limits<std::uint64_t>::max() / count) {
        throw ValidationError("psrio: requested sample block is too large");
    }
    const auto bytes_needed = count * m_stride;
    std::uint64_t have      = 0;
    const auto* source      = bytes_at_cursor(have);
    if (have == 0U && m_page == nullptr && !m_eod) {
        fetch_page();
        source = bytes_at_cursor(have);
    }
    auto whole = have;
    if (m_page_final && m_page != nullptr && m_byte < page_end()) {
        const auto remaining = page_end() - m_byte;
        whole = remaining < m_stride ? 0U : remaining - (remaining % m_stride);
        whole = std::min(whole, have);
    }
    if (source != nullptr && whole >= bytes_needed) {
        unpack_to(std::span<const std::byte>(
                      source, static_cast<std::size_t>(bytes_needed)),
                  dest);
        m_byte += bytes_needed;
        if (m_page_final && m_page != nullptr && m_byte <= page_end() &&
            page_end() - m_byte < m_stride) {
            note_eod();
        }
        return count;
    }

    std::vector<std::byte> packed(static_cast<std::size_t>(bytes_needed));
    const auto got = pull(packed);
    if (got % m_stride != 0U) {
        throw FormatError("psrio: PSRDADA observation ended inside a sample");
    }
    const auto nread = got / m_stride;
    if (nread == 0U) {
        return 0U;
    }
    unpack_to(std::span<const std::byte>(
                  packed.data(), static_cast<std::size_t>(nread * m_stride)),
              dest.first(static_cast<std::size_t>(nread * m_nchans)));
    return nread;
}

inline std::uint64_t RingReader::read_samples(std::uint64_t count,
                                              std::span<float> dest) {
    return read_samples_impl(count, dest);
}

inline std::uint64_t RingReader::read_samples(std::uint64_t count,
                                              std::span<std::uint8_t> dest) {
    return read_samples_impl(count, dest);
}

inline std::uint64_t RingReader::read_samples(std::uint64_t count,
                                              std::span<std::uint16_t> dest) {
    return read_samples_impl(count, dest);
}

inline std::uint64_t RingReader::read_bytes(std::uint64_t nbytes,
                                            std::span<std::byte> dest) {
    if (dest.size() != nbytes) {
        throw ValidationError(fmt::format(
            "psrio: destination has {} bytes but the request needs {}",
            dest.size(), nbytes));
    }
    if (nbytes == 0U) {
        return 0U;
    }
    if (m_stride == 0U || nbytes % m_stride != 0U) {
        throw ValidationError("psrio: byte request must be a positive multiple "
                              "of the sample stride");
    }
    const auto samples    = nbytes / m_stride;
    const auto read_count = read_block(samples, dest);
    return read_count * m_stride;
}

inline std::vector<std::byte> RingReader::read_block(std::uint64_t count) {
    const auto bytes_needed = count * m_stride;
    std::vector<std::byte> out(static_cast<std::size_t>(bytes_needed));
    const auto actual = read_block(count, std::span<std::byte>(out));
    out.resize(static_cast<std::size_t>(actual * m_stride));
    return out;
}

inline std::vector<std::byte> RingReader::read_bytes(std::uint64_t nbytes) {
    std::vector<std::byte> out(static_cast<std::size_t>(nbytes));
    const auto actual = read_bytes(nbytes, std::span<std::byte>(out));
    out.resize(static_cast<std::size_t>(actual));
    return out;
}

template <typename T>
inline std::vector<T> RingReader::read_samples(std::uint64_t count) {
    const auto values_needed = count * m_nchans;
    std::vector<T> out(static_cast<std::size_t>(values_needed));
    const auto actual = read_samples(count, std::span<T>(out));
    out.resize(static_cast<std::size_t>(actual * m_nchans));
    return out;
}

/// Parsed metadata of one observation, plus every header keyword as text.
///
/// Units are the same for both dialects: seconds, MHz, and packed SIGPROC
/// coordinates.
class RingHeader {
public:
    /// Parse a DADA header held in memory. The text is copied.
    /// @throws ValidationError if a keyword is missing or not supported.
    /// @throws FormatError if a numeric keyword is not a number.
    static RingHeader parse(std::string_view ascii,
                            const RingOpenOptions& options = {});

    [[nodiscard]] HeaderDialect dialect() const noexcept { return m_dialect; }
    [[nodiscard]] AxisOrder axis_order() const noexcept { return m_order; }
    [[nodiscard]] std::uint64_t nchans() const noexcept { return m_nchans; }
    [[nodiscard]] std::uint64_t nbeams() const noexcept { return m_nbeams; }
    [[nodiscard]] std::uint64_t npol() const noexcept { return m_npol; }
    /// Always 1 (real samples).
    [[nodiscard]] static int ndim() noexcept { return 1; }
    /// Stored bits per value, positive also when the header says -32.
    [[nodiscard]] int nbits() const noexcept { return bits_of(m_type); }
    [[nodiscard]] SampleType sample_type() const noexcept { return m_type; }

    /// Bytes of one time sample over all beams, polarisations and channels.
    [[nodiscard]] std::uint64_t bytes_per_time_slice() const noexcept {
        return m_slice_bytes;
    }
    /// Bytes of one spectrum of one beam and polarisation.
    [[nodiscard]] std::uint64_t bytes_per_beam_spectrum() const noexcept {
        return m_spectrum_bytes;
    }

    /// Sample interval in seconds.
    [[nodiscard]] double tsamp() const noexcept { return m_tsamp; }
    /// Spectra per second.
    [[nodiscard]] double spectra_rate() const noexcept {
        return m_spectra_rate;
    }
    /// Centre frequency of channel 0, in MHz.
    [[nodiscard]] double fch1() const noexcept { return m_fch1; }
    /// Signed channel spacing, in MHz.
    [[nodiscard]] double foff() const noexcept { return m_foff; }
    [[nodiscard]] double bandwidth() const noexcept {
        return std::abs(m_foff) * static_cast<double>(m_nchans);
    }
    [[nodiscard]] double center_frequency() const noexcept {
        return m_fch1 + (m_foff * (static_cast<double>(m_nchans) - 1.0) / 2.0);
    }

    /// Start time as MJD, from `MJD_START` or else `UTC_START`, advanced by
    /// `OBS_OFFSET` when RingOpenOptions::apply_obs_offset is set.
    [[nodiscard]] double tstart() const noexcept { return m_tstart; }
    /// Start time as POSIX seconds, advanced like tstart().
    [[nodiscard]] std::time_t utc_start() const noexcept { return m_utc; }
    /// `OBS_OFFSET` in bytes, or 0 when absent.
    [[nodiscard]] std::uint64_t obs_offset_bytes() const noexcept {
        return m_obs_offset;
    }

    /// SIGPROC packed coordinates (hhmmss.ss, ddmmss.ss), or 0 when absent.
    [[nodiscard]] double raj() const noexcept { return m_raj; }
    [[nodiscard]] double dej() const noexcept { return m_dej; }
    /// `BEAM`, or 0 when absent.
    [[nodiscard]] int beam() const noexcept { return m_beam; }
    [[nodiscard]] std::string_view source_name() const noexcept {
        return m_source_name;
    }
    [[nodiscard]] std::string_view telescope() const noexcept {
        return m_telescope;
    }
    /// The header text as the writer stored it.
    [[nodiscard]] std::string_view raw_header() const noexcept { return m_raw; }

    /// Keyword lookup. Case is ignored.
    [[nodiscard]] bool has_key(std::string_view key) const {
        return m_entries.contains(key);
    }
    [[nodiscard]] std::optional<std::string_view>
    header_string(std::string_view key) const;
    /// @throws FormatError if @p key is present but not an integer.
    [[nodiscard]] std::optional<std::int64_t>
    header_int(std::string_view key) const;
    /// @throws FormatError if @p key is present but not a finite number.
    [[nodiscard]] std::optional<double> header_real(std::string_view key) const;

private:
    using Keys = std::initializer_list<std::string_view>;

    RingHeader() = default;

    void parse_geometry(const RingOpenOptions& options);
    void parse_order(const RingOpenOptions& options);
    void parse_sampling();
    void parse_start(const RingOpenOptions& options);
    void parse_pointing();

    [[nodiscard]] bool is_craft() const noexcept {
        return m_dialect == HeaderDialect::kCraft;
    }
    /// Value of the first of @p keys that is present.
    [[nodiscard]] std::optional<std::string_view> first_string(Keys keys) const;
    [[nodiscard]] std::uint64_t positive_int(Keys keys) const;
    [[nodiscard]] double required_real(Keys keys) const;
    [[nodiscard]] double coordinate(std::string_view key,
                                    std::string_view packed_key) const;

    detail::HeaderEntries m_entries;
    std::string m_raw;
    std::string m_source_name{"Unknown"};
    std::string m_telescope{"Unknown"};
    std::uint64_t m_nchans         = 0;
    std::uint64_t m_nbeams         = 1;
    std::uint64_t m_npol           = 1;
    std::uint64_t m_slice_bytes    = 0;
    std::uint64_t m_spectrum_bytes = 0;
    std::uint64_t m_obs_offset     = 0;
    double m_tsamp                 = 0.0;
    double m_spectra_rate          = 0.0;
    double m_fch1                  = 0.0;
    double m_foff                  = 0.0;
    double m_tstart                = 0.0;
    double m_raj                   = 0.0;
    double m_dej                   = 0.0;
    std::time_t m_utc              = 0;
    int m_beam                     = 0;
    HeaderDialect m_dialect        = HeaderDialect::kStandard;
    AxisOrder m_order              = AxisOrder::kTF;
    SampleType m_type              = SampleType::kUInt8;
};

inline std::optional<std::string_view>
RingHeader::header_string(std::string_view key) const {
    const auto found = m_entries.find(key);
    if (found == m_entries.end()) {
        return std::nullopt;
    }
    return found->second;
}

inline std::optional<std::int64_t>
RingHeader::header_int(std::string_view key) const {
    const auto found = m_entries.find(key);
    if (found == m_entries.end()) {
        return std::nullopt;
    }
    const auto value = detail::to_integer(found->second);
    if (!value) {
        throw FormatError(fmt::format(
            "psrio: PSRDADA {} is not an integer: '{}'", key, found->second));
    }
    return value;
}

inline std::optional<double>
RingHeader::header_real(std::string_view key) const {
    const auto found = m_entries.find(key);
    if (found == m_entries.end()) {
        return std::nullopt;
    }
    const auto value = detail::to_real(found->second);
    if (!value) {
        throw FormatError(
            fmt::format("psrio: PSRDADA {} is not a finite number: '{}'", key,
                        found->second));
    }
    return value;
}

inline std::optional<std::string_view>
RingHeader::first_string(Keys keys) const {
    for (const auto key : keys) {
        if (const auto value = header_string(key)) {
            return value;
        }
    }
    return std::nullopt;
}

inline std::uint64_t RingHeader::positive_int(Keys keys) const {
    for (const auto key : keys) {
        const auto value = header_int(key);
        if (!value) {
            continue;
        }
        if (*value <= 0) {
            throw ValidationError(
                fmt::format("psrio: PSRDADA {} must be positive", key));
        }
        return static_cast<std::uint64_t>(*value);
    }
    throw ValidationError(
        fmt::format("psrio: PSRDADA header missing {}", *keys.begin()));
}

inline double RingHeader::required_real(Keys keys) const {
    for (const auto key : keys) {
        if (const auto value = header_real(key)) {
            return *value;
        }
    }
    throw ValidationError(
        fmt::format("psrio: PSRDADA header missing {}", *keys.begin()));
}

inline RingHeader RingHeader::parse(std::string_view ascii,
                                    const RingOpenOptions& options) {
    ascii = ascii.substr(0, ascii.find('\0'));
    RingHeader out;
    out.m_dialect = options.dialect;
    out.m_entries = detail::parse_ascii_entries(ascii);
    if (out.has_key("HDR_SIZE")) {
        const auto size = out.positive_int({"HDR_SIZE"});
        if (size < ascii.size()) {
            ascii         = ascii.substr(0, static_cast<std::size_t>(size));
            out.m_entries = detail::parse_ascii_entries(ascii);
        }
    }
    out.m_raw = ascii;

    out.parse_geometry(options);
    out.parse_order(options);
    out.parse_sampling();
    out.parse_start(options);
    out.parse_pointing();
    return out;
}

inline void RingHeader::parse_geometry(const RingOpenOptions& options) {
    m_nchans = positive_int({"NCHAN"});
    m_npol   = positive_int({"NPOL"});
    if (is_craft() || has_key("NBEAM") || has_key("NBEAMS")) {
        m_nbeams = positive_int({"NBEAM", "NBEAMS"});
    }
    if (m_npol > (options.allow_multipol ? 2U : 1U)) {
        throw ValidationError(fmt::format(
            "psrio: PSRDADA NPOL {} is not supported (detected intensity, {})",
            m_npol, options.allow_multipol ? "1 or 2" : "1"));
    }
    if (m_nbeams > 1U && !options.allow_multibeam) {
        throw ValidationError("psrio: PSRDADA ring holds more than one beam");
    }
    if (header_int("NDIM").value_or(1) != 1) {
        throw ValidationError(
            "psrio: PSRDADA NDIM must be 1 (real intensity samples)");
    }

    const auto nbit = header_int("NBIT");
    if (!nbit) {
        throw ValidationError("psrio: PSRDADA header missing NBIT");
    }
    if (*nbit < -32 || *nbit > 32) {
        throw ValidationError(
            "psrio: PSRDADA NBIT is not a supported sample width");
    }
    m_type = detail::type_from_nbit(static_cast<int>(*nbit));
    if (m_type == SampleType::kUInt32) {
        const auto dtype = header_string("DTYPE").value_or("");
        if (is_craft() || dtype == "<f4" ||
            detail::equal_ignore_case(dtype, "float32") ||
            detail::equal_ignore_case(dtype, "f32")) {
            m_type = SampleType::kFloat32;
        }
    }

    constexpr auto kMax = std::numeric_limits<std::uint64_t>::max();
    const auto width    = static_cast<std::uint64_t>(bits_of(m_type));
    if (m_nchans > kMax / width / m_npol / m_nbeams) {
        throw ValidationError("psrio: PSRDADA channel geometry is too large");
    }
    if (m_nchans * width % 8U != 0U) {
        throw ValidationError(
            "psrio: PSRDADA NCHAN * NBIT must be a positive multiple of 8");
    }
    m_spectrum_bytes = m_nchans * width / 8U;
    m_slice_bytes    = m_spectrum_bytes * m_npol * m_nbeams;
}

inline void RingHeader::parse_order(const RingOpenOptions& options) {
    if (!is_craft() && has_key("DORDER")) {
        throw ValidationError("psrio: PSRDADA header contains DORDER; open "
                              "with HeaderDialect::kCraft");
    }
    const auto text =
        is_craft() ? first_string({"DORDER", "ORDER"})
                   : std::optional(header_string("ORDER").value_or("TF"));
    if (!text) {
        throw ValidationError("psrio: PSRDADA header missing DORDER");
    }
    if (detail::equal_ignore_case(*text, "TF")) {
        m_order = AxisOrder::kTF;
    } else if (detail::equal_ignore_case(*text, "TFBP")) {
        m_order = AxisOrder::kTFBP;
    } else if (detail::equal_ignore_case(*text, "BPFT")) {
        m_order = AxisOrder::kBPFT;
    } else if (detail::equal_ignore_case(*text, "BPTF")) {
        m_order = AxisOrder::kBPTF;
    } else {
        throw ValidationError(fmt::format(
            "psrio: PSRDADA axis order '{}' is not TF, TFBP, BPFT or BPTF",
            *text));
    }
    if (m_order == AxisOrder::kTF && (m_nbeams != 1U || m_npol != 1U)) {
        throw ValidationError("psrio: PSRDADA axis order TF needs one beam "
                              "and one polarisation");
    }
    if (m_order != AxisOrder::kTF && !options.allow_multibeam) {
        throw ValidationError(
            "psrio: PSRDADA axis order must be TF (time then frequency)");
    }
    if (m_order == AxisOrder::kBPFT && bits_of(m_type) < 8) {
        throw ValidationError(
            "psrio: PSRDADA axis order BPFT needs at least 8 bits per sample");
    }
}

inline void RingHeader::parse_sampling() {
    const auto nchans  = static_cast<double>(m_nchans);
    const double tsamp = required_real({"TSAMP"});
    const double freq  = is_craft() ? required_real({"FREQ", "CFREQ"})
                                    : required_real({"CFREQ", "FREQ"});
    const double width = is_craft() ? required_real({"BW", "BANDWIDTH"})
                                    : required_real({"BANDWIDTH", "BW"});
    if (!(tsamp > 0.0)) {
        throw ValidationError("psrio: PSRDADA TSAMP must be positive");
    }
    if (width == 0.0) {
        throw ValidationError("psrio: PSRDADA bandwidth must not be zero");
    }
    if (is_craft()) {
        m_tsamp        = tsamp;
        m_spectra_rate = 1.0 / tsamp;
        m_foff         = width;
        m_fch1         = freq;
    } else {
        m_tsamp        = tsamp / 1.0e6;
        m_spectra_rate = 1.0e6 / tsamp;
        m_foff         = width / nchans;
        m_fch1         = freq - (width / 2.0) + (m_foff / 2.0);
    }
}

inline void RingHeader::parse_start(const RingOpenOptions& options) {
    constexpr double kUnixEpochMjd = 40587.0;
    constexpr double kLargestMjd   = 1.0e7;

    auto mjd       = header_real("MJD_START");
    const auto utc = header_string("UTC_START");
    if (!is_craft() && mjd == 0.0) {
        mjd.reset(); // left unset by the writer
    }
    if (!mjd && !utc) {
        throw ValidationError(
            "psrio: PSRDADA header missing MJD_START and UTC_START");
    }
    if (mjd &&
        (*mjd < 0.0 || *mjd > kLargestMjd || (is_craft() && *mjd == 0.0))) {
        throw ValidationError("psrio: PSRDADA MJD_START is out of range");
    }
    if (utc) {
        m_utc = detail::parse_utc_start(std::string(*utc).c_str());
    }
    m_tstart = mjd ? *mjd
                   : kUnixEpochMjd +
                         (static_cast<double>(m_utc) / detail::kSecondsPerDay);
    if (!utc) {
        m_utc = astro::mjd_to_time(m_tstart);
    }

    const auto offset = header_int("OBS_OFFSET").value_or(0);
    if (offset < 0) {
        throw ValidationError("psrio: PSRDADA OBS_OFFSET must be >= 0");
    }
    m_obs_offset = static_cast<std::uint64_t>(offset);
    if (m_obs_offset == 0U || !options.apply_obs_offset) {
        return;
    }
    if (m_obs_offset % m_slice_bytes != 0U) {
        throw ValidationError(
            "psrio: PSRDADA OBS_OFFSET is not a whole number of time samples");
    }
    const auto skipped = m_obs_offset / m_slice_bytes;
    m_tstart += static_cast<double>(skipped) * m_tsamp / detail::kSecondsPerDay;
    if (m_tstart > kLargestMjd) {
        throw ValidationError("psrio: PSRDADA OBS_OFFSET is out of range");
    }
    m_utc = astro::mjd_to_time(m_tstart);
}

inline double RingHeader::coordinate(std::string_view key,
                                     std::string_view packed_key) const {
    const bool in_degrees = is_craft() && has_key(key);
    const auto text       = first_string({key, packed_key});
    if (!text) {
        return 0.0;
    }
    const auto value = detail::packed_coordinate(std::string(*text));
    if (!value) {
        throw ValidationError(
            fmt::format("psrio: PSRDADA {} is invalid: '{}'", key, *text));
    }
    if (!in_degrees || text->find(':') != std::string_view::npos) {
        return *value;
    }
    const bool is_ra = key == "RA";
    if (is_ra ? (*value < 0.0 || *value >= 360.0) : std::abs(*value) > 90.0) {
        throw ValidationError(
            fmt::format("psrio: PSRDADA {} is out of range: '{}'", key, *text));
    }
    return astro::deg_to_dms(is_ra ? *value / 15.0 : *value);
}

inline void RingHeader::parse_pointing() {
    m_raj           = coordinate("RA", "SRC_RAJ");
    m_dej           = coordinate("DEC", "SRC_DEJ");
    const auto beam = header_int("BEAM").value_or(0);
    if (beam < 0 || beam > std::numeric_limits<int>::max()) {
        throw ValidationError("psrio: PSRDADA BEAM must be >= 0");
    }
    m_beam        = static_cast<int>(beam);
    m_source_name = first_string({"SRC_NAME", "SOURCE"}).value_or("Unknown");
    m_telescope   = header_string("TELESCOPE").value_or("Unknown");
}

namespace detail {

/// RingStream state at a fixed address, so that a lease survives a move.
struct StreamState {
    HduGuard guard;
    std::optional<RingHeader> header;
    std::uint64_t page_index = 0;
    bool has_observation     = false;
    /// Pages of an observation whose header is consumed may still be queued.
    bool needs_drain = false;
};

} // namespace detail

/// One data page, read in place. Releasing or destroying the lease returns
/// the slot to the writer.
///
/// Release it before the owning RingStream is destroyed or assigned to.
/// Moving the stream is fine.
class PageLease {
public:
    PageLease() noexcept                   = default;
    PageLease(const PageLease&)            = delete;
    PageLease& operator=(const PageLease&) = delete;

    PageLease(PageLease&& other) noexcept
        : m_state(std::exchange(other.m_state, nullptr)),
          m_bytes(std::exchange(other.m_bytes, {})),
          m_nsamples(std::exchange(other.m_nsamples, 0U)),
          m_page_index(std::exchange(other.m_page_index, 0U)),
          m_slot_index(std::exchange(other.m_slot_index, 0U)),
          m_last(std::exchange(other.m_last, false)) {}

    PageLease& operator=(PageLease&& other) noexcept {
        if (this != &other) {
            abandon();
            m_state      = std::exchange(other.m_state, nullptr);
            m_bytes      = std::exchange(other.m_bytes, {});
            m_nsamples   = std::exchange(other.m_nsamples, 0U);
            m_page_index = std::exchange(other.m_page_index, 0U);
            m_slot_index = std::exchange(other.m_slot_index, 0U);
            m_last       = std::exchange(other.m_last, false);
        }
        return *this;
    }

    ~PageLease() noexcept { abandon(); }

    [[nodiscard]] explicit operator bool() const noexcept { return active(); }
    [[nodiscard]] bool active() const noexcept { return m_state != nullptr; }

    /// Whole time samples of the page, in ring memory.
    [[nodiscard]] std::span<const std::byte> bytes() const noexcept {
        return m_bytes;
    }
    /// Time samples in the page. For `BPFT` and `BPTF` this is also the
    /// length of the page's time axis.
    [[nodiscard]] std::uint64_t nsamples() const noexcept { return m_nsamples; }
    /// Position of the page in the observation, from 0.
    [[nodiscard]] std::uint64_t page_index() const noexcept {
        return m_page_index;
    }
    /// Index of the page in RingStream::data_slots().
    [[nodiscard]] std::uint64_t slot_index() const noexcept {
        return m_slot_index;
    }
    /// True if the writer ended the observation on this page. A writer can
    /// also end it with a separate empty page, so only
    /// WaitStatus::kEndOfData always marks the end.
    [[nodiscard]] bool is_last() const noexcept { return m_last; }

    /// Return the slot to the writer now. Does nothing on an inactive lease.
    /// @throws IoError if the ring rejects it.
    void release() {
        if (m_state == nullptr) {
            return;
        }
        detail::clear_page(m_state->guard.data());
        m_state->guard.set_holding(false);
        forget();
    }

private:
    friend class RingStream;

    void abandon() noexcept {
        if (m_state != nullptr) {
            ipcbuf_mark_cleared(m_state->guard.data());
            m_state->guard.set_holding(false);
            forget();
        }
    }

    void forget() noexcept {
        m_state      = nullptr;
        m_bytes      = {};
        m_nsamples   = 0;
        m_page_index = 0;
        m_slot_index = 0;
        m_last       = false;
    }

    detail::StreamState* m_state = nullptr;
    std::span<const std::byte> m_bytes;
    std::uint64_t m_nsamples   = 0;
    std::uint64_t m_page_index = 0;
    std::uint64_t m_slot_index = 0;
    bool m_last                = false;
};

/// Reader that stays attached to a PSRDADA ring over many observations and
/// hands out its pages without copying.
///
/// @code
/// RingStream ring(0xdada);
/// PageLease page;
/// while (ring.next_observation(std::nullopt, &stop) == WaitStatus::kReady) {
///     while (ring.next_page(page, std::nullopt, &stop) ==
///            WaitStatus::kReady) {
///         consume(ring.header(), page.bytes());
///     }
/// }
/// @endcode
///
/// Waiting calls take an optional timeout and an optional stop flag, and also
/// return WaitStatus::kInterrupted when a signal handler runs. Any of them
/// can be repeated after kTimeout or kInterrupted.
///
/// If an earlier reader left partway through an observation, the first
/// next_observation() discards the rest of it.
class RingStream {
public:
    /// Connect to ring @p key and lock it for reading. Does not wait for a
    /// header, but blocks while every reader place of the ring is taken.
    /// @throws IoError if the ring cannot be connected or locked.
    explicit RingStream(std::uint32_t key, RingOpenOptions options = {})
        : m_state(std::make_unique<detail::StreamState>()),
          m_options(options),
          m_key(key) {
        m_state->guard.open(key);
        m_state->needs_drain = m_state->guard.resumed_mid_transfer();
    }

    RingStream(const RingStream&)                = delete;
    RingStream& operator=(const RingStream&)     = delete;
    RingStream(RingStream&&) noexcept            = default;
    RingStream& operator=(RingStream&&) noexcept = default;
    ~RingStream()                                = default;

    [[nodiscard]] std::uint32_t key() const noexcept { return m_key; }
    [[nodiscard]] const RingOpenOptions& options() const noexcept {
        return m_options;
    }

    /// Address and size of every data slot. Fixed while attached.
    [[nodiscard]] std::vector<RingSlot> data_slots() const;

    /// Current ring counters. Does not lock or block.
    [[nodiscard]] RingOccupancy occupancy() const noexcept;

    /// True from a successful next_observation() until finish_observation()
    /// or the next next_observation().
    [[nodiscard]] bool has_observation() const noexcept {
        return m_state != nullptr && m_state->has_observation;
    }

    /// Header of the open observation.
    /// @throws ValidationError if no observation is open.
    [[nodiscard]] const RingHeader& header() const;

    /// Finish the open observation, if any, and wait for the next header.
    /// Both steps share @p timeout.
    ///
    /// Never returns kEndOfData: PSRDADA does not signal that a ring will
    /// carry no more observations. Use @p timeout or @p stop_flag to leave.
    /// @throws ValidationError or FormatError if the header is not usable. The
    ///         next call then skips that observation's data.
    /// @throws ValidationError if a page is still leased.
    [[nodiscard]] WaitStatus next_observation(
        std::optional<std::chrono::milliseconds> timeout = std::nullopt,
        const std::atomic<bool>* stop_flag               = nullptr);

    /// Wait for the next page of the open observation.
    ///
    /// An active @p out is released first. A partial time sample at the end
    /// of the observation is dropped for `TF` and `TFBP`.
    /// @throws ValidationError if no observation is open or another lease is
    ///         active.
    /// @throws FormatError if the page does not hold whole time samples. The
    ///         page is released.
    [[nodiscard]] WaitStatus
    next_page(PageLease& out,
              std::optional<std::chrono::milliseconds> timeout = std::nullopt,
              const std::atomic<bool>* stop_flag               = nullptr);

    /// Close the observation, discarding its unread pages. This waits for
    /// the writer to end it.
    ///
    /// Returns kReady once finished, or if there was nothing to finish. After
    /// kTimeout or kInterrupted the observation is no longer readable, and
    /// the next call continues discarding.
    /// @throws ValidationError if a page is still leased.
    [[nodiscard]] WaitStatus finish_observation(
        std::optional<std::chrono::milliseconds> timeout = std::nullopt,
        const std::atomic<bool>* stop_flag               = nullptr);

private:
    [[nodiscard]] detail::StreamState& state() const {
        if (m_state == nullptr) {
            throw ValidationError("psrio: PSRDADA stream is empty");
        }
        return *m_state;
    }

    WaitStatus finish(const detail::WaitLimits& limits);

    std::unique_ptr<detail::StreamState> m_state;
    RingOpenOptions m_options;
    std::uint32_t m_key = 0;
};

inline std::vector<RingSlot> RingStream::data_slots() const {
    auto* ring       = state().guard.data();
    const auto nbufs = ipcbuf_get_nbufs(ring);
    const auto bufsz = ipcbuf_get_bufsz(ring);
    std::vector<RingSlot> slots;
    slots.reserve(static_cast<std::size_t>(nbufs));
    for (std::uint64_t index = 0; index < nbufs; ++index) {
        slots.push_back({.data = ring->buffer[index], .bytes = bufsz});
    }
    return slots;
}

inline RingOccupancy RingStream::occupancy() const noexcept {
    if (m_state == nullptr) {
        return {};
    }
    auto* ring        = m_state->guard.data();
    const auto reader = ring->iread;
    return {
        .nbufs       = ipcbuf_get_nbufs(ring),
        .bufsz       = ipcbuf_get_bufsz(ring),
        .nfull       = ipcbuf_get_nfull_iread(ring, reader),
        .nclear      = ipcbuf_get_nclear_iread(ring, reader),
        .write_count = ipcbuf_get_write_count(ring),
        .read_count  = ipcbuf_get_read_count(ring),
    };
}

inline const RingHeader& RingStream::header() const {
    if (!has_observation() || !m_state->header.has_value()) {
        throw ValidationError("psrio: no PSRDADA observation is open");
    }
    return *m_state->header;
}

inline WaitStatus RingStream::finish(const detail::WaitLimits& limits) {
    auto& stream = state();
    if (stream.guard.holding()) {
        throw ValidationError(
            "psrio: release the PSRDADA page before ending its observation");
    }
    stream.has_observation = false;
    if (stream.needs_drain) {
        const auto status = detail::drain_transfer(stream.guard.data(), limits);
        if (status != WaitStatus::kReady) {
            return status;
        }
        stream.needs_drain = false;
    }
    return WaitStatus::kReady;
}

inline WaitStatus
RingStream::finish_observation(std::optional<std::chrono::milliseconds> timeout,
                               const std::atomic<bool>* stop_flag) {
    return finish(detail::WaitLimits::from(timeout, stop_flag));
}

inline WaitStatus
RingStream::next_observation(std::optional<std::chrono::milliseconds> timeout,
                             const std::atomic<bool>* stop_flag) {
    const auto limits = detail::WaitLimits::from(timeout, stop_flag);
    if (const auto status = finish(limits); status != WaitStatus::kReady) {
        return status;
    }
    auto& stream = *m_state;
    std::string text;
    const auto status =
        detail::read_header(stream.guard.header(), limits, text);
    if (status != WaitStatus::kReady) {
        return status;
    }
    // Set before parsing, so that a rejected header still skips its data.
    stream.needs_drain     = true;
    stream.page_index      = 0;
    stream.header          = RingHeader::parse(text, m_options);
    stream.has_observation = true;
    return WaitStatus::kReady;
}

inline WaitStatus
RingStream::next_page(PageLease& out,
                      std::optional<std::chrono::milliseconds> timeout,
                      const std::atomic<bool>* stop_flag) {
    out.release();
    auto& stream       = state();
    const auto& format = header();
    if (stream.guard.holding()) {
        throw ValidationError(
            "psrio: release the PSRDADA page before asking for the next one");
    }
    const auto limits          = detail::WaitLimits::from(timeout, stop_flag);
    const auto slice           = format.bytes_per_time_slice();
    const bool time_is_slowest = format.axis_order() == AxisOrder::kTF ||
                                 format.axis_order() == AxisOrder::kTFBP;
    auto* ring                 = stream.guard.data();
    while (ipcbuf_eod(ring) == 0) {
        const auto status = detail::wait_full(ring, limits);
        if (status != WaitStatus::kReady) {
            return status;
        }
        std::uint64_t nbytes = 0;
        const char* page     = detail::open_page(ring, nbytes);
        const bool last      = detail::page_is_last(ring);
        const auto slot      = ipcbuf_get_read_index(ring);
        const auto nsamples  = nbytes / slice;
        if (nbytes % slice != 0U && !(last && time_is_slowest)) {
            detail::clear_page(ring);
            throw FormatError(fmt::format(
                "psrio: PSRDADA page of {} bytes does not hold whole time "
                "samples of {} bytes",
                nbytes, slice));
        }
        if (nsamples == 0U) {
            detail::clear_page(ring);
            continue;
        }
        stream.guard.set_holding(true);
        out.m_state      = &stream;
        out.m_bytes      = {reinterpret_cast<const std::byte*>(page),
                            static_cast<std::size_t>(nsamples * slice)};
        out.m_nsamples   = nsamples;
        out.m_page_index = stream.page_index++;
        out.m_slot_index = slot;
        out.m_last       = last;
        return WaitStatus::kReady;
    }
    return WaitStatus::kEndOfData;
}

} // namespace psrio::formats::psrdada
