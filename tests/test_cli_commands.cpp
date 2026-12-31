#include "cli.hpp"
#include "cutout_fixture.hpp"
#include "psrfits_bytes.hpp"
#include "sigproc_bytes.hpp"

#ifdef PSRIO_CLI_HAS_DMT
#include <dmt/algorithms/ddmt.hpp>
#include <dmt/algorithms/fdmt.hpp>
#endif

#include <catch2/catch_approx.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fmt/format.h>
#include <fstream>
#include <initializer_list>
#include <ios>
#include <psrio/block_source.hpp>
#include <psrio/detail/rfile.hpp>
#include <psrio/digifil.hpp>
#include <psrio/formats/psrfits/table.hpp>
#include <psrio/formats/sigproc.hpp>
#include <psrio/timeseries.hpp>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <unistd.h>
#include <utility>
#include <vector>

namespace {

namespace fs = std::filesystem;
using psrio::TimeSeriesReader;
using psrio::formats::sigproc::FilterbankReader;

const fs::path kData{PSRIO_TEST_DATA_DIR};
const fs::path kTutorial = kData / "tutorial.fil";
const fs::path kTim      = kData / "GBT_J1807-0847.tim";

class TempDir {
public:
    TempDir() {
        static std::atomic<int> counter{0};
        m_path = fs::temp_directory_path() /
                 ("psrio_cli_" + std::to_string(::getpid()) + "_" +
                  std::to_string(counter.fetch_add(1)));
        fs::remove_all(m_path);
        fs::create_directories(m_path);
    }
    ~TempDir() { fs::remove_all(m_path); }

    TempDir(const TempDir&)            = delete;
    TempDir& operator=(const TempDir&) = delete;
    TempDir(TempDir&&)                 = delete;
    TempDir& operator=(TempDir&&)      = delete;

    [[nodiscard]] std::string operator/(const std::string& name) const {
        return (m_path / name).string();
    }
    [[nodiscard]] const fs::path& path() const noexcept { return m_path; }

private:
    fs::path m_path;
};

struct Result {
    int code;
    std::string out;
    std::string err;
};

Result psrio_run(std::initializer_list<std::string> args) {
    const std::vector<std::string> argv(args);
    std::ostringstream out;
    std::ostringstream err;
    const int code = psrio::cli::run(argv, out, err);
    return {.code = code, .out = out.str(), .err = err.str()};
}

void require_ok(const Result& result) {
    INFO(result.err);
    REQUIRE(result.code == 0);
}

std::vector<float> read_all(FilterbankReader& reader) {
    reader.rewind();
    return reader.read_samples<float>(reader.nsamples());
}

std::vector<float> read_series(const fs::path& path) {
    TimeSeriesReader reader(path);
    return reader.read_samples(reader.nsamples());
}

std::vector<std::byte> read_payload(const fs::path& path) {
    FilterbankReader reader(path);
    return reader.read_block(reader.nsamples());
}

/// Values of channels [c0, c0 + nc) of every sample.
std::vector<float> channels(std::span<const float> data,
                            std::size_t nchans,
                            std::size_t c0,
                            std::size_t nc) {
    std::vector<float> out;
    for (std::size_t base = 0; base < data.size(); base += nchans) {
        out.insert(out.end(),
                   data.begin() + static_cast<std::ptrdiff_t>(base + c0),
                   data.begin() + static_cast<std::ptrdiff_t>(base + c0 + nc));
    }
    return out;
}

} // namespace

TEST_CASE("psrio without a command prints usage and fails", "[cli]") {
    const auto result = psrio_run({});
    CHECK(result.code != 0);
    const auto help = psrio_run({"--help"});
    CHECK(help.code == 0);
#ifdef PSRIO_CLI_HAS_DMT
    CHECK(help.out.find("dedisperse") != std::string::npos);
#endif
}

TEST_CASE("psrio inspect prints keys, JSON, and statistics", "[cli][inspect]") {
    auto result = psrio_run({"inspect", kTutorial.string(), "-k", "nchans"});
    require_ok(result);
    CHECK(result.out == "64\n");

    result = psrio_run({"header", kTutorial.string(), "--key", "tsamp"});
    require_ok(result);
    CHECK(std::stod(result.out) == 0.00032);

    result = psrio_run({"inspect", kTutorial.string(), "-k", "source"});
    require_ok(result);
    CHECK(result.out.find("P: 250") == 0U);

    result = psrio_run({"inspect", kTutorial.string(), "--json", "--stats"});
    require_ok(result);
    CHECK(result.out.front() == '{');
    CHECK(result.out.find("\"nchans\": 64") != std::string::npos);
    CHECK(result.out.find("\"nan_fraction\": 0") != std::string::npos);

    result = psrio_run({"inspect", kTim.string(), "-k", "nsamples"});
    require_ok(result);
    CHECK(std::stoull(result.out) == TimeSeriesReader(kTim).nsamples());

    result = psrio_run(
        {"inspect", (kData / "GBT_J1807-0847.dat").string(), "-k", "dm"});
    require_ok(result);
    CHECK(std::stod(result.out) == Catch::Approx(112.3802));

    result = psrio_run({"inspect", kTutorial.string(), "-k", "nope"});
    CHECK(result.code == 1);
    CHECK(result.err.find("available keys") != std::string::npos);
}

TEST_CASE("psrio slice copies a time and channel range", "[cli][slice]") {
    const TempDir dir;
    FilterbankReader in(kTutorial);
    const auto all = read_all(in);

    SECTION("byte-aligned channels are copied raw") {
        require_ok(psrio_run({"slice", kTutorial.string(), "-o", dir / "s.fil",
                              "-s", "1000", "-n", "5000", "--start-chan", "8",
                              "--nchans", "16"}));
        FilterbankReader out(dir / "s.fil");
        CHECK(out.nsamples() == 5000U);
        CHECK(out.nchans() == 16U);
        CHECK(out.header().fch1.value() == Catch::Approx(1510.0 - (8 * 1.09)));
        CHECK(out.header().tstart.value() ==
              Catch::Approx(in.header().mjd_after_samples(1000)));
        const auto expected =
            channels(std::span<const float>(all).subspan(
                         std::size_t{1000} * 64, std::size_t{5000} * 64),
                     64, 8, 16);
        CHECK(read_all(out) == expected);
    }

    SECTION("unaligned sub-byte channels are repacked") {
        require_ok(psrio_run({"extract", kTutorial.string(), "-o",
                              dir / "u.fil", "--start-chan", "3", "--nchans",
                              "8", "--duration", "1.0"}));
        FilterbankReader out(dir / "u.fil");
        CHECK(out.nsamples() == 3125U);
        const auto expected =
            channels(std::span<const float>(all).first(std::size_t{3125} * 64),
                     64, 3, 8);
        CHECK(read_all(out) == expected);
    }

    SECTION("a whole-byte stride is required") {
        const auto result =
            psrio_run({"slice", kTutorial.string(), "-o", dir / "bad.fil",
                       "--start-chan", "3", "--nchans", "5"});
        CHECK(result.code == 1);
    }

    SECTION("time series slice to PRESTO") {
        require_ok(psrio_run({"slice", kTim.string(), "-o", dir / "t.dat",
                              "--start-sample", "10", "-n", "100"}));
        const auto full = read_series(kTim);
        const auto part = read_series(dir / "t.dat");
        CHECK(part ==
              std::vector<float>(full.begin() + 10, full.begin() + 110));
    }

    SECTION("the output may not overwrite the input") {
        const auto result =
            psrio_run({"slice", kTutorial.string(), "-o", kTutorial.string()});
        CHECK(result.code == 1);
    }
}

TEST_CASE("psrio splice joins sub-bands", "[cli][splice]") {
    const TempDir dir;
    require_ok(psrio_run({"slice", kTutorial.string(), "-o", dir / "lo.fil",
                          "--start-chan", "32", "-n", "4000"}));
    require_ok(psrio_run({"slice", kTutorial.string(), "-o", dir / "hi.fil",
                          "--nchans", "32", "-n", "4000"}));
    require_ok(psrio_run(
        {"slice", kTutorial.string(), "-o", dir / "ref.fil", "-n", "4000"}));

    SECTION("contiguous bands sort by descending frequency") {
        require_ok(psrio_run({"splice", dir / "lo.fil", dir / "hi.fil", "-o",
                              dir / "sp.fil", "--gulp", "999"}));
        const FilterbankReader out(dir / "sp.fil");
        CHECK(out.header().frequency_table.empty());
        CHECK(out.header().fch1.value() == 1510.0);
        CHECK(out.header().foff.value() == Catch::Approx(-1.09));
        CHECK(read_payload(dir / "sp.fil") == read_payload(dir / "ref.fil"));
    }

    SECTION("--keep-order writes a frequency table") {
        require_ok(psrio_run({"splice", dir / "lo.fil", dir / "hi.fil", "-o",
                              dir / "kp.fil", "--keep-order"}));
        const FilterbankReader out(dir / "kp.fil");
        REQUIRE(out.header().frequency_table.size() == 64U);
        CHECK(out.header().frequency_table.front() ==
              Catch::Approx(1510.0 - (32 * 1.09)));
    }

    SECTION("mismatched sample times are rejected") {
        require_ok(psrio_run({"decimate", dir / "lo.fil", "-o",
                              dir / "slow.fil", "-t", "2", "-b", "8"}));
        CHECK(psrio_run({"splice", dir / "slow.fil", dir / "hi.fil", "-o",
                         dir / "x.fil"})
                  .code == 1);
    }
}

TEST_CASE("psrio decimate averages samples and channels", "[cli][decimate]") {
    const TempDir dir;
    FilterbankReader in(kTutorial);
    const auto all = read_all(in);

    require_ok(psrio_run({"decimate", kTutorial.string(), "-o", dir / "d.fil",
                          "-t", "4", "-c", "8", "--gulp", "1001"}));
    FilterbankReader out(dir / "d.fil");
    CHECK(out.nbits() == 32);
    CHECK(out.nchans() == 8U);
    CHECK(out.nsamples() == 187520U / 4U);
    CHECK(out.header().tsamp.value() == Catch::Approx(0.00128));
    CHECK(out.header().foff.value() == Catch::Approx(-8.72));
    CHECK(out.header().fch1.value() == Catch::Approx(1510.0 - (3.5 * 1.09)));
    const auto got = out.read_samples<float>(3);
    for (std::size_t s = 0; s < 3; ++s) {
        for (std::size_t c = 0; c < 8; ++c) {
            float acc = 0.0F;
            for (std::size_t t = 0; t < 4; ++t) {
                for (std::size_t k = 0; k < 8; ++k) {
                    acc += all[(((s * 4) + t) * 64) + (c * 8) + k];
                }
            }
            CHECK(got[(s * 8) + c] == Catch::Approx(acc / 32.0F));
        }
    }

    SECTION("one remaining channel writes a time series") {
        require_ok(psrio_run({"decimate", kTutorial.string(), "-o",
                              dir / "d.tim", "-t", "3", "-c", "64", "--sum"}));
        const auto series = read_series(dir / "d.tim");
        CHECK(series.size() == 187520U / 3U);
        float first = 0.0F;
        for (std::size_t i = 0; i < std::size_t{3} * 64; ++i) {
            first += all[i];
        }
        CHECK(series.front() == first);
    }

    SECTION("a factor that does not divide nchans is rejected") {
        CHECK(psrio_run({"decimate", kTutorial.string(), "-o", dir / "x.fil",
                         "-c", "3"})
                  .code == 1);
    }
}

TEST_CASE("psrio convert changes bit depth, channel order, and format",
          "[cli][convert]") {
    const TempDir dir;
    FilterbankReader in(kTutorial);
    const auto all = read_all(in);

    SECTION("--fswap reverses the channels losslessly") {
        require_ok(psrio_run(
            {"convert", kTutorial.string(), "-o", dir / "f.fil", "--fswap"}));
        FilterbankReader out(dir / "f.fil");
        CHECK(out.nbits() == 2);
        CHECK(out.header().fch1.value() == Catch::Approx(1510.0 - (63 * 1.09)));
        CHECK(out.header().foff.value() == Catch::Approx(1.09));
        out.set_fswap(true);
        CHECK(read_all(out) == all);
    }

    SECTION("more bits keep the values") {
        require_ok(psrio_run(
            {"convert", kTutorial.string(), "-o", dir / "b8.fil", "-b", "8"}));
        FilterbankReader out(dir / "b8.fil");
        CHECK(out.nbits() == 8);
        CHECK(read_all(out) == all);
    }

    SECTION("fewer bits go through digifil") {
        require_ok(psrio_run({"convert", kTutorial.string(), "-o",
                              dir / "b16.fil", "-b", "16"}));
        require_ok(psrio_run(
            {"convert", dir / "b16.fil", "-o", dir / "b4.fil", "-b", "4"}));
        const FilterbankReader out(dir / "b4.fil");
        CHECK(out.nbits() == 4);
        CHECK(out.nsamples() == 187520U);
        CHECK(psrio_run({"convert", dir / "b16.fil", "-o", dir / "x.fil", "-b",
                         "8", "--fswap"})
                  .code == 1);
    }

    SECTION(".tim and .dat round trip") {
        require_ok(psrio_run({"convert", kTim.string(), "-o", dir / "a.dat"}));
        require_ok(psrio_run({"convert", dir / "a.dat", "-o", dir / "b.tim"}));
        const auto original = read_series(kTim);
        CHECK(read_series(dir / "a.dat") == original);
        CHECK(read_series(dir / "b.tim") == original);
        CHECK(psrio_run(
                  {"convert", kTim.string(), "-o", dir / "c.dat", "-b", "8"})
                  .code == 1);
    }
}

TEST_CASE("psrio digifil matches the library pipeline", "[cli][digifil]") {
    const TempDir dir;
    require_ok(psrio_run({"digifil", kTutorial.string(), "-o", dir / "d.fil",
                          "-b", "2", "-t", "3", "-f", "4", "-I", "0.5"}));

    FilterbankReader reader(kTutorial);
    const auto header = reader.header();
    psrio::BlockSource source(std::move(reader));
    psrio::digifil::Config config;
    config.nbits           = 2;
    config.tscrunch        = 3;
    config.fscrunch        = 4;
    config.rescale_seconds = 0.5;
    psrio::digifil::run(source, header, dir / "lib.fil", config);
    CHECK(read_payload(dir / "d.fil") == read_payload(dir / "lib.fil"));
    CHECK(FilterbankReader(dir / "d.fil").nchans() == 16U);
}

TEST_CASE("psrio clean zap-times replaces a sample range", "[cli][clean]") {
    const TempDir dir;
    require_ok(psrio_run({"clean", "zap-times", kTutorial.string(), "-s", "10",
                          "-e", "20", "-o", dir / "z.fil"}));
    const auto row      = FilterbankReader(kTutorial).nchans();
    const auto original = FilterbankReader(kTutorial).read_samples<float>(30);
    const auto zapped = FilterbankReader(dir / "z.fil").read_samples<float>(30);
    for (std::size_t index = 0; index < original.size(); ++index) {
        const auto sample = index / row;
        if (sample >= 10U && sample < 20U) {
            CHECK(zapped[index] == 0.0F);
        } else {
            CHECK(zapped[index] == original[index]);
        }
    }

    // There is no in-place mode: the input is never overwritten.
    CHECK(psrio_run({"clean", "zap-times", kTutorial.string(), "-s", "10", "-e",
                     "20", "--in-place"})
              .code != 0);
    CHECK(psrio_run({"clean", "zap-times", kTutorial.string(), "-s", "20", "-e",
                     "10", "-o", dir / "bad.fil"})
              .code != 0);
}

TEST_CASE("psrio header --set edits SIGPROC keys in place", "[cli][header]") {
    const TempDir dir;
    const auto copy = dir.path() / "edit.fil";
    fs::copy_file(kTutorial, copy);
    const auto before = read_payload(copy);

    const auto result =
        psrio_run({"header", copy.string(), "--set", "tstart=55000.5", "--set",
                   "source_name=J1234", "--dry-run"});
    require_ok(result);
    CHECK(result.out.find("tstart: 50000 -> 55000.5") != std::string::npos);
    CHECK(FilterbankReader(copy).header().tstart == 50000.0);

    require_ok(
        psrio_run({"header", copy.string(), "--set", "tstart=55000.5", "--set",
                   "source_name=J1234", "--set", "machine_id=5"}));
    const auto header = FilterbankReader(copy).header();
    CHECK(header.tstart == 55000.5);
    REQUIRE(header.source_name.has_value());
    CHECK(header.source_name->starts_with("J1234 "));
    CHECK(header.source_name->size() ==
          FilterbankReader(kTutorial).header().source_name->size());
    CHECK(fs::file_size(copy) == fs::file_size(kTutorial));
    CHECK(read_payload(copy) == before);

    // Refused edits leave the file as it was.
    const std::vector<std::string> refused{"nbits=8",
                                           "tsamp=-1",
                                           "unknown=1",
                                           "refdm=4",
                                           "foff=0",
                                           "data_type=9",
                                           "source_name=" +
                                               std::string(80, 'x')};
    for (const auto& bad : refused) {
        INFO(bad);
        const auto refusal = psrio_run({"header", copy.string(), "--set", bad});
        CHECK(refusal.code != 0);
    }
    CHECK(FilterbankReader(copy).header().tstart == 55000.5);

    // Sky positions must be valid packed HHMMSS.S / DDMMSS.S values, as in
    // sigpyproc.
    auto with_position    = FilterbankReader(kTutorial).header();
    with_position.src_raj = 123456.0;
    with_position.src_dej = -101010.0;
    const auto header_raw = with_position.to_bytes();
    const auto payload    = read_payload(kTutorial);
    const auto positioned = dir.path() / "position.fil";
    {
        std::ofstream out(positioned, std::ios::binary);
        out.write(reinterpret_cast<const char*>(header_raw.data()), // NOLINT
                  static_cast<std::streamsize>(header_raw.size()));
        out.write(reinterpret_cast<const char*>(payload.data()), // NOLINT
                  static_cast<std::streamsize>(payload.size()));
    }
    for (const std::string bad :
         {"src_raj=250000", "src_raj=126000", "src_raj=-10000",
          "src_dej=910000", "src_dej=106100"}) {
        INFO(bad);
        CHECK(psrio_run({"header", positioned.string(), "--set", bad}).code !=
              0);
    }
    require_ok(psrio_run({"header", positioned.string(), "--set",
                          "src_raj=101010.5", "--set", "src_dej=-900000"}));
    const auto moved = FilterbankReader(positioned).header();
    CHECK(moved.src_raj == 101010.5);
    CHECK(moved.src_dej == -900000.0);
}

TEST_CASE("psrio digifil takes dspsr's block and output options",
          "[cli][digifil]") {
    const TempDir dir;
    SECTION("-U sets the block from a RAM limit") {
        require_ok(psrio_run({"digifil", kTutorial.string(), "-o",
                              dir / "u.fil", "-U", "1", "-B", "16"}));
        FilterbankReader reader(kTutorial);
        const auto header = reader.header();
        psrio::BlockSource source(std::move(reader));
        psrio::digifil::Config config;
        config.max_ram_mb = 1.0;
        psrio::digifil::run(source, header, dir / "lib.fil", config);
        CHECK(read_payload(dir / "u.fil") == read_payload(dir / "lib.fil"));
    }
    SECTION("without -o the output is the input stem in the working "
            "directory") {
        const auto previous = fs::current_path();
        fs::current_path(dir.path());
        const auto result = psrio_run({"digifil", kTutorial.string()});
        fs::current_path(previous);
        require_ok(result);
        auto name = kTutorial.filename();
        name.replace_extension(".fil");
        CHECK(fs::exists(dir / name.string()));
    }
    SECTION("unsupported combinations fail") {
        CHECK(psrio_run({"digifil", kTutorial.string(), "-o", dir / "a.fil",
                         "-d", "2"})
                  .code != 0);
        CHECK(psrio_run({"digifil", kTutorial.string(), "-o", dir / "b.fil",
                         "--gulp", "64", "-U", "8"})
                  .code != 0);
    }
}

#ifdef PSRIO_CLI_HAS_DMT
TEST_CASE("psrio dedisperse checks --device", "[cli][dedisperse]") {
    const TempDir dir;
    require_ok(psrio_run({"dedisperse", "--dm", "0,30", kTutorial.string(),
                          "-o", dir / "cpu", "--device", "cpu"}));
    for (const auto* device : {"tpu", "cuda:x", "cuda:-1"}) {
        INFO(device);
        const auto result =
            psrio_run({"dedisperse", "--dm", "0", kTutorial.string(), "-o",
                       dir / "bad", "--device", device});
        CHECK(result.code != 0);
        CHECK(result.err.find("--device") != std::string::npos);
    }
}

TEST_CASE("psrio dedisperse writes one series per DM", "[cli][dedisperse]") {
    const TempDir dir;
    FilterbankReader in(kTutorial);
    const auto all      = read_all(in);
    const auto nsamples = in.nsamples();
    const auto nchans   = in.nchans();

    std::vector<float> channel_sum(static_cast<std::size_t>(nsamples), 0.0F);
    for (std::size_t s = 0; s < nsamples; ++s) {
        for (std::size_t c = 0; c < nchans; ++c) {
            channel_sum[s] += all[(s * nchans) + c];
        }
    }

    const auto f_min = static_cast<float>(1510.0 - (63 * 1.09) - 0.545);
    const auto f_max = static_cast<float>(1510.0 + 0.545);
    const std::vector<float> dm10{10.0F};
    const dmt::algorithms::DDMT reference(f_min, f_max, nchans, 0.00032F, dm10,
                                          {}, 32, {}, 1, f_max);
    const auto nout10 = reference.get_output_nsamps(nsamples);

    SECTION("single DMs to .tim and .dat") {
        require_ok(psrio_run({"dedisperse", kTutorial.string(), "-o",
                              dir / "dm0.tim", "--dm", "0", "--gulp", "5000"}));
        CHECK(read_series(dir / "dm0.tim") == channel_sum);

        require_ok(psrio_run({"dedisperse", kTutorial.string(), "-o",
                              dir / "dm10.dat", "-d", "10", "-j", "2"}));
        TimeSeriesReader series(dir / "dm10.dat");
        CHECK(series.nsamples() == nout10);
        CHECK(series.header().dm == Catch::Approx(10.0));
        CHECK(series.header().tstart == 50000.0);
        CHECK(fs::exists(dir / "dm10.inf"));

        const auto& table = reference.get_plan().get_container().delay_table;
        const auto got    = series.read_samples(16);
        for (std::size_t k = 0; k < got.size(); ++k) {
            float acc = 0.0F;
            for (std::size_t c = 0; c < nchans; ++c) {
                const auto file_chan = nchans - 1U - c;
                acc += all[((k + table[c]) * nchans) + file_chan];
            }
            CHECK(got[k] == acc);
        }
    }

    SECTION("a DM list writes prefixed files that agree across engines") {
        require_ok(psrio_run({"dedisperse", kTutorial.string(), "-o",
                              (dir.path() / "run").string(), "--dm", "0,10"}));
        require_ok(psrio_run({"dedisperse", kTutorial.string(), "-o",
                              (dir.path() / "sd").string(), "--dm-start", "0",
                              "--dm-end", "10", "--dm-step", "10", "--algo",
                              "sdmt", "--gulp", "777"}));
        for (const auto* dm : {"0.00", "10.00"}) {
            const auto ddmt =
                read_series(dir / ("run_DM" + std::string(dm) + ".tim"));
            const auto sdmt =
                read_series(dir / ("sd_DM" + std::string(dm) + ".tim"));
            CHECK(ddmt.size() == nout10);
            CHECK(ddmt == sdmt);
        }
        CHECK(read_series(dir / "run_DM0.00.tim") ==
              std::vector<float>(channel_sum.begin(),
                                 channel_sum.begin() +
                                     static_cast<std::ptrdiff_t>(nout10)));
    }

    SECTION("fdmt at DM 0 is the channel sum") {
        require_ok(psrio_run({"dedisperse", kTutorial.string(), "-o",
                              (dir.path() / "f").string(), "-d", "0,10",
                              "--algo", "fdmt", "--gulp", "4096"}));
        const auto dm0 = read_series(dir / "f_DM0.00.tim");
        REQUIRE(dm0.size() > nsamples - 64U);
        REQUIRE(dm0.size() < nsamples);
        CHECK(dm0 ==
              std::vector<float>(channel_sum.begin(),
                                 channel_sum.begin() +
                                     static_cast<std::ptrdiff_t>(dm0.size())));
    }

    SECTION("fdmt output does not depend on the gulp") {
        for (const auto* fref : {"top", "bottom"}) {
            for (const auto* gulp : {"1000", "4096", "262144"}) {
                require_ok(psrio_run({"dedisperse", kTutorial.string(), "-o",
                                      (dir.path() / gulp).string(), "-d",
                                      "0,30", "--algo", "fdmt", "--fref", fref,
                                      "--gulp", gulp}));
            }
            const auto whole = read_series(dir / "262144_DM30.16.tim");
            REQUIRE(whole.size() > 100000U);
            CHECK(read_series(dir / "1000_DM30.16.tim") == whole);
            CHECK(read_series(dir / "4096_DM30.16.tim") == whole);
        }
    }

    SECTION("fdmt places an impulse on its own trace at the reference time") {
        const std::vector<float> grid{0.0F, 30.0F};
        const dmt::algorithms::FDMT plan_engine(
            f_min, f_max, nchans, 4096, 0.00032F, grid, false, "valid", {});
        const auto& plan    = plan_engine.get_plan();
        const auto trial    = plan.get_dm_grid_final().size() - 1U;
        const auto trace    = plan.trace_dm(trial);
        const auto lowest   = std::ranges::min(trace);
        std::int64_t dt_max = 0;
        for (std::size_t d = 0; d < plan.get_dm_grid_final().size(); ++d) {
            dt_max = std::max<std::int64_t>(
                dt_max, -std::ranges::min(plan.trace_dm(d)));
        }

        constexpr std::int64_t kOut = 3000;
        auto header                 = in.header();
        header.nbits                = 32;
        std::vector<float> data(static_cast<std::size_t>(nsamples * nchans),
                                0.0F);
        for (std::size_t c = 0; c < nchans; ++c) {
            const auto sample = static_cast<std::size_t>(kOut + trace[c]);
            data[(sample * nchans) + (nchans - 1U - c)] = 1.0F;
        }
        {
            psrio::formats::sigproc::FilterbankWriter writer(dir / "imp.fil",
                                                             header);
            writer.write_samples(nsamples, std::span<const float>(data));
            writer.close();
        }

        const auto peak = [](const std::vector<float>& series) {
            const auto it = std::ranges::max_element(series);
            return std::pair{static_cast<std::int64_t>(it - series.begin()),
                             *it};
        };
        const auto name =
            fmt::format("_DM{:.2f}.tim", plan.get_dm_grid_final()[trial]);
        for (const auto* fref : {"top", "bottom"}) {
            const auto prefix = (dir.path() / fref).string();
            require_ok(
                psrio_run({"dedisperse", dir / "imp.fil", "-o", prefix, "-d",
                           "0,30", "--algo", "fdmt", "--fref", fref}));
            const auto [index, value] = peak(read_series(prefix + name));
            CHECK(value == static_cast<float>(nchans));
            // Top: the top channel's sample. Bottom: the output time at the
            // lower band edge, less the sweep folded into tstart.
            const auto expected =
                std::string_view(fref) == "top" ? kOut + lowest : kOut - dt_max;
            CHECK(index == expected);
        }
    }

    SECTION("--dm before the input does not take the input") {
        const auto prefix = dir / "order";
        require_ok(psrio_run(
            {"dedisperse", "--dm", "0,10", kTutorial.string(), "-o", prefix}));
        // Every trial is cut to the DM 10 sweep.
        const auto dm0 = read_series(dir / "order_DM0.00.tim");
        REQUIRE(dm0.size() == nout10);
        CHECK(std::equal(dm0.begin(), dm0.end(), channel_sum.begin()));
        CHECK(fs::exists(dir / "order_DM10.00.tim"));
        require_ok(psrio_run({"dedisperse", "-d", "0", "-d", "10",
                              kTutorial.string(), "-o", dir / "rep"}));
        CHECK(fs::exists(dir / "rep_DM0.00.tim"));
        CHECK(fs::exists(dir / "rep_DM10.00.tim"));
    }

    SECTION("masked channels are left out of the sum") {
        require_ok(
            psrio_run({"dedisperse", kTutorial.string(), "-o", dir / "m.tim",
                       "-d", "0", "--ignorechans", "0,2-3"}));
        const auto masked = read_series(dir / "m.tim");
        for (std::size_t s = 0; s < 8; ++s) {
            const auto* row = &all[s * nchans];
            CHECK(masked[s] == channel_sum[s] - row[0] - row[2] - row[3]);
        }
    }

    SECTION("bad arguments are rejected") {
        CHECK(psrio_run({"dedisperse", kTutorial.string(), "-o", dir / "x.tim"})
                  .code == 1);
        CHECK(psrio_run({"dedisperse", kTutorial.string(), "-o", dir / "x.tim",
                         "-d", "1", "--dm-start", "0"})
                  .code != 0);
        CHECK(psrio_run({"dedisperse", kTutorial.string(), "-o", dir / "x.tim",
                         "-d", "1", "--ignorechans", "64"})
                  .code == 1);
    }
}
#endif

TEST_CASE("psrio inspect reads a search-mode PSRFITS header",
          "[cli][psrfits]") {
    using psrio::test::append_be;
    using psrio::test::FitsFileBytes;
    FitsFileBytes file;
    file.begin_hdu();
    file.key("SIMPLE", "T");
    file.key("BITPIX", "8");
    file.key("NAXIS", "0");
    file.key("EXTEND", "T");
    file.key("FITSTYPE", "'PSRFITS'");
    file.key("OBS_MODE", "'SEARCH'");
    file.key("TELESCOP", "'Parkes'");
    file.key("SRC_NAME", "'CLITest'");
    file.key("STT_IMJD", "50000");
    file.key("STT_SMJD", "0");
    file.key("STT_OFFS", "0.0");
    file.end_header();
    file.begin_hdu();
    file.key("XTENSION", "'BINTABLE'");
    file.key("BITPIX", "8");
    file.key("NAXIS", "2");
    file.key("NAXIS1", "58");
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
    file.key("TFORM7", "'2B'");
    file.key("NPOL", "1");
    file.key("NCHAN", "2");
    file.key("NBITS", "8");
    file.key("NSBLK", "1");
    file.key("TBIN", "0.001");
    file.key("POL_TYPE", "'INTEN'");
    file.key("ZERO_OFF", "0.0");
    file.key("SIGNINT", "0");
    file.end_header();
    std::vector<std::byte> row;
    append_be(row, 0.001);
    append_be(row, 0.0005);
    append_be(row, 1400.0);
    append_be(row, 1399.0);
    append_be(row, 1.0F);
    append_be(row, 1.0F);
    append_be(row, 0.0F);
    append_be(row, 0.0F);
    append_be(row, 1.0F);
    append_be(row, 1.0F);
    append_be(row, std::uint8_t{3});
    append_be(row, std::uint8_t{4});
    REQUIRE(row.size() == 58U);
    file.raw(row);
    file.pad_data();

    const TempDir dir;
    const auto fits = dir.path() / "tiny.sf";
    file.write(fits);
    const auto source =
        psrio_run({"inspect", fits.string(), "-k", "source_name"});
    require_ok(source);
    CHECK(source.out == "CLITest\n");
    const auto bits = psrio_run({"inspect", fits.string(), "-k", "nbits"});
    require_ok(bits);
    CHECK(bits.out == "32\n");
    const auto stored =
        psrio_run({"inspect", fits.string(), "-k", "stored_nbits"});
    require_ok(stored);
    CHECK(stored.out == "8\n");
    const auto format = psrio_run({"inspect", fits.string(), "-k", "format"});
    require_ok(format);
    CHECK(format.out == "PSRFITS\n");

    const auto sliced = dir.path() / "out.fil";
    require_ok(
        psrio_run({"slice", fits.string(), "-o", sliced.string(), "-n", "1"}));
    psrio::formats::sigproc::FilterbankReader reader(sliced);
    CHECK(reader.nchans() == 2U);
    CHECK(reader.nbits() == 32);
    const auto samples = reader.read_samples<float>(1);
    CHECK(samples[0] == 3.0F);
    CHECK(samples[1] == 4.0F);
}

TEST_CASE("psrio joins contiguous filterbanks in time", "[cli][stream]") {
    const TempDir dir;
    const auto header = [](double tstart) {
        psrio::formats::sigproc::FilterbankHeader out;
        out.nchans      = 2;
        out.nifs        = 1;
        out.nbits       = 8;
        out.tsamp       = 1.0;
        out.tstart      = tstart;
        out.fch1        = 1400.0;
        out.foff        = -1.0;
        out.source_name = "stream";
        return out;
    };
    const auto write = [](const fs::path& path,
                          const psrio::formats::sigproc::FilterbankHeader& hdr,
                          std::initializer_list<std::uint8_t> samples) {
        psrio::formats::sigproc::FilterbankWriter writer(path, hdr);
        std::vector<std::byte> bytes(samples.size());
        std::size_t index = 0;
        for (const auto sample : samples) {
            bytes[index++] = static_cast<std::byte>(sample);
        }
        writer.write_block(samples.size() / 2U, bytes);
        writer.close();
    };
    const auto first  = dir.path() / "a.fil";
    const auto second = dir.path() / "b.fil";
    write(first, header(50000.0), {1, 2, 3, 4});
    write(second, header(50000.0 + (2.0 / 86400.0)), {5, 6, 7, 8});

    const auto count = psrio_run(
        {"inspect", first.string(), second.string(), "-k", "nsamples"});
    require_ok(count);
    CHECK(count.out == "4\n");
    const auto files =
        psrio_run({"inspect", first.string(), second.string(), "-k", "nfiles"});
    require_ok(files);
    CHECK(files.out == "2\n");

    const auto sliced = dir.path() / "joined.fil";
    require_ok(psrio_run(
        {"slice", first.string(), second.string(), "-o", sliced.string()}));
    FilterbankReader out(sliced);
    CHECK(out.nsamples() == 4U);
    const auto got = out.read_samples<std::uint8_t>(4);
    CHECK(got == std::vector<std::uint8_t>{1, 2, 3, 4, 5, 6, 7, 8});

    const auto gapped = dir.path() / "gap.fil";
    write(gapped, header(50000.0 + (4.0 / 86400.0)), {9, 10, 11, 12});
    CHECK(psrio_run(
              {"inspect", first.string(), gapped.string(), "-k", "nsamples"})
              .code == 1);
}

TEST_CASE("psrio cutout writes one burst-centred archive", "[cli][cutout]") {
    const TempDir dir;
    const psrio::test::BurstFixture fixture;
    const auto input = dir.path() / "burst.sf";
    fixture.write(input, 0, fixture.nrows);
    // Pulse at output sample 512 at the band centre: MJD 59630 + 3600.5 s
    // + 0.512 s.
    const std::string toa = "59630.041678379629630";

    const auto dedispersed = dir / "k.ar";
    require_ok(psrio_run({"cutout", input.string(), "-D", "50", "-K", "-b",
                          "32", "-T", "0.128", "--scloffs", "--toa", toa,
                          "--toa-freq", "centre", "-O", dedispersed}));
    {
        const psrio::detail::ReadFile file(dedispersed);
        const auto table = psrio::formats::psrfits::detail::parse_search(
            psrio::formats::psrfits::detail::Source(file), dedispersed);
        CHECK(table.primary.value("OBS_MODE") == "PSR");
        CHECK(table.subint.integer("NBIN") == 32);
        CHECK(table.subint.number("DM") == 50.0);
        CHECK(table.nrows == 1U);
    }

    // Without -K the window defaults to twice the sweep plus 10%.
    const auto swept = dir / "nok.ar";
    const auto result =
        psrio_run({"-v", "cutout", input.string(), "-D", "50", "-b", "16",
                   "--toa", toa, "--toa-freq", "centre", "-O", swept});
    require_ok(result);
    CHECK(fs::exists(swept));
    CHECK(result.err.find("per bin") != std::string::npos);

    const auto both = psrio_run({"cutout", input.string(), "-D", "50", "-b",
                                 "16", "--toa", toa, "-S", "0.1"});
    CHECK(both.code != 0);
    const auto no_length = psrio_run(
        {"cutout", input.string(), "-D", "50", "-K", "-b", "16", "-S", "0.1"});
    CHECK(no_length.code != 0);
    CHECK(no_length.err.find("-T") != std::string::npos);

    // Out-of-range --toa and -S report usable bounds.
    const auto early_toa = psrio_run(
        {"cutout", input.string(), "-D", "50", "-K", "-b", "16", "-T", "0.128",
         "--toa", "59630.041666666666667", "--toa-freq", "centre"});
    CHECK(early_toa.code != 0);
    CHECK(early_toa.err.find("usable --toa range") != std::string::npos);

    const auto late_toa = psrio_run(
        {"cutout", input.string(), "-D", "50", "-K", "-b", "16", "-T", "0.128",
         "--toa", "59630.041700000000000", "--toa-freq", "centre"});
    CHECK(late_toa.code != 0);
    CHECK(late_toa.err.find("usable --toa range") != std::string::npos);

    const auto late_start =
        psrio_run({"cutout", input.string(), "-D", "50", "-K", "-b", "16", "-T",
                   "0.128", "-S", "5.0"});
    CHECK(late_start.code != 0);
    CHECK(late_start.err.find("usable -S range") != std::string::npos);

    const auto too_long = psrio_run({"cutout", input.string(), "-D", "50", "-K",
                                     "-b", "16", "-T", "10.0", "-S", "0.2"});
    CHECK(too_long.code != 0);
    CHECK(too_long.err.find("dispersion sweep") != std::string::npos);

    // --max-memory rejects oversized buffers and accepts 0 (unlimited).
    const auto tiny_mem =
        psrio_run({"cutout", input.string(), "-D", "50", "-K", "-b", "32", "-T",
                   "0.128", "--toa", toa, "--toa-freq", "centre",
                   "--max-memory", "1K", "-O", dir / "tiny.ar"});
    CHECK(tiny_mem.code != 0);
    CHECK(tiny_mem.err.find("--max-memory") != std::string::npos);

    const auto bad_mem = psrio_run(
        {"cutout", input.string(), "-D", "50", "-K", "-b", "32", "-T", "0.128",
         "--toa", toa, "--toa-freq", "centre", "--max-memory", "abc"});
    CHECK(bad_mem.code != 0);

    require_ok(
        psrio_run({"cutout", input.string(), "-D", "50", "-K", "-b", "32", "-T",
                   "0.128", "--toa", toa, "--toa-freq", "centre",
                   "--max-memory", "0", "-O", dir / "unlim.ar"}));

    // --cont opens multi-file inputs lazily and skips timestamp contiguity
    // checks, matching eager cutout on contiguous files.
    const auto part_a = dir.path() / "part_a.sf";
    const auto part_b = dir.path() / "part_b.sf";
    const auto part_c = dir.path() / "part_gap.sf";
    fixture.write(part_a, 0, 8);
    fixture.write(part_b, 8, 8);
    fixture.write(part_c, 12, 4); // timestamp gap after part_a
    const auto gapped_eager =
        psrio_run({"cutout", part_a.string(), part_c.string(), "-D", "50", "-K",
                   "-b", "32", "-T", "0.128", "--toa", toa, "--toa-freq",
                   "centre", "-O", dir / "gap_fail.ar"});
    CHECK(gapped_eager.code != 0);
    require_ok(
        psrio_run({"--cont", "cutout", part_a.string(), part_b.string(), "-D",
                   "50", "-K", "-b", "32", "-T", "0.128", "--scloffs", "--toa",
                   toa, "--toa-freq", "centre", "-O", dir / "cont_ok.ar"}));
    CHECK(fs::exists(dir / "cont_ok.ar"));

    // Multi-band cutout stitches frequency sub-bands (even with time-split
    // sub-bands and per-band STT_OFFS offsets) into one combined archive.
    const auto mb0_a = dir.path() / "mb0_a.sf";
    const auto mb0_b = dir.path() / "mb0_b.sf";
    const auto mb1   = dir.path() / "mb1.sf";
    const auto mb2   = dir.path() / "mb2.sf";
    fixture.write_subband(mb0_a, 0, 8, 0, 2, 0.0042);
    fixture.write_subband(mb0_b, 8, 8, 0, 2, 0.0042);
    fixture.write_subband(mb1, 0, 16, 2, 2, -0.0027);
    fixture.write_subband(mb2, 0, 16, 4, 4, 0.0000);
    const auto mb_out = dir / "multiband.ar";
    const auto mb_res =
        psrio_run({"-v",         "cutout",       mb2.string(), mb0_b.string(),
                   mb1.string(), mb0_a.string(), "-D",         "50",
                   "-K",         "-b",           "32",         "-T",
                   "0.128",      "--scloffs",    "--toa",      toa,
                   "--toa-freq", "centre",       "-O",         mb_out});
    require_ok(mb_res);
    CHECK(mb_res.err.find("stitching 3 frequency bands") != std::string::npos);
    const psrio::detail::ReadFile mb_file(mb_out);
    const psrio::formats::psrfits::detail::Source mb_source(mb_file);
    const auto mb_table =
        psrio::formats::psrfits::detail::parse_search(mb_source, mb_out);
    CHECK(mb_table.primary.number("OBSFREQ") ==
          Catch::Approx(psrio::test::BurstFixture::kObsFreq));
    CHECK(mb_table.primary.number("OBSBW") ==
          Catch::Approx(psrio::test::BurstFixture::kObsBw));
    CHECK(mb_table.primary.integer("OBSNCHAN") ==
          psrio::test::BurstFixture::kNchan);
}

TEST_CASE("psrio digifil supports globs, file lists, verbose progress, and "
          "atomic output",
          "[cli][digifil]") {
    const TempDir dir;
    const auto header = [](double tstart) {
        psrio::formats::sigproc::FilterbankHeader out;
        out.nchans      = 4;
        out.nifs        = 1;
        out.nbits       = 8;
        out.tsamp       = 0.001;
        out.tstart      = tstart;
        out.fch1        = 1400.0;
        out.foff        = -1.0;
        out.source_name = "globtest";
        return out;
    };
    const auto write_chunk = [&](const fs::path& path, double tstart,
                                 std::uint8_t base) {
        psrio::formats::sigproc::FilterbankWriter writer(path, header(tstart));
        std::vector<std::byte> bytes(std::size_t{40} * std::size_t{4});
        for (std::size_t i = 0; i < bytes.size(); ++i) {
            bytes[i] = static_cast<std::byte>(
                static_cast<std::uint8_t>((base + i) % 251U));
        }
        writer.write_block(40U, bytes);
        writer.close();
    };
    // Unpadded numbering (_1, _2, _10) so glob order != chronological order.
    write_chunk(dir.path() / "obs_1.fil", 50000.0, 10);
    write_chunk(dir.path() / "obs_2.fil", 50000.0 + (0.04 / 86400.0), 50);
    write_chunk(dir.path() / "obs_10.fil", 50000.0 + (0.08 / 86400.0), 90);

    const auto glob_out = dir / "from_glob.fil";
    const auto res_glob = psrio_run(
        {"-v", "digifil", (dir.path() / "obs_*.fil").string(), "-o", glob_out,
         "-I", "0", "--progress", "log", "--io-buffer-mb", "32"});
    require_ok(res_glob);
    CHECK(res_glob.err.find("sorted chronologically") != std::string::npos);
    CHECK(res_glob.err.find("100.0%") != std::string::npos);
    CHECK_FALSE(fs::exists(fs::path(glob_out + ".psrio.part")));
    const FilterbankReader got_glob(glob_out);
    CHECK(got_glob.nsamples() == 120U);

    // --file-list with comments and blank lines produces byte-identical output.
    const auto list_path = dir.path() / "files.txt";
    {
        std::ofstream out(list_path);
        out << "# comment line\n\n";
        out << (dir.path() / "obs_10.fil").string() << '\n';
        out << (dir.path() / "obs_1.fil").string() << '\n';
        out << (dir.path() / "obs_2.fil").string() << '\n';
    }
    const auto list_out = dir / "from_list.fil";
    require_ok(psrio_run({"digifil", "--file-list", list_path.string(), "-o",
                          list_out, "-I", "0", "--progress", "none"}));
    CHECK(read_payload(glob_out) == read_payload(list_out));

    // @filelist syntax also works.
    const auto at_out = dir / "from_at.fil";
    require_ok(psrio_run({"digifil", "@" + list_path.string(), "-o", at_out,
                          "-I", "0", "--progress", "none"}));
    CHECK(read_payload(glob_out) == read_payload(at_out));

    // --drop-cache works both as a global option and after the subcommand.
    const auto drop_out = dir / "from_drop.fil";
    const auto res_drop =
        psrio_run({"-v", "digifil", (dir.path() / "obs_*.fil").string(), "-o",
                   drop_out, "-I", "0", "--progress", "none", "--drop-cache"});
    require_ok(res_drop);
    CHECK(res_drop.err.find("drop_cache=true") != std::string::npos);
    CHECK(read_payload(glob_out) == read_payload(drop_out));

    // --cont joins files with a timestamp gap in the given order (as dspsr
    // -cont), whereas without --cont the gap is rejected.
    const auto gap_a = dir.path() / "gap_a.fil";
    const auto gap_b = dir.path() / "gap_b.fil";
    write_chunk(gap_a, 50000.0, 10);
    write_chunk(gap_b, 50000.5, 90);
    const auto gap_fail =
        psrio_run({"digifil", gap_a.string(), gap_b.string(), "-o",
                   dir / "gap_fail.fil", "-I", "0", "--progress", "none"});
    CHECK(gap_fail.code != 0);
    CHECK(gap_fail.err.find("not contiguous") != std::string::npos);

    const auto cont_out = dir / "from_cont.fil";
    const auto res_cont =
        psrio_run({"-v", "digifil", "--cont", gap_b.string(), gap_a.string(),
                   "-o", cont_out, "-I", "0", "--progress", "none"});
    require_ok(res_cont);
    CHECK(res_cont.err.find("forced contiguous") != std::string::npos);
    CHECK(res_cont.err.find("cont=true") != std::string::npos);
    const FilterbankReader got_cont(cont_out);
    CHECK(got_cont.nsamples() == 80U);
    const auto cont_bytes = read_payload(cont_out);
    REQUIRE(cont_bytes.size() == std::size_t{80} * std::size_t{4});
    // gap_b (base 90) comes first because --cont preserves caller order.
    CHECK(cont_bytes[0] == std::byte{90});
    CHECK(cont_bytes[std::size_t{40} * std::size_t{4}] == std::byte{10});

    // Non-matching glob fails with a clear message.
    const auto bad_glob = psrio_run(
        {"digifil", (dir.path() / "nope_*.sf").string(), "-o", dir / "x.fil"});
    CHECK(bad_glob.code != 0);
    CHECK(bad_glob.err.find("matched no files") != std::string::npos);
}

TEST_CASE("psrio inspect shows a file without a sample time",
          "[cli][inspect]") {
    const TempDir dir;
    const auto write = [&dir](const std::string& name,
                              const std::string& bytes) {
        const auto path = dir / name;
        std::ofstream(path, std::ios::binary) << bytes;
        return path;
    };
    const auto check = [](const std::string& path, const std::string& key,
                          const std::string& value) {
        CAPTURE(path);
        const auto result = psrio_run({"inspect", path, "-k", key});
        require_ok(result);
        CHECK(result.out == value + "\n");
        CHECK(result.err.find("no positive sample time") != std::string::npos);
        // Its samples still cannot be read.
        if (key == "nsamples") {
            CHECK(psrio_run({"inspect", path, "--stats"}).code != 0);
        }
    };

    psrio::test::SigprocBytes sigproc;
    sigproc.string("HEADER_START");
    sigproc.key_i32("nchans", 1);
    sigproc.key_i32("nbits", 2);
    sigproc.key_f64("tstart", 60000.0);
    sigproc.string("HEADER_END");
    sigproc.out.resize(sigproc.out.size() + 5U);
    std::string bytes(sigproc.out.size(), '\0');
    std::memcpy(bytes.data(), sigproc.out.data(), bytes.size());
    check(write("a.tim", bytes), "nsamples", "20");
    check(write("a.fil", bytes), "nsamples", "20");

    write("b.dat", std::string(16, '\0'));
    check(write("b.inf", " Number of bins in the time series      =  4\n"
                         " Width of each time series bin (sec)    =  0\n"),
          "nsamples", "4");

    std::string guppi;
    for (const auto* card :
         {"OBSNCHAN= 1", "NPOL    = 1", "NBITS   = 8", "BLOCSIZE= 8",
          "OBSFREQ = 1000.0", "CHAN_BW = -1.0", "TBIN    = 0.0", "END"}) {
        guppi += fmt::format("{:<80}", card);
    }
    check(write("c.raw", guppi + std::string(8, '\0')), "tsamp", "0");

    std::string dada = "HEADER DADA\nHDR_SIZE 512\nNBIT 8\nNPOL 1\nTSAMP 0\n";
    dada.resize(520, '\0');
    check(write("d.dada", dada), "tsamp", "0");

    // A file with a sample time gives no warning.
    const auto good = psrio_run({"inspect", kTim.string(), "-k", "tsamp"});
    CHECK(good.err.empty());
}
