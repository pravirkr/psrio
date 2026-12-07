# Burst Cutouts (`psrio cutout`)

`psrio cutout` extracts a burst-centred, single-subintegration fold-mode PSRFITS archive (`.ar`) directly from search-mode PSRFITS files (`.sf`, `.fits`), replacing `dspsr -s -c T -T T -b -D [-K] -scloffs` and multi-band `psradd -R` workflows.

It supports 1, 2, 4, 8, and 16-bit search-mode PSRFITS across single files, multi-file time chunks, and multi-band receivers (such as Effelsberg UBB's 7 sub-bands) in a single pass, writing a PSRCHIVE-compatible archive ready for `vap`, `paz`, `pam`, `pat`, `psrstat`, `psrsplit`, `pac`, `psradd`, and `rmfit`.

---

## Quick Examples

### 1. Single-Band (or Time-Contiguous) Dedispersed Cutout

Centre a `0.5 s`, `1024`-bin, dedispersed (`-K`) cutout on a burst TOA at the top of the band:

```bash
psrio cutout uwl_*.sf \
  -D 413.0 -K --scloffs -T 0.5 -b 1024 \
  --toa 59630.4037 --toa-freq top \
  -j 4 -O burst.ar
```

### 2. Multi-Band Receiver (e.g. Effelsberg UBB 7 Bands → One Archive)

Pass all sub-band files together. `psrio cutout` groups files by frequency, aligns per-band `STT_IMJD/SMJD/OFFS` onto a single phase grid, reads the full dispersion sweep automatically for every band, and writes one combined `7168`-channel archive:

```bash
# 7 UBB bands (search1..search7), burst detected in Band 3 (fch1 = 2976.196289 MHz)
psrio -v cutout search{1..7}/obs/*.fits \
  -D 348.82 -K --scloffs -T 1.0 -b 4096 \
  --toa 61264.955979712686 --toa-freq 2976.196289 \
  -j 4 -O frb_ubb_7band.ar
```

For native 1-sample-per-bin resolution (`TBIN = 64.17 µs` → `15584` bins for `1.0 s`), set `-b 15584`.

### 3. Full Dispersed Sweep (No `-K`)

Omit `-K` and `-T` to automatically size the window to `2 × max_abs_delay × (1 + --margin)` (default `10%` margin), keeping the full dispersed sweep intact for downstream dedispersion with `pam -D`:

```bash
psrio -v cutout search{1..7}/obs/*.fits \
  -D 348.82 --scloffs -b 4096 \
  --toa 61264.955979712686 --toa-freq 2976.196289 \
  -j 4 -O frb_ubb_sweep.ar

# Dedisperse later with PSRCHIVE:
pam -D -e dedisp frb_ubb_sweep.ar
```

### 4. Window by Start Offset (`-S`, `dspsr`-Style)

Use `-S <seconds>` instead of `--toa` to specify the window start relative to the beginning of the data (band-centre time when `-K` is set):

```bash
psrio cutout obs.sf -D 413.0 -K --scloffs -S 12.5 -T 0.5 -b 1024 -O cutout.ar
```

---

## Command-Line Options

```text
psrio [GLOBAL OPTIONS] cutout [OPTIONS] inputs...
```

| Option | Default | Description |
|---|---|---|
| `inputs...` | *(required)* | One or more search-mode PSRFITS files (`.sf`, `.fits`); accepts single bands, time chunks, and/or frequency sub-bands. |
| `-D, --dm FLOAT` | *(required)* | Dispersion measure in $\mathrm{pc\,cm^{-3}}$. |
| `-b, --nbin UINT` | *(required)* | Number of phase bins in the output profile. |
| `-K, --dedisperse` | off | Remove inter-channel dispersion delays by integer-sample shifting (`dspsr -K`, referenced to `OBSFREQ`). Requires `-T`. |
| `--scloffs` | off | Apply `DAT_SCL`, `DAT_OFFS`, and `ZERO_OFF` when unpacking (`dspsr -scloffs`). Always honoured (warns for `GUPPI`/`PUPPI`/`VEGAS`/`COBALT`, where `dspsr` ignores `-scloffs`). |
| `--toa MJD` | — | Burst arrival MJD at `--toa-freq`; places the burst at phase `0.5` (bin `nbin / 2`). Give exactly one of `--toa` or `-S`. |
| `--toa-freq SPEC` | `top` | Reference frequency of `--toa`: `top` (highest channel centre), `bottom` (lowest channel centre), `centre` (`OBSFREQ`), `inf`, or an explicit frequency in MHz (e.g. `2976.196289`). |
| `-S, --start SEC` | — | Window start in seconds from the start of the observation (or common start for multi-band). Give exactly one of `--toa` or `-S`. |
| `-T, --length SEC` | auto | Output archive duration in seconds, rounded up to whole samples per bin (`nsamples = ceil(T * rate / nbin) * nbin`). Required with `-K`; without `-K`, defaults to `2 × max_abs_delay × (1 + --margin)`. |
| `--margin FLOAT` | `0.1` | Fractional margin added to the auto window length when `-T` and `-K` are omitted. |
| `-O, --output PATH` | `<stem>_<MJD>.<ext>` | Output archive path. |
| `-e, --ext STR` | `ar` | File extension for the default output filename. |
| `--max-memory SIZE` | `8G` | Upper bound on the float32 fold accumulator buffer (`B`, `K`, `M`, `G`, `T`, or `0` for unlimited). |
| `-j, --threads N` | `OMP_NUM_THREADS` / all | Number of OpenMP threads for unpacking and folding. |
| `--cont` | off | *(Global option)* Treat single-band multi-file inputs as contiguous in the given order and open lazily (as `dspsr -cont`). |
| `--drop-cache` | off | *(Global option, Linux)* Advise the OS to drop consumed input pages from the page cache. |
| `-v, --verbose` / `-q, --quiet` | normal | Increase diagnostic output (window MJD, samples/bin, stitched band span) or restrict to warnings/errors. |

---

## Choosing `--toa-freq` Correctly

When extracting a multi-band cutout from a candidate detected in a single sub-band (for example by **TransientX** or **Heimdall**):

- Check which frequency the search pipeline references its candidate MJD to. For TransientX search filterbanks, the reported `mjd` is at the **top channel centre (`fch1`) of the searched sub-band** (not the sub-band centre frequency, and not the top of the full multi-band receiver).
- Pass that sub-band's `fch1` directly via `--toa-freq <MHz>` (e.g. `--toa-freq 2976.196289` for UBB Band 3). `psrio cutout` automatically shifts the TOA across the stitched bandwidth using `DM / 2.41e-4` so the burst lands cleanly at phase `0.500` in every sub-band — no manual TOA conversion is required.
- Use `--toa-freq top` when `--toa` is already referenced to the highest channel centre of the full input set, or `--toa-freq inf` for infinite-frequency MJDs.

---

## Multi-Band Stitching Behaviour

When multiple files with different `(OBSFREQ, OBSBW, NCHAN)` are supplied:

1. **Automatic grouping & sorting:** Files sharing `(OBSFREQ, OBSBW, NCHAN)` are grouped into time-contiguous streams per sub-band, then ordered along the sign of `OBSBW`. All sub-bands must share `TBIN`, `NPOL`, `POL_TYPE`, and uniform channel spacing `CHAN_BW`.
2. **Inter-band epoch alignment:** Each sub-band is aligned from its own `STT_IMJD`/`STT_SMJD`/`STT_OFFS` onto a single phase grid (`≤ 0.5 sample` integer-sample residual), even when sub-band start offsets differ by milliseconds.
3. **Automatic sweep padding:** Unlike `dspsr -T <len> -K` (which truncates output duration by the in-band dispersion sweep and can fail to write an archive when a low-frequency band's sweep exceeds `-T`), `psrio cutout` treats `-T` as the exact output archive length and reads the extra sweep span automatically from each band.
4. **Missing-band gaps:** If an intermediate sub-band is absent, `psrio cutout` preserves a uniform frequency grid by inserting zero-filled gap channels with `DAT_WTS = 0` (and warns with the gap channel count).
5. **Bounded memory:** Sub-bands are streamed one at a time in 64 MiB chunks and their read buffers are released before advancing to the next band. Peak RAM is primarily the single `NPOL × NCHAN × nbin × 4 B` accumulator (guarded by `--max-memory`).

> [!NOTE]
> `--cont` currently applies to lazy single-band multi-file streams. For multi-band inputs, omit `--cont` so `psrio cutout` can probe and group files by frequency.

---

## Downstream PSRCHIVE Workflows

`psrio cutout` archives match `dspsr` conventions (`DM / 2.41e-4`, `OBSFREQ` reference, `DAT_WTS = 1` on active channels, PSRCHIVE int16 profile quantisation, and `dspsr` `OFFS_SUB` epoching).

- **RFI zapping and inspection:**
  ```bash
  vap -c "freq bw nchan npol nbin dm dmc length mjd" burst.ar
  paz -r -e paz burst.ar
  psrstat -j FTp -c snr burst.paz
  ```
- **Per-band calibration (`psrsplit` → `pac` → `psradd -R`):**
  ```bash
  psrsplit -c 1024 burst.ar
  # apply pac per split band archive, then recombine:
  psradd -R -o burst_cal.ar burst.000*_0000.calib
  ```
- **Refining DM on a `-K` archive:**
  Include enough `-T` padding to accommodate $\pm|\Delta t(\Delta\text{DM})|$, then undo the initial DM and re-dedisperse at the updated DM:
  ```bash
  pam --DD -e dd burst.ar
  pam -d 349.52 -D -e redisp burst.dd
  ```
- **Byte-parity verification against `dspsr`:**
  `scripts/compare_dspsr_cutout.py` compares `psrio cutout` against `dspsr` (natively or via `--singularity`) on any single-band search-mode PSRFITS file.
