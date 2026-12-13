from __future__ import annotations

import csv
import hashlib
import math
import os
import tempfile
import time
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np


ACQUISITION_MODES = ("recorded", "dda", "dia")
PEAK_MODES = ("centroid", "recorded")
MS_LEVELS = (1, 2)
# m/z and intensity are always the first two peak columns. These optional
# columns follow in this order; all but signal_to_noise come from Thermo
# centroid (label) streams, and signal_to_noise is intensity / noise.
OPTIONAL_PEAK_COLUMNS = ("resolution", "noise", "baseline", "charge", "signal_to_noise")
PEAK_COLUMN_LABELS = {
    "mz": "m/z", "intensity": "intensity", "resolution": "resolution",
    "noise": "noise", "baseline": "baseline", "charge": "charge",
    "signal_to_noise": "intensity/noise",
}
METADATA_COLUMNS = (
    "source_file", "scan", "title", "acquisition", "status", "reason",
    "pepmass_mz", "pepmass_source", "charge", "retention_time_seconds",
    "monoisotopic_mz", "isolation_target_mz", "isolation_width_mz",
    "isolation_offset_mz", "polarity", "centroid_source", "peaks_written",
    "invalid_peaks_removed",
    "peak_mode", "peak_source",
    "precursor_intensity_source", "precursor_ms1_scan",
    "ms_level", "scan_header", "spectrum_type", "peak_columns", "missing_peak_arrays",
)


def finite_number(value):
    try:
        value = float(value)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError, OverflowError):
        return None


def _positive(value):
    value = finite_number(value)
    return value if value is not None and value > 0 else None


def _text(value):
    return str(value).replace("\r", " ").replace("\n", " ").replace("\t", " ")


def plan_mgf_outputs(inputs, output_dir, suffix=""):
    """Keep the usual sample folders, disambiguating equal basenames.

    ``suffix`` distinguishes exports of one sample, e.g. ``_MS1``.
    """
    paths = list(dict.fromkeys(str(Path(p).resolve()) for p in inputs))
    counts = Counter(Path(p).stem.casefold() for p in paths)
    result = {}
    for path in paths:
        stem = Path(path).stem
        if counts[stem.casefold()] > 1:
            stem += "_" + hashlib.sha256(path.encode("utf-8")).hexdigest()[:12]
        result[path] = Path(output_dir) / stem / f"{stem}{suffix}.mgf"
    return result


def _publish_new(stage, target):
    """Publish a complete file without replacing an existing output.

    A hard link cannot overwrite an output created by another converter in
    the meantime. Filesystems without hard links (exFAT, FAT32, some network
    shares) instead reserve the name with an exclusive create, then move the
    complete file over that empty placeholder.
    """
    try:
        os.link(stage, target)
        return
    except FileExistsError:
        raise
    except OSError:
        pass
    fd = os.open(target, os.O_WRONLY | os.O_CREAT | os.O_EXCL)  # FileExistsError if taken
    os.close(fd)
    try:
        os.replace(stage, target)
    except BaseException:
        Path(target).unlink(missing_ok=True)
        raise


@dataclass
class MGFExportSummary:
    output: Path
    metadata: Path
    scans_examined: int = 0
    spectra_written: int = 0
    skipped: Counter = field(default_factory=Counter)
    invalid_peaks_removed: int = 0
    isolation_target_spectra: int = 0
    ms_level: int = 2
    first_scan: int | None = None
    last_scan: int | None = None
    spectra_missing_arrays: int = 0
    spectrum_types: Counter = field(default_factory=Counter)

    def describe(self):
        reasons = ", ".join(f"{key}: {value}" for key, value in self.skipped.items()) or "none"
        scans = f"scans {self.first_scan}-{self.last_scan}; " if self.first_scan is not None else ""
        types = ", ".join(f"{key}: {value}" for key, value in sorted(self.spectrum_types.items()))
        extra = f"recorded scan types ({types}); " if types else ""
        if self.spectra_missing_arrays:
            extra += f"{self.spectra_missing_arrays} spectra lack requested peak arrays (written as NaN); "
        return (
            f"MGF MS{self.ms_level}: {scans}{self.spectra_written} spectra written; {extra}"
            f"{sum(self.skipped.values())} skipped ({reasons}); "
            f"{self.invalid_peaks_removed} invalid peaks removed; "
            f"{self.isolation_target_spectra} spectra use isolation-target m/z. "
            f"Output: {self.output}; metadata: {self.metadata}"
        )


def _range(value, name, cast):
    if value is None:
        return None
    try:
        start, end = value
        start, end = cast(start), cast(end)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"MGF {name} must be a (start, end) pair") from exc
    if cast is float and not (math.isfinite(start) and math.isfinite(end)):
        raise ValueError(f"MGF {name} must be finite")
    if start < 0 or end < start:
        raise ValueError(f"MGF {name} needs 0 <= start <= end, got {start}-{end}")
    return start, end


def _format_value(column, value):
    value = finite_number(value)
    if value is None:
        return "NaN"
    if column == "charge" and value.is_integer():
        return str(int(value))
    return f"{value:.10g}"


class MGFExporter:
    """Export an open MetaXtract reader without owning or closing it.

    ``ms_level`` selects MS2 (default) or MS1 spectra. MS1 blocks have no
    precursor (PEPMASS/CHARGE). ``columns`` adds optional per-peak columns
    after m/z and intensity (see ``OPTIONAL_PEAK_COLUMNS``); a value missing
    from a scan is written as ``NaN``. ``scan_range`` and ``rt_range``
    (minutes) are inclusive and may be combined. ``title_scan_header`` adds
    the Thermo scan header (filter string) to each TITLE.

    ``recorded`` preserves usable recorded precursor information without guessing
    acquisition type. ``dia`` exports window spectra using isolation-target m/z,
    omitting precursor charge/intensity. This performs no DIA deconvolution.
    ``on_progress(examined, total, written)`` runs on the calling thread.
    """

    def __init__(self, acquisition="recorded", overwrite=False, peak_mode="centroid", *,
                 ms_level=2, columns=(), scan_range=None, rt_range=None, title_scan_header=True):
        if acquisition not in ACQUISITION_MODES:
            raise ValueError(f"MGF acquisition must be one of {ACQUISITION_MODES}")
        if peak_mode not in PEAK_MODES:
            raise ValueError(f"MGF peak mode must be one of {PEAK_MODES}")
        try:
            ms_level = int(ms_level)
        except (TypeError, ValueError):
            ms_level = None
        if ms_level not in MS_LEVELS:
            raise ValueError(f"MGF MS level must be one of {MS_LEVELS}")
        columns = tuple(dict.fromkeys(c for c in (columns or ()) if c not in ("mz", "intensity")))
        unknown = [c for c in columns if c not in OPTIONAL_PEAK_COLUMNS]
        if unknown:
            raise ValueError(f"Unknown MGF peak columns {unknown}; choose from {OPTIONAL_PEAK_COLUMNS}")
        self.acquisition = acquisition
        self.overwrite = bool(overwrite)
        self.peak_mode = peak_mode
        self.ms_level = ms_level
        # Keep the documented column order whatever order the caller used.
        self.columns = tuple(c for c in OPTIONAL_PEAK_COLUMNS if c in columns)
        self.scan_range = _range(scan_range, "scan range", int)
        self.rt_range = _range(rt_range, "RT range (minutes)", float)
        self.title_scan_header = bool(title_scan_header)
        arrays = {c for c in self.columns if c != "signal_to_noise"}
        if "signal_to_noise" in self.columns:
            arrays.add("noise")
        self._reader_arrays = tuple(c for c in OPTIONAL_PEAK_COLUMNS if c in arrays)

    @property
    def peak_columns(self):
        return ("mz", "intensity") + self.columns

    def describe_settings(self):
        parts = [f"MS{self.ms_level}", f"peaks: {self.peak_mode}",
                 "columns: " + " ".join(PEAK_COLUMN_LABELS[c] for c in self.peak_columns)]
        if self.ms_level == 2:
            parts.insert(1, f"precursor policy: {self.acquisition}")
        if self.scan_range:
            parts.append(f"scans {self.scan_range[0]}-{self.scan_range[1]}")
        if self.rt_range:
            parts.append(f"RT {self.rt_range[0]:g}-{self.rt_range[1]:g} min")
        if not (self.scan_range or self.rt_range):
            parts.append("all scans")
        return "; ".join(parts)

    def _scan_bounds(self, reader):
        """Inclusive scans to examine, narrowed by scan and RT ranges."""
        first = int(reader.FirstSpectrumNumber)
        last = int(reader.LastSpectrumNumber)
        if self.scan_range:
            if self.scan_range[0] > last or self.scan_range[1] < first:
                raise ValueError(f"Scan range {self.scan_range[0]}-{self.scan_range[1]} is outside "
                                 f"the file's scans {first}-{last}")
            first, last = max(first, self.scan_range[0]), min(last, self.scan_range[1])
        rt_of = getattr(reader, "GetMGFRetentionTime", None)
        if self.rt_range and callable(rt_of) and first <= last:
            # Retention time increases with scan number, so bisect for the
            # bounds instead of reading every scan outside the range.
            def rt(scan):
                value = finite_number(rt_of(scan))
                return -math.inf if value is None else value

            low_rt, high_rt = self.rt_range
            lo, hi = first, last + 1
            while lo < hi:
                mid = (lo + hi) // 2
                lo, hi = (mid + 1, hi) if rt(mid) < low_rt else (lo, mid)
            start = lo
            lo, hi = start, last + 1
            while lo < hi:
                mid = (lo + hi) // 2
                lo, hi = (mid + 1, hi) if rt(mid) <= high_rt else (lo, mid)
            first, last = start, lo - 1
        return first, last

    def export(self, raw_parser, output_path, *, on_progress=None, should_stop=None):
        output = Path(output_path)
        metadata = output.with_suffix(".mgf.metadata.tsv")
        summary = MGFExportSummary(output, metadata, ms_level=self.ms_level)
        output.parent.mkdir(parents=True, exist_ok=True)
        for target in (output, metadata):
            if target.exists() and (not self.overwrite or not target.is_file()):
                raise FileExistsError(f"MGF output already exists: {target}")

        first, last = self._scan_bounds(raw_parser)
        summary.first_scan, summary.last_scan = first, last
        total = max(0, last - first + 1)
        source = str(Path(raw_parser.filename).resolve())
        last_update = 0.0

        def check_stop():
            if should_stop is not None and should_stop():
                raise InterruptedError("MGF conversion cancelled")

        with tempfile.TemporaryDirectory(prefix=".mgf-", dir=output.parent) as temporary:
            staged = [Path(temporary) / "spectra.mgf", Path(temporary) / "metadata.tsv"]
            with staged[0].open("w", encoding="ascii", errors="backslashreplace", newline="\n") as mgf, staged[1].open("w", encoding="utf-8", newline="") as table:
                mgf.write(f"# MetaXtract MS{self.ms_level} export; see companion .mgf.metadata.tsv\n")
                if self.ms_level == 2:
                    mgf.write("# Isolation-target PEPMASS values do not identify individual precursors.\n")
                mgf.write("# Settings: " + self.describe_settings() + "\n")
                if self.columns:
                    mgf.write("# Peak columns: " + " ".join(PEAK_COLUMN_LABELS[c] for c in self.peak_columns)
                              + " (NaN = unavailable for that peak)\n")
                writer = csv.DictWriter(table, METADATA_COLUMNS, delimiter="\t")
                writer.writeheader()
                if on_progress:
                    on_progress(0, total, 0)
                for scan in range(first, last + 1):
                    check_stop()
                    row = None
                    try:
                        row = self._spectrum(raw_parser, scan, source, summary, mgf)
                    except Exception as exc:
                        # Disk/write failures must fail the file, not silently skip scans.
                        if isinstance(exc, (OSError, InterruptedError)):
                            raise
                        summary.skipped["read_error"] += 1
                        row = {"source_file": source, "scan": scan, "status": "skipped",
                               "reason": f"read_error: {_text(exc)}", "acquisition": self._acquisition_label(),
                               "ms_level": self.ms_level}
                    if row is not None:
                        writer.writerow(row)
                    summary.scans_examined += 1
                    now = time.monotonic()
                    if on_progress and now - last_update >= 0.1:
                        on_progress(summary.scans_examined, total, summary.spectra_written)
                        last_update = now
                check_stop()
            if not summary.spectra_written:
                hint = ""
                if summary.skipped.get("read_error") and self.peak_mode == "centroid":
                    hint = " Profile scans without centroid data cannot be centroided; choose recorded peaks."
                raise ValueError(f"No exportable MS{self.ms_level} spectra.{hint} {summary.describe()}")
            check_stop()
            self._publish(staged, [output, metadata], Path(temporary))
        if on_progress:
            on_progress(total, total, summary.spectra_written)
        return summary

    def preflight(self, reader, *, max_scans=20000, max_spectra=3):
        """Dry-run these settings on an open reader without writing anything.

        Returns a list of human-readable problems; empty means the export
        should work. Checks that the scan/RT range fits the file and that the
        first spectra of this MS level in the range can be read with the
        chosen peak mode. Ranges longer than ``max_scans`` with no spectrum
        of this level among their first scans are not reported.
        """
        try:
            first, last = self._scan_bounds(reader)
        except ValueError as exc:
            return [str(exc)]
        if first > last:
            return [f"RT range {self.rt_range[0]:g}-{self.rt_range[1]:g} min contains no scans of this file"]
        readable, errors, examined = 0, [], 0
        for scan in range(first, last + 1):
            if examined >= max_scans or readable >= max_spectra or len(errors) >= max_spectra:
                break
            examined += 1
            try:
                spectrum = self._read(reader, scan)
            except Exception as exc:
                errors.append(f"scan {scan}: {_text(exc)}")
                continue
            if spectrum is None:
                continue
            rt = finite_number(spectrum.get("retention_time_minutes"))
            if self.rt_range and (rt is None or not self.rt_range[0] <= rt <= self.rt_range[1]):
                continue
            readable += 1
        if readable:
            return []
        if errors:
            hint = (" Choose recorded peaks: profile scans without centroid data cannot be centroided."
                    if self.peak_mode == "centroid" else "")
            return [f"MS{self.ms_level} spectra cannot be read with {self.peak_mode} peaks "
                    f"({errors[0]}).{hint}"]
        if examined >= last - first + 1:
            where = "the selected range" if (self.scan_range or self.rt_range) else "this file"
            return [f"No MS{self.ms_level} scans in {where} (scans {first}-{last})"]
        return []

    def _acquisition_label(self):
        return self.acquisition if self.ms_level == 2 else ""

    def _read(self, reader, scan):
        kwargs = {}
        if self.peak_mode != "centroid":
            kwargs["peak_mode"] = self.peak_mode
        if self.ms_level != 2:
            kwargs["ms_level"] = self.ms_level
        if self._reader_arrays:
            kwargs["peak_arrays"] = self._reader_arrays
        read_scan = getattr(reader, "GetMGFScanData", None)
        if not callable(read_scan):
            order = reader.GetMSOrder(scan)
            if order is None or int(order) < 1:
                raise ValueError("Missing MS order")
            if int(order) != self.ms_level:
                return None
            read_scan = reader.GetMGFSpectrumFromScanNumber
        return read_scan(scan, **kwargs)

    def _spectrum(self, reader, scan, source, summary, mgf):
        spectrum = self._read(reader, scan)
        if spectrum is None:  # Another MS level: the reader checks MS order once.
            return None
        rt_minutes = finite_number(spectrum.get("retention_time_minutes"))
        if self.rt_range and (rt_minutes is None or not self.rt_range[0] <= rt_minutes <= self.rt_range[1]):
            return None
        rt = finite_number(rt_minutes * 60) if rt_minutes is not None and rt_minutes >= 0 else None
        header = _text(spectrum.get("scan_header") or "").strip()
        title = f"File: {_text(Path(source).name)}; scan={scan}"
        if self.title_scan_header and header:
            title += f"; header={header}"
        title = title.encode("ascii", errors="backslashreplace").decode("ascii")
        spectrum_type = spectrum.get("spectrum_type", "")
        row = dict(source_file=source, scan=scan, acquisition=self._acquisition_label(),
                   status="exported", reason="", retention_time_seconds=rt,
                   polarity=spectrum.get("polarity", ""),
                   centroid_source=spectrum.get("centroid_source", ""),
                   peak_mode=self.peak_mode,
                   peak_source=spectrum.get("peak_source", spectrum.get("centroid_source", "")),
                   ms_level=self.ms_level, scan_header=header, spectrum_type=spectrum_type,
                   peak_columns=" ".join(self.peak_columns))
        lines = ["BEGIN IONS"]
        if self.ms_level == 2:
            lines = self._precursor(reader, scan, spectrum, summary, row, title)
            if lines is None:
                return row
        else:
            row["title"] = title
            lines += [f"TITLE={title}", f"SCANS={scan}"]
        masses, intensities = spectrum["masses"], spectrum["intensities"]
        if len(masses) != len(intensities):
            raise ValueError("Peak m/z and intensity arrays differ in length")
        arrays = spectrum.get("peak_arrays") or {}
        missing = [name for name in self._reader_arrays if name not in arrays]
        row["missing_peak_arrays"] = " ".join(missing)
        original_count = len(masses)
        masses, intensities, extra = self._prepare_peaks(masses, intensities, arrays)
        removed = original_count - len(masses)
        row.update(peaks_written=len(masses), invalid_peaks_removed=removed)
        summary.invalid_peaks_removed += removed
        if not len(masses):
            row.update(status="skipped", reason="empty_spectrum")
            summary.skipped[row["reason"]] += 1
            return row
        if rt is not None:
            lines.append(f"RTINSECONDS={rt:.8f}")
        if self.columns:
            summary.spectra_missing_arrays += bool([c for c in self.columns if c in missing
                                                    or (c == "signal_to_noise" and "noise" in missing)])
            columns = [extra.get(c) if c != "signal_to_noise" else None for c in self.columns]
            if "signal_to_noise" in self.columns:
                noise = extra.get("noise")
                if noise is not None:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        ratio = np.where(noise > 0, np.asarray(intensities) / noise, np.nan)
                    columns[self.columns.index("signal_to_noise")] = ratio
            for index, (mass, intensity) in enumerate(zip(masses, intensities)):
                text = " ".join(_format_value(name, None if array is None else array[index])
                                for name, array in zip(self.columns, columns))
                lines.append(f"{mass:.12g} {intensity:.10g} {text}")
        else:
            lines.extend(f"{mass:.12g} {intensity:.10g}" for mass, intensity in zip(masses, intensities))
        lines.extend(["END IONS", "", ""])
        # The complete block was built before anything is written.
        mgf.write("\n".join(lines))
        summary.spectra_written += 1
        summary.spectrum_types[spectrum_type or "unknown"] += 1
        summary.isolation_target_spectra += row.get("pepmass_source") == "isolation_target"
        return row

    def _precursor(self, reader, scan, spectrum, summary, row, title):
        """MS2 header lines, or None after recording why the scan is skipped."""
        mono = _positive(spectrum.get("monoisotopic_mz"))
        target = _positive(spectrum.get("isolation_target_mz"))
        pepmass = target if self.acquisition == "dia" else (mono or target)
        pepmass_source = "isolation_target" if self.acquisition == "dia" or not mono else "monoisotopic"
        charge = finite_number(spectrum.get("charge"))
        # The adapter returns None for missing trailer charge. Signed values
        # here include valid -1 for a negative, singly charged ion.
        charge = int(charge) if charge is not None and charge != 0 and charge.is_integer() else None
        if self.acquisition == "dia":
            charge = None
        if pepmass_source == "isolation_target":
            title += "; precursor=isolation_target"
        row.update(title=title, pepmass_mz=pepmass, pepmass_source=pepmass_source, charge=charge,
                   monoisotopic_mz=mono, isolation_target_mz=target,
                   isolation_width_mz=finite_number(spectrum.get("isolation_width_mz")),
                   isolation_offset_mz=finite_number(spectrum.get("isolation_offset_mz")))
        if pepmass is None:
            row.update(status="skipped", reason="missing_precursor")
            summary.skipped[row["reason"]] += 1
            return None
        lines = ["BEGIN IONS", f"TITLE={title}", f"SCANS={scan}", f"PEPMASS={pepmass:.10f}"]
        intensity = _positive(spectrum.get("precursor_intensity"))
        intensity_source = "recorded" if intensity is not None else "missing"
        parent_scan = None
        derive_intensity = getattr(reader, "GetMGFPrecursorIntensityFromScanNumber", None)
        if self.acquisition == "dda" and intensity is None and target is not None and callable(derive_intensity):
            try:
                value, parent_scan, intensity_source = derive_intensity(
                    scan, target, spectrum.get("isolation_width_mz"), spectrum.get("master_scan"))
                intensity = _positive(value)
            except Exception:
                # Optional precursor information must not discard valid MS2 peaks.
                intensity_source = "unavailable"
        row["precursor_intensity_source"] = "omitted_dia" if self.acquisition == "dia" else intensity_source
        row["precursor_ms1_scan"] = parent_scan
        if intensity is not None and self.acquisition != "dia":
            lines[-1] += f" {intensity:.10g}"
        if charge is not None:
            lines.append(f"CHARGE={abs(charge)}{'+' if charge > 0 else '-'}")
        return lines

    def _prepare_peaks(self, masses, intensities, arrays=None):
        def numeric(values):
            try:
                return np.asarray(values, dtype=np.float64)
            except (TypeError, ValueError):
                return np.asarray([finite_number(v) for v in values], dtype=np.float64)

        masses, intensities = numeric(masses), numeric(intensities)
        if masses.ndim != 1 or intensities.ndim != 1:
            raise ValueError("Peak arrays must be one-dimensional")
        extra = {}
        for name, values in (arrays or {}).items():
            values = numeric(values)
            if values.shape == masses.shape:
                extra[name] = values
        valid = np.isfinite(masses) & np.isfinite(intensities) & (masses > 0)
        valid &= intensities >= 0 if self.peak_mode == "recorded" else intensities > 0
        if not np.all(valid):
            masses, intensities = masses[valid], intensities[valid]
            extra = {name: values[valid] for name, values in extra.items()}
        # Vendor arrays are normally sorted; avoid Python tuple allocation and
        # sorting every spectrum when no ordering change is needed.
        if np.any(masses[1:] < masses[:-1]):
            order = np.argsort(masses, kind="stable")
            masses, intensities = masses[order], intensities[order]
            extra = {name: values[order] for name, values in extra.items()}
        if arrays is None:
            return masses.tolist(), intensities.tolist()
        return masses.tolist(), intensities.tolist(), extra

    def _publish(self, staged, targets, temporary):
        """Publish each complete file, restoring old outputs on ordinary errors."""
        installed, backups = [], {}
        try:
            for index, (stage, target) in enumerate(zip(staged, targets)):
                if self.overwrite:
                    if target.exists():
                        backup = temporary / f"backup-{index}"
                        os.replace(target, backup)
                        backups[target] = backup
                    os.replace(stage, target)
                else:
                    _publish_new(stage, target)
                installed.append(target)
        except BaseException:
            for target in installed:
                target.unlink(missing_ok=True)
            for target, backup in backups.items():
                os.replace(backup, target)
            raise
