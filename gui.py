from __future__ import annotations

import csv
import json
import math
import os
import re
import signal
import sys
import threading
from datetime import datetime
from pathlib import Path
import traceback
from PySide6.QtCore import QEvent, QObject, Signal, Slot, QThread, Qt, QTimer
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QApplication,
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QGroupBox,
    QHeaderView,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QProgressBar,
    QRadioButton,
    QScrollArea,
    QSizePolicy,
    QSpacerItem,
    QSpinBox,
    QTextEdit,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
    QListWidget,
    QListWidgetItem
)

from raw_parser import MetaXtract
from mgf_exporter import MGFExporter, OPTIONAL_PEAK_COLUMNS, PEAK_COLUMN_LABELS, plan_mgf_outputs
from version import VERSION
from plotly_visualizer import (
    PlotlyMS1Visualizer,
    PlotlyMS2Visualizer,
    write_comparison_html,
    write_comparison_html_multi,
    write_comparison_html_with_boxplots,
)

from anndata_export import export_ms2_to_h5ad
from runtime_metrics import (
    FileUsageMonitor,
    append_runtime_usage_tsv,
    format_bytes,
    format_file_usage,
)
from sdrf_columns import column_group
from sdrf_export import (
    available_sdrf_columns,
    enrich_sdrf_rows_for_file,
    normalize_acquisition_method,
    normalize_instrument,
    raw_instrument_name,
    validate_sdrf_metadata,
    write_sdrf,
)

class MS1Visualizer:
    def __init__(self, single_file_name: str, output_dir: str):
        self.single_file_name = single_file_name
        self.output_dir = Path(output_dir)
        self.ms1_scans = []
        self.ms1_data = {
            "Scan Start Time (min)": [],
            "Elapsed Scan Time (sec)": [],
            "Total Ion Current": [],
            "Total Number of Peaks": [],
            "Base Peak Intensity": [],
            "Base Peak m/z": [],
            "Ion Injection Time (ms)": [],
        }

    def generate_pdf_report(self, output_pdf_report: str):
        pass


class MS2Visualizer:
    def __init__(self, single_file_name: str, output_dir: str):
        self.single_file_name = single_file_name
        self.output_dir = Path(output_dir)
        self.ms2_scans = []
        self.ms2_data = {
            "Scan Start Time (min)": [],
            "Elapsed Scan Time (sec)": [],
            "Total Ion Current": [],
            "Total Number of Peaks": [],
            "Selected Ion Intensity": [],
            "Charge State": [],
            "Ion Injection Time (ms)": [],
        }

    def generate_pdf_report(self, output_pdf_report: str):
        pass



_NUM_RE = re.compile(r"[-+]?\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?")

def _tsv_safe(v):
    if v is None:
        return ""
    if isinstance(v, (dict, list, tuple)):
        return json.dumps(v, ensure_ascii=False)
    s = str(v)
    return s.replace("\r\n", " ").replace("\n", " ").replace("\r", " ")

def write_info_tsv(raw_parser, out_tsv_path: str, should_stop=None):
    raw_parser.CountMS2(should_stop=should_stop)

    instrument_details = raw_parser.GetInstrumentDetails() or {}
    sample_information = raw_parser.GetSampleInformation() or {}

    rows = []

    rows += [
        ("File", "RAW File Name", raw_parser.GetRAWFileName()),
        ("File", "User ID", raw_parser.GetUserID()),
        ("File", "File Creation Date", raw_parser.GetFileCreationDate()),
        ("Instrument", "Instrument Name", raw_parser.GetInstrumentName()),
        ("Counts", "Number of MS2 Scans (centroid)", raw_parser.NumMS2Centroid),
        ("Counts", "Number of MS2 Scans (profile)", raw_parser.NumMS2Profile),
        ("Counts", "Number of MS1 Scans", raw_parser.NumMS1),
        ("Counts", "Total Number of Scans", raw_parser.NumSpectra),
        ("Run", "Start Time", raw_parser.StartTime),
        ("Run", "End Time", raw_parser.EndTime),
        ("Run", "Lowest Mass", raw_parser.LowMass),
        ("Run", "Highest Mass", raw_parser.HighMass),
        ("Run", "Mass Resolution", raw_parser.MassResolution),
        ("Run", "Highest Integrated Intensity", raw_parser.GetMaxIntegratedIntensity()),
        ("Run", "Highest Base Peak", raw_parser.GetHighestBasePeakOfRawFile()),
    ]

    for k, v in instrument_details.items():
        rows.append(("Instrument Details", k, v))

    for k, v in sample_information.items():
        rows.append(("Sample", k, v))

    with open(out_tsv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Section", "Key", "Value"])
        for sec, key, val in rows:
            w.writerow([_tsv_safe(sec), _tsv_safe(key), _tsv_safe(val)])


def to_float(x):

    if x is None:
        return None
    if isinstance(x, (int, float)):
        return float(x)
    s = str(x).strip()
    if not s:
        return None
    s = s.replace("\u00a0", " ").strip()
    m = _NUM_RE.search(s)
    if not m:
        return None
    token = m.group(0).replace(",", ".")
    try:
        return float(token)
    except Exception:
        return None

def to_int(x):

    v = to_float(x)
    return int(v) if v is not None else None

def safe_call(fn, default=None):

    try:
        return fn()
    except Exception:
        return default

def td_get(trailer_data, key):

    if not trailer_data:
        return None
    #print(trailer_data)
    return trailer_data.get(key, None)


COLUMN_SOURCE_ALIASES = {
    "Scan Start Time (min)": ("Retention Time (min)", "Retention Time (s)"),
    "Base Peak m/z": ("Base Peak Mass",),
    "Selected Ion Intensity": ("Precursor Intensity",),
    "Scan Window m/z Range": ("Mass Ranges",),
    "Filter String": ("Scan Description",),
    "Dissociation Method": ("Activation Type",),
    "Sampling Frequency": ("Frequency",),
    "Experimental Precursor Monoisotopic m/z": ("Monoisotopic M/Z",),
    "Isolation Window Width (m/z)": ("MS2 Isolation Width",),
    "Normalized Collision Energy (%)": ("HCD Energy",),
    "Collision Energy (eV)": ("HCD Energy eV",),
    "FAIMS Compensation Voltage": ("FAIMS CV",),
    "thermo_Number of Channels": ("Number of Channels",),
    "thermo_AGC": ("AGC",),
    "thermo_Micro Scan Count": ("Micro Scan Count",),
    "thermo_Elapsed Scan Time (sec)": ("Elapsed Scan Time (sec)",),
    "thermo_Average Scan by Inst": ("Average Scan by Inst",),
    "thermo_Orbitrap Resolution": ("Orbitrap Resolution",),
    "thermo_API Process Delay": ("API Process Delay",),
    "thermo_Dependency Type": ("Dependency Type",),
    "thermo_Multi Inject Info": ("Multi Inject Info",),
    "thermo_Master Scan Number": ("Master Scan Number",),
    "thermo_Access ID": ("Access ID",),
    "thermo_Conversion Parameter I": ("Conversion Parameter I",),
    "thermo_Conversion Parameter A": ("Conversion Parameter A",),
    "thermo_Conversion Parameter B": ("Conversion Parameter B",),
    "thermo_Conversion Parameter C": ("Conversion Parameter C",),
    "thermo_Conversion Parameter D": ("Conversion Parameter D",),
    "thermo_Conversion Parameter E": ("Conversion Parameter E",),
    "thermo_Temperature Comp. (ppm)": ("Temperature Comp. (ppm)",),
    "thermo_RF Comp. (ppm)": ("RF Comp. (ppm)",),
    "thermo_Space Charge Comp. (ppm)": ("Space Charge Comp. (ppm)",),
    "thermo_Resolution Comp. (ppm)": ("Resolution Comp. (ppm)",),
    "thermo_Number of LM Found": ("Number of LM Found",),
    "thermo_LM Correction (ppm)": ("LM Correction (ppm)",),
    "thermo_RawOvFtT": ("RawOvFtT",),
    "thermo_Injection t0": ("Injection t0",),
    "thermo_Reagent Ion Injection Time (ms)": ("Reagent Ion Injection Time (ms)",),
    "thermo_FAIMS Voltage On": ("FAIMS Voltage On",),
    "thermo_Multiple Injection": ("Multiple Injection",),
}


def trailer_value(trailer_data, output_label: str):
    if not trailer_data:
        return None
    for key in (output_label, *COLUMN_SOURCE_ALIASES.get(output_label, ())):
        value = trailer_data.get(key, None)
        if value not in (None, ""):
            return value
    return None


def selected_ion_intensity_value(raw_parser, scan_number: int, trailer_data) -> tuple[object, str]:
    value = trailer_value(trailer_data, "Selected Ion Intensity")
    numeric_value = to_float(value)
    if numeric_value is not None and math.isfinite(numeric_value):
        return value, "trailer"

    value = safe_call(lambda: raw_parser.GetPrecursorIntensityFromScanNumber(scan_number))
    numeric_value = to_float(value)
    if numeric_value is not None and math.isfinite(numeric_value):
        return value, "computed"
    return "N/A", "missing"


class LogWindow(QDialog):

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("MetaXtract Log")
        self.setMinimumSize(820, 520)
        lay = QVBoxLayout(self)
        self.text = QTextEdit(self)
        self.text.setReadOnly(True)
        lay.addWidget(self.text)

    @Slot(str)
    def append_log(self, msg: str):
        self.text.append(str(msg))


class _ExtractionWorker(QObject):
    progress = Signal(int)
    progress_text = Signal(str)
    log = Signal(str)
    finished = Signal()
    failed = Signal(str)

    def __init__(
        self,
        selected_files: list[str],
        output_dir_raw: str,
        selected_options: list[str],
        selected_header_options_ms2: list[str],
        selected_header_options_ms1: list[str],
        plotly_enabled: bool,
        export_fmt: str | None,
        multi_cmp: bool,
        cmp_files: list[str] | None,
        sdrf_payload: dict | None = None,
        hdf5_export: bool = False,
        ms2_peaklist_export: bool = False,
        ms1_peaklist_export: bool = False,
        ms2_technical_details_export: bool = False,
        ms1_technical_details_export: bool = False,
        mgf_settings: list[dict] | None = None,
        
    ):
        super().__init__()
        self.selected_files = selected_files
        self.output_dir_raw = output_dir_raw
        self.selected_options = selected_options
        self.selected_header_options_ms2 = selected_header_options_ms2
        self.selected_header_options_ms1 = selected_header_options_ms1
        self.plotly_enabled = plotly_enabled
        self.export_fmt = export_fmt
        self.multi_cmp = bool(multi_cmp)
        self.hdf5_export = bool(hdf5_export)
        self.ms2_peaklist_export = bool(ms2_peaklist_export)
        self.ms1_peaklist_export = bool(ms1_peaklist_export)
        self.ms2_technical_details_export = bool(ms2_technical_details_export)
        self.ms1_technical_details_export = bool(ms1_technical_details_export)
        self.cmp_files = (cmp_files or [])
        self.sdrf_payload = sdrf_payload or {}
        # One exporter per requested MS level; MS1 files get an "_MS1" suffix.
        self.mgf_exporters = [mgf_exporter_from_settings(settings) for settings in (mgf_settings or [])]
        # Files without scans of an exporter's MS level are skipped, not failed.
        self.mgf_skip = {
            int(settings["ms_level"]): {str(Path(p).resolve()) for p in settings.get("skip_files") or ()}
            for settings in (mgf_settings or [])
        }
        self.convert_mgf = bool(self.mgf_exporters)
        self._stop_event = threading.Event()
        self._current_raw_parser = None
        self._file_usage_monitor: FileUsageMonitor | None = None
        self._file_usage_path: str | None = None
        self._runtime_log_path: Path | None = None

    @Slot()
    def stop(self):
        self._stop_event.set()

    def should_stop(self) -> bool:
        return self._stop_event.is_set() or QThread.currentThread().isInterruptionRequested()

    def _close_current_raw_file(self) -> None:
        raw_parser = self._current_raw_parser
        self._current_raw_parser = None
        if raw_parser is not None:
            safe_call(lambda: raw_parser.CloseRAWFile(), None)

    def _start_file_usage(self, selected_file: str) -> None:
        self._file_usage_path = selected_file
        self._file_usage_monitor = FileUsageMonitor().start()
        self.log.emit(
            f"[METRICS] Started: {selected_file} | "
            f"Memory RSS: {format_bytes(self._file_usage_monitor.start_rss_bytes)}"
        )

    def _finish_file_usage(self, status: str) -> None:
        monitor = self._file_usage_monitor
        selected_file = self._file_usage_path
        self._file_usage_monitor = None
        self._file_usage_path = None
        if monitor is None or selected_file is None:
            return
        usage = monitor.stop()
        self.log.emit(f"[METRICS] {status}: {selected_file} | {format_file_usage(usage)}")
        if self._runtime_log_path is not None:
            try:
                append_runtime_usage_tsv(self._runtime_log_path, selected_file, status, usage)
            except Exception as e:
                self.log.emit(f"[METRICS][WARN] Could not write runtime TSV: {e}")

    def _remove_empty_lines(self, input_file: str) -> None:
        try:
            with open(input_file, "r", encoding="utf-8", errors="replace") as f:
                lines = f.readlines()
            with open(input_file, "w", encoding="utf-8", errors="replace") as f:
                for line in lines:
                    if line.strip():
                        f.write(line)
        except Exception:
            return

    def _write_plotly(self, ms1_vis: PlotlyMS1Visualizer | None, ms2_vis: PlotlyMS2Visualizer | None) -> None:

        if not self.plotly_enabled:
            return
        try:
            if ms1_vis is not None:
                idx = ms1_vis.write_html_report()
                self.log.emit(f"[VIS] MS1 report: {idx}")
                if self.export_fmt:
                    outs = ms1_vis.export_images(self.export_fmt)
                    self.log.emit(f"[VIS] MS1 exported {len(outs)} images as {self.export_fmt}")
            if ms2_vis is not None:
                idx = ms2_vis.write_html_report()
                self.log.emit(f"[VIS] MS2 report: {idx}")
                if self.export_fmt:
                    outs = ms2_vis.export_images(self.export_fmt)
                    self.log.emit(f"[VIS] MS2 exported {len(outs)} images as {self.export_fmt}")
        except Exception as e:
            self.log.emit(f"[VIS][WARN] {e}")

    def _extract_ms2_scan_header(
        self,
        raw_parser,
        out_dir: Path,
        selected_options: list[str],
        base: str,
        plotly_vis: PlotlyMS2Visualizer | None,
    ):
        ts = datetime.now().strftime("%Y%m%d_%H%M%S")
        csv_path = out_dir / f"{base}_scan_header_ms2_{ts}.csv"

        with open(csv_path, "w", newline="", encoding="utf-8", errors="replace") as f:
            w = csv.writer(f)
            w.writerow(["Scan Number", "RAW File"] + selected_options)

            num_scans = int(getattr(raw_parser, "NumSpectra", 0) or 0)
            last_ui = 0

            for scan_number in range(1, num_scans + 1):
                if self.should_stop():
                    break

                ms_order = safe_call(lambda: int(raw_parser.GetMSOrder(scan_number)), 0)
                if ms_order != 2:
                    continue
                #if not safe_call(lambda: raw_parser.CheckMS2Centroid(scan_number), False):
                #    continue

                trailer_data = safe_call(lambda: raw_parser.GetTrailerExtraInformaionEdited(scan_number), {}) or {}

                def opt_value(opt: str):
                    v = trailer_value(trailer_data, opt)
                    if v is not None:
                        return v

                    if opt in ("Scan Start Time (min)", "Retention Time (min)", "Retention Time (s)"):
                        v = safe_call(lambda: raw_parser.GetRetentionTimeFromScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    if opt == "Total Ion Current":
                        v = safe_call(lambda: raw_parser.GetTICForScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    if opt == "Total Number of Peaks":
                        v = safe_call(lambda: raw_parser.GetNumPeaksForScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    if opt in ("Base Peak m/z", "Base Peak Mass"):
                        bp = safe_call(lambda: raw_parser.GetBasePeakForScanNumber(scan_number), (None, None))
                        return bp[0] if isinstance(bp, (list, tuple)) and len(bp) >= 2 and bp[0] not in (None, "") else "N/A"

                    if opt == "Base Peak Intensity":
                        bp = safe_call(lambda: raw_parser.GetBasePeakForScanNumber(scan_number), (None, None))
                        return bp[1] if isinstance(bp, (list, tuple)) and len(bp) >= 2 and bp[1] not in (None, "") else "N/A"

                    if opt in ("Selected Ion Intensity", "Precursor Intensity"):
                        v, _source = selected_ion_intensity_value(raw_parser, scan_number, trailer_data)
                        return v if v not in (None, "") else "N/A"

                    if opt in ("Scan Window m/z Range", "Mass Ranges"):
                        n = safe_call(lambda: raw_parser.GetNumberOfMassRangesFromScanNumber(scan_number), 0) or 0
                        ranges = []
                        for i in range(n):
                            lo, hi = safe_call(lambda i=i: raw_parser.GetMassRangeFromScanNumber(scan_number, i), (None, None))
                            if lo is None or hi is None:
                                continue
                            ranges.append(f"{lo}-{hi}")
                        return "; ".join(ranges) if ranges else "N/A"

                    if opt in ("Filter String", "Scan Description"):
                        v = safe_call(lambda: raw_parser.GetScanEventStringForScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    if opt == "Scan Mode":
                        v = safe_call(lambda: raw_parser.GetScanModeFromScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    if opt == "Detector Type":
                        return safe_call(lambda: raw_parser.GetDetectorTypeFromScanNumber(scan_number), "N/A")
                    if opt == "Mass Analyzer Type":
                        return safe_call(lambda: raw_parser.GetMassAnalyzerTypeFromScanNumber(scan_number), "N/A")
                    if opt in ("Dissociation Method", "Activation Type"):
                        return safe_call(lambda: raw_parser.GetActivationTypeForScanNumber(scan_number), "N/A")
                    if opt == "Collision Energy":
                        return safe_call(lambda: raw_parser.GetCollisionEnergyForScanNumber(scan_number), "N/A")
                    if opt in ("Sampling Frequency", "Frequency"):
                        return safe_call(lambda: raw_parser.GetFrequencyForScanNumber(scan_number), "N/A")
                    if opt in ("thermo_Number of Channels", "Number of Channels"):
                        return safe_call(lambda: raw_parser.GetNumChannelsForScanNumber(scan_number), "N/A")

                    return "N/A"

                w.writerow([scan_number, base] + [opt_value(o) for o in selected_options])

                if plotly_vis is not None:
                    #rt = to_float(td_get(trailer_data, "Retention Time (s)"))
                    rt = to_float(safe_call(lambda: raw_parser.GetRetentionTimeFromScanNumber(scan_number)))
                    est = to_float(td_get(trailer_data, "Elapsed Scan Time (sec)"))
                    #tic = to_float(td_get(trailer_data, "Total Ion Current"))
                    tic = to_float(safe_call(lambda: raw_parser.GetTICForScanNumber(scan_number)))
                    #tnp = to_int(td_get(trailer_data, "Total Number of Peaks"))
                    #prec_i = to_float(td_get(trailer_data, "Precursor Intensity"))
                    tnp = to_int(safe_call(lambda: raw_parser.GetNumPeaksForScanNumber(scan_number)))
                    cs = to_int(td_get(trailer_data, "Charge State"))
                    iit = to_float(td_get(trailer_data, "Ion Injection Time (ms)"))
                    prec_i_raw, prec_i_source = selected_ion_intensity_value(raw_parser, scan_number, trailer_data)
                    prec_i = to_float(prec_i_raw)
                    
                    if rt is None:
                        rt = to_float(safe_call(lambda: raw_parser.GetRetentionTimeFromScanNumber(scan_number)))
                    if est is None:
                        est = to_float(safe_call(lambda: raw_parser.GetElaspedScanTimeFromScanNumber(scan_number)))
                    if tic is None:
                        tic = to_float(safe_call(lambda: raw_parser.GetTICForScanNumber(scan_number)))
                    if tnp is None:
                        tnp = to_int(safe_call(lambda: raw_parser.GetNumPeaksForScanNumber(scan_number)))
                    if prec_i is None:
                        prec_i_raw, prec_i_source = selected_ion_intensity_value(raw_parser, scan_number, trailer_data)
                        prec_i = to_float(prec_i_raw)
                    if cs is None:
                        cs = to_int(safe_call(lambda: raw_parser.GetMS2ChargeFromScanNumber(scan_number)))
                    if iit is None:
                        iit = to_float(safe_call(lambda: raw_parser.GetIonInjectionTimeFromScanNumber(scan_number)))
                        
                    bp = safe_call(lambda: raw_parser.GetBasePeakForScanNumber(scan_number), None)
                    bp_int = to_float(bp[1]) if isinstance(bp, (list, tuple)) and len(bp) >= 2 else 0.0
                    plotly_vis.ms2_data["Base Peak Intensity"].append(bp_int or 0.0)
                    plotly_vis.ms2_scans.append(scan_number)
                    plotly_vis.ms2_data["Scan Start Time (min)"].append(rt if rt is not None else 0.0)
                    plotly_vis.ms2_data["Elapsed Scan Time (sec)"].append(est or 0.0)
                    plotly_vis.ms2_data["Total Ion Current"].append(tic or 0.0)
                    plotly_vis.ms2_data["Total Number of Peaks"].append(tnp or 0)
                    plotly_vis.ms2_data["Selected Ion Intensity"].append(prec_i or 0.0)
                    plotly_vis.ms2_data["Selected Ion Intensity Source"].append(prec_i_source)
                    plotly_vis.ms2_data["Charge State"].append(cs or 0)
                    plotly_vis.ms2_data["Ion Injection Time (ms)"].append(iit or 0.0)

                if scan_number - last_ui >= 300:
                    last_ui = scan_number
                    self.progress.emit(int((scan_number / max(1, num_scans)) * 100))

        self.log.emit(f"[INFO] MS2 scan header CSV: {csv_path}")

    def _extract_ms1_scan_header(
        self,
        raw_parser,
        out_dir: Path,
        selected_options: list[str],
        base: str,
        plotly_vis: PlotlyMS1Visualizer | None,
    ):
        ts = datetime.now().strftime("%Y%m%d_%H%M%S")
        csv_path = out_dir / f"{base}_scan_header_ms1_{ts}.csv"

        with open(csv_path, "w", newline="", encoding="utf-8", errors="replace") as f:
            w = csv.writer(f)
            w.writerow(["Scan Number", "RAW File"] + selected_options)

            num_scans = int(getattr(raw_parser, "NumSpectra", 0) or 0)
            last_ui = 0

            for scan_number in range(1, num_scans + 1):
                if self.should_stop():
                    break

                ms_order = safe_call(lambda: int(raw_parser.GetMSOrder(scan_number)), 0)
                if ms_order != 1:
                    continue

                trailer_data = safe_call(lambda: raw_parser.GetTrailerExtraInformaionEdited(scan_number), {}) or {}

                def opt_value(opt: str):
                    v = trailer_value(trailer_data, opt)
                    if v is not None:
                        return v

                    if opt in ("Scan Start Time (min)", "Retention Time (min)", "Retention Time (s)"):
                        v = safe_call(lambda: raw_parser.GetRetentionTimeFromScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    if opt == "Total Ion Current":
                        v = safe_call(lambda: raw_parser.GetTICForScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    if opt == "Total Number of Peaks":
                        v = safe_call(lambda: raw_parser.GetNumPeaksForScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    if opt in ("Base Peak m/z", "Base Peak Mass"):
                        bp = safe_call(lambda: raw_parser.GetBasePeakForScanNumber(scan_number), (None, None))
                        return bp[0] if isinstance(bp, (list, tuple)) and len(bp) >= 2 and bp[0] not in (None, "") else "N/A"

                    if opt == "Base Peak Intensity":
                        bp = safe_call(lambda: raw_parser.GetBasePeakForScanNumber(scan_number), (None, None))
                        return bp[1] if isinstance(bp, (list, tuple)) and len(bp) >= 2 and bp[1] not in (None, "") else "N/A"

                    if opt == "Ion Injection Time (ms)":
                        v = safe_call(lambda: raw_parser.GetIonInjectionTimeFromScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    if opt == "Scan Mode":
                        v = safe_call(lambda: raw_parser.GetScanModeFromScanNumber(scan_number))
                        return v if v not in (None, "") else "N/A"

                    return "N/A"

                w.writerow([scan_number, base] + [opt_value(o) for o in selected_options])

                if plotly_vis is not None:
                    #rt = to_float(td_get(trailer_data, "Retention Time (s)"))
                    rt = to_float(safe_call(lambda: raw_parser.GetRetentionTimeFromScanNumber(scan_number)))
                    est = to_float(td_get(trailer_data, "Elapsed Scan Time (sec)"))
                    #tic = to_float(td_get(trailer_data, "Total Ion Current"))
                    tic = to_float(safe_call(lambda: raw_parser.GetTICForScanNumber(scan_number)))
                    #tnp = to_int(td_get(trailer_data, "Total Number of Peaks"))
                    tnp = to_int(safe_call(lambda: raw_parser.GetNumPeaksForScanNumber(scan_number)))
                    #print(tnp)
                    iit = to_float(td_get(trailer_data, "Ion Injection Time (ms)"))

                    if rt is None:
                        rt = to_float(safe_call(lambda: raw_parser.GetRetentionTimeFromScanNumber(scan_number)))
                    if est is None:
                        est = to_float(safe_call(lambda: raw_parser.GetElaspedScanTimeFromScanNumber(scan_number)))
                    if tic is None:
                        tic = to_float(safe_call(lambda: raw_parser.GetTICForScanNumber(scan_number)))
                    if tnp is None:
                        tnp = to_int(safe_call(lambda: raw_parser.GetNumPeaksForScanNumber(scan_number)))
                       # print(tnp)
                    if iit is None:
                        iit = to_float(safe_call(lambda: raw_parser.GetIonInjectionTimeFromScanNumber(scan_number)))

                    bp = safe_call(lambda: raw_parser.GetBasePeakForScanNumber(scan_number), None)
                    bp_mass = to_float(bp[0]) if isinstance(bp, (list, tuple)) and len(bp) >= 2 else 0.0
                    bp_int = to_float(bp[1]) if isinstance(bp, (list, tuple)) and len(bp) >= 2 else 0.0

                    plotly_vis.ms1_scans.append(scan_number)
                    plotly_vis.ms1_data["Scan Start Time (min)"].append(rt if rt is not None else 0.0)
                    plotly_vis.ms1_data["Elapsed Scan Time (sec)"].append(est or 0.0)
                    plotly_vis.ms1_data["Total Ion Current"].append(tic or 0.0)
                    plotly_vis.ms1_data["Total Number of Peaks"].append(tnp or 0)
                    plotly_vis.ms1_data["Base Peak m/z"].append(bp_mass or 0.0)
                    plotly_vis.ms1_data["Base Peak Intensity"].append(bp_int or 0.0)
                    plotly_vis.ms1_data["Ion Injection Time (ms)"].append(iit or 0.0)

                if scan_number - last_ui >= 300:
                    last_ui = scan_number
                    self.progress.emit(int((scan_number / max(1, num_scans)) * 100))

        self.log.emit(f"[INFO] MS1 scan header CSV: {csv_path}")

    def _extract_technical_details(
        self,
        raw_parser,
        out_dir: Path,
        base: str,
        ms_order: int,
    ):
        ts = datetime.now().strftime("%Y%m%d_%H%M%S")
        ms_label = f"ms{ms_order}"
        csv_path = out_dir / f"{base}_technical_details_{ms_label}_{ts}.csv"

        rows = []
        columns = ["Scan Number", "RAW File"]
        seen_columns = set(columns)

        num_scans = int(getattr(raw_parser, "NumSpectra", 0) or 0)
        last_ui = 0

        for scan_number in range(1, num_scans + 1):
            if self.should_stop():
                break

            scan_ms_order = safe_call(lambda: int(raw_parser.GetMSOrder(scan_number)), 0)
            if scan_ms_order != ms_order:
                continue

            info = safe_call(lambda: raw_parser.GetMoreMSInfos(scan_number), {}) or {}
            if not isinstance(info, dict):
                info = {}

            row = {"Scan Number": scan_number, "RAW File": base}
            for key, value in info.items():
                if key in ("Scan Number", "RAW File"):
                    continue
                if key not in seen_columns:
                    seen_columns.add(key)
                    columns.append(key)
                row[key] = value
            rows.append(row)

            if scan_number - last_ui >= 300:
                last_ui = scan_number
                self.progress.emit(int((scan_number / max(1, num_scans)) * 100))

        with open(csv_path, "w", newline="", encoding="utf-8", errors="replace") as f:
            w = csv.writer(f)
            w.writerow(columns)
            for row in rows:
                w.writerow([_tsv_safe(row.get(col, "N/A")) for col in columns])

        self.log.emit(f"[INFO] MS{ms_order} technical details CSV: {csv_path}")

    @Slot()
    def run(self):
        try:
            all_ms1_tic = []
            all_ms1_bpi = []
            all_ms1_tnp = []

            all_ms2_tic = []
            all_ms2_tnp = []
            all_ms2_prec = []
            
            ms1_box_tic, ms1_box_bpi, ms1_box_tnp = {}, {}, {}
            ms2_box_tic, ms2_box_bpi, ms2_box_tnp = {}, {}, {}
            sdrf_rows = []

            global_out = Path(self.output_dir_raw)
            global_out.mkdir(parents=True, exist_ok=True)
            self._runtime_log_path = global_out / f"runtime_summary_{datetime.now().strftime('%Y%m%d_%H%M%S')}.tsv"
            self.log.emit(f"[METRICS] Runtime TSV: {self._runtime_log_path}")
            cmp_set = set(self.cmp_files) if (self.multi_cmp and self.cmp_files) else None

            processed_files = [p for p in self.selected_files if cmp_set is None or p in cmp_set]
            if self.convert_mgf:
                processed_files = list(dict.fromkeys(str(Path(p).resolve()) for p in processed_files))
            mgf_outputs = {
                exporter.ms_level: plan_mgf_outputs(
                    processed_files, global_out, "" if exporter.ms_level == 2 else f"_MS{exporter.ms_level}")
                for exporter in self.mgf_exporters
            }
            mgf_failures = []
            for exporter in self.mgf_exporters:
                self.log.emit(f"[INFO] MGF settings: {exporter.describe_settings()}")
                if exporter.ms_level == 2:
                    self.log.emit("[INFO] DIA mode omits precursor charge/intensity. "
                                  "This conversion does not deconvolve DIA spectra.")

            for file_index, selected_file in enumerate(processed_files, 1):
                mgf_failed = False
                if self.should_stop():
                    break

                self.log.emit(f"[INFO] Processing: {selected_file}")
                self._start_file_usage(selected_file)

                try:
                    raw_parser = MetaXtract(selected_file)
                except Exception as exc:
                    if not self.convert_mgf:
                        raise
                    mgf_failures.append(selected_file)
                    self.log.emit(f"[ERROR] Could not open {selected_file}: {exc}")
                    self._finish_file_usage("Failed")
                    continue
                self._current_raw_parser = raw_parser
                base = os.path.splitext(os.path.basename(selected_file))[0]
                out_dir = Path(self.output_dir_raw) / base
                out_dir.mkdir(parents=True, exist_ok=True)

                if self.sdrf_payload:
                    instrument = raw_instrument_name(raw_parser)
                    acquisition_date = safe_call(lambda: raw_parser.GetFileCreationDate(), "")
                    file_rows = enrich_sdrf_rows_for_file(
                        self.sdrf_payload.get("rows", []),
                        selected_file,
                        instrument,
                        acquisition_date,
                    )
                    if any(not row.get("instrument") for row in file_rows):
                        raise ValueError(
                            f"No instrument model was found for {selected_file}. "
                            "Provide an instrument override in the SDRF editor."
                        )
                    sdrf_rows.extend(file_rows)

                plotly_ms1 = PlotlyMS1Visualizer(base, str(out_dir)) if self.plotly_enabled else None
                plotly_ms2 = PlotlyMS2Visualizer(base, str(out_dir)) if self.plotly_enabled else None

                if self.plotly_enabled and not self.selected_header_options_ms2:
                    self.selected_header_options_ms2 = ["Scan Start Time (min)"]
                if self.plotly_enabled and not self.selected_header_options_ms1:
                    self.selected_header_options_ms1 = ["Scan Start Time (min)"]
                    
                for exporter in self.mgf_exporters:
                    level = f"MS{exporter.ms_level}"
                    if str(Path(selected_file).resolve()) in self.mgf_skip.get(exporter.ms_level, ()):
                        self.log.emit(f"[INFO] MGF {level} skipped for {selected_file}: it has no {level} scans.")
                        continue
                    try:
                        def mgf_progress(examined, total, written, level=level):
                            self.progress.emit(min(99, int(examined * 100 / max(1, total))))
                            self.progress_text.emit(
                                f"MGF {level} · File {file_index}/{len(processed_files)} · {base} · "
                                f"{examined}/{total} scans · {written} spectra written"
                            )
                        summary = exporter.export(
                            raw_parser, mgf_outputs[exporter.ms_level][str(Path(selected_file).resolve())],
                            on_progress=mgf_progress, should_stop=self.should_stop,
                        )
                        self.progress.emit(100)
                        self.log.emit(f"[INFO] {summary.describe()}")
                    except InterruptedError:
                        raise
                    except Exception as exc:
                        if not mgf_failed:
                            mgf_failures.append(selected_file)
                        mgf_failed = True
                        self.log.emit(f"[ERROR] MGF {level} conversion failed for {selected_file}: {exc}")
                    if self.should_stop():
                        break
                if self.convert_mgf and self.should_stop():
                    break
                if self.convert_mgf:
                    self.progress_text.emit(f"File {file_index}/{len(processed_files)} · {base} · completing exports")

                info_tsv_path = None
                if "File-based Details" in self.selected_options:
                    info_tsv = out_dir / f"{base}_info_{datetime.now().strftime('%Y%m%d_%H%M%S')}.tsv"
                    write_info_tsv(raw_parser, info_tsv, should_stop=self.should_stop)
                    info_tsv_path = str(info_tsv)
                    self.log.emit(f"[INFO] Wrote: {info_tsv}")
                    # info_file = out_dir / f"{base}_info_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"
                    # safe_call(lambda: raw_parser.CountMS2(), None)
                    # sample_information = safe_call(lambda: raw_parser.GetSampleInformation(), {}) or {}
                    # instrument_details = safe_call(lambda: raw_parser.GetInstrumentDetails(), {}) or {}
                    # with open(info_file, "w", encoding="utf-8", errors="replace") as f:
                    #     f.write(f"- RAW File Name: {safe_call(lambda: raw_parser.GetRAWFileName(), 'N/A')}\n")
                    #     f.write("- Instrument Details:\n")
                    #     for k, v in instrument_details.items():
                    #         f.write(f"{k}: {v}\n")
                    #     f.write("\n")
                    #     f.write(f"- User ID: {safe_call(lambda: raw_parser.GetUserID(), 'N/A')}\n")
                    #     f.write(f"- File Creation Date: {safe_call(lambda: raw_parser.GetFileCreationDate(), 'N/A')}\n")
                    #     f.write(f"- Instrument Name: {safe_call(lambda: raw_parser.GetInstrumentName(), 'N/A')}\n")
                    #     f.write(f"- Number of MS2 Scans (centroid): {getattr(raw_parser, 'NumMS2Centroid', 'N/A')}\n")
                    #     f.write(f"- Number of MS2 Scans (profile): {getattr(raw_parser, 'NumMS2Profile', 'N/A')}\n")
                    #     f.write(f"- Number of MS1 Scans: {getattr(raw_parser, 'NumMS1', 'N/A')}\n")
                    #     f.write(f"- Total Number of Scans: {getattr(raw_parser, 'NumSpectra', 'N/A')}\n")
                    #     f.write(f"- Start Time: {getattr(raw_parser, 'StartTime', 'N/A')}\n")
                    #     f.write(f"- End Time: {getattr(raw_parser, 'EndTime', 'N/A')}\n")
                    #     f.write(f"- Lowest Mass: {getattr(raw_parser, 'LowMass', 'N/A')}\n")
                    #     f.write(f"- Highest Mass: {getattr(raw_parser, 'HighMass', 'N/A')}\n")
                    #     f.write(f"- Mass Resolution: {getattr(raw_parser, 'MassResolution', 'N/A')}\n")
                    #     f.write(f"- Highest Integrated Intensity: {safe_call(lambda: raw_parser.GetMaxIntegratedIntensity(), 'N/A')}\n")
                    #     f.write(f"- Highest Base Peak: {safe_call(lambda: raw_parser.GetHighestBasePeakOfRawFile(), 'N/A')}\n\n")
                    #     f.write("Sample Information\n")
                    #     for k, v in sample_information.items():
                    #         f.write(f"{k}: {v}\n")
                    # self.log.emit(f"[INFO] Wrote: {info_file}")

                if self.should_stop():
                    break

                if "MS-Method" in self.selected_options:
                    ms_method_file = out_dir / f"{base}_MS_method_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"
                    with open(ms_method_file, "w", encoding="utf-8", errors="replace") as f:
                        f.write(f"{safe_call(lambda: raw_parser.GetMSMethod(), '')}\n")
                    self._remove_empty_lines(str(ms_method_file))
                    self.log.emit(f"[INFO] Wrote: {ms_method_file}")

                if self.should_stop():
                    break

                if "LC-Method" in self.selected_options:
                    lc_method_file = out_dir / f"{base}_LC_method_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"
                    with open(lc_method_file, "w", encoding="utf-8", errors="replace") as f:
                        f.write(f"{safe_call(lambda: raw_parser.GetLCMethod(), '')}\n")
                    self._remove_empty_lines(str(lc_method_file))
                    self.log.emit(f"[INFO] Wrote: {lc_method_file}")

                if self.should_stop():
                    break

                if self.selected_header_options_ms2:
                    self._extract_ms2_scan_header(raw_parser, out_dir, self.selected_header_options_ms2, base, plotly_ms2)

                if self.should_stop():
                    break

                if self.ms2_technical_details_export:
                    self._extract_technical_details(raw_parser, out_dir, base, 2)
                    
                if self.should_stop():
                    break

                if self.hdf5_export:
                    out_h5ad = out_dir / f"{base}_MS2.h5ad"
                    export_ms2_to_h5ad(raw_parser, out_h5ad, info_tsv_path=info_tsv_path, should_stop=self.should_stop)
                    self.log.emit(f"[INFO] Wrote: {out_h5ad}")
                    
                if self.should_stop():
                    break

                if self.ms2_peaklist_export:
                    out_pq = out_dir / f"{base}_ms2_peaklist.parquet"
                    raw_parser.ExportPeakList(str(out_pq), should_stop=self.should_stop)
                    self.log.emit(f"[INFO] Wrote: {out_pq}")
                    
                if self.should_stop():
                    break

                if self.ms1_peaklist_export:
                    out_pq = out_dir / f"{base}_ms1_peaklist.parquet"
                    raw_parser.ExportMS1PeakList(str(out_pq), should_stop=self.should_stop)
                    self.log.emit(f"[INFO] Wrote: {out_pq}")
                    

                if self.should_stop():
                    break

                if self.selected_header_options_ms1:
                    self._extract_ms1_scan_header(raw_parser, out_dir, self.selected_header_options_ms1, base, plotly_ms1)

                if self.should_stop():
                    break

                if self.ms1_technical_details_export:
                    self._extract_technical_details(raw_parser, out_dir, base, 1)

                if self.should_stop():
                    break

                self._write_plotly(plotly_ms1, plotly_ms2)
                if self.should_stop():
                    break

                if plotly_ms1 is not None:
                    ms1_box_tic[base] = list(plotly_ms1.ms1_data.get("Total Ion Current", []))
                    ms1_box_bpi[base] = list(plotly_ms1.ms1_data.get("Base Peak Intensity", []))
                    ms1_box_tnp[base] = list(plotly_ms1.ms1_data.get("Total Number of Peaks", []))

                if plotly_ms2 is not None:
                    ms2_box_tic[base] = list(plotly_ms2.ms2_data.get("Total Ion Current", []))
                    ms2_box_tnp[base] = list(plotly_ms2.ms2_data.get("Total Number of Peaks", []))
                    ms2_box_bpi[base] = list(plotly_ms2.ms2_data.get("Base Peak Intensity", [])) 


                if plotly_ms1 is not None:
                    x, y = plotly_ms1.tic_trace()
                    all_ms1_tic.append((base, x, y))
                    x, y = plotly_ms1.bpi_trace()
                    all_ms1_bpi.append((base, x, y))
                    x, y = plotly_ms1.tnp_trace()
                    all_ms1_tnp.append((base, x, y))

                if plotly_ms2 is not None:
                    x, y = plotly_ms2.tic_trace()
                    all_ms2_tic.append((base, x, y))
                    x, y = plotly_ms2.tnp_trace()
                    all_ms2_tnp.append((base, x, y))
                    x, y = plotly_ms2.prec_trace()
                    all_ms2_prec.append((base, x, y))


                safe_call(lambda: raw_parser.CloseRAWFile(), None)
                self._current_raw_parser = None
                self.progress.emit(100)
                self.log.emit(f"[INFO] Finished: {selected_file}")
                self._finish_file_usage("Failed" if mgf_failed else "Finished")
                self.log.emit("")

            if self.should_stop():
                self._close_current_raw_file()
                self._finish_file_usage("Stopped")
                self.log.emit("[INFO] Processing stopped.")

            if not self.should_stop() and self.plotly_enabled and len(all_ms1_tic) >= 2:
                out = global_out / "MS1_compare.html"
                write_comparison_html_with_boxplots(
                    out,
                    "MS1 Comparison",
                    overlay_panels=[
                        ("Overlay TIC (MS1)", "TIC", all_ms1_tic),
                        ("Overlay BPI (MS1)", "BPI", all_ms1_bpi),
                        ("Overlay Total Peaks (MS1)", "Total Peaks", all_ms1_tnp),
                    ],
                    box_panels=[
                        ("MS1 TIC Boxplot (across samples)", "log10(TIC+1)", ms1_box_tic, True),
                        ("MS1 BPI Boxplot (across samples)", "log10(BPI+1)", ms1_box_bpi, True),
                        ("MS1 TNP Boxplot (across samples)", "Total Peaks", ms1_box_tnp, False),
                    ],
                )
                self.log.emit(f"[VIS] MS1 comparison: {out}")


            if not self.should_stop() and self.plotly_enabled and len(all_ms2_tic) >= 2:
                out = global_out / "MS2_compare.html"
                write_comparison_html_with_boxplots(
                    out,
                    "MS2 Comparison",
                    overlay_panels=[
                        ("Overlay TIC (MS2)", "TIC", all_ms2_tic),
                        ("Overlay Total Peaks (MS2)", "Total Peaks", all_ms2_tnp),
                        ("Overlay Selected Ion Intensity (MS2)", "Selected Ion Intensity", all_ms2_prec),
                    ],
                    box_panels=[
                        ("MS2 TIC Boxplot (across samples)", "log10(TIC+1)", ms2_box_tic, True),
                        ("MS2 TNP Boxplot (across samples)", "Total Peaks", ms2_box_tnp, False),
                        ("MS2 BPI Boxplot (across samples)", "log10(BPI+1)", ms2_box_bpi, True),
                    ],
                )
                self.log.emit(f"[VIS] MS2 comparison: {out}")

            if not self.should_stop() and self.sdrf_payload:
                out = write_sdrf(
                    global_out / "metadata.sdrf.tsv",
                    sdrf_rows,
                    factor_name=self.sdrf_payload.get("factor_name", ""),
                    extra_columns=self.sdrf_payload.get("extra_columns", []),
                )
                self.log.emit(f"[INFO] SDRF-Proteomics metadata: {out}")
            if mgf_failures:
                self.progress_text.emit(f"MGF conversion failed for {len(mgf_failures)} file(s); see log")
                self.failed.emit("MGF conversion failed for:\n" + "\n".join(mgf_failures) + "\nSee the log for details.")
            else:
                self.progress_text.emit("Stopped" if self.should_stop() else "Finished")
                self.finished.emit()
        except InterruptedError:
            self._close_current_raw_file()
            self._finish_file_usage("Stopped")
            self.log.emit("[INFO] Processing stopped.")
            self.progress_text.emit("Stopped")
            self.finished.emit()
        except Exception as e:
            self._close_current_raw_file()
            self._finish_file_usage("Failed")
            #self.failed.emit(str(e))
            tb = traceback.format_exc()
            try:
                self.log.emit(tb)
            except Exception:
                pass
            self.failed.emit(f"{e}\n\n{tb}")

# Settings keys used only by the GUI, not by MGFExporter.
_MGF_GUI_KEYS = ("skip_files",)
_MGF_INSPECTIONS: dict[tuple[str, int], dict] = {}


def mgf_exporter_from_settings(settings: dict) -> MGFExporter:
    return MGFExporter(**{k: v for k, v in settings.items() if k not in _MGF_GUI_KEYS})


def inspect_mgf_file(path: str, ms_level: int) -> dict:
    """Cached RAW inspection for the MGF options dialog."""
    key = (str(Path(path).resolve()), int(ms_level))
    if key not in _MGF_INSPECTIONS:
        reader = MetaXtract(path)
        try:
            _MGF_INSPECTIONS[key] = reader.InspectMGFContent(int(ms_level))
        finally:
            safe_call(lambda: reader.CloseRAWFile(), None)
    return _MGF_INSPECTIONS[key]


def check_mgf_settings(settings: dict, files: list[str]) -> tuple[list[str], list[str]]:
    """Dry-run MGF settings on every file before conversion starts.

    Returns ``(problems, skip_files)``. Problems are selections that would make
    the export fail; files without any scan of the MS level are skipped.
    """
    level = int(settings["ms_level"])
    try:
        exporter = mgf_exporter_from_settings(settings)
    except ValueError as exc:
        return [str(exc)], []
    problems, skip = [], []
    for path in files:
        name = os.path.basename(path)
        try:
            info = inspect_mgf_file(path, level)
        except Exception as exc:
            problems.append(f"{name}: could not open the RAW file ({exc})")
            continue
        if not info["level_scans"]:
            skip.append(path)
            continue
        reader = None
        try:
            reader = MetaXtract(path)
            problems.extend(f"{name}: {problem}" for problem in exporter.preflight(reader))
        except Exception as exc:
            problems.append(f"{name}: {exc}")
        finally:
            if reader is not None:
                safe_call(lambda: reader.CloseRAWFile(), None)
    if files and len(skip) == len(files):
        problems.append(f"None of the selected files contain MS{level} scans.")
    return problems, skip


# Dark message boxes and input prompts (errors, warnings, information).
MESSAGE_BOX_STYLE = """
QMessageBox, QInputDialog { background: #0f1115; color: #ffffff; }
QMessageBox QLabel, QInputDialog QLabel { color: #ffffff; background: transparent; font-size: 12px; }
QMessageBox QPushButton, QInputDialog QPushButton {
    background: #7a001a; color: #ffffff; border: 1px solid #a00023;
    border-radius: 10px; padding: 7px 18px; font-weight: 700; min-width: 70px;
}
QMessageBox QPushButton:hover, QInputDialog QPushButton:hover { background: #920020; border-color: #c21f45; }
QMessageBox QPushButton:pressed, QInputDialog QPushButton:pressed { background: #600014; }
QInputDialog QLineEdit {
    background: #161a22; color: #ffffff; border: 1px solid #364158;
    border-radius: 7px; padding: 6px 8px;
}
QMessageBox QTextEdit { background: #0b0d12; color: #ffffff; border: 1px solid #2a3242; }
"""


MGF_DIALOG_STYLE = """
QDialog#mgfOptionsDialog { background: #0f1115; color: #e9eef5; }
QScrollArea#mgfScroll { border: none; background: #0f1115; }
QScrollArea#mgfScroll > QWidget#qt_scrollarea_viewport { background: #0f1115; border-radius: 0; }
QWidget#mgfContent { background: #0f1115; }
QLabel, QCheckBox, QRadioButton { color: #e9eef5; font-size: 12px; background: transparent; }
QCheckBox:disabled, QRadioButton:disabled, QLabel:disabled { color: #8fa0b6; }
QGroupBox {
    background: #0b0d12; color: #e9eef5; border: 1px solid #2a3242;
    border-radius: 14px; margin-top: 12px; padding: 12px 10px 10px 10px;
}
QGroupBox::title { subcontrol-origin: margin; left: 12px; padding: 0 6px; color: #ffffff; font-weight: 900; }
QCheckBox, QRadioButton { spacing: 10px; }
QCheckBox::indicator, QRadioButton::indicator { width: 16px; height: 16px; }
QCheckBox::indicator:unchecked { border: 1px solid #48556f; background: #161a22; border-radius: 4px; }
QCheckBox::indicator:checked { border: 1px solid #c21f45; background: #7a001a; border-radius: 4px; }
QCheckBox::indicator:checked:disabled { border: 1px solid #48556f; background: #4a2630; }
QRadioButton::indicator:unchecked { border: 1px solid #48556f; background: #161a22; border-radius: 8px; }
QRadioButton::indicator:checked { border: 4px solid #161a22; background: #c21f45; border-radius: 8px; }
QComboBox, QSpinBox, QDoubleSpinBox {
    background: #161a22; color: #e9eef5; border: 1px solid #364158; border-radius: 7px;
    padding: 5px 8px; min-height: 20px;
    selection-background-color: #7a001a; selection-color: #ffffff;
}
QComboBox:focus, QSpinBox:focus, QDoubleSpinBox:focus { border: 1px solid #c21f45; }
QComboBox:disabled, QSpinBox:disabled, QDoubleSpinBox:disabled { background: #11141b; color: #5d6a80; border-color: #262d3b; }
QComboBox::drop-down { background: #202737; border: none; border-left: 1px solid #364158;
    border-top-right-radius: 7px; border-bottom-right-radius: 7px; width: 24px; }
QComboBox QAbstractItemView { background: #161a22; color: #e9eef5; border: 1px solid #364158;
    selection-background-color: #7a001a; selection-color: #ffffff; outline: none; }
QSpinBox::up-button, QDoubleSpinBox::up-button, QSpinBox::down-button, QDoubleSpinBox::down-button {
    background: #202737; border: none; border-left: 1px solid #364158; width: 18px; }
QSpinBox::up-button:hover, QDoubleSpinBox::up-button:hover,
QSpinBox::down-button:hover, QDoubleSpinBox::down-button:hover { background: #7a001a; }
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow { width: 0; height: 0; border-left: 4px solid transparent;
    border-right: 4px solid transparent; border-bottom: 5px solid #e9eef5; }
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow { width: 0; height: 0; border-left: 4px solid transparent;
    border-right: 4px solid transparent; border-top: 5px solid #e9eef5; }
QPushButton { background: #7a001a; color: #ffffff; border: 1px solid #a00023;
    border-radius: 10px; padding: 8px 16px; font-weight: 700; }
QPushButton:hover { background: #920020; border-color: #c21f45; }
QPushButton:pressed { background: #600014; }
QScrollBar:vertical { background: #0b0d12; width: 10px; border: none; margin: 0; }
QScrollBar::handle:vertical { background: #48556f; border-radius: 5px; min-height: 24px; }
QScrollBar::handle:vertical:hover { background: #65738e; }
QScrollBar::add-line, QScrollBar::sub-line, QScrollBar::add-page, QScrollBar::sub-page { background: transparent; border: none; }
QToolTip { background: #202737; color: #ffffff; border: 1px solid #48556f; padding: 5px; }
QLabel#mgfProblems { background: #3a0d18; color: #ffffff; border: 1px solid #c21f45;
    border-radius: 8px; padding: 8px; }
QLabel#mgfNote { color: #c8d2e0; }
"""


class MGFOptionsDialog(QDialog):
    """Choose what an MS1 or MS2 MGF export writes.

    Every selected RAW file is inspected. Options that cannot work for these
    files (centroid peaks that cannot be produced, columns no file provides,
    ranges outside the files) are disabled, and OK dry-runs the settings on
    each file, keeping the dialog open while anything would fail.
    """

    def __init__(self, ms_level: int, files: list[str], settings: dict | None = None, parent=None,
                 problems: list[str] | None = None):
        super().__init__(parent)
        self.ms_level = int(ms_level)
        self.files = list(dict.fromkeys(files))
        self.settings: dict | None = None
        self.infos: dict[str, dict] = {}
        self.inspect_errors: dict[str, str] = {}
        self.setWindowTitle(f"Convert to MGF (MS{self.ms_level}) options")
        self.setObjectName("mgfOptionsDialog")
        self.setMinimumSize(660, 420)
        self.setStyleSheet(MGF_DIALOG_STYLE + MESSAGE_BOX_STYLE)
        previous = settings or {}
        outer = QVBoxLayout(self)
        outer.setContentsMargins(14, 14, 14, 14)
        outer.setSpacing(10)
        # All options scroll; OK/Cancel stay visible below the scroll area.
        self.scroll = QScrollArea(self)
        self.scroll.setObjectName("mgfScroll")
        self.scroll.setWidgetResizable(True)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        content = QWidget(self.scroll)
        content.setObjectName("mgfContent")
        self.scroll.setWidget(content)
        outer.addWidget(self.scroll, 1)
        lay = QVBoxLayout(content)
        lay.setContentsMargins(4, 4, 10, 4)
        lay.setSpacing(10)

        self.problem_label = QLabel(self)
        self.problem_label.setObjectName("mgfProblems")
        self.problem_label.setWordWrap(True)
        self.problem_label.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.problem_label.setVisible(False)
        lay.addWidget(self.problem_label)

        inspect_box = QGroupBox("Selected RAW files", self)
        inspect = QVBoxLayout(inspect_box)
        self.overview_label = QLabel(self)
        self.overview_label.setWordWrap(True)
        inspect.addWidget(self.overview_label)
        inspect.addWidget(QLabel("Details for file:", self))
        self.file_combo = QComboBox(self)
        for path in self.files:
            self.file_combo.addItem(os.path.basename(path), path)
        inspect.addWidget(self.file_combo)
        self.inspect_label = QLabel(self)
        self.inspect_label.setWordWrap(True)
        self.inspect_label.setTextInteractionFlags(Qt.TextSelectableByMouse)
        inspect.addWidget(self.inspect_label)
        lay.addWidget(inspect_box)

        columns_box = QGroupBox("Peak columns (one line per peak, in this order)", self)
        columns = QVBoxLayout(columns_box)
        self.column_boxes: dict[str, QCheckBox] = {}
        for key in ("mz", "intensity") + OPTIONAL_PEAK_COLUMNS:
            cb = QCheckBox(self._column_text(key), self)
            if key in ("mz", "intensity"):
                cb.setChecked(True)
                cb.setEnabled(False)
            else:
                cb.setChecked(key in (previous.get("columns") or ()))
            self.column_boxes[key] = cb
            columns.addWidget(cb)
        columns_note = QLabel(
            "Extra columns are not part of the standard MGF format. Columns no selected file "
            "provides are disabled; values a scan does not provide are written as NaN. "
            "intensity/noise is calculated per peak.", self)
        columns_note.setObjectName("mgfNote")
        columns_note.setWordWrap(True)
        columns.addWidget(columns_note)
        lay.addWidget(columns_box)

        spectra_box = QGroupBox("Spectra", self)
        spectra = QVBoxLayout(spectra_box)
        self.cb_header = QCheckBox("Add the scan header (filter string) to each TITLE", self)
        self.cb_header.setChecked(previous.get("title_scan_header", True))
        spectra.addWidget(self.cb_header)
        peaks = QHBoxLayout()
        peaks.addWidget(QLabel("Peaks", self))
        self.peak_mode = QComboBox(self)
        self.peak_mode.addItem("Centroid (stored centroids, label data or vendor centroiding)", "centroid")
        self.peak_mode.addItem("Recorded (keep profile points and zeros as stored)", "recorded")
        self.peak_mode.setCurrentIndex(max(0, self.peak_mode.findData(previous.get("peak_mode", "centroid"))))
        peaks.addWidget(self.peak_mode, 1)
        spectra.addLayout(peaks)
        self.peak_note = QLabel(self)
        self.peak_note.setObjectName("mgfNote")
        self.peak_note.setWordWrap(True)
        self.peak_note.setVisible(False)
        spectra.addWidget(self.peak_note)
        self.acquisition = None
        if self.ms_level == 2:
            precursor = QHBoxLayout()
            precursor.addWidget(QLabel("Precursor data", self))
            self.acquisition = QComboBox(self)
            self.acquisition.addItem("Use recorded precursor data", "recorded")
            self.acquisition.addItem("DDA", "dda")
            self.acquisition.addItem("DIA window spectra (no deconvolution)", "dia")
            self.acquisition.setCurrentIndex(max(0, self.acquisition.findData(previous.get("acquisition", "recorded"))))
            precursor.addWidget(self.acquisition, 1)
            spectra.addLayout(precursor)
        lay.addWidget(spectra_box)

        range_box = QGroupBox("Scans to export", self)
        ranges = QVBoxLayout(range_box)
        self.rb_all = QRadioButton("All scans", self)
        self.rb_scans = QRadioButton("Scan range (inclusive; equal start and end exports one scan)", self)
        self.rb_rt = QRadioButton("Retention time range (minutes, inclusive)", self)
        self.scan_start, self.scan_end = QSpinBox(self), QSpinBox(self)
        self.rt_start, self.rt_end = QDoubleSpinBox(self), QDoubleSpinBox(self)
        for spin in (self.scan_start, self.scan_end, self.rt_start, self.rt_end):
            spin.setMinimumWidth(130)
            spin.setFocusPolicy(Qt.StrongFocus)
            spin.setAccelerated(True)
            spin.installEventFilter(self)
        for spin in (self.scan_start, self.scan_end):
            spin.setRange(0, 100_000_000)
        for spin in (self.rt_start, self.rt_end):
            spin.setRange(0, 100_000)
            spin.setDecimals(4)
            spin.setSuffix(" min")
        ranges.addWidget(self.rb_all)
        for radio, start, end in ((self.rb_scans, self.scan_start, self.scan_end),
                                  (self.rb_rt, self.rt_start, self.rt_end)):
            ranges.addWidget(radio)
            row = QHBoxLayout()
            row.setContentsMargins(28, 0, 0, 0)
            row.addWidget(QLabel("from", self))
            row.addWidget(start)
            row.addSpacing(8)
            row.addWidget(QLabel("to", self))
            row.addWidget(end)
            row.addStretch(1)
            ranges.addLayout(row)
            radio.toggled.connect(start.setEnabled)
            radio.toggled.connect(end.setEnabled)
            start.setEnabled(False)
            end.setEnabled(False)
        self.ranges_note = QLabel(self)
        self.ranges_note.setObjectName("mgfNote")
        self.ranges_note.setWordWrap(True)
        ranges.addWidget(self.ranges_note)
        lay.addWidget(range_box)

        self.cb_overwrite = QCheckBox("Replace existing MGF outputs", self)
        self.cb_overwrite.setChecked(bool(previous.get("overwrite", False)))
        lay.addWidget(self.cb_overwrite)

        buttons = QHBoxLayout()
        buttons.addStretch(1)
        cancel, self.ok_button = QPushButton("Cancel", self), QPushButton("OK", self)
        self.ok_button.setDefault(True)
        buttons.addWidget(cancel)
        buttons.addWidget(self.ok_button)
        outer.addLayout(buttons)
        cancel.clicked.connect(self.reject)
        self.ok_button.clicked.connect(self._accept)

        self._inspect_all()
        self.file_combo.currentIndexChanged.connect(lambda _index: self._show_file_details())
        self.peak_mode.currentIndexChanged.connect(lambda _index: self._apply_columns())
        self._apply_constraints()
        self._show_file_details()
        # Restore earlier ranges only if they fit these files; otherwise fall
        # back to all scans rather than silently squeezing them to the edge.
        def fits(radio, start, end, values):
            return (values and radio.isEnabled()
                    and start.minimum() <= float(values[0]) <= float(values[1]) <= end.maximum())

        self.rb_all.setChecked(True)
        if fits(self.rb_scans, self.scan_start, self.scan_end, previous.get("scan_range")):
            self.scan_start.setValue(int(previous["scan_range"][0]))
            self.scan_end.setValue(int(previous["scan_range"][1]))
            self.rb_scans.setChecked(True)
        elif fits(self.rb_rt, self.rt_start, self.rt_end, previous.get("rt_range")):
            self.rt_start.setValue(float(previous["rt_range"][0]))
            self.rt_end.setValue(float(previous["rt_range"][1]))
            self.rb_rt.setChecked(True)
        elif previous.get("scan_range") or previous.get("rt_range"):
            problems = list(problems or []) + [
                "The earlier scan/RT range does not fit these files; it was reset to all scans."]
        if problems:
            self._show_problems(
                ["The selected MGF options cannot be exported. Choose options that fit these files:"]
                + list(problems))

    # ----- inspection and constraints -------------------------------------------------

    def _inspect_all(self):
        if not self.files:
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            for path in self.files:
                try:
                    self.infos[path] = inspect_mgf_file(path, self.ms_level)
                except Exception as exc:
                    self.inspect_errors[path] = str(exc)
                QApplication.processEvents()
        finally:
            QApplication.restoreOverrideCursor()

    def _level_infos(self):
        return {path: info for path, info in self.infos.items() if info["level_scans"]}

    @staticmethod
    def _mode_works(info, mode):
        state = info["modes"][mode]
        return state["ok"] > 0 or not state["failed"]

    def _apply_constraints(self):
        level = f"MS{self.ms_level}"
        infos = self._level_infos()
        names = lambda paths: ", ".join(os.path.basename(p) for p in paths)
        overview = []
        if not self.files:
            overview.append("Select RAW files to inspect them; options are checked again when you click Run.")
        else:
            overview.append(f"{len(infos)} of {len(self.files)} file(s) contain {level} scans.")
        missing = [p for p in self.infos if p not in infos]
        if missing:
            overview.append(f"No {level} scans (will be skipped): {names(missing)}")
        if self.inspect_errors:
            overview.append(f"Could not be opened: {names(self.inspect_errors)}")
        self.overview_label.setText(self._wrappable("\n".join(overview)))

        problems = []
        if self.files and not infos:
            problems.append(f"None of the selected files contain {level} scans, so there is nothing to export.")
        # Peak modes that fail for any file are disabled.
        model = self.peak_mode.model()
        blocked = {}
        for index in range(self.peak_mode.count()):
            mode = self.peak_mode.itemData(index)
            bad = [p for p, info in infos.items() if not self._mode_works(info, mode)]
            blocked[mode] = bad
            item = model.item(index)
            if item is not None:
                item.setEnabled(not bad)
        usable = [i for i in range(self.peak_mode.count()) if not blocked[self.peak_mode.itemData(i)]]
        if usable and self.peak_mode.currentIndex() not in usable:
            self.peak_mode.setCurrentIndex(usable[0])
        notes = []
        if blocked.get("centroid"):
            notes.append(f"Centroid is unavailable: {level} profile scans in {names(blocked['centroid'])} "
                         "have no centroid data and cannot be centroided.")
        if blocked.get("recorded"):
            notes.append(f"Recorded is unavailable for {names(blocked['recorded'])}.")
        if not usable and infos:
            problems.append(f"No peak mode can read the {level} spectra of these files.")
        self.peak_note.setText(self._wrappable("\n".join(notes)))
        self.peak_note.setVisible(bool(notes))

        # Ranges are limited to what every file containing this level covers.
        range_notes = []
        if infos:
            lo = max(i["first_scan"] for i in infos.values())
            hi = min(i["last_scan"] for i in infos.values())
            self.rb_scans.setEnabled(lo <= hi)
            if lo <= hi:
                self.scan_start.setRange(lo, hi)
                self.scan_end.setRange(lo, hi)
                self.scan_start.setValue(lo)
                self.scan_end.setValue(hi)
                range_notes.append(f"Scans {lo}–{hi} exist in every file.")
            rt_lo = math.floor(max(i["start_rt_minutes"] for i in infos.values()) * 1e4) / 1e4
            rt_hi = math.ceil(min(i["end_rt_minutes"] for i in infos.values()) * 1e4) / 1e4
            self.rb_rt.setEnabled(rt_lo <= rt_hi)
            if rt_lo <= rt_hi:
                self.rt_start.setRange(max(0.0, rt_lo), rt_hi)
                self.rt_end.setRange(max(0.0, rt_lo), rt_hi)
                self.rt_start.setValue(max(0.0, rt_lo))
                self.rt_end.setValue(rt_hi)
                range_notes.append(f"RT {rt_lo:.4f}–{rt_hi:.4f} min is covered by every file.")
        range_notes.append("Ranges apply to every selected RAW file.")
        self.ranges_note.setText(" ".join(range_notes))
        for radio in (self.rb_scans, self.rb_rt):
            if radio.isChecked() and not radio.isEnabled():
                self.rb_all.setChecked(True)

        self._apply_columns()
        self.ok_button.setEnabled(not problems)
        if problems:
            self._show_problems(problems)

    def _apply_columns(self):
        infos = self._level_infos()
        mode = self.peak_mode.currentData()
        if not infos:
            for key in OPTIONAL_PEAK_COLUMNS:
                self.column_boxes[key].setText(self._column_text(key))
            return
        per_file = [set(info["modes"][mode]["arrays"]) for info in infos.values()]
        union = set().union(*per_file)
        everywhere = set.intersection(*per_file)
        for key in OPTIONAL_PEAK_COLUMNS:
            needed = "noise" if key == "signal_to_noise" else key
            cb = self.column_boxes[key]
            if needed not in union:
                cb.setChecked(False)
                cb.setEnabled(False)
                cb.setText(self._column_text(key) + f"  — not available with {mode} peaks")
            else:
                cb.setEnabled(True)
                suffix = "  ✓ found" if needed in everywhere else "  ✓ found in some files (NaN in others)"
                cb.setText(self._column_text(key) + suffix)

    def _show_file_details(self):
        path = self.file_combo.currentData()
        if not path:
            self.inspect_label.setText("")
            return
        if path in self.inspect_errors:
            self.inspect_label.setText(f"Could not inspect {os.path.basename(path)}: {self.inspect_errors[path]}")
            return
        info = self.infos[path]
        approx = "≈" if info["sampled"] else ""
        lines = [
            f"Scans {info['first_scan']}–{info['last_scan']}; "
            f"RT {info['start_rt_minutes']:.4f}–{info['end_rt_minutes']:.4f} min.",
            f"MS{self.ms_level} scans: {approx}{info['level_scans']} "
            f"(sampled: {info['centroid_scans']} centroid, {info['profile_scans']} profile).",
        ]
        for mode in ("centroid", "recorded"):
            state = info["modes"][mode]
            if not info["probed_scans"]:
                break
            if state["ok"]:
                arrays = ", ".join(PEAK_COLUMN_LABELS[a] for a in ("mz", "intensity") + OPTIONAL_PEAK_COLUMNS
                                   if a in state["arrays"])
                text = f"{mode.capitalize()} peaks: {state['ok']}/{info['probed_scans']} test scans read; arrays: {arrays}"
                if state["failed"]:
                    text += f" ({state['failed']} cannot be read and will be skipped)"
            else:
                text = f"{mode.capitalize()} peaks: not possible ({state['error']})"
            lines.append(text)
        if info["example_headers"]:
            lines.append("Example scan header: " + info["example_headers"][0])
        if not info["level_scans"]:
            lines.append(f"No MS{self.ms_level} scans were found in this file; it will be skipped.")
        self.inspect_label.setText("\n".join(lines))

    @staticmethod
    def _wrappable(text):
        # Long RAW names have no spaces; allow line breaks after underscores.
        return str(text).replace("_", "_\u200b")

    def _show_problems(self, problems):
        self.problem_label.setText(self._wrappable(
            "\n".join(f"• {p}" if i else p for i, p in enumerate(problems))))
        self.problem_label.setVisible(True)
        self.scroll.verticalScrollBar().setValue(0)

    # ----- Qt plumbing ---------------------------------------------------------------

    def eventFilter(self, obj, event):
        # A wheel over an unfocused spin box scrolls the dialog instead of
        # silently changing a scan or RT value.
        if event.type() == QEvent.Wheel and isinstance(obj, (QSpinBox, QDoubleSpinBox)) and not obj.hasFocus():
            event.ignore()
            return True
        return super().eventFilter(obj, event)

    def showEvent(self, event):
        super().showEvent(event)
        screen = self.screen().availableGeometry() if self.screen() else None
        if screen is not None:
            self.resize(min(760, screen.width() - 80), min(self.sizeHint().height() + 300, screen.height() - 80))

    @staticmethod
    def _column_text(key):
        text = PEAK_COLUMN_LABELS[key]
        if key == "signal_to_noise":
            text += " (signal-to-noise; needs noise)"
        return text

    def _accept(self):
        scan_range = rt_range = None
        if self.rb_scans.isChecked():
            scan_range = (self.scan_start.value(), self.scan_end.value())
            if scan_range[0] > scan_range[1]:
                self._show_problems(["The first scan must not be after the last scan."])
                return
        elif self.rb_rt.isChecked():
            rt_range = (self.rt_start.value(), self.rt_end.value())
            if rt_range[0] > rt_range[1]:
                self._show_problems(["The RT range start must not be after its end."])
                return
        settings = {
            "ms_level": self.ms_level,
            "acquisition": self.acquisition.currentData() if self.acquisition else "recorded",
            "peak_mode": self.peak_mode.currentData(),
            "columns": [k for k in OPTIONAL_PEAK_COLUMNS if self.column_boxes[k].isChecked()],
            "title_scan_header": self.cb_header.isChecked(),
            "scan_range": scan_range,
            "rt_range": rt_range,
            "overwrite": self.cb_overwrite.isChecked(),
        }
        skip = []
        if self.files:
            QApplication.setOverrideCursor(Qt.WaitCursor)
            try:
                problems, skip = check_mgf_settings(settings, self.files)
            finally:
                QApplication.restoreOverrideCursor()
            if problems:
                self._show_problems(["These options would fail; change them and click OK again:"] + problems)
                return
        settings["skip_files"] = skip
        self.settings = settings
        self.accept()

    @staticmethod
    def summary(settings: dict | None) -> str:
        if not settings:
            return "not configured"
        try:
            text = mgf_exporter_from_settings(settings).describe_settings()
        except ValueError as exc:
            return f"invalid: {exc}"
        if settings.get("skip_files"):
            text += f"; skipping {len(settings['skip_files'])} file(s) without MS{settings['ms_level']} scans"
        return text


class ComparisonSamplePickerDialog(QDialog):
    def __init__(self, files: list[str], parent=None):
        super().__init__(parent)
        self.setWindowTitle("Select samples to compare")
        self.setMinimumSize(760, 420)
        self._files = files
        self.selected: list[str] = []

        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("Select at least 2 samples for the comparison:", self))

        self.listw = QListWidget(self)
        self.listw.setSelectionMode(QListWidget.MultiSelection)
        for fp in files:
            it = QListWidgetItem(fp)
            self.listw.addItem(it)
        lay.addWidget(self.listw, 1)

        btns = QHBoxLayout()
        btn_all = QPushButton("Select all", self)
        btn_clear = QPushButton("Clear", self)
        btn_cancel = QPushButton("Cancel", self)
        btn_ok = QPushButton("OK", self)
        btns.addWidget(btn_all)
        btns.addWidget(btn_clear)
        btns.addStretch(1)
        btns.addWidget(btn_cancel)
        btns.addWidget(btn_ok)
        lay.addLayout(btns)

        btn_all.clicked.connect(self.listw.selectAll)
        btn_clear.clicked.connect(self.listw.clearSelection)
        btn_cancel.clicked.connect(self.reject)
        btn_ok.clicked.connect(self._accept_checked)

    def _accept_checked(self):
        picked = [it.text() for it in self.listw.selectedItems()]
        if len(picked) < 2:
            QMessageBox.critical(self, "Error", "Select at least 2 samples.")
            return
        self.selected = picked
        self.accept()


class SdrfColumnPickerDialog(QDialog):
    CUSTOM_FACTOR = "factor value[custom factor]"

    def __init__(self, headers: list[str], parent=None):
        super().__init__(parent)
        self.setWindowTitle("Add SDRF columns")
        self.setMinimumSize(760, 580)
        self.selected_headers: list[str] = []

        layout = QVBoxLayout(self)
        help_text = QLabel(
            "Search the official SDRF registry, select one or more known column names, "
            "then click Add selected columns.",
            self,
        )
        help_text.setWordWrap(True)
        layout.addWidget(help_text)

        self.search = QLineEdit(self)
        self.search.setPlaceholderText("Search, e.g. disease, treatment, collision energy...")
        layout.addWidget(self.search)

        self.listw = QListWidget(self)
        self.listw.setSelectionMode(QAbstractItemView.ExtendedSelection)
        factor_item = QListWidgetItem(
            f"{self.CUSTOM_FACTOR}    —    Experimental factors"
        )
        factor_item.setData(Qt.UserRole, self.CUSTOM_FACTOR)
        factor_item.setToolTip("Adds factor value[your factor name] after asking for its name.")
        self.listw.addItem(factor_item)
        for header in headers:
            group = column_group(header)
            item = QListWidgetItem(f"{header}    —    {group}")
            item.setData(Qt.UserRole, header)
            item.setToolTip(f"Official SDRF column: {header}")
            self.listw.addItem(item)
        layout.addWidget(self.listw, 1)

        self.count_label = QLabel(self)
        layout.addWidget(self.count_label)

        buttons = QHBoxLayout()
        btn_cancel = QPushButton("Cancel", self)
        btn_add = QPushButton("Add selected columns", self)
        buttons.addStretch(1)
        buttons.addWidget(btn_cancel)
        buttons.addWidget(btn_add)
        layout.addLayout(buttons)

        self.search.textChanged.connect(self._filter_items)
        btn_cancel.clicked.connect(self.reject)
        btn_add.clicked.connect(self._accept_selected)
        self._filter_items("")

    def _filter_items(self, query: str) -> None:
        words = query.casefold().split()
        visible = 0
        for index in range(self.listw.count()):
            item = self.listw.item(index)
            matches = all(word in item.text().casefold() for word in words)
            item.setHidden(not matches)
            if matches:
                visible += 1
        self.count_label.setText(f"{visible} columns shown")

    def _accept_selected(self) -> None:
        self.selected_headers = [
            item.data(Qt.UserRole) for item in self.listw.selectedItems()
        ]
        if not self.selected_headers:
            QMessageBox.information(self, "SDRF columns", "Select at least one column.")
            return
        self.accept()


class SdrfMetadataDialog(QDialog):
    ACQUISITION_METHOD_OPTIONS = (
        ("DDA — Data-dependent acquisition", "DDA"),
        ("DIA — Data-independent acquisition", "DIA"),
        ("PRM — Parallel reaction monitoring", "PRM"),
        ("SRM — Selected reaction monitoring", "SRM"),
    )

    REQUIRED_COLUMNS = [
        ("RAW file", "file", "comment[data file]", False),
        ("source name", "source_name", "source name", False),
        ("assay name", "assay_name", "assay name", False),
        ("characteristics[organism]", "organism", "characteristics[organism]", False),
        ("characteristics[organism part]", "organism_part", "characteristics[organism part]", False),
        ("characteristics[biological replicate]", "biological_replicate", "characteristics[biological replicate]", False),
        ("comment[proteomics data acquisition method]", "acquisition_method", "comment[proteomics data acquisition method]", False),
        ("comment[label]", "label", "comment[label]", False),
        ("comment[cleavage agent details]", "cleavage_agent", "comment[cleavage agent details]", False),
        ("comment[fraction identifier]", "fraction_identifier", "comment[fraction identifier]", False),
        ("comment[technical replicate]", "technical_replicate", "comment[technical replicate]", False),
        ("comment[instrument] (detected; editable)", "instrument_override", "comment[instrument]", False),
    ]

    def __init__(self, files: list[str], detected_instruments=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("SDRF-Proteomics metadata")
        self.setMinimumSize(1050, 620)
        self.files = list(files)
        self.detected_instruments = dict(detected_instruments or {})
        self.payload: dict = {}
        self.columns = list(self.REQUIRED_COLUMNS)
        self.setStyleSheet(
            """
            QDialog {
                background: #0f1115;
                color: #e9eef5;
            }
            QLabel {
                color: #e9eef5;
                font-size: 12px;
            }
            QLineEdit, QComboBox {
                background: #161a22;
                color: #e9eef5;
                border: 1px solid #364158;
                border-radius: 7px;
                padding: 6px 8px;
                selection-background-color: #7a001a;
                selection-color: #ffffff;
            }
            QLineEdit:focus, QComboBox:focus {
                border: 1px solid #c21f45;
            }
            QLineEdit::placeholder {
                color: #8fa0b6;
            }
            QComboBox::drop-down {
                background: #202737;
                border: none;
                border-left: 1px solid #364158;
                border-top-right-radius: 7px;
                border-bottom-right-radius: 7px;
                width: 24px;
            }
            QComboBox QAbstractItemView {
                background: #161a22;
                color: #e9eef5;
                border: 1px solid #364158;
                selection-background-color: #7a001a;
                selection-color: #ffffff;
                outline: none;
            }
            QTableWidget, QListWidget {
                background: #121620;
                alternate-background-color: #171c27;
                color: #e9eef5;
                gridline-color: #30394c;
                border: 1px solid #364158;
                border-radius: 9px;
                selection-background-color: #7a001a;
                selection-color: #ffffff;
                outline: none;
            }
            QTableWidget::item, QListWidget::item {
                color: #e9eef5;
                padding: 6px;
                border: none;
            }
            QTableWidget::item:selected, QListWidget::item:selected {
                background: #7a001a;
                color: #ffffff;
            }
            QHeaderView::section {
                background: #202737;
                color: #ffffff;
                border: none;
                border-right: 1px solid #364158;
                border-bottom: 1px solid #48556f;
                padding: 8px 6px;
                font-weight: 700;
            }
            QTableCornerButton::section {
                background: #202737;
                border: none;
                border-right: 1px solid #364158;
                border-bottom: 1px solid #48556f;
            }
            QPushButton {
                background: #7a001a;
                color: #ffffff;
                border: 1px solid #a00023;
                border-radius: 10px;
                padding: 8px 13px;
                font-weight: 700;
            }
            QPushButton:hover {
                background: #920020;
                border-color: #c21f45;
            }
            QPushButton:pressed {
                background: #600014;
            }
            QScrollBar:vertical, QScrollBar:horizontal {
                background: #0b0d12;
                border: none;
                margin: 0;
            }
            QScrollBar::handle:vertical, QScrollBar::handle:horizontal {
                background: #48556f;
                border-radius: 5px;
                min-height: 24px;
                min-width: 24px;
            }
            QScrollBar::handle:vertical:hover, QScrollBar::handle:horizontal:hover {
                background: #65738e;
            }
            QScrollBar::add-line, QScrollBar::sub-line,
            QScrollBar::add-page, QScrollBar::sub-page {
                background: transparent;
                border: none;
            }
            QToolTip {
                background: #202737;
                color: #ffffff;
                border: 1px solid #48556f;
                padding: 5px;
            }
            """
        )

        layout = QVBoxLayout(self)
        instructions = QLabel(
            "Only required MS-proteomics fields are shown initially. Complete them, then use "
            "Add column for any optional, recommended, or specialized SDRF field. "
            "MetaXtract fills the data filename, instrument, acquisition date, SDRF version, and template. "
            "The instrument is detected from each RAW file and can be edited if correction is needed. "
            "Choose the acquisition method from its dropdown. Trypsin/Lys-C shorthand can be used.",
            self,
        )
        instructions.setWordWrap(True)
        layout.addWidget(instructions)

        self.table = QTableWidget(0, len(self.columns), self)
        self.table.setHorizontalHeaderLabels([column[0] for column in self.columns])
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(True)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(36)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.Interactive)
        header.setStretchLastSection(True)
        self.table.setColumnWidth(0, 280)
        self.table.setColumnWidth(1, 140)
        self.table.setColumnWidth(2, 140)
        for file_path in self.files:
            self._append_row(self._defaults_for_file(file_path))
        layout.addWidget(self.table, 1)

        edit_buttons = QHBoxLayout()
        btn_add = QPushButton("Add sample row", self)
        btn_remove = QPushButton("Remove selected rows", self)
        btn_copy = QPushButton("Copy selected metadata to all rows", self)
        btn_add_column = QPushButton("Add column", self)
        btn_remove_column = QPushButton("Remove optional column", self)
        edit_buttons.addWidget(btn_add)
        edit_buttons.addWidget(btn_remove)
        edit_buttons.addWidget(btn_copy)
        edit_buttons.addWidget(btn_add_column)
        edit_buttons.addWidget(btn_remove_column)
        edit_buttons.addStretch(1)
        layout.addLayout(edit_buttons)

        dialog_buttons = QHBoxLayout()
        btn_cancel = QPushButton("Cancel", self)
        btn_export = QPushButton("Use this metadata", self)
        dialog_buttons.addStretch(1)
        dialog_buttons.addWidget(btn_cancel)
        dialog_buttons.addWidget(btn_export)
        layout.addLayout(dialog_buttons)

        btn_add.clicked.connect(self._add_sample_row)
        btn_remove.clicked.connect(self._remove_selected_rows)
        btn_copy.clicked.connect(self._copy_selected_metadata)
        btn_add_column.clicked.connect(self._add_columns)
        btn_remove_column.clicked.connect(self._remove_optional_column)
        btn_cancel.clicked.connect(self.reject)
        btn_export.clicked.connect(self._accept_metadata)

    def _defaults_for_file(self, file_path: str) -> dict:
        base = os.path.splitext(os.path.basename(file_path))[0]
        return {
            "file": file_path,
            "source_name": base,
            "assay_name": base,
            "organism": "",
            "organism_part": "not available",
            "biological_replicate": "1",
            "acquisition_method": "",
            "label": "",
            "cleavage_agent": "",
            "fraction_identifier": "1",
            "technical_replicate": "1",
            "instrument_override": self.detected_instruments.get(file_path, ""),
        }

    def _append_row(self, values: dict) -> None:
        row_index = self.table.rowCount()
        self.table.insertRow(row_index)
        for column_index, (_, key, _, _) in enumerate(self.columns):
            value = str(values.get(key, ""))
            if key == "file":
                combo = QComboBox(self.table)
                combo.addItems(self.files)
                combo.setCurrentText(value)
                self.table.setCellWidget(row_index, column_index, combo)
            elif key == "acquisition_method":
                combo = QComboBox(self.table)
                combo.addItem("Select acquisition method", "")
                for label, method in self.ACQUISITION_METHOD_OPTIONS:
                    combo.addItem(label, method)
                self._set_combo_value(combo, value)
                self.table.setCellWidget(row_index, column_index, combo)
            else:
                self.table.setItem(row_index, column_index, QTableWidgetItem(value))

    @staticmethod
    def _set_combo_value(combo: QComboBox, value: str) -> None:
        target = normalize_acquisition_method(value)
        for item_index in range(combo.count()):
            item_value = combo.itemData(item_index)
            if item_value is None:
                item_value = combo.itemText(item_index)
            if normalize_acquisition_method(item_value) == target:
                combo.setCurrentIndex(item_index)
                return
        combo.setCurrentIndex(0)

    def _value(self, row_index: int, column_index: int) -> str:
        widget = self.table.cellWidget(row_index, column_index)
        if isinstance(widget, QComboBox):
            item_value = widget.currentData()
            if item_value is not None:
                return str(item_value).strip()
            return widget.currentText().strip()
        item = self.table.item(row_index, column_index)
        return item.text().strip() if item is not None else ""

    def _row_values(self, row_index: int) -> dict:
        return {
            key: self._value(row_index, column_index)
            for column_index, (_, key, _, _) in enumerate(self.columns)
        }

    def _add_sample_row(self) -> None:
        source_row = self.table.currentRow()
        if source_row >= 0:
            values = self._row_values(source_row)
            values["source_name"] = ""
            values["label"] = ""
            for _, key, header, removable in self.columns:
                if removable and header.startswith("factor value["):
                    values[key] = ""
        else:
            values = self._defaults_for_file(self.files[0])
        self._append_row(values)
        self.table.setCurrentCell(self.table.rowCount() - 1, 1)

    def _remove_selected_rows(self) -> None:
        selected_rows = sorted({index.row() for index in self.table.selectedIndexes()}, reverse=True)
        for row_index in selected_rows:
            self.table.removeRow(row_index)

    def _copy_selected_metadata(self) -> None:
        source_row = self.table.currentRow()
        if source_row < 0:
            QMessageBox.information(self, "SDRF metadata", "Select a row to copy first.")
            return
        values = self._row_values(source_row)
        for row_index in range(self.table.rowCount()):
            if row_index == source_row:
                continue
            for column_index in range(3, len(self.columns)):
                key = self.columns[column_index][1]
                widget = self.table.cellWidget(row_index, column_index)
                if isinstance(widget, QComboBox):
                    self._set_combo_value(widget, values.get(key, ""))
                    continue
                item = self.table.item(row_index, column_index)
                if item is None:
                    item = QTableWidgetItem()
                    self.table.setItem(row_index, column_index, item)
                item.setText(values.get(key, ""))

    def _add_columns(self) -> None:
        existing_headers = [column[2] for column in self.columns]
        picker = SdrfColumnPickerDialog(
            available_sdrf_columns(existing_headers),
            self,
        )
        if picker.exec() != QDialog.Accepted:
            return

        for selected_header in picker.selected_headers:
            header = selected_header
            if header == SdrfColumnPickerDialog.CUSTOM_FACTOR:
                factor_name, accepted = QInputDialog.getText(
                    self,
                    "Experimental factor",
                    "Factor name (for example: disease, treatment, time):",
                )
                factor_name = factor_name.strip().casefold()
                if not accepted:
                    continue
                if not factor_name or any(char in factor_name for char in "[]\t\r\n"):
                    QMessageBox.critical(
                        self,
                        "Invalid factor name",
                        "Enter a factor name without brackets, tabs, or line breaks.",
                    )
                    continue
                header = f"factor value[{factor_name}]"

            if header in {column[2] for column in self.columns}:
                QMessageBox.information(
                    self,
                    "SDRF columns",
                    f"{header} is already present.",
                )
                continue
            self._append_optional_column(header)

    def _append_optional_column(self, header: str) -> None:
        column_index = self.table.columnCount()
        self.table.insertColumn(column_index)
        self.columns.append((header, header, header, True))
        header_item = QTableWidgetItem(header)
        header_item.setToolTip(f"SDRF column: {header}")
        self.table.setHorizontalHeaderItem(column_index, header_item)
        self.table.setColumnWidth(column_index, max(180, min(360, len(header) * 8)))
        for row_index in range(self.table.rowCount()):
            self.table.setItem(row_index, column_index, QTableWidgetItem(""))
        self.table.setCurrentCell(0, column_index)

    def _remove_optional_column(self) -> None:
        column_index = self.table.currentColumn()
        if column_index < 0:
            QMessageBox.information(self, "SDRF columns", "Select a column first.")
            return
        label, _, header, removable = self.columns[column_index]
        if not removable:
            QMessageBox.information(
                self,
                "SDRF columns",
                f"{label} is a required column and cannot be removed.",
            )
            return
        self.table.removeColumn(column_index)
        self.columns.pop(column_index)

    def _accept_metadata(self) -> None:
        rows = [self._row_values(row_index) for row_index in range(self.table.rowCount())]
        extra_columns = [header for _, _, header, removable in self.columns if removable]
        errors = validate_sdrf_metadata(
            rows,
            self.files,
            extra_columns=extra_columns,
        )
        if errors:
            shown = errors[:12]
            if len(errors) > len(shown):
                shown.append(f"...and {len(errors) - len(shown)} more errors")
            QMessageBox.critical(self, "Invalid SDRF metadata", "\n".join(shown))
            return
        self.payload = {
            "factor_name": "",
            "extra_columns": extra_columns,
            "rows": rows,
        }
        self.accept()

class MetaXtract_GUI(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"MetaXtract {VERSION}")
        self.setMinimumSize(1020, 760)
        self._thread: QThread | None = None
        self._worker: _ExtractionWorker | None = None
        self.selected_files: list[str] = []

        self.setStyleSheet( #https://doc.qt.io/qt-6/stylesheet-examples.html
            """
            QMainWindow { background: #0f1115; }
            QLabel, QCheckBox { color: #e9eef5; font-size: 12px; }
            QLineEdit {
                background: #161a22; color: #e9eef5; border: 1px solid #2a3242;
                border-radius: 10px; padding: 7px 10px;
            }
            QPushButton {
                background: #7a001a; color: #ffffff; border: 1px solid #a00023;
                border-radius: 12px; padding: 9px 14px; font-weight: 700;
            }
            QPushButton:hover { background: #920020; }
            QPushButton:disabled { background: #2a3242; border: 1px solid #2a3242; color: #8fa0b6; }
            QGroupBox {
                border: 1px solid #2a3242; border-radius: 14px; margin-top: 10px;
                padding: 10px;
            }
            QGroupBox::title {
                subcontrol-origin: margin;
                left: 12px;
                padding: 0 6px;
                color: #ffffff;
                font-weight: 900;
            }
            QProgressBar {
                border: 1px solid #2a3242; border-radius: 10px;
                text-align: center; color: #e9eef5; background: #161a22; height: 18px;
            }
            QProgressBar::chunk { background: #7a001a; border-radius: 10px; }
            QScrollArea { border: none; background: transparent; }
            QScrollArea QWidget { background: transparent; }
            QScrollArea QWidget#qt_scrollarea_viewport { background: #0b0d12; border-radius: 12px; }
            QGroupBox { background: #0b0d12; }
            QCheckBox { spacing: 10px; }
            QCheckBox::indicator { width: 16px; height: 16px; }
            QCheckBox::indicator:unchecked { border: 1px solid #2a3242; background: #161a22; border-radius: 4px; }
            QCheckBox::indicator:checked { border: 1px solid #a00023; background: #7a001a; border-radius: 4px; }
            QTextEdit {
                background: #0b0d12; color: #e9eef5; border: 1px solid #2a3242;
                border-radius: 12px; padding: 8px;
            }
            """
            + MESSAGE_BOX_STYLE
        )

        root = QWidget(self)
        self.setCentralWidget(root)
        main = QVBoxLayout(root)
        main.setContentsMargins(16, 16, 16, 16)
        main.setSpacing(12)

        gb_io = QGroupBox("Inputs", self)
        io = QVBoxLayout(gb_io)

        r1 = QHBoxLayout()
        self.file_field = QLineEdit(self)
        self.file_field.setReadOnly(True)
        btn_files = QPushButton("Select RAW files", self)
        btn_files.clicked.connect(self.select_files)
        r1.addWidget(QLabel("RAW files", self))
        r1.addWidget(self.file_field, 1)
        r1.addWidget(btn_files)
        io.addLayout(r1)

        r2 = QHBoxLayout()
        self.output_field = QLineEdit(self)
        btn_out = QPushButton("Select output dir", self)
        btn_out.clicked.connect(self.select_output_dir)
        r2.addWidget(QLabel("Output dir", self))
        r2.addWidget(self.output_field, 1)
        r2.addWidget(btn_out)
        io.addLayout(r2)

        main.addWidget(gb_io)

        gb_opt = QGroupBox("Outputs", self)
        opt = QVBoxLayout(gb_opt)
        self.cb_file_details = QCheckBox("File-based Details", self)
        self.cb_ms_method = QCheckBox("MS-Method", self)
        self.cb_lc_method = QCheckBox("LC-Method", self)
        self.cb_plotly = QCheckBox("Visualisations", self)
        self.cb_ms2_peaklist = QCheckBox("Export MS2 extended peak list (parquet)", self)
        self.cb_ms1_peaklist = QCheckBox("Export MS1 peak list (parquet)", self)
        self.cb_ms2_technical_details = QCheckBox("Export MS2 technical details", self)
        self.cb_ms1_technical_details = QCheckBox("Export MS1 technical details", self)
        self.cb_sdrf = QCheckBox("Export SDRF-Proteomics metadata (.sdrf.tsv)", self)
        # MGF conversion: one checkbox per MS level; each opens an options dialog.
        self.mgf_settings: dict[int, dict] = {}
        self.cb_mgf_levels: dict[int, QCheckBox] = {}
        self.mgf_option_buttons: dict[int, QPushButton] = {}
        self.mgf_summaries: dict[int, QLabel] = {}
        for level in (2, 1):
            cb = QCheckBox(f"Convert to MGF (MS{level})", self)
            button = QPushButton("Options…", self)
            button.setEnabled(False)
            label = QLabel("", self)
            label.setWordWrap(True)
            label.setVisible(False)
            cb.toggled.connect(lambda checked, level=level: self._mgf_selection_changed(level, checked))
            button.clicked.connect(lambda _checked=False, level=level: self._configure_mgf(level))
            self.cb_mgf_levels[level] = cb
            self.mgf_option_buttons[level] = button
            self.mgf_summaries[level] = label
        #self.cb_hdf5 = QCheckBox("AnnData (HDF5 .h5ad) [MS2 only]", self)
        
        self.cb_multi_cmp = QCheckBox("Multi-sample comparison (choose 2 or more samples)", self)
        self.cb_multi_cmp.setEnabled(True)
        opt.addWidget(self.cb_multi_cmp)
        opt.addWidget(self.cb_file_details)
        opt.addWidget(self.cb_ms_method)
        opt.addWidget(self.cb_lc_method)
        opt.addWidget(self.cb_plotly)
        opt.addWidget(self.cb_ms2_peaklist)
        opt.addWidget(self.cb_ms1_peaklist)
        opt.addWidget(self.cb_ms2_technical_details)
        opt.addWidget(self.cb_ms1_technical_details)
        opt.addWidget(self.cb_sdrf)
        for level in (2, 1):
            row = QHBoxLayout()
            row.addWidget(self.cb_mgf_levels[level])
            row.addWidget(self.mgf_option_buttons[level])
            row.addStretch(1)
            opt.addLayout(row)
            opt.addWidget(self.mgf_summaries[level])
        #opt.addWidget(self.cb_hdf5)
        main.addWidget(gb_opt)

        gb_cols = QGroupBox("Scan Header Columns", self)
        cols = QHBoxLayout(gb_cols)

        self.scan_header_options = []
        ms2_box = QGroupBox("MS2", self)
        ms2_l = QVBoxLayout(ms2_box)
        ms2_buttons = QHBoxLayout()
        ms2_select_all = QPushButton("Select All (MS2)", self)
        ms2_clear_selection = QPushButton("Clear Selection (MS2)", self)
        ms2_select_all.clicked.connect(lambda: [cb.setChecked(True) for cb in self.scan_header_options])
        ms2_clear_selection.clicked.connect(lambda: [cb.setChecked(False) for cb in self.scan_header_options])
        ms2_buttons.addWidget(ms2_select_all)
        ms2_buttons.addWidget(ms2_clear_selection)
        ms2_l.addLayout(ms2_buttons)
        ms2_scroll = QScrollArea(self)
        ms2_scroll.setWidgetResizable(True)
        ms2_inner = QWidget(self)
        ms2_inner_l = QVBoxLayout(ms2_inner)

        ms2_cols = [
            "Total Ion Current", "Total Number of Peaks", "thermo_Number of Channels", "Sampling Frequency",
            "Collision Energy", "Scan Start Time (min)", "Scan Window m/z Range", "Selected Ion Intensity",
            "Filter String", "Scan Mode", "thermo_AGC", "thermo_Micro Scan Count", "Ion Injection Time (ms)",
            "thermo_Elapsed Scan Time (sec)", "Dissociation Method", "Mass Analyzer Type", "Detector Type",
            "Base Peak m/z", "thermo_Average Scan by Inst", "thermo_Orbitrap Resolution", "thermo_API Process Delay",
            "thermo_Dependency Type", "thermo_Multi Inject Info", "Base Peak Intensity", "thermo_Master Scan Number",
            "Experimental Precursor Monoisotopic m/z", "Charge State", "Normalized Collision Energy (%)", "Collision Energy (eV)",
            "Isolation Window Width (m/z)", "thermo_Access ID", "thermo_Conversion Parameter I", "thermo_Conversion Parameter A",
            "thermo_Conversion Parameter B", "thermo_Conversion Parameter C", "thermo_Conversion Parameter D",
            "thermo_Conversion Parameter E", "thermo_Temperature Comp. (ppm)", "thermo_RF Comp. (ppm)",
            "thermo_Space Charge Comp. (ppm)", "thermo_Resolution Comp. (ppm)", "thermo_Number of LM Found",
            "thermo_LM Correction (ppm)", "thermo_RawOvFtT", "thermo_Injection t0", "thermo_Reagent Ion Injection Time (ms)",
            "thermo_FAIMS Voltage On", "FAIMS Compensation Voltage",
        ]
        for c in ms2_cols:
            cb = QCheckBox(c, self)
            self.scan_header_options.append(cb)
            ms2_inner_l.addWidget(cb)
        ms2_inner_l.addItem(QSpacerItem(10, 10, QSizePolicy.Minimum, QSizePolicy.Expanding))
        ms2_scroll.setWidget(ms2_inner)
        ms2_l.addWidget(ms2_scroll)

        self.scan_header_options_ms1 = []
        ms1_box = QGroupBox("MS1", self)
        ms1_l = QVBoxLayout(ms1_box)
        ms1_buttons = QHBoxLayout()
        ms1_select_all = QPushButton("Select All (MS1)", self)
        ms1_clear_selection = QPushButton("Clear Selection (MS1)", self)
        ms1_select_all.clicked.connect(lambda: [cb.setChecked(True) for cb in self.scan_header_options_ms1])
        ms1_clear_selection.clicked.connect(lambda: [cb.setChecked(False) for cb in self.scan_header_options_ms1])
        ms1_buttons.addWidget(ms1_select_all)
        ms1_buttons.addWidget(ms1_clear_selection)
        ms1_l.addLayout(ms1_buttons)
        ms1_scroll = QScrollArea(self)
        ms1_scroll.setWidgetResizable(True)
        ms1_inner = QWidget(self)
        ms1_inner_l = QVBoxLayout(ms1_inner)

        ms1_cols = [
            "Ion Injection Time (ms)", "Total Number of Peaks", "Total Ion Current",
            "Scan Start Time (min)", "Base Peak Intensity", "Base Peak m/z",
            "Scan Mode", "thermo_Multi Inject Info", "thermo_Multiple Injection",
        ]
        for c in ms1_cols:
            cb = QCheckBox(c, self)
            self.scan_header_options_ms1.append(cb)
            ms1_inner_l.addWidget(cb)
        ms1_inner_l.addItem(QSpacerItem(10, 10, QSizePolicy.Minimum, QSizePolicy.Expanding))
        ms1_scroll.setWidget(ms1_inner)
        ms1_l.addWidget(ms1_scroll)

        cols.addWidget(ms2_box, 1)
        cols.addWidget(ms1_box, 1)
        main.addWidget(gb_cols, 1)

        gb_run = QGroupBox("Run", self)
        run = QVBoxLayout(gb_run)
        self.progress_bar = QProgressBar(self)
        self.progress_bar.setRange(0, 100)
        run.addWidget(self.progress_bar)
        self.progress_label = QLabel("Ready", self)
        self.progress_label.setWordWrap(True)
        run.addWidget(self.progress_label)

        rr = QHBoxLayout()
        self.btn_run = QPushButton("Run", self)
        self.btn_run.clicked.connect(self.extract_information)
        self.btn_stop = QPushButton("Stop", self)
        self.btn_stop.clicked.connect(self.stop_processing)
        self.btn_stop.setEnabled(False)
        rr.addStretch(1)
        rr.addWidget(self.btn_stop)
        rr.addWidget(self.btn_run)
        run.addLayout(rr)

        main.addWidget(gb_run)

    def show_error(self, msg: str):
        QMessageBox.critical(self, "Error", str(msg))

    def _detect_sdrf_instruments(self, files: list[str]) -> tuple[dict[str, str], list[str]]:
        detected = {}
        failures = []
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            for file_path in files:
                raw_parser = None
                try:
                    raw_parser = MetaXtract(file_path)
                    instrument = normalize_instrument(raw_instrument_name(raw_parser))
                    if instrument:
                        detected[file_path] = instrument
                    else:
                        failures.append(file_path)
                except Exception:
                    failures.append(file_path)
                finally:
                    if raw_parser is not None:
                        safe_call(lambda: raw_parser.CloseRAWFile(), None)
        finally:
            QApplication.restoreOverrideCursor()
        return detected, failures

    def _mgf_selection_changed(self, level, enabled):
        self.mgf_option_buttons[level].setEnabled(enabled)
        self.mgf_summaries[level].setVisible(enabled)
        if not enabled:
            return
        if not self.selected_files:
            self.select_files()
        if not self._configure_mgf(level):
            self.cb_mgf_levels[level].setChecked(False)

    def _configure_mgf(self, level) -> bool:
        dlg = MGFOptionsDialog(level, list(self.selected_files or []), self.mgf_settings.get(level), self)
        if dlg.exec() != QDialog.Accepted or dlg.settings is None:
            return level in self.mgf_settings and self.cb_mgf_levels[level].isChecked()
        self.mgf_settings[level] = dlg.settings
        self.mgf_summaries[level].setText("    " + MGFOptionsDialog.summary(dlg.settings))
        return True

    def select_files(self):
        files, _ = QFileDialog.getOpenFileNames(self, "Select RAW files", "", "RAW Files (*.raw *.RAW);;All Files (*)")
        if files:
            self.selected_files = files
            self.file_field.setText("; ".join(map(str, files)))

    def select_output_dir(self):
        d = QFileDialog.getExistingDirectory(self, "Select output directory")
        if d:
            self.output_field.setText(d)

    @Slot()
    def _on_done(self):
        if getattr(self, "log_window", None) is not None:
            self.log_window.append_log("Done.")
        self.btn_run.setEnabled(True)
        self.btn_stop.setEnabled(False)
        self._shutdown_thread(wait=True)

    @Slot(str)
    def _on_fail(self, msg: str):
        self.btn_run.setEnabled(True)
        self.btn_stop.setEnabled(False)
        self.show_error(msg)
        self._shutdown_thread(wait=True)

    def _shutdown_thread(self, wait: bool, force: bool = False, timeout_ms: int = 5000) -> bool:
        t = self._thread
        w = self._worker

        if w is not None:
            try:
                w.stop()
            except Exception:
                pass

        if t is not None:
            try:
                t.requestInterruption()
            except Exception:
                pass
            try:
                t.quit()
            except Exception:
                pass

            if wait and QThread.currentThread() != t:
                if force:
                    t.wait(timeout_ms)
                else:
                    t.wait()

            if force and t.isRunning():
                try:
                    t.terminate()
                    t.wait(1000)
                except Exception:
                    pass

            if force and t.isRunning():
                os._exit(0)

            if t.isRunning():
                return False

            t.deleteLater()

        self._thread = None
        self._worker = None
        return True

    def stop_processing(self):
        if self._worker is not None:
            try:
                self._worker.stop()
            except Exception:
                pass
        self.btn_stop.setEnabled(False)

    def request_shutdown(self, wait: bool = True, force: bool = False) -> bool:
        if self._thread is not None and self._thread.isRunning():
            self.stop_processing()
            return self._shutdown_thread(wait=wait, force=force)
        return True

    def extract_information(self):
        selected_files = getattr(self, "selected_files", None)
        output_dir_raw = self.output_field.text().strip()

        selected_options = []
        if self.cb_file_details.isChecked():
            selected_options.append("File-based Details")
        if self.cb_ms_method.isChecked():
            selected_options.append("MS-Method")
        if self.cb_lc_method.isChecked():
            selected_options.append("LC-Method")

        plotly_enabled = self.cb_plotly.isChecked()
        ms2_peaklist_export = self.cb_ms2_peaklist.isChecked()
        ms1_peaklist_export = self.cb_ms1_peaklist.isChecked()
        ms2_technical_details_export = self.cb_ms2_technical_details.isChecked()
        ms1_technical_details_export = self.cb_ms1_technical_details.isChecked()
        sdrf_enabled = self.cb_sdrf.isChecked()
        #hdf5_export = self.cb_hdf5.isChecked()
        hdf5_export = False
        export_fmt = None

        if not selected_files:
            self.show_error("Select at least one RAW file.")
            return
        if not output_dir_raw:
            self.show_error("Select an output directory.")
            return
        
        multi_cmp = self.cb_plotly.isChecked() and self.cb_multi_cmp.isChecked()
        cmp_files = None
        
        if multi_cmp:
            if len(selected_files) < 2:
                self.show_error("Multi sample comparison requires at least 2 selected RAW files.")
                return
            if len(selected_files) == 2:
                cmp_files = list(selected_files)
            else:
                dlg = ComparisonSamplePickerDialog(list(selected_files), self)
                if dlg.exec() != QDialog.Accepted:
                    return
                cmp_files = dlg.selected

        # Check MGF options against the files about to run; reopen the options
        # dialog, with the reasons, instead of starting a conversion that fails.
        mgf_settings = []
        mgf_files = list(cmp_files if (multi_cmp and cmp_files) else selected_files)
        for level in (2, 1):
            if not self.cb_mgf_levels[level].isChecked():
                continue
            settings = self.mgf_settings.get(level)
            if settings is None:
                problems = [f"Choose the MGF MS{level} options."]
            else:
                QApplication.setOverrideCursor(Qt.WaitCursor)
                try:
                    problems, skip = check_mgf_settings(settings, mgf_files)
                finally:
                    QApplication.restoreOverrideCursor()
            if problems:
                dlg = MGFOptionsDialog(level, mgf_files, settings, self, problems=problems)
                if dlg.exec() != QDialog.Accepted or dlg.settings is None:
                    return
                settings = dlg.settings
            else:
                settings = dict(settings, skip_files=skip)
            self.mgf_settings[level] = settings
            self.mgf_summaries[level].setText("    " + MGFOptionsDialog.summary(settings))
            mgf_settings.append(settings)

        sdrf_payload = None
        if sdrf_enabled:
            processed_files = cmp_files if (multi_cmp and cmp_files) else selected_files
            detected_instruments, detection_failures = self._detect_sdrf_instruments(
                list(processed_files)
            )
            if detection_failures:
                failed_names = "\n".join(os.path.basename(path) for path in detection_failures)
                QMessageBox.warning(
                    self,
                    "Instrument model not detected",
                    "MetaXtract could not prefill comment[instrument] for:\n"
                    f"{failed_names}\n\nEnter the instrument model manually for those rows.",
                )
            dlg = SdrfMetadataDialog(
                list(processed_files),
                detected_instruments=detected_instruments,
                parent=self,
            )
            if dlg.exec() != QDialog.Accepted:
                return
            sdrf_payload = dlg.payload

        if self._thread is not None and self._thread.isRunning():
            self.show_error("Processing already running.")
            return

        scan_header_options_ms2 = [cb.text() for cb in self.scan_header_options if cb.isChecked()]
        scan_header_options_ms1 = [cb.text() for cb in self.scan_header_options_ms1 if cb.isChecked()]

        self.log_window = LogWindow(self)
        self.log_window.show()

        self.progress_bar.setValue(0)
        self.progress_label.setText("Starting")
        self.btn_run.setEnabled(False)
        self.btn_stop.setEnabled(True)

        self._thread = QThread()
        self._worker = _ExtractionWorker(
            selected_files=selected_files,
            output_dir_raw=output_dir_raw,
            selected_options=selected_options,
            selected_header_options_ms2=scan_header_options_ms2,
            selected_header_options_ms1=scan_header_options_ms1,
            plotly_enabled=plotly_enabled,
            export_fmt=export_fmt,
            multi_cmp=multi_cmp,
            cmp_files=cmp_files,
            sdrf_payload=sdrf_payload,
            hdf5_export=hdf5_export, 
            ms2_peaklist_export=ms2_peaklist_export,
            ms1_peaklist_export=ms1_peaklist_export,
            ms2_technical_details_export=ms2_technical_details_export,
            ms1_technical_details_export=ms1_technical_details_export,
            mgf_settings=mgf_settings,
        )
        self._worker.moveToThread(self._thread)

        self._thread.started.connect(self._worker.run)
        self._worker.progress.connect(self.progress_bar.setValue, Qt.QueuedConnection)
        self._worker.progress_text.connect(self.progress_label.setText, Qt.QueuedConnection)
        self._worker.log.connect(self.log_window.append_log, Qt.QueuedConnection)
        self._worker.finished.connect(self._on_done, Qt.QueuedConnection)
        self._worker.failed.connect(self._on_fail, Qt.QueuedConnection)
        self._thread.finished.connect(self._worker.deleteLater)

        self._thread.start()

    def closeEvent(self, event):
        self.request_shutdown(wait=True, force=True)
        event.accept()


def install_shutdown_handlers(app: QApplication, window: MetaXtract_GUI) -> None:
    timer = QTimer(app)
    timer.start(200)
    timer.timeout.connect(lambda: None)
    app._metaxtract_signal_timer = timer

    shutting_down = False

    def handle_signal(signum, _frame):
        nonlocal shutting_down
        if shutting_down:
            os._exit(128 + int(signum))
        shutting_down = True
        window.request_shutdown(wait=True, force=True)
        app.quit()

    handled_signals = [signal.SIGINT, signal.SIGTERM]
    if hasattr(signal, "SIGBREAK"):
        handled_signals.append(signal.SIGBREAK)

    for sig in handled_signals:
        try:
            signal.signal(sig, handle_signal)
        except (OSError, ValueError):
            pass

    app.aboutToQuit.connect(lambda: window.request_shutdown(wait=True, force=True))


def main():
    app = QApplication(sys.argv)
    app.setFont(QFont("Segoe UI", 10))
    app.setStyleSheet(MESSAGE_BOX_STYLE)
    w = MetaXtract_GUI()
    install_shutdown_handlers(app, w)
    w.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
