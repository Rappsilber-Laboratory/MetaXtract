# python .\main.py --config .\config.yml
#pyinstaller --noconfirm --onedir --console --name MetaXtract   --icon assets/icon.ico   --add-data "os_data;os_data"   --add-data "assets;assets"   --hidden-import=clr --hidden-import=System --hidden-import=pythonnet   --hidden-import=matplotlib.backends.backend_pdf --hidden-import=matplotlib.backends   --collect-all PySide6   --collect-all h5py   --collect-submodules h5py   --exclude-module PyQt6 --exclude-module PyQt6.sip --exclude-module PyQt6.QtCore --exclude-module PyQt6.QtGui --exclude-module PyQt6.QtWidgets   main.py
from __future__ import annotations

import sys
import argparse
from pathlib import Path

from version import VERSION


def _is_cli(args: argparse.Namespace) -> bool:
    return any(
        [
            bool(getattr(args, "config", None)),
            bool(getattr(args, "input", None)),
            bool(getattr(args, "output_dir", None)),
            bool(getattr(args, "file_based_details", False)),
            bool(getattr(args, "ms_method", False)),
            bool(getattr(args, "lc_method", False)),
            bool(getattr(args, "graphical_representation", False)),
            bool(getattr(args, "complete_ms1", False)),
            bool(getattr(args, "complete_ms2", False)),
            bool(getattr(args, "convert_mgf", False)),
            bool(getattr(args, "ms2_peaklist_export", False)),
            bool(getattr(args, "ms1_peaklist_export", False)),
            bool(getattr(args, "sdrf_draft", False)),
            bool(getattr(args, "sdrf_metadata", None)),
            bool(getattr(args, "sdrf_template_out", None)),
        ]
    )


def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=f"MetaXtract {VERSION}")
    p.add_argument("--version", action="version", version=f"MetaXtract {VERSION}")

    p.add_argument("--config", type=str, help="Path to YAML configuration file")

    p.add_argument("--input", nargs="+", help="Path(s) to RAW files (overrides config io.input)")
    p.add_argument("--output-dir", dest="output_dir", help="Output directory (overrides config io.output_dir)")

    p.add_argument("--convert-mgf", action="store_true",
                   help="Convert RAW spectra to MGF (MS2 by default; see --mgf-ms-levels)")
    p.add_argument("--mgf-ms-levels", type=int, nargs="+", choices=(1, 2), default=None,
                   help="MS levels to export: 2 writes <sample>.mgf, 1 writes <sample>_MS1.mgf (default: 2)")
    p.add_argument("--mgf-columns", nargs="+", default=None,
                   choices=("resolution", "noise", "baseline", "charge", "signal_to_noise"),
                   help="Extra per-peak columns after m/z and intensity; signal_to_noise is intensity/noise")
    p.add_argument("--mgf-scan-range", type=int, nargs=2, metavar=("FIRST", "LAST"), default=None,
                   help="Export only scans FIRST..LAST (inclusive; equal values export one scan)")
    p.add_argument("--mgf-rt-range", type=float, nargs=2, metavar=("START", "END"), default=None,
                   help="Export only scans with retention time START..END minutes (inclusive)")
    p.add_argument("--mgf-no-scan-header", action="store_true",
                   help="Do not add the scan header (filter string) to MGF TITLE lines")
    p.add_argument("--mgf-acquisition", choices=("recorded", "dda", "dia"), default=None,
                   help="MGF precursor policy: recorded (default), dda, or dia window spectra")
    p.add_argument("--mgf-peak-mode", choices=("centroid", "recorded"), default=None,
                   help="MGF peaks: centroid (default) or recorded (preserve profile points and zeros)")
    p.add_argument("--mgf-overwrite", action="store_true", help="Allow replacement of existing MGF outputs")

    p.add_argument("--file-based-details", dest="file_based_details", action="store_true", help="Extract file-based details")
    p.add_argument("--ms-method", dest="ms_method", action="store_true", help="Extract MS method")
    p.add_argument("--lc-method", dest="lc_method", action="store_true", help="Extract LC method")
    p.add_argument(
        "--hdf5-export",
        dest="hdf5_export",
        action="store_true",
        help="Export MS2 as AnnData HDF5 (.h5ad)",
    )

    p.add_argument(
        "--graphical-representation",
        dest="graphical_representation",
        action="store_true",
        help="Generate HTML visualisations",
    )

    p.add_argument("--complete-ms1", dest="complete_ms1", action="store_true", help="Select all MS1 scan header columns")
    p.add_argument("--complete-ms2", dest="complete_ms2", action="store_true", help="Select all MS2 scan header columns")
    p.add_argument("--ms2-peaklist-export", dest="ms2_peaklist_export", action="store_true", help="Export MS2 extended peak list as Parquet",)
    p.add_argument("--ms1-peaklist-export", dest="ms1_peaklist_export", action="store_true", help="Export MS1 peak list as Parquet",)
    p.add_argument("--ms2-technical-details-export", dest="ms2_technical_details_export", action="store_true", help="Export MS2 technical details CSV")
    p.add_argument("--ms1-technical-details-export", dest="ms1_technical_details_export", action="store_true", help="Export MS1 technical details CSV")
    p.add_argument(
        "--sdrf-draft",
        dest="sdrf_draft",
        action="store_true",
        help="Write a draft SDRF TSV during the CLI run with only RAW-derived fields filled",
    )
    p.add_argument(
        "--sdrf-metadata",
        dest="sdrf_metadata",
        help="Path to a user-filled SDRF metadata TSV for CLI export",
    )
    p.add_argument(
        "--sdrf-template-out",
        dest="sdrf_template_out",
        help="Write a fillable SDRF metadata TSV template for the selected inputs and exit",
    )

    return p


def main() -> None:
    parser = build_arg_parser()
    args, _unknown = parser.parse_known_args()

    if _is_cli(args):
        from cli_parser import run_cli

        run_cli(args)
        return

    if sys.platform == "win32":
        try:
            import ctypes

            ctypes.windll.user32.ShowWindow(ctypes.windll.kernel32.GetConsoleWindow(), 0)
        except Exception:
            pass

    from PySide6.QtWidgets import QApplication
    from PySide6.QtGui import QIcon

    from gui import MetaXtract_GUI, install_shutdown_handlers

    app = QApplication(sys.argv)

    icon_path = Path(__file__).parent / "assets" / "icon.ico"
    app.setWindowIcon(QIcon(str(icon_path)))
    window = MetaXtract_GUI()
    install_shutdown_handlers(app, window)
    window.resize(650, 800)
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
