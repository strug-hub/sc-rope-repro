"""Register the TrueType faces used by the simulation figure scripts."""
import os
from pathlib import Path

from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont


FAMILIES = (
    ("Arial.ttf", "Arial Bold.ttf", "Georgia.ttf"),
    ("arial.ttf", "arialbd.ttf", "georgia.ttf"),
    ("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf", "LiberationSerif-Regular.ttf"),
    ("DejaVuSans.ttf", "DejaVuSans-Bold.ttf", "DejaVuSerif.ttf"),
)


def register_plot_fonts(regular_tag, bold_tag, serif_tag=None):
    configured = os.environ.get("SCROPE_FONT_DIR")
    if configured:
        roots = [Path(configured).expanduser()]
    else:
        roots = [Path("/System/Library/Fonts/Supplemental"),
                 Path("/usr/local/share/fonts"), Path("/usr/share/fonts"),
                 Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local/share")) / "fonts"]
    for root in roots:
        if not root.is_dir():
            continue
        for regular, bold, serif in FAMILIES:
            for regular_file in sorted(root.rglob(regular)):
                bold_file = regular_file.with_name(bold)
                if not bold_file.is_file():
                    continue
                pdfmetrics.registerFont(TTFont(regular_tag, str(regular_file)))
                pdfmetrics.registerFont(TTFont(bold_tag, str(bold_file)))
                if serif_tag:
                    # The serif face is used only for intermediate proof titles.
                    serif_file = next(root.rglob(serif), regular_file)
                    pdfmetrics.registerFont(TTFont(serif_tag, str(serif_file)))
                return
    raise RuntimeError(
        "Install the regular and bold TrueType faces of Liberation Sans or DejaVu Sans, "
        "or set SCROPE_FONT_DIR to a directory containing those faces or Arial."
    )
