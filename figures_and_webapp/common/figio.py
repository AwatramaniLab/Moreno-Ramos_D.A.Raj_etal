"""Helvetica registration and the .png (600 dpi) + .ai figure writer."""

from pathlib import Path

import matplotlib.font_manager as fm
import matplotlib.pyplot as plt

FONTS = Path(__file__).resolve().parent / "_fonts"


def ensure_helvetica():
    FONTS.mkdir(parents=True, exist_ok=True)
    faces = {0: FONTS / "Helvetica-Regular.ttf", 1: FONTS / "Helvetica-Bold.ttf"}
    try:
        if not all(p.exists() for p in faces.values()):
            from fontTools.ttLib.ttCollection import TTCollection
            ttc = TTCollection("/System/Library/Fonts/Helvetica.ttc")
            for idx, path in faces.items():
                ttc.fonts[idx].save(str(path))
        for path in faces.values():
            fm.fontManager.addfont(str(path))
        return True
    except Exception:
        return False


def save_panel(fig, base, pad=0.1):
    """Write base.ai (PDF-compatible vector, live text with pdf.fonttype=42) and base.png (600 dpi)."""
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(base.with_suffix(".ai"), format="pdf", bbox_inches="tight", pad_inches=pad)
    fig.savefig(base.with_suffix(".png"), bbox_inches="tight", pad_inches=pad, dpi=600)
    plt.close(fig)
    print(f"Wrote {base}.{{ai,png}}")
