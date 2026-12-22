"""Generate the multi-resolution ChemSmith `.ico` icon and install Windows Desktop / Start Menu shortcuts.

Works in two modes:
1. Standalone packaged mode (`--exe path/to/ChemSmith.exe`): points shortcuts directly to `ChemSmith.exe`.
2. Local editable / venv mode (default): points shortcuts to `pythonw.exe -X utf8 -m chemsmith.desktop_app`
   so double-clicking launches the native Qt6 desktop app cleanly with zero console window.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

from chemsmith.workbench.paths import get_chemsmith_home


def generate_chemsmith_ico(out_ico: Path) -> Path:
    """Render a crisp multi-resolution (16..256 px) Windows `.ico` matching the native app icon."""
    from PIL import Image, ImageDraw

    out_ico = Path(out_ico).expanduser().resolve()
    out_ico.parent.mkdir(parents=True, exist_ok=True)

    # Draw at 512x512 with 2x supersampling then downsample cleanly into standard ICO sizes
    S = 512
    im = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    dr = ImageDraw.Draw(im)

    # Rounded cobalt-blue badge
    pad = 18
    rad = 112
    dr.rounded_rectangle([pad, pad, S - pad, S - pad], radius=rad, fill=(29, 78, 216, 255))
    # Subtle top-left highlight sheen
    dr.rounded_rectangle([pad + 10, pad + 10, S - pad - 10, S // 2], radius=rad - 12, fill=(37, 99, 235, 110))

    # Crisp white benzene hexagon
    cx, cy = S * 0.5, S * 0.52
    r = S * 0.295
    pts = []
    for k in range(6):
        ang = math.radians(60 * k - 90)
        pts.append((cx + r * math.cos(ang), cy + r * math.sin(ang)))
    pts_closed = pts + [pts[0]]
    dr.line(pts_closed, fill=(255, 255, 255, 255), width=32, joint="curve")
    # Smooth round joints at vertices
    for vx, vy in pts:
        dr.ellipse([vx - 16, vy - 16, vx + 16, vy + 16], fill=(255, 255, 255, 255))

    # Inner aromatic circle
    ir = r * 0.45
    dr.ellipse([cx - ir, cy - ir, cx + ir, cy + ir], outline=(255, 255, 255, 255), width=26)

    # Gold spark dot at upper-right
    sx, sy = cx + r * 0.72, cy - r * 0.72
    sr = 48
    dr.ellipse([sx - sr, sy - sr, sx + sr, sy + sr], fill=(251, 191, 36, 255))

    sizes = [(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)]
    im.save(out_ico, format="ICO", sizes=sizes)
    return out_ico


def _create_windows_lnk(
    lnk_path: Path,
    *,
    target_exe: str,
    arguments: str,
    working_dir: str,
    icon_path: Path,
    description: str,
) -> Path:
    lnk_path.parent.mkdir(parents=True, exist_ok=True)
    ps_script = (
        "$ws = New-Object -ComObject WScript.Shell; "
        f"$s = $ws.CreateShortcut('{str(lnk_path).replace(chr(39), chr(39)*2)}'); "
        f"$s.TargetPath = '{target_exe.replace(chr(39), chr(39)*2)}'; "
        f"$s.Arguments = '{arguments.replace(chr(39), chr(39)*2)}'; "
        f"$s.WorkingDirectory = '{working_dir.replace(chr(39), chr(39)*2)}'; "
        f"$s.IconLocation = '{str(icon_path).replace(chr(39), chr(39)*2)},0'; "
        f"$s.Description = '{description.replace(chr(39), chr(39)*2)}'; "
        "$s.Save()"
    )
    subprocess.run(
        ["powershell", "-NoProfile", "-NonInteractive", "-Command", ps_script],
        check=True,
        capture_output=True,
        text=True,
    )
    return lnk_path


def install_shortcuts(
    *,
    standalone_exe: Optional[Path] = None,
    desktop: bool = True,
    start_menu: bool = True,
    home: Optional[Path] = None,
) -> Dict[str, Any]:
    """Generate ChemSmith `.ico` and install Desktop & Start Menu shortcuts on Windows."""
    if os.name != "nt":
        return {"ok": False, "error": "Shortcut installation is currently implemented for Windows."}

    ico_path = generate_chemsmith_ico(get_chemsmith_home(home) / "chemsmith.ico")

    if standalone_exe is not None:
        target_exe = str(Path(standalone_exe).expanduser().resolve())
        arguments = ""
        work_dir = str(Path(target_exe).parent)
    else:
        py_exe = Path(sys.executable).resolve()
        pyw = py_exe.with_name("pythonw.exe")
        target_exe = str(pyw if pyw.is_file() else py_exe)
        arguments = "-X utf8 -m chemsmith.desktop_app"
        work_dir = str(Path.home())

    created: List[str] = []
    if desktop:
        desk_dir = Path(os.environ.get("USERPROFILE", str(Path.home()))) / "Desktop"
        if desk_dir.is_dir():
            p = _create_windows_lnk(
                desk_dir / "ChemSmith.lnk",
                target_exe=target_exe,
                arguments=arguments,
                working_dir=work_dir,
                icon_path=ico_path,
                description="ChemSmith — 给 AI 用的 ChemDraw",
            )
            created.append(str(p))

    if start_menu:
        appdata = os.environ.get("APPDATA")
        if appdata:
            sm_dir = Path(appdata) / "Microsoft" / "Windows" / "Start Menu" / "Programs" / "ChemSmith"
            p = _create_windows_lnk(
                sm_dir / "ChemSmith.lnk",
                target_exe=target_exe,
                arguments=arguments,
                working_dir=work_dir,
                icon_path=ico_path,
                description="ChemSmith — 给 AI 用的 ChemDraw",
            )
            created.append(str(p))

    return {
        "ok": len(created) > 0,
        "icon": str(ico_path),
        "target_exe": target_exe,
        "arguments": arguments,
        "shortcuts": created,
    }


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Generate ChemSmith icon and install Windows shortcuts")
    parser.add_argument("--exe", default=None, help="Optional standalone ChemSmith.exe path")
    parser.add_argument("--no-desktop", action="store_true")
    parser.add_argument("--no-start-menu", action="store_true")
    args = parser.parse_args(argv)
    res = install_shortcuts(
        standalone_exe=Path(args.exe) if args.exe else None,
        desktop=not args.no_desktop,
        start_menu=not args.no_start_menu,
    )
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
