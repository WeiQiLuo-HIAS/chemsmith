"""ChemSmith Pro v0.9.1 Core 2: Offline Edge-Connected Background Removal (One-Click White-Matte Cutout).

Why edge-connected flood-fill instead of naive global white threshold?
Global white removal punches holes INSIDE white drug capsules, white flasks, and closed rings!
This pure-Pillow engine:
1. Samples the border background color from the 4 corners (handles pure white OR off-white paper).
2. Flood-fills ONLY pixels reachable from the image outer edges within `tolerance`, leaving all
   interior white regions completely intact!
3. Applies smooth anti-aliased alpha feathering along the foreground silhouette boundary so pasted
   assets look crisp on both white paper and tinted slides.
4. Optionally auto-crops dead outer margins and saves straight into the local Asset Vault (where
   true opaque-contour magnetic snapping works automatically!).
"""

from __future__ import annotations

from collections import deque
from pathlib import Path
from typing import Any, Dict, Optional, Tuple, Union

from PIL import Image

from .container_bridge import add_asset_to_vault

__all__ = [
    "remove_image_background",
]


def _color_dist(c1: Tuple[int, int, int], c2: Tuple[int, int, int]) -> int:
    return max(abs(c1[0] - c2[0]), abs(c1[1] - c2[1]), abs(c1[2] - c2[2]))


def remove_image_background(
    image_path: Union[str, Path],
    *,
    out_path: Optional[Union[str, Path]] = None,
    tolerance: int = 24,
    feather: int = 16,
    autocrop: bool = True,
    pad_px: int = 6,
    save_to_vault_alias: Optional[str] = None,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Remove outer uniform white/light background via edge flood-fill into a clean transparent PNG."""
    src = Path(image_path).expanduser().resolve()
    if not src.is_file():
        raise FileNotFoundError(f"Image not found: {src}")

    dst = Path(out_path).expanduser().resolve() if out_path else src.with_name(f"{src.stem}_nobg.png")
    dst.parent.mkdir(parents=True, exist_ok=True)

    with Image.open(src) as im_raw:
        im = im_raw.convert("RGBA")
        w, h = im.size
        px = im.load()

        # Estimate background RGB from the 4 outer corners
        corners = [px[0, 0][:3], px[w - 1, 0][:3], px[0, h - 1][:3], px[w - 1, h - 1][:3]]
        bg_r = sorted(c[0] for c in corners)[2]
        bg_g = sorted(c[1] for c in corners)[2]
        bg_b = sorted(c[2] for c in corners)[2]
        bg_rgb = (bg_r, bg_g, bg_b)

        tol = max(4, min(100, int(tolerance)))
        fth = max(0, min(80, int(feather)))
        tol_outer = tol + fth

        # Edge-connected BFS flood fill
        visited = bytearray(w * h)
        bg_mask = bytearray(w * h)
        q: deque = deque()

        def _try_push(x: int, y: int) -> None:
            idx = y * w + x
            if visited[idx]:
                return
            r, g, b, a = px[x, y]
            if a <= 10 or _color_dist((r, g, b), bg_rgb) <= tol:
                visited[idx] = 1
                bg_mask[idx] = 1
                q.append((x, y))

        for x in range(w):
            _try_push(x, 0)
            _try_push(x, h - 1)
        for y in range(h):
            _try_push(0, y)
            _try_push(w - 1, y)

        removed_px = 0
        while q:
            cx, cy = q.popleft()
            r, g, b, _a = px[cx, cy]
            px[cx, cy] = (r, g, b, 0)
            removed_px += 1
            for nx, ny in ((cx - 1, cy), (cx + 1, cy), (cx, cy - 1), (cx, cy + 1)):
                if 0 <= nx < w and 0 <= ny < h:
                    nidx = ny * w + nx
                    if not visited[nidx]:
                        nr, ng, nb, na = px[nx, ny]
                        d = _color_dist((nr, ng, nb), bg_rgb)
                        if na <= 10 or d <= tol:
                            visited[nidx] = 1
                            bg_mask[nidx] = 1
                            q.append((nx, ny))
                        elif fth > 0 and d <= tol_outer:
                            # Soft anti-aliased boundary feathering without punching holes inside
                            visited[nidx] = 1
                            alpha_scale = max(0.0, min(1.0, (d - tol) / float(fth)))
                            px[nx, ny] = (nr, ng, nb, int(round(na * alpha_scale)))

        out_im = im
        if autocrop:
            bbox = out_im.getbbox()
            if bbox is not None:
                p = max(0, int(pad_px))
                x0 = max(0, bbox[0] - p)
                y0 = max(0, bbox[1] - p)
                x1 = min(w, bbox[2] + p)
                y1 = min(h, bbox[3] + p)
                out_im = out_im.crop((x0, y0, x1, y1))

        out_im.save(dst, "PNG")
        out_w, out_h = out_im.size

    vault_info: Optional[Dict[str, Any]] = None
    if save_to_vault_alias:
        vault_info = add_asset_to_vault(dst, alias=str(save_to_vault_alias), home=home)

    return {
        "ok": True,
        "source_path": str(src),
        "out_path": str(dst),
        "original_size": [w, h],
        "output_size": [out_w, out_h],
        "bg_rgb": list(bg_rgb),
        "removed_pixels": removed_px,
        "vault_asset": vault_info,
    }
