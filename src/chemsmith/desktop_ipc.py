"""Pure local IPC channel for ChemSmith Native Desktop App (zero HTTP, zero browser).

Uses an authenticated localhost-only NDJSON socket (`127.0.0.1` ephemeral port + per-session
random token stored in `~/.chemsmith/desktop_ipc.json`) so any CLI command (`cs do`, `cs move`,
`cs edit`, `cs studio --bg`) can wake up the single-instance native Qt window or stream live
AI virtual-cursor steps in <2 ms with zero firewall prompts and zero web server exposure.
"""

from __future__ import annotations

import json
import os
import re
import secrets
import socket
import socketserver
import threading
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

from .workbench.paths import get_chemsmith_home

__all__ = [
    "DesktopIPCServer",
    "get_ipc_session_file",
    "get_recent_sessions_file",
    "register_live_doc",
    "remove_live_doc",
    "list_live_docs",
    "summarize_doc_for_human",
    "set_doc_display_title",
    "send_ipc_command",
    "is_desktop_running",
]


def get_ipc_session_file(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "desktop_ipc.json"


def get_recent_sessions_file(home: Optional[Union[str, Path]] = None) -> Path:
    return get_chemsmith_home(home) / "recent_sessions.json"


_UUID_DIR_RE = re.compile(r"^[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}$|^[0-9a-f]{12,}$", re.IGNORECASE)


def _clean_stem_name(doc_path: Path) -> str:
    stem = doc_path.name
    if stem.endswith(".csmith.json"):
        stem = stem[: -len(".csmith.json")]
    elif stem.endswith(".json"):
        stem = stem[:-5]
    return stem.strip("_- ") or "未命名图纸"


def summarize_doc_for_human(doc_path: Path) -> Dict[str, Any]:
    """Read `.csmith.json` quickly (<1ms) to produce a human-readable title and chemistry content summary."""
    stem = _clean_stem_name(doc_path)
    if stem.lower().lstrip("_") == "onboarding_demo":
        stem = "演示画布"
    title = ""
    summary = "空白画布"
    open_reviews = 0
    try:
        if doc_path.is_file() and doc_path.stat().st_size < 6 * 1024 * 1024:
            raw = json.loads(doc_path.read_text(encoding="utf-8"))
            if isinstance(raw, dict):
                meta = raw.get("metadata") if isinstance(raw.get("metadata"), dict) else {}
                for cand in (meta.get("display_title"), raw.get("display_title"), raw.get("title")):
                    s = str(cand or "").strip()
                    if s:
                        title = s[:26]
                        break

                mols = raw.get("mols") or {}
                objs = raw.get("objects") or []
                notes = raw.get("review_notes") or []
                open_reviews = sum(
                    1 for n in notes if isinstance(n, dict) and str(n.get("status", "open")) == "open"
                )

                n_mol = len(mols) if isinstance(mols, (dict, list)) else 0
                n_arr = 0
                n_arc = 0
                n_tbl = 0
                first_title_txt = ""
                first_cond_txt = ""
                for o in (objs if isinstance(objs, list) else []):
                    if not isinstance(o, dict):
                        continue
                    k = str(o.get("type") or o.get("kind") or "")
                    if k == "arrow":
                        n_arr += 1
                        if not first_cond_txt:
                            for lb in (o.get("labels") or []):
                                if isinstance(lb, dict):
                                    ptxt = str(lb.get("plain_text") or lb.get("raw_content") or "").strip()
                                    if ptxt:
                                        first_cond_txt = ptxt.splitlines()[0][:22]
                                        break
                    elif k == "curved_arrow":
                        n_arc += 1
                    elif k == "table":
                        n_tbl += 1
                    elif k == "text":
                        txt_v = str(o.get("plain_text") or o.get("raw_content") or o.get("text") or "").strip()
                        if txt_v and not first_title_txt:
                            role = str(o.get("semantic_role") or o.get("role") or "").lower()
                            if role == "title" or any("\u4e00" <= ch <= "\u9fff" for ch in txt_v):
                                first_title_txt = txt_v.splitlines()[0][:22]

                if not title and first_title_txt:
                    title = first_title_txt

                parts_s: List[str] = []
                if n_mol:
                    parts_s.append(f"{n_mol} 分子")
                if n_arc >= 3:
                    parts_s.append("催化循环")
                elif n_arr:
                    parts_s.append(f"{n_arr} 反应")
                if n_tbl:
                    parts_s.append("筛选表")
                if first_cond_txt and len(parts_s) <= 2:
                    parts_s.append(first_cond_txt)
                if parts_s:
                    summary = " · ".join(parts_s)
    except Exception:
        pass

    return {
        "display_name": title or stem,
        "chem_summary": summary,
        "open_review_count": open_reviews,
    }


def set_doc_display_title(doc_path: Path, new_title: str) -> bool:
    """Persist a user-chosen human-readable title into `.csmith.json` metadata."""
    try:
        dp = Path(doc_path).expanduser().resolve()
        if not dp.is_file():
            return False
        raw = json.loads(dp.read_text(encoding="utf-8"))
        if not isinstance(raw, dict):
            return False
        meta = raw.setdefault("metadata", {})
        if not isinstance(meta, dict):
            meta = {}
            raw["metadata"] = meta
        clean_t = str(new_title or "").strip()[:32]
        if clean_t:
            meta["display_title"] = clean_t
        else:
            meta.pop("display_title", None)
        dp.write_text(json.dumps(raw, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return True
    except Exception:
        return False


def _derive_session_label(doc_path: Path, explicit_label: Optional[str] = None) -> Tuple[str, str]:
    """Derive clean human-readable `(chem_summary, display_name)` with zero hex IDs or noisy code folder prefixes."""
    info = summarize_doc_for_human(doc_path)
    doc_title = info["display_name"]
    if explicit_label and str(explicit_label).strip():
        lbl = str(explicit_label).strip()
        if not _UUID_DIR_RE.match(lbl) and not lbl.startswith("_"):
            return lbl, doc_title
    return info["chem_summary"], doc_title


def register_live_doc(
    doc_path: Union[str, Path],
    *,
    workspace_label: Optional[str] = None,
    source: Optional[str] = None,
    open_review_count: int = 0,
    home: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Record an active live `.csmith.json` document into `~/.chemsmith/recent_sessions.json`."""
    from datetime import datetime

    if home is None and os.environ.get("CHEMSMITH_NO_LIVE_PUSH", "").strip() in ("1", "true", "yes"):
        return {"doc": str(Path(doc_path).expanduser().resolve()), "skipped": True}
    dp = Path(doc_path).expanduser().resolve()
    ws_lbl, title = _derive_session_label(dp, workspace_label)
    now_iso = datetime.now().astimezone().isoformat(timespec="seconds")
    now_ts = int(datetime.now().timestamp())

    rf = get_recent_sessions_file(home)
    entries: List[Dict[str, Any]] = []
    if rf.is_file():
        try:
            raw = json.loads(rf.read_text(encoding="utf-8"))
            if isinstance(raw, list):
                entries = [e for e in raw if isinstance(e, dict) and e.get("doc")]
        except Exception:
            entries = []

    norm_key = str(dp).lower()
    entries = [e for e in entries if str(e.get("doc", "")).lower() != norm_key]
    entry: Dict[str, Any] = {
        "doc": str(dp),
        "title": title,
        "workspace_label": ws_lbl,
        "source": str(source or "AI 会话"),
        "open_review_count": int(open_review_count),
        "updated_at": now_iso,
        "updated_ts": now_ts,
    }
    entries.insert(0, entry)
    entries = entries[:20]
    try:
        rf.parent.mkdir(parents=True, exist_ok=True)
        rf.write_text(json.dumps(entries, ensure_ascii=False, indent=2), encoding="utf-8")
    except Exception:
        pass
    return entry


def remove_live_doc(doc_path: Union[str, Path], *, home: Optional[Union[str, Path]] = None) -> bool:
    """Remove a figure from the recent switcher list (does not delete the file on disk)."""
    rf = get_recent_sessions_file(home)
    if not rf.is_file():
        return False
    try:
        raw = json.loads(rf.read_text(encoding="utf-8"))
        if not isinstance(raw, list):
            return False
        norm_key = str(Path(doc_path).expanduser().resolve()).lower()
        kept = [e for e in raw if isinstance(e, dict) and str(e.get("doc", "")).lower() != norm_key]
        if len(kept) == len(raw):
            return False
        rf.write_text(json.dumps(kept, ensure_ascii=False, indent=2), encoding="utf-8")
        return True
    except Exception:
        return False


def list_live_docs(
    *,
    home: Optional[Union[str, Path]] = None,
    limit: int = 12,
) -> List[Dict[str, Any]]:
    """Return existing recently active live `.csmith.json` sessions ordered by recency."""
    rf = get_recent_sessions_file(home)
    if not rf.is_file():
        return []
    try:
        raw = json.loads(rf.read_text(encoding="utf-8"))
    except Exception:
        return []
    out: List[Dict[str, Any]] = []
    for e in (raw if isinstance(raw, list) else []):
        if not isinstance(e, dict) or not e.get("doc"):
            continue
        p = Path(str(e["doc"]))
        if not p.is_file():
            continue
        # Always compute fresh human-readable title + chemistry summary (zero raw folder names or hex IDs)
        info = summarize_doc_for_human(p)
        clean_e = dict(e)
        clean_e["title"] = info["display_name"]
        clean_e["chem_summary"] = info["chem_summary"]
        clean_e["workspace_label"] = info["chem_summary"]
        clean_e["open_review_count"] = info["open_review_count"]
        out.append(clean_e)
        if len(out) >= int(limit):
            break
    return out


class DesktopIPCServer:
    """Background NDJSON IPC listener embedded inside the native ChemSmith Qt process."""

    def __init__(
        self,
        on_message: Callable[[Dict[str, Any]], Dict[str, Any]],
        *,
        home: Optional[Union[str, Path]] = None,
    ) -> None:
        self._on_message = on_message
        self._home = Path(home).expanduser().resolve() if home else None
        self.token = secrets.token_hex(16)
        self._server: Optional[socketserver.ThreadingTCPServer] = None
        self._thread: Optional[threading.Thread] = None
        self._conn_sem = threading.Semaphore(4)
        self.port: int = 0

    def start(self, doc_path: Union[str, Path]) -> int:
        parent = self

        class _Handler(socketserver.StreamRequestHandler):
            def handle(self) -> None:
                acquired = parent._conn_sem.acquire(timeout=1.5)
                if not acquired:
                    try:
                        self.wfile.write((json.dumps({"ok": False, "error": "Desktop IPC busy"}) + "\n").encode("utf-8"))
                        self.wfile.flush()
                    except Exception:
                        pass
                    return
                try:
                    raw = self.rfile.readline(8 * 1024 * 1024)
                    if not raw:
                        return
                    msg = json.loads(raw.decode("utf-8"))
                    if not isinstance(msg, dict) or msg.get("token") != parent.token:
                        resp = {"ok": False, "error": "Unauthorized IPC token"}
                    else:
                        resp = parent._on_message(msg)
                except Exception as exc:
                    resp = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
                finally:
                    parent._conn_sem.release()
                try:
                    self.wfile.write((json.dumps(resp, ensure_ascii=False) + "\n").encode("utf-8"))
                    self.wfile.flush()
                except Exception:
                    pass

        class _ReusableTCPServer(socketserver.ThreadingTCPServer):
            allow_reuse_address = True
            daemon_threads = True

        self._server = _ReusableTCPServer(("127.0.0.1", 0), _Handler)
        self.port = int(self._server.server_address[1])
        self._thread = threading.Thread(target=self._server.serve_forever, daemon=True)
        self._thread.start()
        self._write_session(doc_path)
        return self.port

    def _write_session(self, doc_path: Union[str, Path]) -> None:
        sf = get_ipc_session_file(self._home)
        sf.parent.mkdir(parents=True, exist_ok=True)
        sf.write_text(
            json.dumps(
                {
                    "port": self.port,
                    "pid": os.getpid(),
                    "token": self.token,
                    "doc": str(Path(doc_path).expanduser().resolve()),
                },
                ensure_ascii=False,
                indent=2,
            ),
            encoding="utf-8",
        )

    def update_doc(self, doc_path: Union[str, Path]) -> None:
        if self.port > 0:
            self._write_session(doc_path)

    def stop(self) -> None:
        if self._server is not None:
            try:
                self._server.shutdown()
                self._server.server_close()
            except Exception:
                pass
            self._server = None
        sf = get_ipc_session_file(self._home)
        try:
            if sf.is_file():
                data = json.loads(sf.read_text(encoding="utf-8"))
                if int(data.get("pid", -1)) == os.getpid():
                    sf.unlink(missing_ok=True)
        except Exception:
            pass


def send_ipc_command(
    cmd: str,
    payload: Optional[Dict[str, Any]] = None,
    *,
    home: Optional[Union[str, Path]] = None,
    timeout: float = 0.25,
) -> Optional[Dict[str, Any]]:
    """Send a command to the running native ChemSmith desktop process; returns None if not running."""
    if os.environ.get("CHEMSMITH_NO_LIVE_PUSH", "").strip() in ("1", "true", "yes"):
        return None
    sf = get_ipc_session_file(home)
    if not sf.is_file():
        return None
    try:
        sess = json.loads(sf.read_text(encoding="utf-8"))
        port = int(sess.get("port", 0))
        token = str(sess.get("token", ""))
        if port <= 0 or not token:
            return None
        msg = {"cmd": str(cmd), "token": token, **(payload or {})}
        raw_out = (json.dumps(msg, ensure_ascii=False) + "\n").encode("utf-8")
        with socket.create_connection(("127.0.0.1", port), timeout=timeout) as sock:
            sock.settimeout(max(timeout, 2.0))
            sock.sendall(raw_out)
            chunks = []
            while True:
                buf = sock.recv(65536)
                if not buf:
                    break
                chunks.append(buf)
                if b"\n" in buf:
                    break
            if not chunks:
                return None
            return json.loads(b"".join(chunks).decode("utf-8").splitlines()[0])
    except Exception:
        return None


def is_desktop_running(*, home: Optional[Union[str, Path]] = None) -> bool:
    res = send_ipc_command("ping", home=home, timeout=0.25)
    return bool(res and res.get("ok"))


def get_running_desktop_doc(*, home: Optional[Union[str, Path]] = None) -> Optional[Path]:
    """Return the active document path of a live ChemSmith desktop window (ignoring onboarding demo)."""
    if os.environ.get("CHEMSMITH_DISABLE_IPC") == "1":
        return None
    res = send_ipc_command("ping", home=home, timeout=0.25)
    if not res or not res.get("ok"):
        return None
    raw_doc = str(res.get("doc") or "").strip()
    if not raw_doc:
        return None
    p = Path(raw_doc).expanduser().resolve()
    if p.name == "_onboarding_demo.csmith.json":
        return None
    return p
