"""Record which TAMIPAMI produced a set of results: `record(results_dir, __file__)` writes
`<results_dir>/provenance/<script>.json`."""
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path


def _git(path, *args):
    p = subprocess.run(["git", "-C", str(path), *args], capture_output=True, text=True)
    return p.stdout.strip() if p.returncode == 0 else None


def tamipami_info():
    """Version and commit of the tamipami that is actually imported (installed package or checkout)."""
    import tamipami
    src = Path(tamipami.__file__).resolve().parent
    if (src.parent / ".git").exists():  # a checkout
        dirty = _git(src.parent, "status", "--porcelain", "--untracked-files=no", "--", "tamipami", "pyproject.toml")
        return {"source": "checkout", "version": _git(src.parent, "describe", "--tags", "--always"),
                "commit": _git(src.parent, "rev-parse", "HEAD"), "dirty": bool(dirty)}
    info = {"source": "installed package", "version": None, "commit": None, "dirty": False}
    try:
        dist = metadata.distribution("tamipami")
        info["version"] = dist.version
        url = dist.read_text("direct_url.json")
        if url:
            info["commit"] = json.loads(url).get("vcs_info", {}).get("commit_id")
    except metadata.PackageNotFoundError:
        pass
    return info


def record(results_dir, script):
    here = Path(__file__).resolve().parent
    script = Path(script).resolve()
    out = Path(results_dir) / "provenance"
    out.mkdir(parents=True, exist_ok=True)
    data = {"script": str(script.relative_to(here)), "arguments": [a.replace(str(here) + "/", "") for a in sys.argv[1:]],
            "date_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "python": platform.python_version(),
            "platform": platform.platform(), "tamipami": tamipami_info()}
    (out / f"{script.stem}.json").write_text(json.dumps(data, indent=2) + "\n")
