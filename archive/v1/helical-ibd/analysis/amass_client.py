"""Minimal Amass API client with an on-disk cache and rate limiting.

Every response is cached under helical-ibd/results/amass_cache/ (gitignored), so re-running a
script costs nothing for calls already made. Amass bills per call ($0.05 per 20 search results,
$0.01 per get-by-ID or lookup), so always go through this client.

The API key is read from the AMASS_API_KEY environment variable or from the repo-root .env.
"""
import hashlib
import json
import os
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "helical-ibd" / "results" / "amass_cache"
BASE = "https://api.amass.tech/api/v1"
_state = {"remaining": 60, "reset": 0.0, "calls": 0, "cached": 0, "credits": 0}
# Set to True to answer searches from the cache only (uncached searches return []): searches are the
# expensive calls ($0.75 for limit=300), get-by-ID is $0.01.
SEARCH_CACHE_ONLY = False


def _ssl_context():
    # python.org builds on macOS ship without a default CA store, so point at certifi or the system bundle.
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except ImportError:
        if Path("/etc/ssl/cert.pem").exists():
            return ssl.create_default_context(cafile="/etc/ssl/cert.pem")
        return ssl.create_default_context()


_SSL = _ssl_context()


def _key():
    k = os.environ.get("AMASS_API_KEY")
    if not k and (ROOT / ".env").exists():
        for line in (ROOT / ".env").read_text().splitlines():
            if line.startswith("AMASS_API_KEY="):
                k = line.split("=", 1)[1].strip()
    if not k:
        raise SystemExit("AMASS_API_KEY not set (env or repo-root .env)")
    return k


def _request(method, path, params=None, body=None, cache_only=False):
    query = urllib.parse.urlencode(params or [], doseq=True)
    url = f"{BASE}{path}" + (f"?{query}" if query else "")
    blob = json.dumps(body, sort_keys=True) if body is not None else ""
    h = hashlib.sha1(f"{method} {url} {blob}".encode()).hexdigest()
    f = CACHE / f"{h}.json"
    if f.exists():
        _state["cached"] += 1
        return json.loads(f.read_text())
    if cache_only:
        return {"data": []}

    for attempt in range(5):
        if _state["remaining"] <= 3:  # back off before hitting the limit
            time.sleep(max(1.0, _state["reset"] - time.time()))
        req = urllib.request.Request(url, method=method, data=blob.encode() if body is not None else None)
        req.add_header("Authorization", f"Bearer {_key()}")
        if body is not None:
            req.add_header("Content-Type", "application/json")
        try:
            with urllib.request.urlopen(req, timeout=60, context=_SSL) as r:
                data = json.loads(r.read())
                hd = r.headers
                _state["remaining"] = int(hd.get("X-RateLimit-Remaining", 60))
                reset = hd.get("X-RateLimit-Reset")
                if reset:
                    from datetime import datetime
                    _state["reset"] = datetime.fromisoformat(reset.replace("Z", "+00:00")).timestamp()
                _state["credits"] += int(hd.get("X-Amass-Credit-Cost", 0) or 0)
                break
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(float(e.headers.get("Retry-After", 10)))
                continue
            if e.code == 404:
                data = {"error": {"status": 404}}
                break
            raise RuntimeError(f"Amass {e.code} on {method} {path}: {e.read()[:300]!r}") from None
    else:
        raise RuntimeError(f"Amass: gave up after retries on {path}")

    _state["calls"] += 1
    CACHE.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(data))
    return data


def search(core, params):
    """GET /cores/{core}/records. `params` is a list of (key, value) pairs; repeat keys for OR."""
    return _request("GET", f"/cores/{core}/records", params=params, cache_only=SEARCH_CACHE_ONLY).get("data", [])


def get(core, amass_id, include=()):
    d = _request("GET", f"/cores/{core}/records/{amass_id}", params=[("include", i) for i in include])
    return d.get("data")


def lookup(core, items):
    """POST /cores/{core}/records/lookup in chunks of 100 items."""
    out = []
    for i in range(0, len(items), 100):
        out += _request("POST", f"/cores/{core}/records/lookup", body={"items": items[i:i + 100]}).get("data", [])
    return out


def stats():
    return dict(_state)
