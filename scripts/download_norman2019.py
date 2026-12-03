"""Stream the single authorized fixed-version file; publish only after disk verification."""

import hashlib
import json
from pathlib import Path
import time
import traceback
from datetime import datetime, timezone
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
NAME = "NormanWeissman2019_filtered.h5ad"
SIZE = 698680199
MD5 = "c870e6967d91c017d9da827bab183cd6"
URL = f"https://zenodo.org/api/records/13350497/files/{NAME}/content"
REPORT = ROOT / "reports/download-audit"
CHUNK = 4 * 1024 * 1024


def stamp():
    return datetime.now(timezone.utc).isoformat()


def log(event, **details):
    record = {"time_utc": stamp(), "event": event, **details}
    with (REPORT / "events.jsonl").open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(record, ensure_ascii=False) + "\n")
    print(json.dumps(record, ensure_ascii=False), flush=True)


def digest(path):
    md5, sha = hashlib.md5(), hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(CHUNK):
            md5.update(block)
            sha.update(block)
    return {"size_bytes": path.stat().st_size, "md5": md5.hexdigest(), "sha256": sha.hexdigest()}


def request(url, **headers):
    return urllib.request.urlopen(urllib.request.Request(
        url, headers={"User-Agent": "PerturbGraph/0.1 source-audit", **headers}), timeout=90)


def main():
    REPORT.mkdir(parents=True, exist_ok=True)
    target = ROOT / "data/raw" / NAME
    temporary = target.with_suffix(".h5ad.part")
    log("start", source=URL, expected_size=SIZE, expected_md5=MD5)
    with request("https://zenodo.org/api/records/13350497") as response:
        metadata = json.load(response)
    entry = next(f for f in metadata["files"] if f["key"] == NAME)
    if entry["size"] != SIZE or entry["checksum"] != "md5:" + MD5:
        raise RuntimeError("Official metadata differs from user-authorized file")
    (REPORT / "official-metadata.json").write_text(json.dumps({
        "retrieved_at_utc": stamp(), "record_id": metadata["id"],
        "version": metadata["metadata"].get("version"), "file": entry,
    }, indent=2), encoding="utf-8")
    reused = target.exists()
    if reused:
        result = digest(target)
        if result["size_bytes"] != SIZE or result["md5"] != MD5:
            raise RuntimeError("Existing final file failed checks; refusing overwrite")
    else:
        for attempt in range(1, 4):
            offset = temporary.stat().st_size if temporary.exists() else 0
            if offset == SIZE:
                break
            if offset > SIZE:
                raise RuntimeError("Partial file is larger than expected; retained for investigation")
            try:
                headers = {"Range": f"bytes={offset}-"} if offset else {}
                with request(URL, **headers) as response:
                    status = response.status
                    if offset and (status != 206 or not response.headers.get("Content-Range", "").startswith(f"bytes {offset}-")):
                        raise RuntimeError("Server did not honor resume range; partial file retained")
                    total = offset
                    last = time.monotonic()
                    with temporary.open("ab" if offset else ("wb" if temporary.exists() else "xb")) as handle:
                        while block := response.read(CHUNK):
                            total += len(block)
                            if total > SIZE:
                                raise RuntimeError("Response exceeds authorized file size")
                            handle.write(block)
                            if time.monotonic() - last > 15:
                                handle.flush()
                                log("progress", bytes=total, percent=round(100 * total / SIZE, 1))
                                last = time.monotonic()
                if temporary.stat().st_size != SIZE:
                    raise RuntimeError("Incomplete transfer")
                break
            except Exception as error:
                log("transfer_error", attempt=attempt, error=repr(error),
                    partial_bytes=temporary.stat().st_size if temporary.exists() else 0)
                if attempt == 3:
                    raise
                time.sleep(2)
        result = digest(temporary)
        log("disk_verification", **result)
        if result["size_bytes"] != SIZE or result["md5"] != MD5:
            raise RuntimeError("Size or MD5 mismatch; .part retained and no final file published")
        temporary.rename(target)
    result.update({"status": "verified", "file": str(target), "source": URL,
                   "verified_at_utc": stamp(), "existing_file_reused": reused,
                   "verified_before_final_rename": not reused})
    (REPORT / "download-verification.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    manifest_path = ROOT / "data/manifests/norman2019.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest.update(download_authorized=True, download_status="downloaded_and_checksum_verified")
    manifest["file"].update(local_checksum_verified=True, local_sha256=result["sha256"])
    manifest["download_report"] = "reports/download-audit/download-verification.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    log("complete", **result)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        REPORT.mkdir(parents=True, exist_ok=True)
        log("failed", error=repr(error), traceback=traceback.format_exc())
        raise
