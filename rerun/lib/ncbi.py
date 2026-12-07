# @kind: tool  thin wrapper around the NCBI `datasets` CLI: low request rate, raw output kept
import os, sys, time, random, subprocess, shutil

_last = [0.0]
GAP = (float(os.environ.get("NCBI_GAP_MIN", "20")), float(os.environ.get("NCBI_GAP_MAX", "40")))   # seconds between two NCBI calls


def datasets(args, raw_path, timeout=900):
    """Run `datasets <args>`; stdout is written to raw_path (kept). Returns (ok, message).
    A second call waits 20-40 s after the first. An empty answer is a failure, not 'nothing found'."""
    if shutil.which("datasets") is None:
        return False, "datasets CLI not found"
    wait = _last[0] + random.uniform(*GAP) - time.time()
    if _last[0] and wait > 0:
        time.sleep(wait)
    tmp = raw_path + ".part"
    try:
        with open(tmp, "wb") as out:
            p = subprocess.run(["datasets"] + list(args), stdout=out, stderr=subprocess.PIPE, timeout=timeout)
    except subprocess.TimeoutExpired:
        _last[0] = time.time()
        return False, "timeout after %d s" % timeout
    _last[0] = time.time()
    err = p.stderr.decode("utf-8", "replace").strip()
    if p.returncode != 0 or os.path.getsize(tmp) == 0:
        if os.path.exists(tmp):
            os.remove(tmp)
        return False, "rc=%d %s" % (p.returncode, err[-1500:])
    os.replace(tmp, raw_path)
    return True, err[-200:]
