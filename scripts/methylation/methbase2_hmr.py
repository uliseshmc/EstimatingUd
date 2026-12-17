#!/usr/bin/env python3
"""Download the MethBase2 hypomethylated regions (HMRs) of human sperm methylomes on hg38.

MethBase2 is the public track hub "Methbase" of the UCSC Genome Browser. Its files cannot be
requested from smithlab.usc.edu directly (HTTP 403), so every record is read through the UCSC
REST API (https://api.genome.ucsc.edu), which serves the same bigBed files. Only two kinds of
answer are asked for: the hg38 track list of the hub, and the records of the selected `_HMR`
tracks. Nothing else is downloaded.

Four subcommands, all with `--out DIR`, the folder everything is written under:

    list         one call for the track list; writes manifest/tracklist_hg38_<date>.json.gz
                 (the answer as received) and manifest/selection.tsv (the `_HMR` tracks whose
                 short label is exactly a --label value, `Sperm` by default)
    fetch        one whole-genome call per selected track (or per track of --tracks); writes
                 hmr/<study>/<experiment>.hmr.bed.gz with a .sha256 beside it, and a row of
                 manifest/fetched.tsv
    check-chrom  one call for one chromosome of one track, compared with the saved file
    summarize    no network: statistics and checks of the saved files, written to
                 manifest/summary.tsv and manifest/checks.txt

The saved files are BED, exactly as UCSC returns the records: chromosome names with `chr`, 0-based
half-open intervals. The tracks are of two kinds (trial of 2026-12-17) and a file has the columns
of its track: six (chrom, start, end, name, score, strand; the score is the number of CpGs of the
HMR) or three (chrom, start, end). No name or score is made up and none is dropped. A track whose
records are not all of one kind is not saved. The files are sorted by chromosome (chr1-chr22,
chrX, chrY, chrM, then the others by name) and start.

Rules the script keeps:

- One request at a time, at least --sleep seconds (5) after the one before, also when the one
  before was made by an earlier run on the same folder (the age of logs/requests.tsv tells). A
  request is tried again only after a timeout or an HTTP 5xx answer, at most --max-retries times
  (3), waiting 10, 30 and 90 seconds. Any other error fails the track. Three failed tracks in a
  row stop `fetch`.
- Every request is written to logs/requests.tsv: time, URL, HTTP status, bytes, seconds.
- Nothing is overwritten and nothing is deleted. A file is written under `<name>.part` and
  renamed. A `.part` file left by a run that was killed is not replaced: the track fails until
  someone has looked at it. The two .tsv logs (requests, fetched) only grow.
- `fetch` skips a track whose file is the one its .sha256 names, so a run that stopped can be
  started again.
- A whole-genome answer that UCSC cut short (`maxItemsLimit`) is not saved: the track is asked
  for again chromosome by chromosome, and the manifest says so.

Only the Python standard library is used.
"""

import argparse
import csv
import datetime
import gzip
import hashlib
import http.client
import io
import json
import os
import re
import statistics
import sys
import time
import urllib.error
import urllib.request
from urllib.parse import urlparse

API_BASE = "https://api.genome.ucsc.edu"
HUB_URL = "http://smithlab.usc.edu/trackdata/methylation/hub.txt"
GENOME = "hg38"
USER_AGENT = "methbase2-hmr-download/1.0 (python-urllib)"

BACKOFF_SECONDS = (10, 30, 90)
CONSECUTIVE_FAILURES_THAT_STOP = 3

HMR_SUFFIX = "_HMR"
SYM_SUFFIX = "_sym"

PRIMARY_CHROMOSOMES = [f"chr{number}" for number in range(1, 23)] + ["chrX", "chrY", "chrM"]
PRIMARY_RANK = {name: rank for rank, name in enumerate(PRIMARY_CHROMOSOMES)}

# A study or experiment name becomes a folder or file name: letters, digits, dot, dash, underscore.
SAFE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*\Z")

# The range of human methylomes given in the MethBase2 README. Outside it a methylome is flagged.
HMR_COUNT_RANGE = (25_000, 110_000)
MEAN_LENGTH_RANGE = (750, 4_000)

SELECTION_FIELDS = [
    "track",
    "study",
    "experiment",
    "sample",
    "short_label",
    "long_label",
    "bigDataUrl",
    "downloadTimeStamp",
]
FETCHED_FIELDS = [
    "track",
    "file",
    "records",
    "records_off_primary",
    "total_bp",
    "api_url",
    "downloadTimeStamp",
    "sha256",
    "requests",
    "fallback",
]
SUMMARY_FIELDS = [
    "track",
    "study",
    "experiment",
    "sample",
    "columns",
    "hmrs",
    "total_bp",
    "median_length",
    "mean_length",
    "median_cpgs",
    "records_chrX",
    "records_chrY",
    "records_off_primary",
    "flags",
]
CHECKS = [
    ("file_present", "every selected track has a file and its .sha256"),
    ("checksum", "every file is the one its .sha256 names"),
    ("fetched_row", "every file has a row of manifest/fetched.tsv with its checksum"),
    ("readable", "every line of a file has the same three or six fields, with whole-number start, end and score"),
    ("chrom_prefix", "every chromosome name starts with chr"),
    ("start_before_end", "0 <= start < end in every record"),
    ("sorted", "records sorted by chromosome, then start"),
    ("no_duplicates", "no interval twice in a file"),
    ("no_overlaps", "no two records of a file overlap"),
]


class Failure(Exception):
    """Something the run reports and does not work around."""


# --- files -------------------------------------------------------------------------------------


def refuse_existing(path):
    """Raise if `path`, or the `.part` it would be written through, is already there."""
    for candidate in (path, path + ".part"):
        if os.path.lexists(candidate):
            raise Failure(f"{candidate} exists: nothing is overwritten or deleted")


def write_new(path, data):
    """Write the bytes `data` to a new file `path`, through `<path>.part`."""
    refuse_existing(path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    part = path + ".part"
    with open(part, "xb") as handle:
        handle.write(data)
        handle.flush()
        os.fsync(handle.fileno())
    if os.path.lexists(path):
        raise Failure(f"{path} appeared while it was being written: {part} is left beside it")
    os.rename(part, path)


def append_row(path, fields, row):
    """Add one tab-separated row to a log table, with its header if the table is new."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    new = not os.path.lexists(path)
    with open(path, "a", encoding="utf-8") as handle:
        if new:
            handle.write("\t".join(fields) + "\n")
        handle.write("\t".join(str(row[field]) for field in fields) + "\n")


def read_table(path):
    """Rows of a tab-separated table with a header, as dictionaries."""
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def gzip_bytes(data):
    """`data` gzipped with no file name and no time in the header, so the same data gives the same file."""
    buffer = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, mtime=0) as handle:
        handle.write(data)
    return buffer.getvalue()


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_sidecar(path):
    """The checksum a `.sha256` file names (its first word)."""
    with open(path, encoding="utf-8") as handle:
        words = handle.read().split()
    return words[0] if words else ""


def clean(text):
    """`text` on one line with single spaces, so it fits a tab-separated cell."""
    return " ".join(str(text).split())


# --- the API -----------------------------------------------------------------------------------


class Client:
    """One request at a time to the UCSC REST API, spaced, retried and logged."""

    def __init__(self, out, sleep, max_retries, timeout):
        self.log_path = os.path.join(out, "logs", "requests.tsv")
        self.sleep = sleep
        self.max_retries = max_retries
        self.timeout = timeout
        self.requests = 0
        self._last_end = None

    @staticmethod
    def url(endpoint, **parameters):
        """The API URL of `endpoint`, its parameters separated by `;`."""
        query = ";".join(f"{name}={value}" for name, value in parameters.items())
        return f"{API_BASE}{endpoint}?{query}"

    def _seconds_since_logged_request(self):
        """How long ago the request log of this folder was last written (a request of an earlier run)."""
        try:
            return time.time() - os.path.getmtime(self.log_path)
        except OSError:
            return float("inf")

    def _wait(self):
        if self._last_end is None:
            since = self._seconds_since_logged_request()
        else:
            since = time.monotonic() - self._last_end
        remaining = min(self.sleep - since, self.sleep)
        if remaining > 0:
            time.sleep(remaining)

    def _log(self, url, status, size, seconds):
        append_row(
            self.log_path,
            ["time", "url", "status", "bytes", "seconds"],
            {
                "time": datetime.datetime.now().isoformat(timespec="seconds"),
                "url": url,
                "status": status,
                "bytes": size,
                "seconds": f"{seconds:.2f}",
            },
        )

    def get(self, url):
        """The body of the answer to `url`. Raises Failure when there is no HTTP 200 answer."""
        attempt = 0
        while True:
            self._wait()
            started = time.monotonic()
            body, status, error, again = b"", "", None, False
            try:
                request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
                with urllib.request.urlopen(request, timeout=self.timeout) as response:
                    status = getattr(response, "status", 200)
                    body = response.read()
                if status != 200:
                    error = f"HTTP {status}"
            except urllib.error.HTTPError as problem:
                status = problem.code
                try:
                    detail = clean(problem.read()[:300].decode("utf-8", "replace"))
                except Exception:
                    detail = ""
                error = f"HTTP {problem.code} {detail}".strip()
                again = 500 <= problem.code < 600
            except urllib.error.URLError as problem:
                again = isinstance(problem.reason, TimeoutError)
                status = "timeout" if again else "URLError"
                error = f"{status}: {problem.reason}"
            except TimeoutError as problem:
                status, error, again = "timeout", f"timeout: {problem}", True
            except (OSError, http.client.HTTPException) as problem:
                status = type(problem).__name__
                error = f"{status}: {problem}"
            self._last_end = time.monotonic()
            self.requests += 1
            self._log(url, status, len(body), self._last_end - started)
            if error is None:
                return body
            if again and attempt < self.max_retries:
                wait = BACKOFF_SECONDS[min(attempt, len(BACKOFF_SECONDS) - 1)]
                attempt += 1
                print(f"  {error}; trying again in {wait} s ({attempt} of {self.max_retries})", flush=True)
                time.sleep(wait)
                continue
            raise Failure(f"{error} for {url}")

    def get_json(self, url):
        """The answer to `url` as a dictionary, and its bytes."""
        body = self.get(url)
        try:
            data = json.loads(body)
        except ValueError as problem:
            raise Failure(f"the answer to {url} is not JSON: {problem}") from None
        if not isinstance(data, dict):
            raise Failure(f"the answer to {url} is not a JSON object")
        return data, body


def make_client(args):
    return Client(args.out, args.sleep, args.max_retries, args.timeout)


def data_parameters(args):
    """The `maxItemsOutput` parameter of a /getData/track call (-1 asks UCSC for its maximum)."""
    if args.max_items_output == 0:
        return {}
    return {"maxItemsOutput": args.max_items_output}


# --- the track list ----------------------------------------------------------------------------


def walk_tracks(container):
    """Yield (name, track, is a leaf) for every track of a /list/tracks answer, nested ones too."""
    for name, value in container.items():
        if not isinstance(value, dict):
            continue
        has_children = any(isinstance(child, dict) for child in value.values())
        yield name, value, not has_children
        yield from walk_tracks(value)


def parse_track_name(track):
    """Study and experiment of an HMR track named `<study>_<experiment>_HMR`."""
    if not track.endswith(HMR_SUFFIX):
        raise Failure(f"{track!r} is not an {HMR_SUFFIX} track")
    study, separator, experiment = track[: -len(HMR_SUFFIX)].partition("_")
    if not separator or not SAFE_NAME.match(study) or not SAFE_NAME.match(experiment):
        raise Failure(f"{track!r} is not of the form <study>_<experiment>{HMR_SUFFIX}")
    return study, experiment


def sample_from_url(url, study, experiment):
    """The sample of `.../<study>/<sample>/<experiment>/<file>`, or '' when the path is of another form."""
    parts = urlparse(url).path.strip("/").split("/")
    if len(parts) >= 4 and parts[-2] == experiment and parts[-4] == study:
        return parts[-3]
    return ""


def select_tracks(container, labels, stamp=""):
    """The selection rows (HMR leaf tracks with a wanted short label) and the counts of the list."""
    wanted = {label.strip() for label in labels}
    counts = {"leaf": 0, "sym": 0, "hmr": 0}
    rows = []
    for name, track, is_leaf in walk_tracks(container):
        if not is_leaf:
            continue
        counts["leaf"] += 1
        if name.endswith(SYM_SUFFIX):
            counts["sym"] += 1
        if not name.endswith(HMR_SUFFIX):
            continue
        counts["hmr"] += 1
        if str(track.get("shortLabel", "")).strip() not in wanted:
            continue
        study, experiment = parse_track_name(name)
        url = clean(track.get("bigDataUrl", ""))
        rows.append(
            {
                "track": name,
                "study": study,
                "experiment": experiment,
                "sample": sample_from_url(url, study, experiment),
                "short_label": clean(track.get("shortLabel", "")),
                "long_label": clean(track.get("longLabel", "")),
                "bigDataUrl": url,
                "downloadTimeStamp": clean(stamp),
            }
        )
    rows.sort(key=lambda row: row["track"])
    targets = [(row["study"], row["experiment"]) for row in rows]
    if len(set(targets)) != len(targets):
        raise Failure("two selected tracks would be written to the same file")
    return rows, counts


def selection_path(out):
    return os.path.join(out, "manifest", "selection.tsv")


def read_selection(out):
    path = selection_path(out)
    if not os.path.isfile(path):
        raise Failure(f"{path} is missing: run list first")
    rows = read_table(path)
    if not rows:
        raise Failure(f"{path} lists no track")
    return rows


def track_paths(out, row):
    """The file of a selected track and its .sha256, with the path relative to `out`."""
    study, experiment = parse_track_name(row["track"])
    if (study, experiment) != (row["study"], row["experiment"]):
        raise Failure(f"selection.tsv: study and experiment of {row['track']} are not those of its name")
    relative = os.path.join("hmr", study, f"{experiment}.hmr.bed.gz")
    path = os.path.join(out, relative)
    return path, path + ".sha256", relative


def cmd_list(args):
    manifest = os.path.join(args.out, "manifest")
    today = datetime.date.today().isoformat()
    raw_path = os.path.join(manifest, f"tracklist_{GENOME}_{today}.json.gz")
    refuse_existing(selection_path(args.out))
    refuse_existing(raw_path)

    client = make_client(args)
    url = client.url("/list/tracks", hubUrl=HUB_URL, genome=GENOME, trackLeavesOnly=1)
    data, body = client.get_json(url)
    container = data.get(GENOME)
    if not isinstance(container, dict):
        raise Failure(f"the track list has no '{GENOME}' object (keys: {sorted(data)[:12]})")
    stamp = data.get("downloadTimeStamp", "")
    rows, counts = select_tracks(container, args.label, stamp)

    print(f"leaf tracks: {counts['leaf']}")
    print(f"{SYM_SUFFIX} tracks (methylomes): {counts['sym']}")
    print(f"{HMR_SUFFIX} tracks: {counts['hmr']}")
    print(f"selected ({HMR_SUFFIX}, short label in {sorted(set(args.label))}): {len(rows)}")
    if not rows:
        raise Failure("no track selected: nothing written")
    per_study = {}
    for row in rows:
        per_study[row["study"]] = per_study.get(row["study"], 0) + 1
    for study, number in sorted(per_study.items(), key=lambda item: (-item[1], item[0])):
        print(f"  {study}\t{number}")
    without_sample = sum(1 for row in rows if not row["sample"])
    if without_sample:
        print(f"selected tracks whose bigDataUrl gives no sample: {without_sample}")

    write_new(raw_path, gzip_bytes(body))
    lines = ["\t".join(SELECTION_FIELDS)]
    lines += ["\t".join(str(row[field]) for field in SELECTION_FIELDS) for row in rows]
    write_new(selection_path(args.out), ("\n".join(lines) + "\n").encode("utf-8"))
    print(f"wrote {raw_path}")
    print(f"wrote {selection_path(args.out)}")
    return 0


# --- records -----------------------------------------------------------------------------------


def as_int(value, what):
    if isinstance(value, int) and not isinstance(value, bool):
        return value
    if isinstance(value, str) and re.fullmatch(r"-?\d+", value):
        return int(value)
    raise Failure(f"{what} is not a whole number: {value!r}")


def bed_record(record):
    """One API record, checked: (chrom, start, end, name, score, strand), or (chrom, start, end)
    for a record that has no name, no score and no strand."""
    if not isinstance(record, dict):
        raise Failure(f"a record is not an object: {record!r}")
    for field in ("chrom", "chromStart", "chromEnd"):
        if field not in record:
            raise Failure(f"a record has no {field}: {record!r}")
    chrom = record["chrom"]
    if not isinstance(chrom, str) or not chrom or chrom.split() != [chrom]:
        raise Failure(f"chrom is not one word: {record!r}")
    start = as_int(record["chromStart"], "chromStart")
    end = as_int(record["chromEnd"], "chromEnd")
    if not 0 <= start < end:
        raise Failure(f"not 0 <= start < end: {record!r}")
    if not any(field in record for field in ("name", "score", "strand")):
        return chrom, start, end
    for field in ("name", "score"):
        if field not in record:
            raise Failure(f"a record has no {field} but has other fields after its end: {record!r}")
    name = record["name"]
    if not isinstance(name, str) or not name or name.split() != [name]:
        raise Failure(f"name is not one word: {record!r}")
    score = as_int(record["score"], "score")
    strand = record.get("strand", ".")
    if strand not in ("+", "-", "."):
        raise Failure(f"strand is not +, - or .: {record!r}")
    return chrom, start, end, name, score, strand


def chrom_key(chrom):
    """Sorts chr1-chr22, chrX, chrY, chrM, then every other name in code-point order."""
    return PRIMARY_RANK.get(chrom, len(PRIMARY_CHROMOSOMES)), chrom


def sort_key(record):
    chrom, start, end = record[:3]
    name = record[3] if len(record) > 3 else ""
    return chrom_key(chrom) + (start, end, name)


def sorted_bed(records):
    """The API records checked and sorted, as tuples that all have six fields or all have three."""
    rows = [bed_record(record) for record in records]
    if len({len(row) for row in rows}) > 1:
        raise Failure("some records of the track have a name and a score and others have not")
    return sorted(rows, key=sort_key)


def bed_text(rows):
    return "".join("\t".join(str(value) for value in row) + "\n" for row in rows)


def read_bed(path):
    """Yield the records of a saved file: (chrom, start, end, name, score, strand) or (chrom, start, end)."""
    width = None
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for number, line in enumerate(handle, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) not in (3, 6):
                raise Failure(f"line {number} has {len(fields)} fields")
            if width is None:
                width = len(fields)
            elif len(fields) != width:
                raise Failure(f"line {number} has {len(fields)} fields and the lines before it {width}")
            try:
                if width == 3:
                    yield fields[0], int(fields[1]), int(fields[2])
                else:
                    yield fields[0], int(fields[1]), int(fields[2]), fields[3], int(fields[4]), fields[5]
            except ValueError:
                raise Failure(f"line {number}: start, end or score is not a whole number") from None


def truncated(data):
    return bool(data.get("maxItemsLimit"))


def records_of(data, track, chrom=None):
    """The records of a /getData/track answer: a list, or for a whole genome one list per chromosome."""
    if track not in data:
        raise Failure(f"the answer has no '{track}' entry (keys: {sorted(data)[:12]})")
    value = data[track]
    if isinstance(value, list):
        records = list(value)
    elif isinstance(value, dict) and chrom is None:
        records = []
        for name, part in value.items():
            if not isinstance(part, list):
                raise Failure(f"'{track}' -> '{name}' is not a list")
            for record in part:
                if isinstance(record, dict):
                    if record.get("chrom", name) != name:
                        raise Failure(f"a record of {name} names {record.get('chrom')!r}")
                    if "chrom" not in record:
                        record = {**record, "chrom": name}
                records.append(record)
    else:
        raise Failure(f"'{track}' holds neither a list nor one list per chromosome")
    returned = data.get("itemsReturned")
    if returned is not None and as_int(returned, "itemsReturned") != len(records):
        raise Failure(f"itemsReturned is {returned} and the answer holds {len(records)} records")
    if chrom is not None:
        for record in records:
            if isinstance(record, dict) and record.get("chrom") != chrom:
                raise Failure(f"asked for {chrom}, got a record of {record.get('chrom')!r}")
    return records


def download_records(client, track, parameters):
    """Every record of `track`: (records, download time stamp, URL of the first call, fallback used)."""
    url = client.url("/getData/track", hubUrl=HUB_URL, genome=GENOME, track=track, **parameters)
    data, _ = client.get_json(url)
    stamp = data.get("downloadTimeStamp", "")
    if not truncated(data):
        return records_of(data, track), stamp, url, False

    print("  whole-genome answer cut short by UCSC: asking chromosome by chromosome", flush=True)
    chrom_url = client.url("/list/chromosomes", hubUrl=HUB_URL, genome=GENOME, track=track)
    chrom_data, _ = client.get_json(chrom_url)
    chromosomes = chrom_data.get("chromosomes")
    if not isinstance(chromosomes, dict) or not chromosomes:
        raise Failure(f"no chromosome list for {track}")
    records = []
    for chrom in sorted(chromosomes, key=chrom_key):
        part_url = client.url(
            "/getData/track", hubUrl=HUB_URL, genome=GENOME, track=track, chrom=chrom, **parameters
        )
        part, _ = client.get_json(part_url)
        if truncated(part):
            raise Failure(f"the answer for {chrom} alone is cut short too")
        records.extend(records_of(part, track, chrom=chrom))
    return records, stamp, url, True


def fetch_track(client, out, row, parameters):
    """Download one selected track. Returns 'skipped' or 'fetched'; raises Failure otherwise."""
    track = row["track"]
    path, sidecar, relative = track_paths(out, row)
    have_file, have_sidecar = os.path.lexists(path), os.path.lexists(sidecar)
    if have_file and have_sidecar:
        if sha256_file(path) == read_sidecar(sidecar):
            return "skipped"
        raise Failure(f"{path} is not the file its .sha256 names: left as it is")
    if have_file or have_sidecar:
        raise Failure(f"{path} or its .sha256 exists without the other: left as it is")
    refuse_existing(path)
    refuse_existing(sidecar)

    before = client.requests
    records, stamp, url, fallback = download_records(client, track, parameters)
    if not records:
        raise Failure("the track has no record")
    rows = sorted_bed(records)
    data = gzip_bytes(bed_text(rows).encode("utf-8"))
    digest = hashlib.sha256(data).hexdigest()
    write_new(path, data)
    write_new(sidecar, f"{digest}  {os.path.basename(path)}\n".encode("utf-8"))
    append_row(
        os.path.join(out, "manifest", "fetched.tsv"),
        FETCHED_FIELDS,
        {
            "track": track,
            "file": relative,
            "records": len(rows),
            "records_off_primary": sum(1 for record in rows if record[0] not in PRIMARY_RANK),
            "total_bp": sum(record[2] - record[1] for record in rows),
            "api_url": url,
            "downloadTimeStamp": clean(stamp),
            "sha256": digest,
            "requests": client.requests - before,
            "fallback": "yes" if fallback else "no",
        },
    )
    print(
        f"  {len(rows)} records, {len(rows[0])} columns, {len(data)} bytes, {client.requests - before} request(s)",
        flush=True,
    )
    return "fetched"


def cmd_fetch(args):
    selection = read_selection(args.out)
    if args.tracks:
        known = {row["track"] for row in selection}
        unknown = [track for track in args.tracks if track not in known]
        if unknown:
            raise Failure(f"not in selection.tsv: {', '.join(unknown)}")
        selection = [row for row in selection if row["track"] in set(args.tracks)]

    client = make_client(args)
    parameters = data_parameters(args)
    outcomes = {"fetched": 0, "skipped": 0}
    failed = []
    in_a_row = 0
    for number, row in enumerate(selection, 1):
        print(f"[{number}/{len(selection)}] {row['track']}", flush=True)
        try:
            outcome = fetch_track(client, args.out, row, parameters)
        except Failure as problem:
            failed.append((row["track"], str(problem)))
            print(f"  FAILED: {problem}", flush=True)
            in_a_row += 1
            if in_a_row >= CONSECUTIVE_FAILURES_THAT_STOP:
                print(f"{in_a_row} tracks failed in a row: stopping", flush=True)
                break
            continue
        in_a_row = 0
        outcomes[outcome] += 1
        if outcome == "skipped":
            print("  already there, checksum verified: skipped", flush=True)

    not_tried = len(selection) - outcomes["fetched"] - outcomes["skipped"] - len(failed)
    print(
        f"fetched {outcomes['fetched']}, skipped {outcomes['skipped']}, failed {len(failed)}, "
        f"not tried {not_tried}, requests {client.requests}"
    )
    for track, problem in failed:
        print(f"failed\t{track}\t{problem}")
    return 1 if failed or not_tried else 0


def cmd_check_chrom(args):
    rows = [row for row in read_selection(args.out) if row["track"] == args.track]
    if not rows:
        raise Failure(f"{args.track} is not in selection.tsv")
    path, sidecar, _ = track_paths(args.out, rows[0])
    if not (os.path.isfile(path) and os.path.isfile(sidecar)):
        raise Failure(f"{path} or its .sha256 is missing: fetch the track first")
    if sha256_file(path) != read_sidecar(sidecar):
        raise Failure(f"{path} is not the file its .sha256 names")
    saved = [record for record in read_bed(path) if record[0] == args.chrom]

    client = make_client(args)
    url = client.url(
        "/getData/track",
        hubUrl=HUB_URL,
        genome=GENOME,
        track=args.track,
        chrom=args.chrom,
        **data_parameters(args),
    )
    data, _ = client.get_json(url)
    if truncated(data):
        raise Failure(f"the answer for {args.chrom} is cut short by UCSC")
    asked = sorted_bed(records_of(data, args.track, chrom=args.chrom))

    print(f"{args.track} {args.chrom}: {len(asked)} records from the API, {len(saved)} in the file")
    if asked == saved:
        print("equal")
        return 0
    only_api = sorted(set(asked) - set(saved), key=sort_key)
    only_file = sorted(set(saved) - set(asked), key=sort_key)
    print(f"different: {len(only_api)} only in the API answer, {len(only_file)} only in the file")
    for label, records in (("API only", only_api), ("file only", only_file)):
        for record in records[:10]:
            print(f"  {label}\t" + "\t".join(str(value) for value in record))
    return 1


# --- summary -----------------------------------------------------------------------------------


def file_report(path):
    """Statistics of one saved file and, per check it fails, where it first fails."""
    lengths, scores = [], []
    on_x = on_y = off_primary = 0
    columns = 0
    problems = {}
    previous_order = previous_interval = None
    furthest_end = {}
    for number, record in enumerate(read_bed(path), 1):
        chrom, start, end = record[:3]
        columns = len(record)
        where = f"line {number} ({chrom}:{start}-{end})"
        lengths.append(end - start)
        if columns == 6:
            scores.append(record[4])
        on_x += chrom == "chrX"
        on_y += chrom == "chrY"
        off_primary += chrom not in PRIMARY_RANK
        if not chrom.startswith("chr"):
            problems.setdefault("chrom_prefix", where)
        if not 0 <= start < end:
            problems.setdefault("start_before_end", where)
        order = chrom_key(chrom) + (start,)
        if previous_order is not None and order < previous_order:
            problems.setdefault("sorted", where)
        previous_order = order
        if (chrom, start, end) == previous_interval:
            problems.setdefault("no_duplicates", where)
        elif start < furthest_end.get(chrom, 0):
            problems.setdefault("no_overlaps", where)
        previous_interval = (chrom, start, end)
        furthest_end[chrom] = max(end, furthest_end.get(chrom, 0))
    if not lengths:
        raise Failure("no record")
    statistics_of_file = {
        "columns": columns,
        "hmrs": len(lengths),
        "total_bp": sum(lengths),
        "median_length": f"{statistics.median(lengths):g}",
        "mean_length": f"{sum(lengths) / len(lengths):.1f}",
        "median_cpgs": f"{statistics.median(scores):g}" if scores else "",
        "records_chrX": on_x,
        "records_chrY": on_y,
        "records_off_primary": off_primary,
    }
    return statistics_of_file, problems


def flags_of(report):
    flags = []
    low, high = HMR_COUNT_RANGE
    if not low <= report["hmrs"] <= high:
        flags.append(f"hmrs_outside_{low}-{high}")
    low, high = MEAN_LENGTH_RANGE
    if not low <= report["total_bp"] / report["hmrs"] <= high:
        flags.append(f"mean_length_outside_{low}-{high}")
    return flags


def cmd_summarize(args):
    selection = read_selection(args.out)
    manifest = os.path.join(args.out, "manifest")
    summary_path = os.path.join(manifest, "summary.tsv")
    checks_path = os.path.join(manifest, "checks.txt")
    refuse_existing(summary_path)
    refuse_existing(checks_path)

    fetched_path = os.path.join(manifest, "fetched.tsv")
    fetched = {}
    if os.path.isfile(fetched_path):
        fetched = {row["track"]: row for row in read_table(fetched_path)}

    failures = {name: [] for name, _ in CHECKS}
    summary, flagged = [], []
    for row in selection:
        track = row["track"]
        path, sidecar, _ = track_paths(args.out, row)
        if not (os.path.isfile(path) and os.path.isfile(sidecar)):
            failures["file_present"].append((track, "file or .sha256 missing"))
            continue
        digest = sha256_file(path)
        if digest != read_sidecar(sidecar):
            failures["checksum"].append((track, "checksum differs from the .sha256"))
        if fetched.get(track, {}).get("sha256") != digest:
            failures["fetched_row"].append((track, "no row of fetched.tsv with this checksum"))
        try:
            report, problems = file_report(path)
        except (Failure, OSError, EOFError) as problem:
            failures["readable"].append((track, str(problem)))
            continue
        for check, where in problems.items():
            failures[check].append((track, where))
        flags = flags_of(report)
        if flags:
            flagged.append((track, flags, report))
        summary.append(
            {
                **report,
                "track": track,
                "study": row["study"],
                "experiment": row["experiment"],
                "sample": row["sample"],
                "flags": ",".join(flags),
            }
        )

    lines = ["\t".join(SUMMARY_FIELDS)]
    lines += ["\t".join(str(row[field]) for field in SUMMARY_FIELDS) for row in summary]
    write_new(summary_path, ("\n".join(lines) + "\n").encode("utf-8"))

    report_lines = [
        f"MethBase2 HMR files under {args.out}",
        f"written {datetime.datetime.now().isoformat(timespec='seconds')}",
        f"selected tracks: {len(selection)}; files read: {len(summary)}",
        "",
    ]
    for name, meaning in CHECKS:
        bad = failures[name]
        report_lines.append(f"{'FAIL' if bad else 'PASS'} {name}: {meaning}" + (f" ({len(bad)} tracks)" if bad else ""))
        report_lines += [f"    {track}\t{detail}" for track, detail in bad]
    low_count, high_count = HMR_COUNT_RANGE
    low_length, high_length = MEAN_LENGTH_RANGE
    report_lines += [
        "",
        f"flagged, outside {low_count}-{high_count} HMRs or a mean length of {low_length}-{high_length} bp "
        f"(not a failed check): {len(flagged)}",
    ]
    report_lines += [
        f"    {track}\t{','.join(flags)}\thmrs={report['hmrs']}\tmean_length={report['mean_length']}"
        for track, flags, report in flagged
    ]
    if summary:
        counts = [row["hmrs"] for row in summary]
        total = sum(row["total_bp"] for row in summary)
        report_lines += [
            "",
            f"files with six columns (name, CpG count, strand): {sum(row['columns'] == 6 for row in summary)}; "
            f"with three: {sum(row['columns'] == 3 for row in summary)}",
            f"HMRs per methylome: min {min(counts)}, median {statistics.median(counts):g}, max {max(counts)}",
            f"mean HMR length over all files: {total / sum(counts):.1f} bp",
            f"records off the primary chromosomes: {sum(row['records_off_primary'] for row in summary)}",
        ]
    text = "\n".join(report_lines) + "\n"
    write_new(checks_path, text.encode("utf-8"))
    print(text, end="")
    print(f"wrote {summary_path}")
    print(f"wrote {checks_path}")
    return 1 if any(failures.values()) else 0


# --- command line ------------------------------------------------------------------------------


def build_parser():
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--out", required=True, help="folder everything is written under")
    common.add_argument(
        "--label",
        action="append",
        help="short label of the methylomes to select, exact after stripping spaces (repeatable; default Sperm)",
    )
    common.add_argument("--sleep", type=float, default=5.0, help="seconds between two requests (5)")
    common.add_argument("--max-retries", type=int, default=3, help="retries after a timeout or HTTP 5xx (3)")
    common.add_argument("--timeout", type=float, default=120.0, help="seconds before a request times out (120)")
    common.add_argument(
        "--max-items-output",
        type=int,
        default=-1,
        help="maxItemsOutput of the /getData/track calls; -1 asks UCSC for its maximum (default), 0 leaves it out",
    )

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", parents=[common], help="track list and selection").set_defaults(run=cmd_list)
    fetch = commands.add_parser("fetch", parents=[common], help="download the selected tracks")
    fetch.add_argument("--tracks", nargs="+", help="only these tracks of selection.tsv")
    fetch.set_defaults(run=cmd_fetch)
    check = commands.add_parser("check-chrom", parents=[common], help="one chromosome against the saved file")
    check.add_argument("--track", required=True)
    check.add_argument("--chrom", required=True)
    check.set_defaults(run=cmd_check_chrom)
    commands.add_parser("summarize", parents=[common], help="statistics and checks, no network").set_defaults(
        run=cmd_summarize
    )
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    if not args.label:
        args.label = ["Sperm"]
    try:
        return args.run(args)
    except Failure as problem:
        print(f"error: {problem}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
