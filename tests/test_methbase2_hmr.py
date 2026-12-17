"""Tests of scripts/methylation/methbase2_hmr.py. No network: urlopen is replaced by a fake API."""

import gzip
import importlib.util
import io
import json
import urllib.error
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "methylation" / "methbase2_hmr.py"
spec = importlib.util.spec_from_file_location("methbase2_hmr", SCRIPT)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

SPERM_1 = "ERP110208_ERX2735840_HMR"
SPERM_2 = "SRP332277_SRX000003_HMR"
DATA = "http://smithlab.usc.edu/methbase/data"


def track(label, study, sample, experiment, kind):
    return {
        "shortLabel": label,
        "longLabel": f"{label} {kind} of {experiment}",
        "type": "bigBed 6",
        "bigDataUrl": f"{DATA}/{study}/{sample}/{experiment}/{experiment}.{kind}.bb",
    }


TRACKLIST = {
    "downloadTime": "2026:12:17T16:00:00Z",
    "downloadTimeStamp": 1797523200,
    "genome": "hg38",
    "hg38": {
        SPERM_1: track("Sperm", "ERP110208", "Human_Sperm", "ERX2735840", "hmr"),
        "ERP110208_ERX2735840_PMD": track("Sperm", "ERP110208", "Human_Sperm", "ERX2735840", "pmd"),
        "ERP110208_ERX2735840_sym": track("Sperm", "ERP110208", "Human_Sperm", "ERX2735840", "sym"),
        "SRP000001_SRX000002_HMR": track("Testis", "SRP000001", "Human_Testis", "SRX000002", "hmr"),
        SPERM_2: track("Sperm  ", "SRP332277", "Human_Sperm2", "SRX000003", "hmr"),
        "SRP332277_SRX000004_HMR": track("Sperm cells", "SRP332277", "Human_Other", "SRX000004", "hmr"),
    },
}


def record(chrom, start, end, name, score=5):
    return {"chrom": chrom, "chromStart": start, "chromEnd": end, "name": name, "score": score, "strand": "+"}


RECORDS = [
    record("chr2", 500, 900, "HYPO3", 12),
    record("chr1", 3000, 4000, "HYPO2", 30),
    record("chr10", 40, 90, "HYPO4", 3),
    record("chr1", 100, 250, "HYPO1", 7),
    record("chrX", 10, 20, "HYPO5", 2),
    record("chr1_KI270706v1_random", 5, 50, "HYPO6", 4),
]
SORTED_LINES = [
    "chr1\t100\t250\tHYPO1\t7\t+",
    "chr1\t3000\t4000\tHYPO2\t30\t+",
    "chr2\t500\t900\tHYPO3\t12\t+",
    "chr10\t40\t90\tHYPO4\t3\t+",
    "chrX\t10\t20\tHYPO5\t2\t+",
    "chr1_KI270706v1_random\t5\t50\tHYPO6\t4\t+",
]
# The same regions as a track without name, score and strand returns them (SRP332277, trial of 2026-12-17).
RECORDS3 = [{field: rec[field] for field in ("chrom", "chromStart", "chromEnd")} for rec in RECORDS]
SORTED_LINES3 = ["\t".join(line.split("\t")[:3]) for line in SORTED_LINES]


class FakeResponse:
    status = 200

    def __init__(self, body):
        self.body = body

    def read(self):
        return self.body

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


class FakeAPI:
    """Stands in for urllib.request.urlopen: `answer(endpoint, query)` gives a dict or an exception."""

    def __init__(self, answer):
        self.answer = answer
        self.urls = []

    def __call__(self, request, timeout=None):
        url = request.full_url
        self.urls.append(url)
        assert url.startswith(mod.API_BASE)
        endpoint, _, query = url[len(mod.API_BASE):].partition("?")
        result = self.answer(endpoint, dict(item.split("=", 1) for item in query.split(";")))
        if isinstance(result, Exception):
            raise result
        return FakeResponse(json.dumps(result).encode())


def hub(records=RECORDS, cut_short=False, by_chromosome=False):
    """The answers of the hub: the track list, and `records` for every track."""

    def answer(endpoint, query):
        assert query["hubUrl"] == mod.HUB_URL and query["genome"] == "hg38"
        if endpoint == "/list/tracks":
            return TRACKLIST
        if endpoint == "/list/chromosomes":
            return {"chromosomes": {rec["chrom"]: 1_000_000 for rec in records}}
        assert endpoint == "/getData/track"
        name = query["track"]
        base = {"downloadTimeStamp": 1797523300, "track": name}
        if "chrom" in query:
            part = [rec for rec in records if rec["chrom"] == query["chrom"]]
            return {**base, "itemsReturned": len(part), name: part}
        if cut_short:
            return {**base, "itemsReturned": 2, "maxItemsLimit": True, name: records[:2]}
        if by_chromosome:
            grouped = {}
            for rec in records:
                grouped.setdefault(rec["chrom"], []).append(rec)
            return {**base, "itemsReturned": len(records), name: grouped}
        return {**base, "itemsReturned": len(records), name: records}

    return answer


def three_columns_for(name):
    """The hub, with the track `name` returning records of three fields."""

    def answer(endpoint, query):
        if endpoint == "/getData/track" and query["track"] == name:
            return hub(records=RECORDS3)(endpoint, query)
        return hub()(endpoint, query)

    return answer


@pytest.fixture
def api(monkeypatch):
    """Install a fake API; returns a function that sets the answers and gives the FakeAPI."""
    monkeypatch.setattr(mod.time, "sleep", lambda seconds: None)

    def install(answer=None):
        fake = FakeAPI(answer or hub())
        monkeypatch.setattr(mod.urllib.request, "urlopen", fake)
        return fake

    return install


def run(out, *arguments):
    return mod.main([arguments[0], "--out", str(out), "--sleep", "0", *arguments[1:]])


def lines_of(path):
    with gzip.open(path, "rt") as handle:
        return handle.read().splitlines()


def table(path):
    return mod.read_table(str(path))


# --- selection and names -------------------------------------------------------------------------


def test_selection_is_hmr_tracks_with_the_exact_label():
    rows, counts = mod.select_tracks(TRACKLIST["hg38"], ["Sperm"], stamp=1797523200)
    assert [row["track"] for row in rows] == [SPERM_1, SPERM_2]  # Testis, "Sperm cells" and the PMD are out
    assert counts == {"leaf": 6, "sym": 1, "hmr": 4}
    assert rows[1]["short_label"] == "Sperm"  # trailing spaces stripped
    assert rows[0]["downloadTimeStamp"] == "1797523200"
    assert [row["track"] for row in mod.select_tracks(TRACKLIST["hg38"], ["Testis"])[0]] == ["SRP000001_SRX000002_HMR"]


def test_names_and_paths_are_parsed():
    assert mod.parse_track_name(SPERM_1) == ("ERP110208", "ERX2735840")
    assert mod.parse_track_name("SRP1_SRX2_rep1_HMR") == ("SRP1", "SRX2_rep1")
    url = f"{DATA}/ERP110208/Human_Sperm/ERX2735840/ERX2735840.hmr.bb"
    assert mod.sample_from_url(url, "ERP110208", "ERX2735840") == "Human_Sperm"
    assert mod.sample_from_url("http://elsewhere/file.bb", "ERP110208", "ERX2735840") == ""
    for bad in ("ERP110208_ERX2735840_PMD", "ERP110208_HMR", "../x_y_HMR", "a_b/c_HMR", "a_.._HMR"):
        with pytest.raises(mod.Failure):
            mod.parse_track_name(bad)


# --- records -------------------------------------------------------------------------------------


def test_records_are_sorted_primary_chromosomes_first():
    assert mod.bed_text(mod.sorted_bed(RECORDS)).splitlines() == SORTED_LINES


@pytest.mark.parametrize(
    "bad",
    [
        record("chr1", 10, 10, "a"),
        record("chr1", 20, 10, "a"),
        record("chr1", -1, 10, "a"),
        {**record("chr1", 1, 10, "a"), "chromStart": "1.5"},
        {**record("chr1", 1, 10, "a"), "score": None},
        {**record("chr1", 1, 10, "a"), "name": "two words"},
        {**record("chr1", 1, 10, "a"), "strand": "?"},
        {"chrom": "chr1", "chromStart": 1, "chromEnd": 10, "name": "a"},  # a name and no score
        {"chrom": "chr1", "chromStart": 1, "chromEnd": 10, "score": 3},
        {"chrom": "chr1", "chromStart": 1, "chromEnd": 10, "strand": "+"},
        {"chrom": "chr1", "chromStart": 10, "chromEnd": 10},
        {"chrom": "chr1", "chromEnd": 10},
    ],
)
def test_a_bad_record_is_rejected(bad):
    with pytest.raises(mod.Failure):
        mod.bed_record(bad)


def test_a_record_has_six_fields_or_three():
    assert mod.bed_record(RECORDS[0]) == ("chr2", 500, 900, "HYPO3", 12, "+")
    assert mod.bed_record(RECORDS3[0]) == ("chr2", 500, 900)
    assert mod.bed_text(mod.sorted_bed(RECORDS3)).splitlines() == SORTED_LINES3
    with pytest.raises(mod.Failure):  # one track, both kinds of record
        mod.sorted_bed(RECORDS[:3] + RECORDS3[3:])


def test_a_track_of_three_columns_is_saved_with_three(tmp_path, api):
    api(three_columns_for(SPERM_2))
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch") == 0
    assert lines_of(tmp_path / "hmr" / "ERP110208" / "ERX2735840.hmr.bed.gz") == SORTED_LINES
    assert lines_of(tmp_path / "hmr" / "SRP332277" / "SRX000003.hmr.bed.gz") == SORTED_LINES3
    rows = table(tmp_path / "manifest" / "fetched.tsv")
    assert rows[1]["records"] == "6" and rows[1]["total_bp"] == "1655" and rows[1]["records_off_primary"] == "1"
    assert run(tmp_path, "check-chrom", "--track", SPERM_2, "--chrom", "chr1") == 0
    assert run(tmp_path, "summarize") == 0
    summary = table(tmp_path / "manifest" / "summary.tsv")
    assert [row["columns"] for row in summary] == ["6", "3"]
    assert summary[1]["median_cpgs"] == "" and summary[1]["median_length"] == "100" and summary[1]["hmrs"] == "6"
    assert "six columns (name, CpG count, strand): 1; with three: 1" in (tmp_path / "manifest" / "checks.txt").read_text()


def test_a_track_of_both_kinds_of_record_is_not_saved(tmp_path, api):
    api(hub(records=RECORDS[:3] + RECORDS3[3:]))
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch", "--tracks", SPERM_1) == 1
    assert not (tmp_path / "hmr").exists()


def test_a_file_of_both_kinds_of_line_is_not_read(tmp_path):
    path = tmp_path / "mixed.bed.gz"
    path.write_bytes(mod.gzip_bytes(b"chr1\t1\t5\tHYPO1\t2\t+\nchr1\t7\t9\n"))
    with pytest.raises(mod.Failure):
        list(mod.read_bed(str(path)))
    path = tmp_path / "four.bed.gz"
    path.write_bytes(mod.gzip_bytes(b"chr1\t1\t5\tHYPO1\n"))
    with pytest.raises(mod.Failure):
        list(mod.read_bed(str(path)))


def test_a_bad_record_leaves_no_file(tmp_path, api):
    api(hub(records=RECORDS + [record("chr3", 9, 9, "HYPO7")]))
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch") == 1
    assert not (tmp_path / "hmr").exists()
    assert not (tmp_path / "manifest" / "fetched.tsv").exists()


# --- list ----------------------------------------------------------------------------------------


def test_list_writes_the_answer_and_the_selection(tmp_path, api):
    fake = api()
    assert run(tmp_path, "list") == 0
    assert len(fake.urls) == 1 and fake.urls[0].endswith(
        f"/list/tracks?hubUrl={mod.HUB_URL};genome=hg38;trackLeavesOnly=1"
    )
    rows = table(tmp_path / "manifest" / "selection.tsv")
    assert [row["track"] for row in rows] == [SPERM_1, SPERM_2]
    assert rows[0]["study"] == "ERP110208" and rows[0]["experiment"] == "ERX2735840"
    assert rows[0]["sample"] == "Human_Sperm" and rows[0]["bigDataUrl"].endswith("ERX2735840.hmr.bb")
    (raw,) = (tmp_path / "manifest").glob("tracklist_hg38_*.json.gz")
    with gzip.open(raw) as handle:
        assert json.load(handle) == TRACKLIST
    assert len(table(tmp_path / "logs" / "requests.tsv")) == 1


def test_list_refuses_to_replace_a_selection(tmp_path, api):
    fake = api()
    assert run(tmp_path, "list") == 0
    before = (tmp_path / "manifest" / "selection.tsv").read_bytes()
    assert run(tmp_path, "list") == 1
    assert len(fake.urls) == 1  # refused before any request
    assert (tmp_path / "manifest" / "selection.tsv").read_bytes() == before


def test_write_new_never_overwrites(tmp_path):
    path = tmp_path / "folder" / "file.txt"
    mod.write_new(str(path), b"first")
    with pytest.raises(mod.Failure):
        mod.write_new(str(path), b"second")
    assert path.read_bytes() == b"first"
    other = tmp_path / "folder" / "other.txt"
    (tmp_path / "folder" / "other.txt.part").write_bytes(b"left by a run that died")
    with pytest.raises(mod.Failure):
        mod.write_new(str(other), b"data")
    assert not other.exists()


# --- fetch ---------------------------------------------------------------------------------------


def test_fetch_writes_sorted_files_and_resumes(tmp_path, api):
    fake = api()
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch") == 0
    assert len(fake.urls) == 3
    assert fake.urls[1].endswith(f"/getData/track?hubUrl={mod.HUB_URL};genome=hg38;track={SPERM_1};maxItemsOutput=-1")
    first = tmp_path / "hmr" / "ERP110208" / "ERX2735840.hmr.bed.gz"
    second = tmp_path / "hmr" / "SRP332277" / "SRX000003.hmr.bed.gz"
    assert lines_of(first) == SORTED_LINES and lines_of(second) == SORTED_LINES
    sidecar = Path(str(first) + ".sha256").read_text().split()
    assert sidecar == [mod.sha256_file(str(first)), "ERX2735840.hmr.bed.gz"]
    rows = table(tmp_path / "manifest" / "fetched.tsv")
    assert [row["track"] for row in rows] == [SPERM_1, SPERM_2]
    assert rows[0]["records"] == "6" and rows[0]["records_off_primary"] == "1"
    assert rows[0]["total_bp"] == str(150 + 1000 + 400 + 50 + 10 + 45)
    assert rows[0]["sha256"] == sidecar[0] and rows[0]["fallback"] == "no" and rows[0]["requests"] == "1"
    assert rows[0]["downloadTimeStamp"] == "1797523300"

    assert run(tmp_path, "fetch") == 0  # both files are there with their checksum: no request
    assert len(fake.urls) == 3
    assert len(table(tmp_path / "manifest" / "fetched.tsv")) == 2


def test_fetch_leaves_a_file_that_is_not_its_checksum(tmp_path, api):
    fake = api()
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch", "--tracks", SPERM_1) == 0
    path = tmp_path / "hmr" / "ERP110208" / "ERX2735840.hmr.bed.gz"
    path.write_bytes(path.read_bytes() + b"changed")
    changed = path.read_bytes()
    requests = len(fake.urls)
    assert run(tmp_path, "fetch", "--tracks", SPERM_1) == 1
    assert path.read_bytes() == changed and len(fake.urls) == requests


def test_fetch_refuses_a_track_that_is_not_selected(tmp_path, api):
    api()
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch", "--tracks", "SRP000001_SRX000002_HMR") == 1


def test_whole_genome_answer_given_per_chromosome(tmp_path, api):
    api(hub(by_chromosome=True))
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch", "--tracks", SPERM_1) == 0
    assert lines_of(tmp_path / "hmr" / "ERP110208" / "ERX2735840.hmr.bed.gz") == SORTED_LINES


def test_an_answer_cut_short_is_asked_again_per_chromosome(tmp_path, api):
    fake = api(hub(cut_short=True))
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch", "--tracks", SPERM_1) == 0
    assert lines_of(tmp_path / "hmr" / "ERP110208" / "ERX2735840.hmr.bed.gz") == SORTED_LINES
    asked = [url.partition("chrom=")[2].partition(";")[0] for url in fake.urls if "chrom=" in url]
    assert asked == ["chr1", "chr2", "chr10", "chrX", "chr1_KI270706v1_random"]
    assert sum("/list/chromosomes?" in url for url in fake.urls) == 1
    (row,) = table(tmp_path / "manifest" / "fetched.tsv")
    assert row["fallback"] == "yes" and row["requests"] == "7" and row["records"] == "6"


def test_items_returned_must_be_the_records(tmp_path, api):
    def answer(endpoint, query):
        result = hub()(endpoint, query)
        if endpoint == "/getData/track":
            result["itemsReturned"] = 99
        return result

    api(answer)
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch", "--tracks", SPERM_1) == 1
    assert not (tmp_path / "hmr").exists()


# --- requests ------------------------------------------------------------------------------------


def http_error(code):
    return urllib.error.HTTPError("url", code, "error", {}, io.BytesIO(b'{"error": "no"}'))


def test_retries_after_5xx_and_timeouts_only(tmp_path, api):
    answers = [http_error(503), urllib.error.URLError(TimeoutError("timed out")), {"ok": 1}]
    fake = api(lambda endpoint, query: answers.pop(0))
    client = mod.Client(str(tmp_path), sleep=0, max_retries=3, timeout=1)
    data, _ = client.get_json(client.url("/list/tracks", hubUrl=mod.HUB_URL, genome="hg38"))
    assert data == {"ok": 1} and len(fake.urls) == 3 and client.requests == 3
    log = table(tmp_path / "logs" / "requests.tsv")
    assert [row["status"] for row in log] == ["503", "timeout", "200"]

    fake = api(lambda endpoint, query: http_error(400))
    with pytest.raises(mod.Failure):
        client.get(client.url("/list/tracks", hubUrl=mod.HUB_URL, genome="hg38"))
    assert len(fake.urls) == 1  # a 4xx is not tried again

    fake = api(lambda endpoint, query: http_error(500))
    with pytest.raises(mod.Failure):
        client.get(client.url("/list/tracks", hubUrl=mod.HUB_URL, genome="hg38"))
    assert len(fake.urls) == 4  # the first try and three retries


def test_requests_are_spaced_also_after_an_earlier_run(tmp_path, api, monkeypatch):
    api(lambda endpoint, query: {"ok": 1})
    waits = []
    monkeypatch.setattr(mod.time, "sleep", waits.append)
    url = mod.Client.url("/list/tracks", hubUrl=mod.HUB_URL, genome="hg38")

    first_run = mod.Client(str(tmp_path), sleep=5, max_retries=0, timeout=1)
    first_run.get(url)
    assert waits == []  # no request log yet: nothing to wait for
    first_run.get(url)
    assert len(waits) == 1 and 4 < waits[0] <= 5  # the same run

    second_run = mod.Client(str(tmp_path), sleep=5, max_retries=0, timeout=1)
    second_run.get(url)
    assert len(waits) == 2 and 4 < waits[1] <= 5  # the request log of the first run is seconds old

    elsewhere = mod.Client(str(tmp_path / "other_folder"), sleep=5, max_retries=0, timeout=1)
    elsewhere.get(url)
    assert len(waits) == 2


# --- check-chrom and summarize -------------------------------------------------------------------


def test_check_chrom_compares_one_chromosome(tmp_path, api):
    api()
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch", "--tracks", SPERM_1) == 0
    assert run(tmp_path, "check-chrom", "--track", SPERM_1, "--chrom", "chr1") == 0
    api(hub(records=RECORDS + [record("chr1", 9000, 9100, "HYPO9")]))
    assert run(tmp_path, "check-chrom", "--track", SPERM_1, "--chrom", "chr1") == 1
    assert run(tmp_path, "check-chrom", "--track", SPERM_1, "--chrom", "chr2") == 0


def test_summarize_writes_the_summary_and_the_checks(tmp_path, api):
    fake = api()
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch") == 0
    requests = len(fake.urls)
    assert run(tmp_path, "summarize") == 0  # too few HMRs is a flag, not a failed check
    assert len(fake.urls) == requests  # no network
    rows = table(tmp_path / "manifest" / "summary.tsv")
    assert [row["track"] for row in rows] == [SPERM_1, SPERM_2]
    assert rows[0]["columns"] == "6" and rows[0]["hmrs"] == "6" and rows[0]["total_bp"] == "1655"
    assert rows[0]["median_length"] == "100" and rows[0]["mean_length"] == "275.8"
    assert rows[0]["median_cpgs"] == "5.5" and rows[0]["records_chrX"] == "1" and rows[0]["records_chrY"] == "0"
    assert rows[0]["records_off_primary"] == "1"
    assert rows[0]["flags"] == "hmrs_outside_25000-110000,mean_length_outside_750-4000"
    checks = (tmp_path / "manifest" / "checks.txt").read_text()
    assert "FAIL" not in checks and checks.count("PASS") == len(mod.CHECKS)
    assert run(tmp_path, "summarize") == 1  # the two files are not replaced


def test_summarize_fails_on_bad_files(tmp_path, api):
    api()
    assert run(tmp_path, "list") == 0
    assert run(tmp_path, "fetch", "--tracks", SPERM_1) == 0  # the second track has no file
    bad = "chr2\t500\t900\ta\t1\t+\nchr1\t100\t250\tb\t1\t+\nchr1\t200\t300\tc\t1\t+\nchr1\t200\t300\tc\t1\t+\n"
    data = mod.gzip_bytes(bad.encode())
    path = tmp_path / "hmr" / "ERP110208" / "ERX2735840.hmr.bed.gz"
    path.write_bytes(data)
    Path(str(path) + ".sha256").write_text(f"{mod.hashlib.sha256(data).hexdigest()}  {path.name}\n")
    assert run(tmp_path, "summarize") == 1
    checks = (tmp_path / "manifest" / "checks.txt").read_text()
    for name in ("file_present", "fetched_row", "sorted", "no_overlaps", "no_duplicates"):
        assert f"FAIL {name}" in checks
    for name in ("checksum", "readable", "chrom_prefix", "start_before_end"):
        assert f"PASS {name}" in checks
