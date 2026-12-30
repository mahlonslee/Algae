import http.server
import threading
import urllib.parse

import pytest

from mag_submit.metadata import Eutils, fetch_biosamples
from test_units import BIOSAMPLE_XML


def _server(replies):
    """Answers each request with the next (status, headers, body); the last one repeats."""
    seen = []

    class H(http.server.BaseHTTPRequestHandler):
        def do_POST(self):
            seen.append(urllib.parse.parse_qs(self.rfile.read(int(self.headers["Content-Length"])).decode()))
            code, headers, body = replies[min(len(seen), len(replies)) - 1]
            self.send_response(code)
            for k, v in headers.items():
                self.send_header(k, v)
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *a):
            pass

    srv = http.server.HTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_port}", seen


def test_eutils_waits_as_told_and_does_not_repeat_bad_requests(monkeypatch):
    from mag_submit import metadata
    waits = []
    monkeypatch.setattr(metadata.time, "sleep", waits.append)
    srv, url, seen = _server([(429, {"Retry-After": "7"}, b""), (503, {}, b""), (200, {}, b"ok")])
    assert Eutils(url).get("efetch") == b"ok"
    srv.shutdown()
    assert 7.0 in waits and 20.0 in waits
    srv, url, seen = _server([(400, {}, b"")])
    with pytest.raises(metadata.FetchError):
        Eutils(url).get("efetch")
    srv.shutdown()
    assert len(seen) == 1


def test_eutils_failed_search_is_an_error_and_fetch_asks_for_all():
    from mag_submit.metadata import FetchError
    srv, url, seen = _server([(200, {}, b'{"esearchresult": {"ERROR": "Search Backend failed"}}')])
    with pytest.raises(FetchError):
        fetch_biosamples(Eutils(url, pause=0), ["SAMN1"])
    srv.shutdown()
    srv, url, seen = _server([(200, {}, b'{"esearchresult": {"count": "35", "webenv": "W", "querykey": "1"}}'),
                              (200, {}, BIOSAMPLE_XML)])
    fetch_biosamples(Eutils(url, pause=0), ["SAMN1"])
    srv.shutdown()
    assert seen[1]["retmax"] == ["35"]


def test_epithets_that_begin_like_sp_cf_or_aff():
    from mag_submit.naming import binomial
    assert binomial("Chaetoceros affinis CCMP159") == "Chaetoceros affinis"
    assert binomial("Ulva spinulosa") == "Ulva spinulosa"
    for x in ("Chlorella sp. A99", "Chlorella sp A99", "Chlorella cf. vulgaris", "Chlorella aff. vulgaris", "Chlorella spp."):
        assert binomial(x) == ""
