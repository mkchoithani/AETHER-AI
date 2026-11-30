"""HTTP server for the web interface. Standard library only — no build step.

Serves ui/index.html and one JSON endpoint. Deliberately not FastAPI: a research
tool a lab can run with `python3 -m aether.server` and nothing else installed is
worth more than a framework.
"""
from __future__ import annotations

import json
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from . import (backends, discovery, explain, generative, orchestrator,
               sources)

UI = Path(__file__).resolve().parent.parent / "ui"
_lock = threading.Semaphore(4)          # the public APIs are shared; be a good citizen


def _target_json(t) -> dict:
    return {
        "symbol": t.symbol, "ensembl": t.ensembl_id, "uniprot": t.uniprot,
        "blind": t.blind_score, "published": t.published_score,
        "drug_evidence": t.drug_channel, "novel": t.novel,
        "channels": t.channels,
        "literature": t.literature or {}, "research": t.research or {},
        "structure": t.structure or {},
        "tractability": (None if t.tractability is None else
                         {"verdict": t.tractability.verdict, "ran": t.tractability.ran,
                          "chembl_id": t.tractability.chembl_id,
                          "n_compounds": t.tractability.n_compounds}),
        # Phase 1 agents. Each is a full evidence record -- grade, status,
        # sources, uncertainty, limitations -- not a bare value, so the
        # interface can show WHY a figure should or should not be trusted.
        "gene": t.gene or None,
        "papers": t.papers or None,
        "crispr": t.crispr or None,
        "chemistry": t.chemistry or None,
    }


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    timeout = 600          # the examiner fits models; the default would cut it off

    def log_message(self, fmt, *args):      # quieter default log
        print(f"  {self.address_string()} {fmt % args}")

    def _send(self, code: int, body: bytes, ctype: str):
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        url = urlparse(self.path)
        if url.path in ("/", "/index.html"):
            return self._send(200, (UI / "index.html").read_bytes(), "text/html; charset=utf-8")
        if url.path == "/api/ask":
            qs = parse_qs(url.query)
            question = (qs.get("q") or [""])[0].strip()
            shortlist = int((qs.get("n") or ["8"])[0])
            examine = int((qs.get("examine") or ["0"])[0])
            if not question:
                return self._send(400, b'{"error":"no question"}', "application/json")
            with _lock:
                try:
                    run = orchestrator.run(question, shortlist=shortlist,
                                           examine=examine, log=lambda *a: None)
                except sources.SourceError as exc:
                    return self._send(200, json.dumps(
                        {"ok": False, "error": str(exc)}).encode(), "application/json")
            ev = run.evidence
            payload = {
                "ok": True, "question": run.question, "seconds": run.seconds,
                "concept": {"id": run.concept.disease_id, "name": run.concept.name,
                            "warnings": run.concept.warnings,
                            "candidates": run.concept.candidates},
                "targets": [_target_json(t) for t in run.targets],
                "evidence": {"circularity": ev.circularity, "n_novel": ev.n_novel,
                             "n_in_trials": ev.n_in_trials, "notes": ev.notes,
                             "failures": ev.failures},
                "gaps": run.gaps,
                "plan": ({"intent": run.plan.intent.value,
                          "explain": run.plan.explain(),
                          "selected": run.plan.selected,
                          "skipped": run.plan.skipped,
                          "stages": run.plan.stages,
                          "n_targets": run.plan.n_targets,
                          "estimate_seconds": run.plan.estimate_seconds}
                         if run.plan else None),
                "trail": run.trail,
                "graph": (run.graph.summary() if run.graph else None),
                "backends": {"structure": backends.capability_matrix(),
                             "generative": generative.backends()},
                "trace": run.trace,
                "report_markdown": explain.report(run),
            }
            return self._send(200, json.dumps(payload).encode(), "application/json")
        if url.path == "/api/examine":
            # The chemistry examiner, one target at a time and on demand.
            #
            # It is not part of /api/ask because it is slow in a way the other
            # stages are not: it downloads the target's full measured activity
            # data and fits three models. Running it for ten targets inside a
            # page load would time out the browser and hammer ChEMBL. A button
            # per target makes the cost visible to whoever is choosing to pay it.
            qs = parse_qs(url.query)
            symbol = (qs.get("symbol") or [""])[0].strip()
            uniprot = (qs.get("uniprot") or [""])[0].strip() or None
            if not symbol:
                return self._send(400, b'{"error":"no symbol"}', "application/json")
            ok, why = discovery.available()
            if not ok:
                return self._send(200, json.dumps(
                    {"ok": False, "ran": False, "verdict": why}).encode(), "application/json")
            with _lock:
                t = discovery.examine(symbol, uniprot)
            return self._send(200, json.dumps({
                "ok": True, "ran": t.ran, "symbol": t.symbol, "verdict": t.verdict,
                "chembl_id": t.chembl_id, "n_compounds": t.n_compounds,
                "splits": (t.detail or {}).get("splits", {}),
            }).encode(), "application/json")
        self._send(404, b"not found", "text/plain")


def main(port: int = 8900):
    srv = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    print(f"AetherAI UI on http://127.0.0.1:{port}  (ctrl-c to stop)")
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")


if __name__ == "__main__":
    import sys
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8900)
