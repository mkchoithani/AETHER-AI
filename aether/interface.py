"""CONVERSATIONAL AI INTERFACE — the front door.

A prompt loop, not a chatbot. It takes a question, runs the platform and prints
the report. It does not paraphrase the question, answer from memory, or fill a
gap with a plausible sentence, because every one of those would put text in
front of a researcher that no stage of the pipeline established.
"""
from __future__ import annotations

import sys

from . import explain, orchestrator, sources

BANNER = """AetherAI — ask about a disease in plain English.

  examples:  find a treatment for idiopathic pulmonary fibrosis
             what should we target in ulcerative colitis?
             psoriasis

  :examine N   run the chemistry examiner on the top N targets (slow)
  :n N         shortlist size (default 8)
  :quit
"""


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv:
        return _once(" ".join(argv), shortlist=8, examine=0)
    print(BANNER)
    shortlist, examine = 8, 0
    while True:
        try:
            q = input("aether> ").strip()
        except (EOFError, KeyboardInterrupt):
            print()
            return 0
        if not q:
            continue
        if q in (":quit", ":q", "quit", "exit"):
            return 0
        if q.startswith(":examine"):
            examine = int(q.split()[-1]); print(f"  examiner: top {examine}"); continue
        if q.startswith(":n"):
            shortlist = int(q.split()[-1]); print(f"  shortlist: {shortlist}"); continue
        _once(q, shortlist, examine)


def _once(question: str, shortlist: int, examine: int) -> int:
    try:
        run = orchestrator.run(question, shortlist=shortlist, examine=examine,
                               log=lambda *a: print("   ", *a))
    except sources.SourceError as exc:
        print(f"\n  Could not answer: {exc}\n")
        return 1
    print()
    print(explain.report(run))
    print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
