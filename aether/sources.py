"""Live data sources. Every call here leaves the machine — read this first.

Hara Vara's own loop makes no network calls, and RESULTS.md section 20 has a test
that holds it to that. AetherAI is a different product with a different contract:
it exists to read public biology, so it cannot make that promise and does not.
Everything that reaches the network in AetherAI lives in this one module, so the
boundary is one file rather than a habit.

No API keys, no accounts, no personal data: these are four public endpoints.
"""
from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

CACHE = Path("data/aether_cache")
UA = "AetherAI/0.1 (non-commercial research prototype)"
OPENTARGETS = "https://api.platform.opentargets.org/api/v4/graphql"
OLS = "https://www.ebi.ac.uk/ols4/api/search"
PUBMED = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ALPHAFOLD_DB = "https://alphafold.ebi.ac.uk/api/prediction"
CTGOV = "https://clinicaltrials.gov/api/v2/studies"
ENSEMBL = "https://rest.ensembl.org"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
EUROPEPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"


class SourceError(RuntimeError):
    """A source could not answer. Never swallowed into a default."""


# NCBI asks unauthenticated clients to stay under 3 requests a second and blocks
# IPs that do not. A benchmark sweep makes hundreds of calls, so the limiter is
# here rather than left to each caller to remember.
_RATE = {"pubmed": 0.34, "europepmc": 0.2, "pubchem": 0.25}
_last: dict[str, float] = {}


def _throttle(kind: str) -> None:
    gap = _RATE.get(kind)
    if not gap:
        return
    prev = _last.get(kind)
    if prev is not None:
        wait = gap - (time.monotonic() - prev)
        if wait > 0:
            time.sleep(wait)
    _last[kind] = time.monotonic()


def _cache_key(kind: str, payload: str) -> Path:
    import hashlib
    h = hashlib.sha256(payload.encode()).hexdigest()[:16]
    return CACHE / kind / f"{h}.json"


def _get(url: str, *, data: bytes | None = None, kind: str, key: str,
         refresh: bool = False, tries: int = 3) -> dict:
    """Fetch and cache. A failure raises; it never returns an empty result.

    An agent that answers "no evidence found" when it actually failed to reach the
    server produces a report that reads as a negative finding. That is the single
    most dangerous failure mode in this pipeline, so there is no except-return-empty
    anywhere in this module.
    """
    path = _cache_key(kind, key)
    if path.exists() and not refresh:
        return json.loads(path.read_text())
    _throttle(kind)
    hdr = {"User-Agent": UA}
    if data is not None:
        hdr["Content-Type"] = "application/json"
    last: Exception | None = None
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=hdr)
            with urllib.request.urlopen(req, timeout=60) as resp:
                out = json.load(resp)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(out))
            return out
        except Exception as exc:                      # noqa: BLE001 - re-raised below
            last = exc
            if attempt < tries - 1 and _worth_retrying(exc):
                # Exponential backoff with a throttle-aware floor. Retrying a 404
                # or a malformed query just wastes someone else's capacity, so
                # only transient failures are retried at all.
                time.sleep(min(8.0, 1.5 * (2 ** attempt)))
                continue
            break
    raise SourceError(f"{kind} failed after {attempt + 1} "
                      f"{'try' if attempt == 0 else 'tries'}: "
                      f"{type(last).__name__}: {last}")


# Status codes worth another attempt: the server is busy or briefly broken.
# 404 and 400 mean the thing genuinely is not there or the query is wrong, and
# repeating them is just noise on somebody else's service.
RETRYABLE_STATUS = {408, 429, 500, 502, 503, 504}


def _worth_retrying(exc: Exception) -> bool:
    code = getattr(exc, "code", None)
    if code is not None:
        return code in RETRYABLE_STATUS
    return isinstance(exc, (urllib.error.URLError, TimeoutError, OSError))


def graphql(query: str, refresh: bool = False) -> dict:
    body = json.dumps({"query": query}).encode()
    out = _get(OPENTARGETS, data=body, kind="opentargets", key=query, refresh=refresh)
    if "errors" in out:
        raise SourceError(f"Open Targets rejected the query: {out['errors'][0]['message']}")
    return out["data"]


def ontology_search(text: str, rows: int = 5, refresh: bool = False) -> list[dict]:
    q = urllib.parse.urlencode({"q": text, "ontology": "efo,mondo", "rows": rows})
    out = _get(f"{OLS}?{q}", kind="ols", key=q, refresh=refresh)
    return out.get("response", {}).get("docs", [])


def pubmed_count(term: str, refresh: bool = False) -> int:
    """Hit count for a query.

    NCBI answers HTTP 200 with an esearchresult carrying no `count` when it is
    throttling or when the term upsets its parser. Observed live: it crashed a
    benchmark sweep nine diseases in. Treating the missing key as zero would have
    been worse than crashing -- "0 papers" is a finding and a throttled request
    is not -- so this raises and the caller decides.
    """
    q = urllib.parse.urlencode({"db": "pubmed", "term": term, "retmax": 0, "retmode": "json"})
    out = _get(f"{PUBMED}/esearch.fcgi?{q}", kind="pubmed", key=q, refresh=refresh)
    res = out.get("esearchresult", {})
    if "count" not in res:
        path = _cache_key("pubmed", q)          # do not keep a useless answer
        path.unlink(missing_ok=True)
        raise SourceError(f"PubMed returned no count for {term!r}: "
                          f"{res.get('ERROR') or list(res)[:4]}")
    return int(res["count"])


def pubmed_ids(term: str, retmax: int = 5, refresh: bool = False) -> list[str]:
    q = urllib.parse.urlencode({"db": "pubmed", "term": term, "retmax": retmax,
                                "retmode": "json", "sort": "relevance"})
    out = _get(f"{PUBMED}/esearch.fcgi?{q}", kind="pubmed", key=q, refresh=refresh)
    return out["esearchresult"].get("idlist", [])


def ensembl_gene(symbol: str, species: str = "homo_sapiens", refresh: bool = False) -> dict | None:
    """Canonical gene record: stable ID, locus, biotype, description."""
    path = f"/lookup/symbol/{species}/{urllib.parse.quote(symbol)}?expand=0&content-type=application/json"
    try:
        return _get(ENSEMBL + path, kind="ensembl", key=f"{species}:{symbol}", refresh=refresh)
    except SourceError as exc:
        if "400" in str(exc) or "404" in str(exc):
            return None            # the symbol is genuinely not in Ensembl
        raise


def uniprot_entry(accession: str, refresh: bool = False) -> dict | None:
    """Protein function, domains, subcellular location — curated, not inferred."""
    fields = ("accession,id,protein_name,gene_names,cc_function,ft_domain,"
              "cc_subcellular_location,cc_disease,xref_pdb,sequence")
    url = f"{UNIPROT}/{urllib.parse.quote(accession)}.json?fields={fields}"
    try:
        return _get(url, kind="uniprot", key=accession, refresh=refresh)
    except SourceError as exc:
        if "404" in str(exc):
            return None
        raise


def europepmc(query: str, page_size: int = 10, refresh: bool = False) -> dict:
    """Literature with titles, abstracts, DOIs and years — not just a hit count.

    PubMed's esearch gives a number; a number cannot be cited. Europe PMC
    returns the records themselves, which is what an evidence trail needs.
    """
    # sort=CITED desc at the API, not after paging. Europe PMC returns newest
    # first by default, which for a well-studied pair means a page of this
    # month's case reports with zero citations while the pivotal trials sit
    # unseen on page nine.
    q = urllib.parse.urlencode({"query": query, "format": "json",
                                "pageSize": page_size, "resultType": "core",
                                "sort": "CITED desc"})
    return _get(f"{EUROPEPMC}/search?{q}", kind="europepmc", key=q, refresh=refresh)


def europepmc_fulltext(pmcid: str, refresh: bool = False) -> str | None:
    """Full text of an OPEN-ACCESS record, as plain text.

    Only ever called for records Europe PMC flags open access. Full text for
    anything else belongs to its publisher, and this project does not scrape it.
    Returns None when the article has no full text in the open subset, which is
    a normal answer rather than a failure.
    """
    path = _cache_key("fulltext", pmcid)
    if path.exists() and not refresh:
        return path.read_text() or None
    _throttle("europepmc")
    url = f"{EUROPEPMC}/{urllib.parse.quote(pmcid)}/fullTextXML"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=60) as resp:
            xml = resp.read()
    except urllib.error.HTTPError as exc:
        if exc.code in (404, 403):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("")            # remember the absence, do not re-ask
            return None
        raise SourceError(f"full text for {pmcid}: HTTP {exc.code}")
    except Exception as exc:               # noqa: BLE001
        raise SourceError(f"full text for {pmcid}: {type(exc).__name__}: {exc}")
    text = _xml_to_text(xml)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return text or None


def _xml_to_text(xml: bytes) -> str:
    """Strip tags without an XML parser dependency, keeping sentence spacing."""
    import re
    body = re.split(rb"<body[^>]*>", xml, maxsplit=1)
    chunk = body[1] if len(body) > 1 else xml
    chunk = re.split(rb"</body>", chunk, maxsplit=1)[0]
    chunk = re.sub(rb"<(table-wrap|fig|ref-list|xref)[^>]*>.*?</\1>", b" ", chunk,
                   flags=re.S)
    txt = re.sub(rb"<[^>]+>", b" ", chunk).decode("utf-8", "replace")
    return " ".join(txt.split())


def pubchem_compound(name: str, refresh: bool = False) -> dict | None:
    """Look a compound up by name. Returns None when PubChem has no such name.

    PubChem answers 404 for an unknown name, which is a real answer about the
    compound and not a failure to reach the service. The two must not collapse.
    """
    # "SMILES" is the stereochemistry-bearing field. PubChem also serves
    # "ConnectivitySMILES", which silently DROPS stereocentres -- atorvastatin
    # comes back with its two @ markers gone. Taking that one would have made
    # the computed stereocentre count zero for every chiral drug, which is a
    # wrong number about a real molecule rather than a missing one.
    props = ("MolecularFormula,MolecularWeight,SMILES,InChIKey,"
             "XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,"
             "RotatableBondCount,Charge,IUPACName")
    url = f"{PUBCHEM}/compound/name/{urllib.parse.quote(name)}/property/{props}/JSON"
    try:
        out = _get(url, kind="pubchem", key=f"name:{name}", refresh=refresh)
    except SourceError as exc:
        if "404" in str(exc):
            return None
        raise
    rows = (out.get("PropertyTable") or {}).get("Properties") or []
    return rows[0] if rows else None


def clinical_trials(condition: str, intervention: str | None = None,
                    refresh: bool = False) -> dict:
    """Interventional studies for a condition, optionally naming a target.

    ClinicalTrials.gov matches the intervention field as free text, so a gene
    symbol finds trials of agents named after it and misses trials of agents that
    are not. It is a floor on activity, not a census, and the report says so.
    """
    params = {"query.cond": condition, "pageSize": 20, "format": "json",
              "countTotal": "true"}
    if intervention:
        params["query.intr"] = intervention
    q = urllib.parse.urlencode(params)
    out = _get(f"{CTGOV}?{q}", kind="ctgov", key=q, refresh=refresh)
    return {"count": out.get("totalCount", len(out.get("studies", []))),
            "studies": out.get("studies", [])}


def alphafold_entry(uniprot: str, refresh: bool = False) -> dict | None:
    """AlphaFold DB's precomputed model. Free, no application, AlphaFold 2 lineage.

    Returns None only when the entry genuinely does not exist (HTTP 404), which is
    a real answer about the protein. Any other failure raises.
    """
    try:
        out = _get(f"{ALPHAFOLD_DB}/{uniprot}", kind="alphafold", key=uniprot, refresh=refresh)
    except SourceError as exc:
        if "404" in str(exc):
            return None
        raise
    return out[0] if isinstance(out, list) and out else None
