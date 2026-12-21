from __future__ import annotations
from typing import Any, Dict, List

from ...uspto_odp.client import USPTOClient, NotFoundError
from ...uspto_odp.patent.applications import search_applications
from ...uspto_odp.types import Pagination


def _safe_get(d: Any, *path: str, default: Any = "") -> Any:
    cur = d
    for p in path:
        if isinstance(cur, dict) and p in cur:
            cur = cur[p]
        else:
            return default
    return cur


def _to_str(v: Any) -> str:
    if v is None:
        return ""
    if isinstance(v, (list, tuple)):
        return "; ".join(_to_str(x) for x in v if x is not None)
    return str(v)

def _search_uspto_patents(company: str, *, limit: int = 200) -> Dict[str, Any]:
    """
    Search USPTO ODP patent applications for a company.

    Notes:
      - USPTO ODP enforces max limit 100 per page.
      - We keep the query parser happy by using simple trailing wildcards and exact phrases.
      - We de-dup across pages and across query variants.
    """
    name = (company or "").strip()
    if not name:
        return {"results": []}

    client = USPTOClient()

    target = max(0, int(limit or 0))
    if target == 0:
        return {"results": []}

    page_size = min(100, target)

    # De-dupe key (prefer application number; fall back to patent number; else repr)
    def _dedup_key(r: dict) -> str:
        a = str(r.get("applicationNumberText") or "").strip()
        p = str(r.get("patentNumber") or "").strip()
        return a or p or repr(r)

    seen: set[str] = set()
    all_results: list[dict] = []

    offset = 0

    while len(all_results) < target:
        res = search_applications(
            client,
            q=name,
            pagination=Pagination(offset=offset, limit=page_size),
            method="auto",
        ) or {}
        print(res) 
        # Issue: Output has a different structure than expected by ChatGPT method

        # Defensive: support a few response shapes
        page_items = None
        for key in ("results", "data", "items", "documents"):
            if isinstance(res.get(key), list):
                page_items = res[key]
                break
        if (
            page_items is None
            and isinstance(res.get("response"), dict)
            and isinstance(res["response"].get("docs"), list)
        ):
            page_items = res["response"]["docs"]

        if not page_items:
            break

        # De-dupe before appending
        new_count = 0
        for item in page_items:
            k = _dedup_key(item if isinstance(item, dict) else {})
            if k in seen:
                continue
            seen.add(k)
            all_results.append(item)
            new_count += 1
            if len(all_results) >= target:
                break

        # Stop if this page didn’t contribute anything new
        if new_count == 0:
            break

        # Typical pagination stop: last page smaller than requested
        if len(page_items) < page_size:
            break

        offset += page_size
    print(all_results)
    return {"results": all_results[:target]}

def _flatten_uspto_patents(resp: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Flatten USPTO ODP search response into table rows."""
    if not isinstance(resp, dict) or not resp:
        return []

    # Handle a few common response shapes defensively.
    candidates: Any = None
    for key in ("results", "data", "items", "documents"):
        if isinstance(resp.get(key), list):
            candidates = resp[key]
            break
    if candidates is None and isinstance(resp.get("response"), dict) and isinstance(resp["response"].get("docs"), list):
        candidates = resp["response"]["docs"]

    if not isinstance(candidates, list):
        return []

    out: List[Dict[str, Any]] = []
    for r in candidates:
        out.append(
            {
                "application_number": _to_str(r.get("applicationNumberText") or r.get("application_number")),
                "patent_number": _to_str(r.get("patentNumber") or r.get("patent_number")),
                "title": _to_str(
                    _safe_get(r, "applicationMetaData", "inventionTitle", default="")
                    or r.get("inventionTitle")
                    or r.get("title")
                ),
                "application_type": _to_str(
                    _safe_get(r, "applicationMetaData", "applicationTypeLabelName", default="")
                    or r.get("applicationTypeLabelName")
                ),
                "filing_date": _to_str(
                    _safe_get(r, "applicationMetaData", "filingDate", default="")
                    or r.get("filingDate")
                ),
                "publication_date": _to_str(
                    _safe_get(r, "applicationMetaData", "publicationDate", default="")
                    or r.get("publicationDate")
                ),
                "assignee": _to_str(
                    _safe_get(r, "applicationMetaData", "assigneeName", default="")
                    or r.get("assigneeName")
                ),
                "applicant": _to_str(
                    _safe_get(r, "applicationMetaData", "firstNamedApplicantName", default="")
                    or _safe_get(r, "applicationMetaData", "applicantName", default="")
                    or r.get("applicantName")
                ),
            }
        )
    return out