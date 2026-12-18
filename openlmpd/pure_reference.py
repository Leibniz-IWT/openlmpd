# SPDX-License-Identifier: MIT
"""Pure-element surface tension references for the Butler calculation.

Rule (N. Ellendt, 2026-11-14), applied per element:
1. SAME STUDY: pure-element sigma(T) from the same publication (same DOI;
   authors + year if no DOI), if that study reports the pure element.
2. SAME GROUP: otherwise from the same research group (see GROUP_RULES); if the
   group reports the element in several studies, the median of those is used.
3. REFERENCE GROUP: otherwise the Brillo group (DLR Cologne, REFERENCE_GROUP),
   median if it reports the element in several studies.
4. FALLBACK: only for elements the reference group never measured, the median
   over all OpenLMPD entries (sigma at the median T_L, and the median slope).
The entry label is the lowest level used for any of its elements:
'same study' < 'same group' < 'reference group' < 'fallback'.
The source of every pure-element value is returned so it can be reported.

Only entries with a linear correlation and numeric compositions are used for
the Butler benchmark (e.g. the Szyszkowski entry Cu_Cu-S_Hakuzan_2025 is kept
in OpenLMPD but skipped here).
"""
import statistics
from collections import defaultdict


# Research groups, assigned by author surnames. The first author is checked
# first; only if it matches no rule are the co-authors checked (in this order). Studies matching no rule form a
# group of their own. Edit here if an assignment is wrong.
GROUP_RULES = [
    ("DLR Cologne (Egry/Brillo)", ["Egry", "Brillo"]),
    ("Chiba Inst. Techn. (Ozawa/Seimiya)", ["Ozawa", "Seimiya"]),
    ("JPL (Rhim)", ["Rhim"]),
    ("JAXA (Ishikawa/Paradis)", ["Ishikawa", "Paradis"]),
    ("Ulm (Fecht/Wunderlich)", ["Fecht", "Wunderlich"]),
    ("NWPU Xi'an (Wei)", ["B. Wei", "Wang Hai-Peng", "H.P. Wang", "Chongde Cao"]),
    ("TU Graz (Pottlacher)", ["Pottlacher"]),
    ("Univ. Bremen (Ellendt)", ["Ellendt"]),
]


REFERENCE_GROUP = "DLR Cologne (Egry/Brillo)"


def group_key(entry):
    """First author decides; co-authors only if the first author matches no rule."""
    authors = entry.get("reference", {}).get("authors", "") or ""
    first = authors.replace(";", ",").split(",")[0]
    for text in (first, authors):
        for name, keys in GROUP_RULES:
            if any(k in text for k in keys):
                return name
    return "study:" + study_key(entry)


def study_key(entry):
    ref = entry.get("reference", {})
    doi = (ref.get("doi") or "").strip().lower()
    return doi or f'{ref.get("authors", "")}|{ref.get("year", "")}'


def is_usable(entry):
    """True for surface tension entries usable in the linear Butler benchmark.
    Entries that repeat a correlation of an earlier publication (field
    'duplicate_of', OpenLMPD v1.0) are not used, so that no correlation counts twice."""
    if entry.get("duplicate_of"):
        return False
    return _linear_numeric(entry)


def _linear_numeric(entry):
    if entry.get("property") != "Surface Tension":
        return False
    if not str(entry.get("correlation_type", "")).startswith("linear"):
        return False
    comps = entry["composition"]["components"]
    return all(c.get("at") is not None for c in comps)


def _params(entry):
    p = entry["parameters"]
    return {"sigma_L": p["sigma_L"]["value"], "sigma_T": p["sigma_T"]["value"],
            "T_L": p["T_L"]["value"]}


class PureReference:
    def __init__(self, raw):
        self.by_study = defaultdict(dict)    # study -> element -> params (+ id)
        by_group_list = defaultdict(lambda: defaultdict(list))
        all_el = defaultdict(list)
        for key, e in raw.items():
            if not _linear_numeric(e):
                continue
            comps = e["composition"]["components"]
            if len(comps) != 1:
                continue
            el = comps[0]["element"]
            prm = _params(e)
            if prm["sigma_L"] is None or prm["sigma_T"] is None or prm["T_L"] is None:
                continue
            prm["source"] = f"same study ({key})"
            # a repeated pure-element correlation still counts as 'same study' for the
            # alloys of that publication (identical values), but not in the medians
            self.by_study[study_key(e)][el] = prm
            if e.get("duplicate_of"):
                continue
            all_el[el].append((key, _params(e)))
            by_group_list[group_key(e)][el].append((key, _params(e)))

        self.fallback = {el: self._median(lst, f"median of {len(lst)} OpenLMPD entries")
                         for el, lst in all_el.items()}
        self.by_group = {}
        for g, els in by_group_list.items():
            self.by_group[g] = {}
            for el, lst in els.items():
                src = (f"same group {g} ({lst[0][0]})" if len(lst) == 1
                       else f"same group {g} (median of {len(lst)})")
                self.by_group[g][el] = self._median(lst, src)

    @staticmethod
    def _median(lst, source):
        T_ref = statistics.median(p["T_L"] for _, p in lst)
        s_ref = statistics.median(p["sigma_L"] + p["sigma_T"] * (T_ref - p["T_L"]) for _, p in lst)
        s_T = statistics.median(p["sigma_T"] for _, p in lst)
        return {"sigma_L": s_ref, "sigma_T": s_T, "T_L": T_ref, "source": source}

    def elements(self):
        return set(self.fallback)

    def for_entry(self, entry, elements):
        """Return {element: params} for an alloy entry and a label: the lowest
        level used for any element ('same study', 'same group',
        'reference group', 'fallback'). Each params dict carries its own
        'source'. Elements without any pure data are left out."""
        same = self.by_study.get(study_key(entry), {})
        grp = self.by_group.get(group_key(entry), {})
        ref = self.by_group.get(REFERENCE_GROUP, {})
        order = ["same study", "same group", "reference group", "fallback"]
        out, worst = {}, 0
        for el in elements:
            for lvl, src in enumerate((same, grp, ref, self.fallback)):
                if el in src:
                    p = dict(src[el])
                    if lvl == 2:
                        p["source"] = "reference group: " + p["source"].replace("same group ", "", 1)
                    out[el] = p
                    worst = max(worst, lvl)
                    break
        return out, order[worst]
