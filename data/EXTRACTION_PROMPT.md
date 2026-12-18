# Prompt for LLM-assisted data extraction

Example prompt with which a large language model extracts the surface tension correlations of a
publication into OpenLMPD entries. It is the prompt of supplementary Box S-1 of the OpenLMPD paper
and was tested on Brillo and Kolland, J. Mater. Sci. 51 (2016) 4888-4901.

How to use it:

1. Attach `schema.json`, `SCHEMA.md`, one complete entry of `surface_tension_v1_0.json` as example,
   and the publication (PDF) to the prompt below.
2. Replace the example persons in section 7 (curator) with the real ones.
3. Check every value of the returned entries against the publication. `verified` stays `false`
   until a second person has done this.
4. `T_min` and `T_max` are often not given as numbers in the publication; the prompt leaves them
   empty (`null`), and the curator takes them manually from the figures.
5. Check the file with `python data/validate.py <file>` before you send it to
   openlmpd@uni-bremen.de.

```text
TASK
Extract all surface tension correlations from the attached paper into OpenLMPD
entries. The data structure is given by the attached schema (schema.json,
SCHEMA.md) and an example entry. Return one JSON object whose keys are the entry
ids and whose values are complete entries with all fields of the example, in the
same order.

GENERAL RULES
- Enter values as printed in the paper (text, tables, equations, supplementary
  files). Never digitize values from figures. Never estimate values or take them
  from other sources.
- If a value is not given in the paper, set it to null and list it in the
  extraction report.
- One entry per correlation: every composition, and every separate measurement
  series of the same composition (e.g. other atmosphere, method or run), gets its
  own entry.
- Only peer-reviewed publications; no preprints.
- Units: surface tension in N/m, temperature coefficient in N/(m K), temperatures
  in K (convert mN/m and degC; list every conversion in the report).

1  IDENTIFICATION
- id: <base element>_<composition>_<first author surname>_<year>, e.g.
  Al_Al90Cu10_Schmitz_2014; pure elements: <El>_Pure_<El>_<author>_<year>;
  several series of one composition: add Run1, Run2, ... before the author.
- base_element: element with the highest content in at.%; for equal contents the
  element named first by the authors.
- alloy_system: all elements joined by "-", sorted by content in at.% (highest
  first; equal contents: base element first, then alphabetical); the element
  symbol for pure elements.

2  COMPOSITION
- label: composition as written by the authors.
- components: one object per element with "at" and "wt". If the paper gives only
  at.% or only wt.%, calculate the other with standard atomic weights (IUPAC),
  round to two decimals and normalize to 100 %. If nominal and analysed
  compositions are given, use the analysed one.

3  MEASUREMENT
- method.technique: one of "EML, Oscillating Drop", "EML, Oscillating Drop
  (Microgravity)", "EML, Oscillating Drop (Parabolic Flight)", "ESL, Oscillating
  Drop", "Aerodynamic Levitation, Oscillating Drop", "Free-Fall Oscillating
  Droplet", "Sessile Drop". Only if none fits, propose a new term.
- method.atmosphere: as described by the authors (gas or gas mixture with
  fractions, pressure, vacuum level, oxygen partial pressure if given).

4  PROPERTY AND CORRELATION
- property "Surface Tension", unit "N/m", phase "Liquid", correlation_type
  "linear: sigma(T) = sigma_L + sigma_T * (T - T_L)".
- T_L: liquidus temperature (alloys) or melting temperature (pure elements) as
  given in the paper; null if the paper gives none.
- sigma_L, sigma_T: if the authors use another form (sigma = A + B*T, another
  reference temperature, mN/m), convert it to the form above with reference T_L:
  sigma_T = slope, sigma_L = sigma(T_L).
- uncertainty: only if the paper states it numerically for the correlation
  parameter; never estimate it.
- T_min, T_max: lowest and highest measured temperature of this series; null if
  not stated as numbers (the curator then reads them from the figures).
- A non-linear correlation (e.g. a Szyszkowski isotherm) is not forced into the
  linear form: report it and ask how to store it.

5  RAW DATA
- Only if individual measured points are given as numbers (table or
  supplementary file): available = true, source = "paper" or
  "paper-supplementary", T in K, sigma and sigma_std in N/m (same length; null
  where no standard deviation is given). Otherwise available = false,
  source = null and empty value lists.

6  REFERENCE
- Check the reference of the paper itself (not the cited literature) against
  Crossref using its DOI: authors, title, journal, year, volume, issue, pages or
  article number. Report every difference.
- authors: initials first, e.g. "J. Schmitz, J. Brillo, I. Egry".
- ris: complete RIS record (TY, AU "Surname, I." one per line, TI, JO, PY, VL,
  IS, SP, EP or article number, DO, ER), identical in content to the fields above.
- duplicate_of: if the same correlation (same group, composition and values) is
  already in OpenLMPD from an earlier publication, the id of that entry; else null.

7  CURATION
- curator (replace the example persons):
  [{"name": "John Doe", "affiliation": "Example University", "email":
    "john.doe@example.org", "orcid": null, "role": "database curation",
    "corresponding": true, "date_added": "<today>"},
   {"name": "Jane Roe", "affiliation": "Example University", "email": null,
    "orcid": null, "role": "data extraction (AI-assisted)",
    "corresponding": false, "date_added": "<today>"}]
- verified: false (true only after a second person has checked every value).
- data_type: "experimental".
- notes: always "" (empty string).

OUTPUT
1. The JSON object with all entries; it must pass schema.json and validate.py.
2. An extraction report: all correlations found (also those not entered, with
   the reason), the location of every value (page, table, equation), all
   conversions, the Crossref check, missing values and open questions.
3. Check: recalculate sigma at T_min and T_max (or at a temperature the paper
   tabulates) from each entry and compare with the values in the paper.
```
