"""PLSDB metadata ingestion, country normalization, and auditable ontology assignment."""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import pandas as pd
import pycountry
import requests

from amrlib.config import sha256_file

logger = logging.getLogger(__name__)

# Curated aliases for BioSample / NCBI geo_loc_name strings before pycountry lookup
COUNTRY_ALIASES: dict[str, str] = {
    "usa": "United States",
    "u.s.a.": "United States",
    "united states of america": "United States",
    "uk": "United Kingdom",
    "u.k.": "United Kingdom",
    "great britain": "United Kingdom",
    "england": "United Kingdom",
    "scotland": "United Kingdom",
    "wales": "United Kingdom",
    "northern ireland": "United Kingdom",
    "viet nam": "Viet Nam",
    "vietnam": "Viet Nam",
    "south korea": "Korea, Republic of",
    "republic of korea": "Korea, Republic of",
    "korea": "Korea, Republic of",
    "north korea": "Korea, Democratic People's Republic of",
    "russia": "Russian Federation",
    "iran": "Iran, Islamic Republic of",
    "taiwan": "Taiwan, Province of China",
    "hong kong": "Hong Kong",
    "macau": "Macao",
    "macao": "Macao",
    "czech republic": "Czechia",
    "turkey": "Türkiye",
    "turkiye": "Türkiye",
    "tanzania": "Tanzania, United Republic of",
    "bolivia": "Bolivia, Plurinational State of",
    "venezuela": "Venezuela, Bolivarian Republic of",
    "moldova": "Moldova, Republic of",
    "laos": "Lao People's Democratic Republic",
    "syria": "Syrian Arab Republic",
    "palestine": "Palestine, State of",
    "state of palestine": "Palestine, State of",
    "democratic republic of the congo": "Congo, The Democratic Republic of the",
    "congo": "Congo",
    "ivory coast": "Côte d'Ivoire",
    "cote d'ivoire": "Côte d'Ivoire",
    "brunei": "Brunei Darussalam",
    "cape verde": "Cabo Verde",
    "swaziland": "Eswatini",
    "burma": "Myanmar",
    "micronesia": "Micronesia, Federated States of",
}

MISSING_LOCATION_TOKENS: set[str] = {
    "",
    "na",
    "n/a",
    "none",
    "null",
    "nan",
    "missing",
    "unknown",
    "not applicable",
    "not collected",
    "not available",
    "not provided",
    "not determined",
    "restricted access",
    "unspecified",
    "other",
    "-",
    "--",
}

COUNTRY_TO_REGION: dict[str, str] = {
    # South Asia
    "India": "South Asia",
    "Bangladesh": "South Asia",
    "Pakistan": "South Asia",
    "Nepal": "South Asia",
    "Sri Lanka": "South Asia",
    "Bhutan": "South Asia",
    "Maldives": "South Asia",
    "Afghanistan": "South Asia",
    # East Asia
    "China": "East Asia",
    "Japan": "East Asia",
    "Korea, Republic of": "East Asia",
    "Korea, Democratic People's Republic of": "East Asia",
    "Taiwan, Province of China": "East Asia",
    "Hong Kong": "East Asia",
    "Macao": "East Asia",
    "Mongolia": "East Asia",
    # Southeast Asia
    "Viet Nam": "Southeast Asia",
    "Thailand": "Southeast Asia",
    "Malaysia": "Southeast Asia",
    "Singapore": "Southeast Asia",
    "Indonesia": "Southeast Asia",
    "Philippines": "Southeast Asia",
    "Cambodia": "Southeast Asia",
    "Myanmar": "Southeast Asia",
    "Lao People's Democratic Republic": "Southeast Asia",
    "Brunei Darussalam": "Southeast Asia",
    "Timor-Leste": "Southeast Asia",
    # Middle East & Central Asia
    "Türkiye": "Middle East & Central Asia",
    "Iran, Islamic Republic of": "Middle East & Central Asia",
    "Iraq": "Middle East & Central Asia",
    "Saudi Arabia": "Middle East & Central Asia",
    "Israel": "Middle East & Central Asia",
    "Jordan": "Middle East & Central Asia",
    "Lebanon": "Middle East & Central Asia",
    "Syrian Arab Republic": "Middle East & Central Asia",
    "United Arab Emirates": "Middle East & Central Asia",
    "Qatar": "Middle East & Central Asia",
    "Kuwait": "Middle East & Central Asia",
    "Oman": "Middle East & Central Asia",
    "Bahrain": "Middle East & Central Asia",
    "Yemen": "Middle East & Central Asia",
    "Palestine, State of": "Middle East & Central Asia",
    "Cyprus": "Middle East & Central Asia",
    "Kazakhstan": "Middle East & Central Asia",
    "Uzbekistan": "Middle East & Central Asia",
    "Georgia": "Middle East & Central Asia",
    "Armenia": "Middle East & Central Asia",
    "Azerbaijan": "Middle East & Central Asia",
    # North America
    "United States": "North America",
    "Canada": "North America",
    "Mexico": "North America",
    # South & Central America / Caribbean
    "Brazil": "Latin America & Caribbean",
    "Argentina": "Latin America & Caribbean",
    "Chile": "Latin America & Caribbean",
    "Colombia": "Latin America & Caribbean",
    "Peru": "Latin America & Caribbean",
    "Ecuador": "Latin America & Caribbean",
    "Uruguay": "Latin America & Caribbean",
    "Paraguay": "Latin America & Caribbean",
    "Bolivia, Plurinational State of": "Latin America & Caribbean",
    "Venezuela, Bolivarian Republic of": "Latin America & Caribbean",
    "Costa Rica": "Latin America & Caribbean",
    "Panama": "Latin America & Caribbean",
    "Cuba": "Latin America & Caribbean",
    "Dominican Republic": "Latin America & Caribbean",
    "Guatemala": "Latin America & Caribbean",
    "Honduras": "Latin America & Caribbean",
    "Nicaragua": "Latin America & Caribbean",
    "Jamaica": "Latin America & Caribbean",
    "Trinidad and Tobago": "Latin America & Caribbean",
    "Puerto Rico": "Latin America & Caribbean",
    # Oceania
    "Australia": "Oceania",
    "New Zealand": "Oceania",
    "Fiji": "Oceania",
    "Papua New Guinea": "Oceania",
    # Antarctica
    "Antarctica": "Antarctica",
    # Europe
    "United Kingdom": "Europe",
    "Germany": "Europe",
    "France": "Europe",
    "Spain": "Europe",
    "Italy": "Europe",
    "Netherlands": "Europe",
    "Belgium": "Europe",
    "Switzerland": "Europe",
    "Austria": "Europe",
    "Portugal": "Europe",
    "Ireland": "Europe",
    "Denmark": "Europe",
    "Sweden": "Europe",
    "Norway": "Europe",
    "Finland": "Europe",
    "Iceland": "Europe",
    "Poland": "Europe",
    "Czechia": "Europe",
    "Slovakia": "Europe",
    "Hungary": "Europe",
    "Romania": "Europe",
    "Bulgaria": "Europe",
    "Greece": "Europe",
    "Croatia": "Europe",
    "Slovenia": "Europe",
    "Serbia": "Europe",
    "Bosnia and Herzegovina": "Europe",
    "North Macedonia": "Europe",
    "Albania": "Europe",
    "Ukraine": "Europe",
    "Belarus": "Europe",
    "Russian Federation": "Europe",
    "Estonia": "Europe",
    "Latvia": "Europe",
    "Lithuania": "Europe",
    "Luxembourg": "Europe",
    "Malta": "Europe",
    "Moldova, Republic of": "Europe",
    "Montenegro": "Europe",
    # Africa
    "South Africa": "Africa",
    "Egypt": "Africa",
    "Nigeria": "Africa",
    "Kenya": "Africa",
    "Ghana": "Africa",
    "Ethiopia": "Africa",
    "Tanzania, United Republic of": "Africa",
    "Uganda": "Africa",
    "Morocco": "Africa",
    "Tunisia": "Africa",
    "Algeria": "Africa",
    "Senegal": "Africa",
    "Cameroon": "Africa",
    "Côte d'Ivoire": "Africa",
    "Zambia": "Africa",
    "Zimbabwe": "Africa",
    "Malawi": "Africa",
    "Mozambique": "Africa",
    "Rwanda": "Africa",
    "Sudan": "Africa",
    "Madagascar": "Africa",
    "Angola": "Africa",
    "Benin": "Africa",
    "Burkina Faso": "Africa",
    "Mali": "Africa",
    "Niger": "Africa",
    "Namibia": "Africa",
    "Botswana": "Africa",
    "Mauritius": "Africa",
}


@dataclass(frozen=True)
class OntologyClassification:
    """Result of classifying an isolation source / ecosystem descriptor."""

    group: str
    category: str
    reason: str
    matched_pattern: str | None = None


class OntologyClassifier:
    """Deterministic, auditable regex classifier built from isolation_ontology.yaml."""

    def __init__(self, ontology: dict[str, Any]) -> None:
        self.version = str(ontology.get("version", "unknown"))
        self.exclude_rules: list[tuple[str, str, list[re.Pattern[str]]]] = []
        for cat, block in ontology.get("exclude_rules", {}).items():
            reason = str(block.get("reason", cat))
            pats = [re.compile(str(p), re.IGNORECASE) for p in block.get("patterns", [])]
            self.exclude_rules.append((str(cat), reason, pats))

        grp_a = ontology.get("group_a_polluted_aquatic_wastewater", {})
        self.group_a_label = str(grp_a.get("label", "Group_A_Polluted_Aquatic_Wastewater"))
        self.group_a_rules: list[tuple[str, list[re.Pattern[str]]]] = []
        for cat, patterns in grp_a.get("categories", {}).items():
            pats = [re.compile(str(p), re.IGNORECASE) for p in patterns]
            self.group_a_rules.append((str(cat), pats))

        grp_b = ontology.get("group_b_baseline_environmental", {})
        self.group_b_label = str(grp_b.get("label", "Group_B_Baseline"))
        self.group_b_rules: list[tuple[str, list[re.Pattern[str]]]] = []
        for cat, patterns in grp_b.get("categories", {}).items():
            pats = [re.compile(str(p), re.IGNORECASE) for p in patterns]
            self.group_b_rules.append((str(cat), pats))

    def classify(self, text: str | None) -> OntologyClassification:
        """Classify a single isolation/ecosystem text string into Group A, Group B, or Excluded."""
        cleaned = re.sub(r"\s+", " ", str(text or "")).strip()
        if cleaned.lower() in MISSING_LOCATION_TOKENS:
            return OntologyClassification(
                group="Excluded",
                category="missing_isolation_source",
                reason="Missing or placeholder isolation_source",
            )

        for cat, reason, patterns in self.exclude_rules:
            for pat in patterns:
                if pat.search(cleaned):
                    return OntologyClassification(
                        group="Excluded",
                        category=f"exclude_{cat}",
                        reason=reason,
                        matched_pattern=pat.pattern,
                    )

        for cat, patterns in self.group_a_rules:
            for pat in patterns:
                if pat.search(cleaned):
                    return OntologyClassification(
                        group=self.group_a_label,
                        category=cat,
                        reason=f"Matched Group A ({cat})",
                        matched_pattern=pat.pattern,
                    )

        for cat, patterns in self.group_b_rules:
            for pat in patterns:
                if pat.search(cleaned):
                    return OntologyClassification(
                        group=self.group_b_label,
                        category=cat,
                        reason=f"Matched Group B ({cat})",
                        matched_pattern=pat.pattern,
                    )

        return OntologyClassification(
            group="Excluded",
            category="unclassified_ambiguous",
            reason="No Group A or Group B environmental ontology rule matched",
        )


@lru_cache(maxsize=8192)
def normalize_country(raw_location: str | None) -> tuple[str | None, str | None, str]:
    """Normalize a BioSample/PLSDB location string to (country_name, iso_alpha3, region)."""
    text = re.sub(r"\s+", " ", str(raw_location or "")).strip()
    if text.lower() in MISSING_LOCATION_TOKENS:
        return None, None, "Unknown"

    # BioSample geo_loc_name typically stores 'Country: Region, City'
    head = re.split(r"[:;,/]", text, maxsplit=1)[0].strip()
    head_clean = re.sub(r"\s*\([^)]*\)\s*$", "", head).strip()
    if head_clean.lower() in MISSING_LOCATION_TOKENS:
        return None, None, "Unknown"

    lookup_key = COUNTRY_ALIASES.get(head_clean.lower(), head_clean)
    country_obj = None
    try:
        country_obj = pycountry.countries.lookup(lookup_key)
    except LookupError:
        # Check exact substring alias in full string before fuzzy lookup
        lower_full = text.lower()
        for alias, target in COUNTRY_ALIASES.items():
            if re.search(rf"\b{re.escape(alias)}\b", lower_full):
                try:
                    country_obj = pycountry.countries.lookup(target)
                    break
                except LookupError:
                    pass
        if country_obj is None and len(head_clean) >= 4:
            try:
                matches = pycountry.countries.search_fuzzy(head_clean)
                if matches:
                    country_obj = matches[0]
            except LookupError:
                country_obj = None

    if country_obj is None:
        return None, None, "Unknown"

    # Prefer common_name for consistent human-readable names where pycountry exposes it
    canonical_name = str(country_obj.name)
    iso_a3 = str(country_obj.alpha_3)
    region = COUNTRY_TO_REGION.get(canonical_name, "Other")
    return canonical_name, iso_a3, region


def parse_collection_year(raw_date: str | None) -> int | None:
    """Extract a plausible 4-digit collection year (1950-2026) from date text."""
    if not raw_date:
        return None
    text = str(raw_date).strip()
    if text.lower() in MISSING_LOCATION_TOKENS:
        return None
    match = re.search(r"\b(19[5-9]\d|20[0-2]\d)\b", text)
    if not match:
        return None
    year = int(match.group(1))
    if 1950 <= year <= 2026:
        return year
    return None


def download_with_cache(
    url: str,
    dest: Path,
    timeout_sec: int = 180,
    force: bool = False,
) -> dict[str, Any]:
    """Download a file atomically with HTML guard and SHA256 calculation."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        digest = sha256_file(dest)
        return {
            "path": str(dest),
            "url": url,
            "bytes": dest.stat().st_size,
            "sha256": digest,
            "cached": True,
        }

    tmp = dest.with_suffix(dest.suffix + ".part")
    logger.info("Downloading %s -> %s", url, dest)
    headers = {"User-Agent": "aquatic-metal-amr-coselection/0.1.0"}
    with requests.get(url, stream=True, timeout=timeout_sec, headers=headers) as resp:
        resp.raise_for_status()
        ctype = resp.headers.get("Content-Type", "").lower()
        if "text/html" in ctype and not dest.suffix.lower().endswith(".html"):
            raise RuntimeError(f"Expected data file from {url} but received Content-Type={ctype}")
        with tmp.open("wb") as handle:
            for chunk in resp.iter_content(chunk_size=1024 * 256):
                if chunk:
                    handle.write(chunk)

    if tmp.stat().st_size == 0:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"Downloaded empty file from {url}")
    tmp.replace(dest)
    digest = sha256_file(dest)
    return {
        "path": str(dest),
        "url": url,
        "bytes": dest.stat().st_size,
        "sha256": digest,
        "cached": False,
    }


def extract_biosample_text_fields(df_bio: pd.DataFrame) -> pd.DataFrame:
    """Build unified isolation text, host text, location text, and collection date columns."""
    out = df_bio.copy()

    # PLSDB 2024_05_31_v2 stores BioSample raw attributes in ECOSYSTEM_query / DISEASE_query / LOCATION_*
    # plus potential direct BIOSAMPLE_* columns depending on schema version.
    def _col_str(col: str) -> pd.Series:
        if col in out.columns:
            return out[col].fillna("").astype(str)
        return pd.Series("", index=out.index, dtype=str)

    # Combine explicit BioSample source attributes cleanly
    iso_candidates = [
        _col_str(c)
        for c in (
            "BIOSAMPLE_IsolationSource",
            "BIOSAMPLE_isolation_source",
            "ECOSYSTEM_query",
            "ECOSYSTEM_tags",
            "BIOSAMPLE_metagenome_source",
            "BIOSAMPLE_plant_body_site",
            "BIOSAMPLE_lab_host",
            "DISEASE_query",
            "DISEASE_tags",
        )
        if c in out.columns
    ]
    if iso_candidates:
        combined = iso_candidates[0]
        for s in iso_candidates[1:]:
            combined = combined.str.cat(s, sep=" ; ")
        out["isolation_text"] = combined.str.replace(r"(?:\s*;\s*)+", "; ", regex=True).str.strip(
            " ;"
        )
    else:
        out["isolation_text"] = ""

    # Raw location priority: LOCATION_name -> LOCATION_query -> BIOSAMPLE_Location
    loc = pd.Series("", index=out.index, dtype=str)
    for col in ("LOCATION_name", "LOCATION_query", "BIOSAMPLE_Location", "BIOSAMPLE_geo_loc_name"):
        if col in out.columns:
            cand = out[col].fillna("").astype(str).str.strip()
            mask = (loc == "") & (~cand.str.lower().isin(MISSING_LOCATION_TOKENS))
            loc = loc.where(~mask, cand)
    out["raw_location"] = loc

    # Collection / record date if present
    cdate = pd.Series("", index=out.index, dtype=str)
    for col in (
        "BIOSAMPLE_CollectionDate",
        "BIOSAMPLE_collection_date",
        "collection_date",
        "NUCCORE_CreateDate",
    ):
        if col in out.columns:
            cand = out[col].fillna("").astype(str).str.strip()
            mask = (cdate == "") & (~cand.str.lower().isin(MISSING_LOCATION_TOKENS))
            cdate = cdate.where(~mask, cand)
    out["raw_collection_date"] = cdate
    return out


def build_isolation_audit(df_classified: pd.DataFrame) -> pd.DataFrame:
    """Summarize isolation text strings -> group -> category -> count for manual review."""
    if df_classified.empty:
        return pd.DataFrame(
            columns=["isolation_text", "isolation_group", "ontology_category", "reason", "count"]
        )
    grouped = (
        df_classified.groupby(
            ["isolation_text", "isolation_group", "ontology_category", "exclusion_reason"],
            dropna=False,
        )
        .size()
        .reset_index(name="count")
        .rename(columns={"exclusion_reason": "reason"})
        .sort_values(by=["count", "isolation_group"], ascending=[False, True])
        .reset_index(drop=True)
    )
    return grouped
