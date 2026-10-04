#!/usr/bin/env python3
from __future__ import annotations

import re
from collections.abc import Iterable


NGS_LIBRARY_RE = re.compile(
    r"Quartet_DNA_ILM_Nova_(?:ARD|BRG)_LCL[5-8]_[0-9]+_[0-9]{8}"
)
HIFI_MOVIE_RE = re.compile(r"m[0-9]+_[0-9]+_[0-9]+")
ILLUMINA_UNIT_RE = re.compile(r"(?:^|\s)([^:\s]+:[0-9]+:[^:\s]+:[1-8])(?=:)")


def header_rg_contexts(header_dict: dict) -> dict[str, str]:
    """Map record RG IDs to a searchable, lossless header context.

    Some graph BAMs contain a serialized read-group line in the ID field,
    while conventional BAMs keep the source-library label in ID/LB/SM/PU.
    Searching all retained fields avoids rewriting either representation.
    """
    contexts: dict[str, str] = {}
    for row in header_dict.get("RG", []):
        ident = str(row.get("ID", ""))
        values = [ident, *(str(value) for value in row.values())]
        contexts[ident] = " ".join(values)
    return contexts


def _unique_known(matches: Iterable[str], known_units: set[str]) -> list[str]:
    return sorted({match for match in matches if match in known_units})


def parse_ngs_library(read, rg_context: dict[str, str],
                      known_units: set[str]) -> tuple[str | None, str]:
    try:
        rg = str(read.get_tag("RG"))
    except (KeyError, ValueError):
        return None, "MISSING_RG"
    context = f"{rg} {rg_context.get(rg, '')}"
    matches = _unique_known(NGS_LIBRARY_RE.findall(context), known_units)
    if len(matches) == 1:
        return matches[0], "OK"
    if len(matches) > 1:
        return None, "AMBIGUOUS_RG"
    return None, "UNPARSED_RG"


def parse_hifi_movie(read, known_units: set[str]) -> tuple[str | None, str]:
    matches = _unique_known(HIFI_MOVIE_RE.findall(read.query_name or ""), known_units)
    if len(matches) == 1:
        return matches[0], "OK"
    if len(matches) > 1:
        return None, "AMBIGUOUS_QNAME"
    return None, "UNPARSED_QNAME"


def parse_ngs_flowcell_lane(read, known_units: set[str]) -> tuple[str | None, str]:
    matches = _unique_known(ILLUMINA_UNIT_RE.findall(read.query_name or ""), known_units)
    if len(matches) == 1:
        return matches[0], "OK"
    if len(matches) > 1:
        return None, "AMBIGUOUS_QNAME"
    return None, "UNPARSED_QNAME"


def parse_unit(read, parser_name: str, rg_context: dict[str, str],
               known_units: set[str]) -> tuple[str | None, str]:
    if parser_name == "NGS_LIBRARY":
        return parse_ngs_library(read, rg_context, known_units)
    if parser_name == "NGS_QNAME_FLOWCELL_LANE":
        return parse_ngs_flowcell_lane(read, known_units)
    if parser_name == "HIFI_MOVIE":
        return parse_hifi_movie(read, known_units)
    return None, f"UNKNOWN_PARSER:{parser_name}"
