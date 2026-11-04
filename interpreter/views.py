from functools import lru_cache
from math import floor
import csv
import logging
import os
import pprint
import re
import subprocess
import sys
import tempfile
from urllib.parse import urlencode

from flask import render_template, request, jsonify
from markupsafe import Markup, escape

interpreter_dir = os.path.dirname(os.path.abspath(__file__))
logger = logging.getLogger(__name__)

# Length of the Dp427m coding sequence in nucleotides, including the stop codon.
CODING_LENGTH = 11058

FIRST_EXON_SKIP_NOTE = """This includes the first exon of the gene - exon skipping will not have an effect. An internal ribosome entry site has been described downstream of this deletion (<a target="_blank" href="http://www.ncbi.nlm.nih.gov/pmc/articles/PMC2663021/">PubMed</a>)."""
LAST_EXON_SKIP_NOTE = """This includes the last exon of the <i>DMD</i> gene. Exon skipping to restore the reading frame is not predicted to have an effect."""

# Longer than any variant description, and short enough to keep number parsing safe.
MAX_INPUT_LENGTH = 500

UCSC_INFO = [
    12,
    "NM_004006",
    "chrX",
    "-",
    31137344,
    33229673,
    31140035,
    33229429,
    79,
    "31137344,31144758,31152218,31164407,31165391,31187559,31190464,31191655,31196048,31196785,31198486,31200854,31222077,31224698,31227614,31241163,31279071,31341714,31366672,31462597,31496222,31497099,31514904,31525397,31645789,31676106,31697491,31747747,31792076,31838091,31854834,31893307,31947712,31950196,31986455,32235032,32305645,32328198,32360216,32361250,32364059,32366522,32380904,32382698,32383136,32398626,32404426,32407617,32408187,32429868,32456357,32459296,32466572,32472778,32481555,32482702,32486614,32490280,32503035,32509393,32519871,32536124,32563275,32583818,32591646,32591861,32613873,32632419,32662248,32663080,32715986,32717228,32827609,32834584,32841411,32862899,32867844,33038255,33229398,",
    "31140047,31144790,31152311,31164531,31165635,31187718,31190530,31191721,31196087,31196922,31198598,31201021,31222235,31224784,31227816,31241238,31279133,31341775,31366751,31462744,31496491,31497220,31515061,31525570,31645979,31676261,31697703,31747865,31792309,31838200,31854939,31893490,31947862,31950344,31986631,32235180,32305818,32328393,32360399,32361403,32364197,32366645,32381075,32382827,32383316,32398797,32404582,32407791,32408298,32430030,32456507,32459431,32466755,32472949,32481711,32482816,32486827,32490426,32503216,32509635,32519959,32536248,32563451,32583998,32591754,32591963,32613993,32632570,32662430,32663269,32716115,32717410,32827728,32834757,32841504,32862977,32867937,33038317,33229673,",
    0,
    "DMD",
    "cmpl",
    "cmpl",
    "0,1,1,0,2,2,2,2,2,0,2,0,1,2,1,1,2,1,0,0,1,0,2,0,2,0,1,0,1,0,0,0,0,2,0,2,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,1,0,2,0,0,0,0,0,2,0,0,0,1,2,0,0,0,0,1,0,",
]


@lru_cache(maxsize=1)
def load_reference_data():
    # Rescue ESE sites http://genes.mit.edu/burgelab/rescue-ese/ESE.txt
    ese_sites = []
    with open(os.path.join(interpreter_dir, "rescue_esesites.txt")) as f:
        for line in f:
            temp = ""
            for char in line:
                if char != "\n":
                    temp += char
                temp = "".join(temp)
            ese_sites += [temp]

    # Fas-ESS hexamers *citation needed*
    ess_sites = []
    with open(os.path.join(interpreter_dir, "esssites.txt")) as f:
        for line in f:
            temp = ""
            for char in line:
                if char != "\n" and char not in "1234567890E-.":
                    if char != " " and char != ".":
                        temp += char
                temp = "".join(temp)
            ess_sites += [temp]

    # Coding region location (c.###) to exon number location conversion
    with open(os.path.join(interpreter_dir, "exon_positions.csv"), "r", encoding="utf-8") as csvfile:
        spamreader = csv.reader(csvfile)
        temp = []
        for row in spamreader:
            temp += [row]
        i = 0
        exon_positions = []
        while i < len(temp):
            temp2 = []
            if "#" in temp[i][0]:
                i += 1
            else:
                for char in temp[i]:
                    if char != "":
                        temp2 += [int(char)]
                exon_positions += [temp2]
                i += 1

    # Domain positions
    with open(os.path.join(interpreter_dir, "domains.txt"), "r") as csvfile:
        spamreader = csv.reader(csvfile)
        temp = []
        for row in spamreader:
            temp += [row]
        domains = []
        for item in temp:
            i = 0
            while i < len(item):
                if i == 0 or i == 1:
                    domains += [item[i]]
                    i += 1
                else:
                    domains += [int(item[i])]
                    i += 1

    # Exon positions in genomic DNA (GRCh38, hg38)
    with open(os.path.join(interpreter_dir, "exons_in_genomic_old.txt"), "r") as csvfile:
        spamreader = csv.reader(csvfile)
        temp = []
        for row in spamreader:
            temp += [row]
        genomic_positions1 = []
        for item in temp:
            intermediate = []
            for subitem in item:
                intermediate += [int(subitem)]
            genomic_positions1 += [intermediate]

    with open(os.path.join(interpreter_dir, "exons_in_genomic.txt"), "r") as csvfile:
        spamreader = csv.reader(csvfile)
        temp = []
        for row in spamreader:
            temp += [row]
        genomic_positions2 = []
        for item in temp:
            intermediate = []
            for subitem in item:
                intermediate += [int(subitem)]
            genomic_positions2 += [intermediate]

    with open(os.path.join(interpreter_dir, "exons_in_genomic_hg19.txt"), "r") as csvfile:
        spamreader = csv.reader(csvfile)
        temp = []
        for row in spamreader:
            temp += [row]
        genomic_positions3 = []
        for item in temp:
            intermediate = []
            for subitem in item:
                intermediate += [int(subitem)]
            genomic_positions3 += [intermediate]

    # Reference genomic DNA (NG_12232.1)
    genomic_dna = ""
    with open(os.path.join(interpreter_dir, "NG_012232.1.txt")) as f:
        for char in f:
            if char != "\n" and char != "\t":
                genomic_dna += char

    # Reference coding sequence (NM_004006.2)
    reference_cdna = ""
    with open(os.path.join(interpreter_dir, "DMD_cDNA.txt")) as f:
        for line in f:
            reference_cdna += line

    # dbNSFP
    NSFP = []
    with open(os.path.join(interpreter_dir, "filtered_X.txt")) as csvfile:
        spamreader = csv.reader(csvfile, delimiter=",")
        for row in spamreader:
            negative_strand = (int(row[1]) - 33344609) * (-1)
            NSFP += [
                [
                    row[1],
                    negative_strand,
                    row[2],
                    row[3],
                    row[25],
                    row[31],
                    row[37],
                    row[41],
                    row[48],
                    row[51],
                    row[54],
                    row[57],
                ]
            ]

    return {
        "ucsc_info": UCSC_INFO,
        "ese_sites": ese_sites,
        "ess_sites": ess_sites,
        "exon_positions": exon_positions,
        "domains": domains,
        "genomic_positions1": genomic_positions1,
        "genomic_positions2": genomic_positions2,
        "genomic_positions3": genomic_positions3,
        "genomic_dna": genomic_dna,
        "reference_cdna": reference_cdna,
        "NSFP": NSFP,
    }


def _triage_modal(title, body, options=None, input_value=None, input_placeholder=None, help_html=None):
    triage = {"title": title, "body": body}
    if options:
        triage["options"] = options
    if input_value is not None or input_placeholder is not None:
        triage["input"] = {
            "value": input_value or "",
            "placeholder": input_placeholder or "",
            "help": help_html or "",
        }
    return triage


def _genomic_bounds(genomic_positions):
    lows = []
    highs = []
    for item in genomic_positions:
        if len(item) < 3:
            continue
        low = min(item[1], item[2])
        high = max(item[1], item[2])
        lows.append(low)
        highs.append(high)
    return min(lows), max(highs)


def _strip_reference_ids(text):
    cleaned = re.sub(r"\bN[A-Z]_\d+\.\d+\b", "", text, flags=re.IGNORECASE)
    return cleaned


def _extract_refseq_id(text):
    match = re.search(r"\bN[A-Z]_\d+\.\d+\b", text, flags=re.IGNORECASE)
    if match:
        return match.group(0)
    return None


def _extract_genomic_numbers(text):
    cleaned = _strip_reference_ids(text)
    nums = [int(n) for n in re.findall(r"\d+", cleaned)]
    return nums


def _is_genomic_input(text, bounds38, bounds19, len_ref):
    upper = text.upper()
    if "G." in upper or "NC_000023" in upper or "CHRX" in upper or "GRCH" in upper:
        return True
    nums = _extract_genomic_numbers(text)
    if not nums:
        return False
    if max(nums) > len_ref and (
        any(bounds38[0] <= n <= bounds38[1] for n in nums)
        or any(bounds19[0] <= n <= bounds19[1] for n in nums)
    ):
        return True
    return False


def _map_genomic_position_to_cdna(pos, exon_positions, genomic_positions):
    # First, try to map directly within an exon.
    for line in exon_positions:
        exon = line[0]
        g_low = min(genomic_positions[exon][1], genomic_positions[exon][2])
        g_high = max(genomic_positions[exon][1], genomic_positions[exon][2])
        if g_low <= pos <= g_high:
            gen_base = genomic_positions[exon][2]
            cdna_pos = line[2] - (pos - gen_base) + 1
            return int(cdna_pos), 0

    # Otherwise, map to the nearest exon boundary and encode intronic offset.
    nearest = None
    for line in exon_positions:
        exon = line[0]
        g_low = min(genomic_positions[exon][1], genomic_positions[exon][2])
        g_high = max(genomic_positions[exon][1], genomic_positions[exon][2])

        # Boundary at exon start (cDNA start) -> negative offset if upstream (higher genomic coord)
        if pos > g_high:
            offset = pos - g_high
            candidate = (offset, line[1], -offset)
            if nearest is None or candidate[0] < nearest[0]:
                nearest = candidate

        # Boundary at exon end (cDNA end) -> positive offset if downstream (lower genomic coord)
        if pos < g_low:
            offset = g_low - pos
            candidate = (offset, line[2], offset)
            if nearest is None or candidate[0] < nearest[0]:
                nearest = candidate

    if nearest is None:
        return None, 0

    _, cdna_pos, signed_offset = nearest
    return int(cdna_pos), int(signed_offset)


def _map_genomic_positions_to_cdna(positions, exon_positions, genomic_positions):
    mapped = []
    intron_positive = []
    intron_negative = []
    for pos in positions:
        cdna_pos, offset = _map_genomic_position_to_cdna(pos, exon_positions, genomic_positions)
        mapped.append(cdna_pos)
        if offset > 0 and not intron_positive:
            intron_positive = [cdna_pos, offset]
        if offset < 0 and not intron_negative:
            intron_negative = [cdna_pos, offset]
    return mapped, [intron_positive, intron_negative]


def _adjust_genomic_nums(raw_nums, bounds):
    lower, upper = bounds
    inside = [n for n in raw_nums if lower <= n <= upper]
    below = [n for n in raw_nums if n < lower]
    above = [n for n in raw_nums if n > upper]
    allowed = len(inside) > 0 or (len(below) > 0 and len(above) > 0)
    if not allowed:
        return [], False
    adjusted = []
    for n in raw_nums:
        if n < lower:
            adjusted.append(lower)
        elif n > upper:
            adjusted.append(upper)
        else:
            adjusted.append(n)
    return adjusted, True


def _parse_intronic_range_segment(segment):
    parts = []
    for item in segment.split("_"):
        match = re.match(r"^(\d+)([+-])(\d+)$", item)
        if match:
            base = int(match.group(1))
            sign = match.group(2)
            offset = int(match.group(3))
            parts.append((base, sign, offset))
    return parts


def _parse_hgvs_intronic_range(mutation):
    compact = mutation.replace(" ", "")
    match = re.search(r"(?:NM_\d+\.\d+:)?c\.\(([^)]+)\)_\(([^)]+)\)([a-z]+)", compact, re.IGNORECASE)
    if not match:
        return None
    left_seg = match.group(1)
    right_seg = match.group(2)
    suffix = match.group(3).lower()
    left_parts = _parse_intronic_range_segment(left_seg)
    right_parts = _parse_intronic_range_segment(right_seg)
    if not left_parts or not right_parts:
        return None
    return {
        "left": left_parts,
        "right": right_parts,
        "suffix": suffix,
    }

# Create your views here.
def index():
    return render_template("index.html")


def _strip_thousands_separators(text):
    return re.sub(r"(?<=\d),(?=\d{3}(?:\D|$))", "", text)


def _requested_assembly(text):
    """Returns "GRCh38", "GRCh37", or None if the input does not name an assembly."""
    upper = text.upper()
    if "GRCH37" in upper or "HG19" in upper or "NC_000023.10" in upper:
        return "GRCh37"
    if "GRCH38" in upper or "HG38" in upper or "NC_000023.11" in upper:
        return "GRCh38"
    return None


def _strip_assembly_label(text):
    return re.sub(r"\((?:GRCH3[78]|HG19|HG38)\)", "", text, flags=re.IGNORECASE)


def _parse_genomic_interval(text):
    """
    Returns a dict describing a two-coordinate genomic interval, or None if the input is not one.
        start, end: ints, ordered genomic coordinates
        kind: "del", "dup", or None if the input does not say
        assembly: "GRCh38", "GRCh37", or None if the input does not say

    Accepts chrX:32,603,868-33,141,513 and g.32603868_33141513dup style input.
    Intervals with uncertain ends, such as g.(?_123)_(456_?)dup, are not handled here.
    """
    if "(" in _strip_assembly_label(text):
        return None
    cleaned = _strip_thousands_separators(_strip_reference_ids(text))
    upper = cleaned.upper()
    if not re.search(r"CHRX|G\.|^\s*X:|:\s*\d", upper) and _requested_assembly(text) is None and "NC_" not in text.upper():
        return None
    match = re.search(r"(\d{7,9})\s*(?:-|_|–|—|\.\.|TO)\s*(\d{7,9})", upper)
    if not match:
        return None
    start, end = sorted((int(match.group(1)), int(match.group(2))))
    kind = None
    if "DEL" in upper and "INS" not in upper:
        kind = "del"
    elif "DUP" in upper:
        kind = "dup"
    elif "INS" in upper or ">" in upper:
        return None
    return {"start": start, "end": end, "kind": kind, "assembly": _requested_assembly(text)}


def _exon_genomic_span(exon, genomic_positions):
    """
    Returns (low, high) inclusive genomic coordinates of an exon on the plus strand.

    The tables store the low end 0-based, so the last base of the exon is one above it.
    """
    row = genomic_positions[exon]
    return min(row[1], row[2]) + 1, max(row[1], row[2])


def _genomic_to_breakpoint(pos, exon_positions, genomic_positions):
    """
    Returns (cDNA base, intronic offset) for a genomic coordinate inside the gene.

    DMD is on the minus strand, so higher genomic coordinates are upstream.
    Positions past either end of the transcript map to its first or last base.
    """
    if pos > _exon_genomic_span(1, genomic_positions)[1]:
        return exon_positions[0][1], 0
    if pos < _exon_genomic_span(79, genomic_positions)[0]:
        return exon_positions[-1][2], 0
    for index, line in enumerate(exon_positions):
        exon = line[0]
        low, high = _exon_genomic_span(exon, genomic_positions)
        if low <= pos <= high:
            return line[1] + (high - pos), 0
        next_high = _exon_genomic_span(exon + 1, genomic_positions)[1]
        if next_high < pos < low:
            to_previous_exon = low - pos
            to_next_exon = pos - next_high
            if to_previous_exon <= to_next_exon:
                return line[2], to_previous_exon
            return exon_positions[index + 1][1], -to_next_exon
    return None, 0


def _format_breakpoint(base, offset):
    if offset == 0:
        return str(base)
    return "%d%+d" % (base, offset)


def _breakpoint_to_genomic(base, offset, exon_positions, genomic_positions):
    for line in exon_positions:
        if line[1] <= base <= line[2]:
            return _exon_genomic_span(line[0], genomic_positions)[1] - (base - line[1]) - offset
    return None


def _exons_in_range(first, last, exon_positions):
    """Returns the numbers of the exons at least partly inside c.first..c.last."""
    return [line[0] for line in exon_positions if line[1] <= last and line[2] >= first]


def _parse_intronic_breakpoints(text):
    """
    Returns (left base, left offset, right base, right offset, kind) for a del or dup with
    at least one intronic breakpoint, such as c.93+100_187-100del, or None for any other input.

    An unknown offset, as in c.187-?_960+?del, is returned as 1 with the sign given: the
    breakpoint is somewhere in that intron, which is all the reading frame depends on.
    """
    compact = re.sub(r"\s", "", text)
    match = re.fullmatch(r"c\.(\d+)([+-](?:\d+|\?))?_(\d+)([+-](?:\d+|\?))?(del|dup)[ACGT]*", compact, re.IGNORECASE)
    if not match or (match.group(2) is None and match.group(4) is None):
        return None
    left_offset, right_offset = [int((group or "0").replace("?", "1")) for group in (match.group(2), match.group(4))]
    return int(match.group(1)), left_offset, int(match.group(3)), right_offset, match.group(5).lower()


def _coding_range(left_base, left_offset, right_base, right_offset, exon_positions):
    """
    Returns (first, last) coding bases between two breakpoints, or None if an offset is not
    anchored on an exon boundary. first > last means no coding base lies between them.

    A + offset sits after the last base of an exon, a - offset before the first base of one.
    """
    exon_starts = {line[1] for line in exon_positions}
    exon_ends = {line[2] for line in exon_positions}
    for base, offset in ((left_base, left_offset), (right_base, right_offset)):
        if (offset > 0 and base not in exon_ends) or (offset < 0 and base not in exon_starts):
            return None
    first = left_base + 1 if left_offset > 0 else left_base
    last = right_base - 1 if right_offset < 0 else right_base
    return first, last


def _exon_list_text(exons):
    if not exons:
        return "none"
    if len(exons) == 1:
        return str(exons[0])
    return "%d-%d" % (exons[0], exons[-1])


def _breakpoint_note(first, last, left_offset, right_offset, exon_positions):
    """Returns a statement of which exons a breakpoint pair removes, and how sure that is."""
    affected = _exons_in_range(first, last, exon_positions)
    starts_at_exon = first in {line[1] for line in exon_positions}
    ends_at_exon = last in {line[2] for line in exon_positions}
    exon_text = ("exon " if len(affected) == 1 else "exons ") + _exon_list_text(affected)
    if starts_at_exon and ends_at_exon:
        if left_offset == 0 or right_offset == 0:
            return "The reading frame is assessed from whole " + exon_text + "."
        return "Both breakpoints are intronic, so the reading frame is assessed from whole " + exon_text + "."
    return (
        "A breakpoint falls inside " + exon_text + " and removes a splice site. The reading frame shown "
        "counts only the coding bases removed (c.%d_%d); the actual splicing outcome cannot be "
        "predicted from DNA alone, so RNA analysis is recommended." % (first, last)
    )


def _interpret_breakpoints(user_input, parsed, assembly_note=None):
    """
    Returns the interpretation of a del/dup with intronic breakpoints, or None to fall through.

    The frame depends only on the coding bases between the breakpoints, so the variant is
    interpreted as those bases and then reported with the breakpoints the user gave.
    """
    data = load_reference_data()
    exon_positions = data["exon_positions"]
    left_base, left_offset, right_base, right_offset, kind = parsed
    coding = _coding_range(left_base, left_offset, right_base, right_offset, exon_positions)
    if coding is None:
        body = (
            Markup("You entered: <span class='text-danger'>")
            + escape(user_input)
            + Markup(
                "</span><br><br>An intronic position must be written from an exon boundary: "
                "'+' after the last base of an exon, '-' before the first base of an exon."
            )
        )
        return {"status": "triage", "triage": _triage_modal("Check intronic position", body, input_placeholder="Enter a DMD variant")}
    first, last = coding
    if first > last:
        return None
    position = str(first) if first == last else "%d_%d" % (first, last)
    payload = _interpret_core("c.%s%s" % (position, kind))
    if payload.get("status") != "ok":
        return payload
    result = payload["result"]
    low38 = _breakpoint_to_genomic(right_base, right_offset, exon_positions, data["genomic_positions2"])
    high38 = _breakpoint_to_genomic(left_base, left_offset, exon_positions, data["genomic_positions2"])
    low19 = _breakpoint_to_genomic(right_base, right_offset, exon_positions, data["genomic_positions3"])
    high19 = _breakpoint_to_genomic(left_base, left_offset, exon_positions, data["genomic_positions3"])
    affected = _exons_in_range(first, last, exon_positions)
    if "?" in user_input:
        # The genomic fields keep the exon boundaries: the breakpoints themselves are unknown.
        result["hgvs"] = re.sub(r"\s", "", _strip_reference_ids(user_input).strip(" :"))
    else:
        result["hgvs"] = "c.%s_%s%s" % (_format_breakpoint(left_base, left_offset), _format_breakpoint(right_base, right_offset), kind)
        result["ghgvs"] = "ChrX:%d_%d%s" % (low38, high38, kind)
        result["ghgvs19"] = "ChrX:%d_%d%s" % (low19, high19, kind)
    result["user_inp"] = user_input
    # Both front ends read exons as [first, last].
    result["exons"] = [affected[0], affected[-1]] if len(affected) > 1 else affected
    result["frame_notes"].insert(0, _breakpoint_note(first, last, left_offset, right_offset, exon_positions))
    if assembly_note:
        result["frame_notes"].insert(0, assembly_note)
    return payload


def _assembly_note(interval, exon_positions, tables):
    """Returns a statement of the assembly used; if it was assumed, also what the other one would give."""
    def exons_for(assembly):
        table = tables[assembly]
        left = _genomic_to_breakpoint(interval["end"], exon_positions, table)
        right = _genomic_to_breakpoint(interval["start"], exon_positions, table)
        coding = _coding_range(left[0], left[1], right[0], right[1], exon_positions)
        return _exons_in_range(coding[0], coding[1], exon_positions) if coding else []

    if interval["assembly"]:
        return "Coordinates interpreted on %s, as specified." % interval["assembly"]
    used = exons_for("GRCh38")
    other = exons_for("GRCh37")
    note = "No genome assembly was specified, so GRCh38 (hg38) was assumed."
    if used != other:
        note += (
            " The exons affected differ between assemblies (GRCh37/hg19: %s; GRCh38/hg38: %s). "
            "Add 'hg19' to your input if these are GRCh37 coordinates."
            % (_exon_list_text(other), _exon_list_text(used))
        )
    return note


def _interpret_genomic_interval(user_input, interval):
    """Returns the interpretation of a chrX:start-end style interval, or None to fall through."""
    data = load_reference_data()
    exon_positions = data["exon_positions"]
    tables = {"GRCh38": data["genomic_positions2"], "GRCh37": data["genomic_positions3"]}

    if interval["kind"] is None:
        body = (
            Markup("You entered: <span class='text-danger'>")
            + escape(user_input)
            + Markup("</span><br><br>Select the variant type and the genome assembly of these coordinates.")
        )
        assemblies = [interval["assembly"]] if interval["assembly"] else ["GRCh38", "GRCh37"]
        options = []
        for type_name in ("Duplication", "Deletion"):
            for assembly in assemblies:
                value = "%s chrX:%d-%d (%s)" % (type_name, interval["start"], interval["end"], assembly)
                options.append({"label": value, "value": value, "class": "btn-primary btn-lg"})
        return {"status": "triage", "triage": _triage_modal("Select variant type", body, options=options)}

    table = tables[interval["assembly"] or "GRCh38"]
    gene_low = _exon_genomic_span(79, table)[0]
    gene_high = _exon_genomic_span(1, table)[1]
    if interval["end"] < gene_low or interval["start"] > gene_high:
        return None
    left = _genomic_to_breakpoint(interval["end"], exon_positions, table)
    right = _genomic_to_breakpoint(interval["start"], exon_positions, table)
    note = _assembly_note(interval, exon_positions, tables)
    if left[1] == 0 and right[1] == 0:
        payload = _interpret_core("c.%d_%d%s" % (left[0], right[0], interval["kind"]))
        if payload.get("status") == "ok":
            payload["result"]["user_inp"] = user_input
            payload["result"]["frame_notes"].insert(0, note)
        return payload
    payload = _interpret_breakpoints(user_input, (left[0], left[1], right[0], right[1], interval["kind"]), note)
    if payload is not None:
        return payload
    body = (
        Markup("You entered: <span class='text-danger'>")
        + escape(user_input)
        + Markup("</span><br><br>This interval lies entirely within one intron, so no exon is removed or duplicated and no reading frame change is predicted from DNA alone.")
    )
    return {"status": "triage", "triage": _triage_modal("Variant is intronic", body, input_placeholder="Enter a DMD variant")}


def _frame_notes(exon_input):
    """Returns statements of what the reading frame result assumes, for display beside it."""
    if not exon_input:
        return []
    return [
        "Exon-based input: this result assumes the whole of each listed exon is affected and that "
        "breakpoints are intronic. If a breakpoint is within an exon, enter the variant with "
        "c. coordinates, since this can change the reading frame."
    ]


def _apply_terminal_exon_rules(result):
    """
    Corrects deletions that remove the start or the stop codon.

    The reading-frame rule compares a shortened transcript with the reference. Without
    the start or stop codon there is no such comparison, so no frame call is made.
    """
    match = re.fullmatch(r"c\.(\d+)_(\d+)del", result["hgvs"])
    if not match:
        return
    start, end = int(match.group(1)), int(match.group(2))
    if start == 1:
        result["consequence"] = "<c style='color:red'>Start codon lost</c><br>"
        result["posskip"] = [FIRST_EXON_SKIP_NOTE]
        result["frame_notes"].append(
            "This deletion removes the translation start codon (c.1), so the reading-frame rule does not apply."
        )
    elif end >= CODING_LENGTH:
        result["consequence"] = "<c style='color:red'>Stop codon lost</c><br>"
        result["posskip"] = [LAST_EXON_SKIP_NOTE]
        result["frame_notes"].append(
            "This deletion removes the normal stop codon and 3' end of the gene, so the reading-frame rule does not apply."
        )
    else:
        return
    result["consequence_message"] = ""
    result["therapy"] = "<c style='color:orange'>Not currently</c> - Please see 'Therapies' tab"


def interpret_variant(mut):
    """
    Returns the interpretation of one user input as a dict, always with a "status" key:
        "ok": "result" holds the values for the results page
        "triage": "triage" holds a clarifying question for the user
        "error": "message" says why the input could not be used
    """
    if not mut or not mut.strip():
        return {"status": "error", "success": False, "message": "No input provided."}
    user_input = mut.strip()
    if len(user_input) > MAX_INPUT_LENGTH:
        return {"status": "error", "success": False, "message": "Input is too long to be a variant description."}

    if re.match(r"c\.\(?[-*]", _strip_reference_ids(user_input).strip(" :"), re.IGNORECASE):
        body = (
            Markup("You entered: <span class='text-danger'>")
            + escape(user_input)
            + Markup(
                "</span><br><br>This position is in the 5' or 3' untranslated region (c.- or c.*). "
                "DOVE interprets variants from c.1 to the stop codon and their flanking introns."
            )
        )
        triage = _triage_modal("Position outside the coding sequence", body, input_placeholder="Enter a DMD variant")
        return {"status": "triage", "triage": triage}

    interval = _parse_genomic_interval(user_input)
    if interval:
        payload = _interpret_genomic_interval(user_input, interval)
        if payload is not None:
            return payload

    breakpoints = _parse_intronic_breakpoints(_strip_reference_ids(user_input).strip(" :"))
    if breakpoints:
        payload = _interpret_breakpoints(user_input, breakpoints)
        if payload is not None:
            return payload

    return _interpret_core(user_input)


def _motif_results(ese, ese_finder, ess, type_ese):
    """Returns the Rescue-ESE, ESEFinder and ESS values shown on the In Silico Predictions tab."""
    rescueese = "<c style='color:red'>Disruption of ESE</c>" if ese else "<c style='color:green'>No change predicted</c>"
    if ese_finder:
        names = "<br>".join(item[0] for item in type_ese)
        changes = "<br>".join(item[2] for item in type_ese)
        esefinder = "<td>%s<br></td><td>%s<br></td>" % (names, changes)
    else:
        esefinder = "<td>None</td><td><c style='color:green'>No motifs significantly changed</c></td>"
    if ess:
        ess_message = "<c style='color:red'>Mutation creates a novel ESS motif</c>"
    else:
        ess_message = "<c style='color:green'>No ESS motifs created</c>"
    return rescueese, esefinder, ess_message


def _change_size(length_mutation):
    """Returns the size of a change; a delins length is a [deleted, inserted, text] list."""
    if type(length_mutation) == list:
        return max(item for item in length_mutation if type(item) == int)
    return length_mutation


def _interpret_core(mut):
    if not mut:
        return {"status": "error", "success": False, "message": "No input provided."}
    user_input = mut.strip()
    if not user_input:
        return {"status": "error", "success": False, "message": "No input provided."}

    transcript = _extract_refseq_id(user_input) or "NM_004006.2"
    mut = _strip_reference_ids(user_input).strip()
    if mut.startswith(":"):
        mut = mut[1:].strip()

    data = load_reference_data()
    ucsc_info = data["ucsc_info"]
    ese_sites = data["ese_sites"]
    ess_sites = data["ess_sites"]
    exon_positions = data["exon_positions"]
    domains = data["domains"]
    genomic_positions1 = data["genomic_positions1"]
    genomic_positions2 = data["genomic_positions2"]
    genomic_positions3 = data["genomic_positions3"]
    genomic_dna = data["genomic_dna"]
    reference_cdna = data["reference_cdna"]
    NSFP = data["NSFP"]

    ex_lengths, ex_seqs, ex_styled = get_exons(ucsc_info, genomic_dna)


    #Initialize variables to defaults
    posskip = [""]
    boundary_change = []
    past_max = False
    ex_input = False
    part = False
    large_deletion = False
    triage = False
    path_pred = 0
    len_ref = len(reference_cdna)
    sift = 'Not missense'
    polyphen = 'Not missense'
    lrt = 'Not missense'
    mutationtaster = 'Not missense'
    mutationassessor = 'Not missense'
    fathmm = 'Not missense'
    provean = 'Not missense'
    metasvm = 'Not missense'
    nsfp_score = ''
    pm_change = ""
    pm_pre = ""
    nsfp_message = ''
    cv = ''
    consequence = ''
    consequence_statement = ''
    ese_message = ''
    esefinder = ''
    rescueese = ''
    ess_message = ''
    splice_message = ''
    splice_message2 = ''
    motif_message = ''
    ds = ''
    splice_result = []
    long_aa_change = []
    readthrough_elig = "<c style='color:red'><b>Not eligible</b></c>"

    #Look for numbers and key phrases in user input.
    ex_input = exoninput(mut)
    mutype, search = type_inp(mut, ex_input)
    parsed_intronic_range = False
    intron_range = _parse_hgvs_intronic_range(mut)
    if intron_range:
        suffix = intron_range["suffix"]
        if suffix in ("delins", "del", "dup", "ins"):
            if suffix == "delins":
                mutype, search = "Deletion/Insertion", "delins"
            elif suffix == "del":
                mutype, search = "Deletion", "del"
            elif suffix == "dup":
                mutype, search = "Duplication", "dup"
            elif suffix == "ins":
                mutype, search = "Insertion", "ins"
        left_parts = intron_range["left"]
        right_parts = intron_range["right"]

        left_choice = left_parts[1] if len(left_parts) > 1 else left_parts[0]
        right_choice = right_parts[0] if len(right_parts) > 0 else right_parts[-1]

        left_base, left_sign, left_offset = left_choice
        right_base, right_sign, right_offset = right_choice

        num_list = [left_base, right_base]
        intron_positive = []
        intron_negative = []

        if left_sign == "+" and not intron_positive:
            intron_positive = [left_base, left_offset]
        if left_sign == "-" and not intron_negative:
            intron_negative = [left_base, -left_offset]

        if right_sign == "+" and not intron_positive:
            intron_positive = [right_base, right_offset]
        if right_sign == "-" and not intron_negative:
            intron_negative = [right_base, -right_offset]

        intron_list = [intron_positive, intron_negative]
        parsed_intronic_range = True

    bounds38 = _genomic_bounds(genomic_positions2)
    bounds19 = _genomic_bounds(genomic_positions3)
    genomic_input = _is_genomic_input(mut, bounds38, bounds19, len_ref)
    # chrX contains an X, which is not exon notation.
    if genomic_input:
        ex_input = False

    if genomic_input and mutype == "Invalid mutation":
        upper = mut.upper()
        if "DEL" in upper and "INS" in upper:
            mutype, search = "Deletion/Insertion", "delins"
        elif "DEL" in upper:
            mutype, search = "Deletion", "del"
        elif "DUP" in upper:
            mutype, search = "Duplication", "dup"
        elif "INS" in upper:
            mutype, search = "Insertion", "ins"
        elif ">" in upper or "POINT" in upper or "TRANS" in upper or "TO" in upper:
            mutype, search = "Point mutation", ">"

    if genomic_input and not parsed_intronic_range:
        raw_nums = _extract_genomic_numbers(mut)
        if len(raw_nums) == 0:
            return {"status": "error", "success": False, "message": "No genomic positions detected."}

        adjusted_nums, allowed = _adjust_genomic_nums(raw_nums, bounds38)
        use_hg19 = False

        if not allowed:
            adjusted_nums, allowed = _adjust_genomic_nums(raw_nums, bounds19)
            use_hg19 = True

        if not allowed:
            body = (
                Markup("The genomic coordinates provided do not fall within the DMD gene region.")
                + Markup("<br><br>Please verify the reference sequence and coordinates.")
            )
            triage = _triage_modal("Genomic coordinates out of range", body, input_placeholder="Enter a DMD variant")
            return {"status": "triage", "triage": triage}

        if use_hg19:
            mapped, intron_list = _map_genomic_positions_to_cdna(adjusted_nums, exon_positions, genomic_positions3)
        else:
            mapped, intron_list = _map_genomic_positions_to_cdna(adjusted_nums, exon_positions, genomic_positions2)
        num_list = [n for n in mapped if n is not None]

        if len(num_list) == 0:
            return {"status": "error", "success": False, "message": "No variant type or position detected."}
    elif not parsed_intronic_range:
        num_list, intron_list = parse(mut, mutype, exon_positions, ex_input)


    #If no numbers, or key phrases are detected in user input, redirect to input page with error message.
    if mutype == "Invalid mutation" and len(num_list) == 0:
        return {"status": "error", "success": False, "message": "No variant type or position detected."}


    #Check if numbers extend past the length of the coding region.
    for num in num_list:
        if int(num) > 3685*3 and not ex_input: #AA length *3
            past_max = True
        elif int(num) > len_ref:
            past_max = True
        else:
            pass


    #If there is only one cDNA position and the intron list is not empty, mutation type is intron_only OR if the num_list is empty
    intron_only = intron_count(intron_list, num_list)


    #Check to see if the user meant exon if the numbers entered were below 80 (the number of exons in DMD = 79).
    if (mutype == "Deletion" or mutype == "Duplication") and "c." not in mut and len(num_list) > 0 and not ex_input and "Nucleotide" not in mut and not genomic_input:
        if max(num_list) < 80 and not ex_input:
            temp = mutype
            if len(num_list) == 1:
                temp += " of exon "
                temp += str(num_list[0])
            if len(num_list) > 1:
                temp += " of exons "
                temp += str(min(num_list))
                temp += "-"
                temp += str(max(num_list))

            body = (
                Markup("You entered: <span class='text-danger'>")
                + escape(mut)
                + Markup("</span><br><br>Did you mean the exon-based notation below?")
            )
            options = [
                {"label": f"Yes, use exon notation: {temp}", "value": temp, "class": "btn-success btn-lg"},
                {
                    "label": f"No, use nucleotide notation: (Nucleotide) {mut}",
                    "value": f"(Nucleotide) {mut}",
                    "class": "btn-danger btn-lg",
                },
            ]
            triage = _triage_modal("Clarify notation", body, options=options)
            return {"status": "triage", "triage": triage}


#Triage other common input errors (3 cases):

    if past_max or mutype == "Invalid mutation":
        #Numbers past the length of the cDNA:
        if past_max:
            body = (
                Markup("You entered: <span class='text-danger'>")
                + escape(mut)
                + Markup(
                    f"</span><br><br>The largest position ({max(num_list)}) exceeds the length of the "
                    "<i>DMD, Dp427m</i> coding sequence (11055 nt)."
                )
            )
            triage = _triage_modal(
                "Position out of range",
                body,
                input_placeholder="Enter your revised mutation",
            )
            return {"status": "triage", "triage": triage}

        #Numbers, but no key words:
        if mutype == "Invalid mutation" and not past_max and len(num_list) > 0:
            tridel = "Deletion of Nucleotide(s) "
            tridelex = "Deletion of Exon(s) "
            tridup = "Duplication of Nucleotide(s) "
            tridupex = "Duplication of Exon(s) "
            triins = "Insertion at Nucleotide position(s) "
            tridelins = "Deletion/Insertion at Nucleotide position(s) "
            tripoint = "Point mutation at Nucleotide position(s) "
            if len(num_list) == 1:
                tridel += str(num_list[0])
                tridup += str(num_list[0])
                tridelex += str(num_list[0])
                tridupex += str(num_list[0])
                triins += str(num_list[0])
                tridelins += str(num_list[0])
                tripoint += str(num_list[0])
            if len(num_list) > 1:
                temp1 = str(min(num_list)), "_", str(max(num_list))
                temp1 = "".join(temp1)
                temp2 = str(min(num_list)), "-", str(max(num_list))
                temp2 = "".join(temp2)
                tridup += temp1
                tridel += temp1
                triins += temp1
                tridelins += temp1
                tripoint += temp1
                tridelex += temp2
                tridupex += temp2

            body = (
                Markup("You entered: <span class='text-danger'>")
                + escape(mut)
                + Markup("</span><br><br>Select the mutation type you intended.")
            )
            options = [
                {"label": tridel, "value": tridel, "class": "btn-success btn-lg"},
                {"label": tridup, "value": tridup, "class": "btn-success btn-lg"},
                {"label": tripoint, "value": tripoint, "class": "btn-primary btn-lg"},
                {"label": triins, "value": triins, "class": "btn-primary btn-lg"},
                {"label": tridelins, "value": tridelins, "class": "btn-primary btn-lg"},
            ]
            if max(num_list) < 80:
                options.insert(1, {"label": tridelex, "value": tridelex, "class": "btn-info btn-lg"})
                options.insert(3, {"label": tridupex, "value": tridupex, "class": "btn-info btn-lg"})

            triage = _triage_modal("Select mutation type", body, options=options)
            return {"status": "triage", "triage": triage}

    #Key word found in input, but no numbers.
    if mutype != "Invalid mutation" and len(num_list) == 0 and not intron_only:
        body = (
            Markup("You entered: <span class='text-danger'>")
            + escape(mut)
            + Markup(
                f"</span><br><br>This mutation type ({mutype}) requires a position to be interpreted."
            )
        )
        prefill = f"{pm_pre}{search}{pm_change} of "
        triage = _triage_modal(
            "Missing position",
            body,
            input_value=prefill,
            help_html="*Note that the symbol '>' denotes point mutation*",
        )
        return {"status": "triage", "triage": triage}

    #No input errors.
    if not past_max and mutype != "Invalid mutation": # and len(num_list) != 0:
        if intron_only:
            missense = False
            nonsense = False
            silent = True
            frame_shift = False
            length_mutation, pm_change, pm_pre = get_length(mut, mutype, num_list, mut, ex_input, reference_cdna)
            positions_in_genomic1, positions_in_genomic2, positions_in_genomic3 = cdna2gen(num_list, exon_positions, genomic_positions1, genomic_positions2, genomic_positions3, intron_list)
            ghgvs, ghgvs19 = HGVS(positions_in_genomic2, positions_in_genomic3, mutype, search, length_mutation, ex_input, [[],[]], pm_change, pm_pre, True)


            if mutype == "Point mutation" and len(pm_pre) == 0:
                if mutype == "Point mutation" or mutype == "Deletion/Insertion":
                    if len(num_list) == 1:
                        pm_pre = genomic_dna[min(positions_in_genomic1)]
                    if len(num_list)>1:
                        pm_pre = genomic_dna[min(positions_in_genomic1):max(positions_in_genomic1)]
                else:
                    if len(num_list) == 1:
                        pm_change = genomic_dna[min(positions_in_genomic1)]
                    if len(num_list)>1 and _change_size(length_mutation) < 4:
                        pm_change = genomic_dna[min(positions_in_genomic1):max(positions_in_genomic1)]
            cDNA, mut_genomic_dna =  alter_cDNA(reference_cdna, num_list, positions_in_genomic1, length_mutation, mutype, pm_change, genomic_dna, intron_only)
            ese, ess, ese_finder, type_ese, type_ess = ese_find(cDNA, reference_cdna, ese_sites, ess_sites, positions_in_genomic1, genomic_dna, length_mutation, mut_genomic_dna)
            splice_test = splice_check(positions_in_genomic1, length_mutation, mut_genomic_dna, genomic_dna)
            nsfp_results, path_pred = gen_point(positions_in_genomic1, pm_change, intron_only, length_mutation, NSFP)
            standard_hgvs, catcher = HGVS(num_list, num_list, mutype, search, length_mutation, ex_input, intron_list, pm_change, pm_pre)
            mv_results = myVariantSearch(standard_hgvs)
            CV = ClinVar(mv_results, standard_hgvs)
            mutype = "Intronic"
            exon_numbers = "Intronic"
            ds = "Intron only"
            posskip = [
                "This variant is intronic. Exon skipping eligibility depends on its effect on splicing, "
                "which requires RNA analysis to determine."
            ]
            consequence_statement = "See <i>In Silico</i> predictions - splice site and splice motif changes"
            therapy = "If splicing changes are predicted, RNA analysis is required to determine eligibility for therapy."
            if len(splice_test) > 1:
                splice_message = "<b><c style='color:red'>Splice site alteration predicted</c></b>"
            if len(splice_test)>=7:
                    i=0
                    while i<len(splice_test)-6:
                        temp = """<td>%s</td><td>%s</td><td>%s</td><td>%s</td>""" % (str(splice_test[i+4]), str(splice_test[i+1]), str(splice_test[i+3]), str(splice_test[i+6]))
                        splice_result += [temp]
                        i += 7
            if (ese or ese_finder or ess) and (_change_size(length_mutation) < 30 or mutype=="Deletion/Insertion"):
                ese_message = "<c style='color:red'><b>Changes to splice regulatory element(s) predicted</b></c>"
                motif_message = ese_message
            if path_pred > 0 and _change_size(length_mutation) < 30:
                nsfp_score = ''
                if path_pred > 2 and path_pred < 6:
                    nsfp_score += "<c style='color:orange'><b>"
                if path_pred <= 2:
                    nsfp_score += "<c style='color:green'><b>"
                if path_pred >=6:
                    nsfp_score += "<c style='color:red'><b>"
                nsfp_message += "%s %s/8 </b></c> <b>prediction algorithms indicate negative impact on protein function.</b><br>" % (nsfp_score, path_pred)
            if _change_size(length_mutation) < 30 or mutype=="Deletion/Insertion":
                insilico_message = "<i>Please check the 'In Silico Predictions' for more details</i>"
            if _change_size(length_mutation) >= 30 and mutype!="Deletion/Insertion":
                insilico_message = "<i>In Silico predictions are not made for this mutation type.<br><br>Please see </i><b>'Predicted consequence'</b><i> for reading frame changes, and </i><b>'The Reading-frame Rule'</b><i> in resources for more information</i>"
            if _change_size(length_mutation) < 30:
                rescueese, esefinder, ess_message = _motif_results(ese, ese_finder, ess, type_ese)
                if len(splice_test) < 7:
                    splice_message2 = "<c style='color:green'>No changes predicted</c>"
            else:
                large_deletion = True
                splice_message2 = "<c style='color:orange'><b>Predictions are not made for this type of mutation</b></c>"
            if 'Pathogenic' in CV:
                cv += "<c style='color:red'>"
            if 'Benign' in CV:
                cv += "<c style='color:green'>"
            cv += CV

            #Start output body for all parseable mutations (non-intron only, valid input)
        elif mutype != "Invalid mutation" and not intron_only:
            length_mutation = 0
            missense = False
            nonsense = False
            silent = False
            frame_shift = False
            if len(num_list) != 0:
                length_mutation, pm_change, pm_pre = get_length(mut, mutype, num_list, mut, ex_input, reference_cdna)
                positions_in_genomic1, positions_in_genomic2, positions_in_genomic3 = cdna2gen(num_list, exon_positions, genomic_positions1, genomic_positions2, genomic_positions3, intron_list)
                ghgvs, ghgvs19 = HGVS(positions_in_genomic2, positions_in_genomic3, mutype, search, length_mutation, ex_input, [[],[]], pm_change, pm_pre, True)
                if len(pm_pre) == 0:
                    if mutype == "Point mutation" or "Insertion" in mutype:
                        if len(num_list) == 1:
                            pm_pre = genomic_dna[min(positions_in_genomic1)]
                        if len(num_list)>1:
                            pm_pre = genomic_dna[min(positions_in_genomic1)-1:max(positions_in_genomic1)]
                    if mutype == "Deletion" or mutype == "Duplication":
                        if len(num_list) == 1:
                            pm_change = genomic_dna[min(positions_in_genomic1)]
                        if len(num_list)>1 and _change_size(length_mutation) < 4:
                            pm_change = genomic_dna[min(positions_in_genomic1)-1:max(positions_in_genomic1)]
                cDNA, mut_genomic_dna = alter_cDNA(reference_cdna, num_list, positions_in_genomic1, length_mutation, mutype, pm_change, genomic_dna, intron_only)
                if ("Insertion" in mutype or mutype == "Point mutation") and len(pm_change) == 0:
                    body = (
                        Markup("You entered: <span class='text-danger'>")
                        + escape(mut)
                        + Markup(
                            "</span><br><br>This mutation type requires that you input the inserted nucleotides "
                            "(i.e. an A, T, G, C or combination thereof)."
                        )
                    )
                    prefill = "c."
                    if len(num_list) == 1:
                        prefill += str(num_list[0])
                    if len(num_list) > 1:
                        prefill += str(min(num_list))
                        prefill += "_"
                        prefill += str(max(num_list))
                    if mutype == "Point mutation" and pm_pre:
                        prefill += pm_pre
                    prefill += search
                    triage = _triage_modal(
                        "Missing inserted bases",
                        body,
                        input_value=prefill,
                    )
                    return {"status": "triage", "triage": triage}
                frame_shift = frame(length_mutation, mutype, num_list)
                exon_numbers = []
                exon_ints = []
                if (mutype == "Deletion" or mutype == "Duplication"):
                    exon_numbers, part = exons(num_list, exon_positions, ex_input, mut, part)
                    if len(exon_numbers) != 0:
                        #ex_input = True
                        for item in exon_numbers:
                            exon_ints += [int(item)]
                            temp = str(exon_numbers[0]), "-", str(exon_numbers[len(exon_numbers)-1])
                            temp = ''.join(temp)
                standard_hgvs, catcher = HGVS(num_list, num_list, mutype, search, length_mutation, ex_input, intron_list, pm_change, pm_pre)
                mv_results = myVariantSearch(standard_hgvs)
                CV = ClinVar(mv_results, standard_hgvs)
                aa_ref = translate(reference_cdna[244:])
                nsfp_results, path_pred = gen_point(positions_in_genomic1, complement(pm_change), intron_only, length_mutation, NSFP)

                if mutype == "Deletion" and len(num_list) != 0:
                    cDNA, mut_genomic_dna = alter_cDNA(reference_cdna, num_list, positions_in_genomic1, length_mutation, mutype, pm_change, genomic_dna, intron_only)
                    aa_seq = translate(cDNA[244:])
                    if frame_shift == False:
                        aa_length = (length_mutation)/3
                        i = 0
                        filler = ''
                        while i < aa_length:
                            filler += '-'
                            i+=1
                        start1 = 0
                        end1 = num_list[0] #if there's no frame shift, the filler will line up perfectly.
                        aa_seqgapped = aa_seq[start1:floor(end1/3)] + filler + aa_seq[floor(end1/3):]
                        aa_seqgapped = ''.join(aa_seqgapped)
                        boundary_change, useless, PTC = easy_align(aa_ref, aa_seqgapped, mutype, frame_shift, True)
                    if frame_shift:
                        aa_seqgapped = aa_seq
                    aa_change, align, PTC = easy_align(aa_ref, aa_seqgapped, mutype, frame_shift)
                    if len(exon_ints)!=0 and _change_size(length_mutation) > 31:
                        posskip = possible_skips(exon_ints, length_mutation, reference_cdna, frame_shift, exon_positions, mutype, num_list, aa_ref)

                if mutype == "Duplication":
                    cDNA, mut_genomic_dna = alter_cDNA(reference_cdna, num_list, positions_in_genomic1, length_mutation, mutype, pm_change, genomic_dna, intron_only)
                    aa_seq = translate(cDNA[244:])
                    aa_change, align, PTC = easy_align(aa_ref, aa_seq, mutype, frame_shift)
                    posskip = possible_skips(exon_ints, length_mutation, reference_cdna, frame_shift, exon_positions, mutype, num_list, aa_ref)

                if mutype == "Deletion/Insertion" or mutype == "Point mutation" or mutype == "Insertion":
                    cDNA, mut_genomic_dna = alter_cDNA(reference_cdna, num_list, positions_in_genomic1, length_mutation, mutype, pm_change, genomic_dna, intron_only)
                    aa_seq = translate(cDNA[244:])
                    aa_change, align, PTC = easy_align(aa_ref, aa_seq, mutype, frame_shift)
                    exon_numbers, part = exons(num_list, exon_positions, ex_input, mut, part)
                if len(num_list) != 0:
                    ese, ess, ese_finder, type_ese, type_ess = ese_find(cDNA, reference_cdna, ese_sites, ess_sites, positions_in_genomic1, genomic_dna, length_mutation, mut_genomic_dna)

                if mutype != "Duplication":
                    long_aa_change = aa_longform(aa_change, mutype, frame_shift, num_list, length_mutation, aa_ref)

                if mutype == "Duplication":
                    if frame_shift:
                        long_aa_change = aa_longform(aa_change, mutype, frame_shift, num_list, length_mutation, aa_ref)

                if len(num_list) != 0:
                    silent, missense, nonsense, statement1, statement2, statement3 = output_statements(mut, mutype, length_mutation, aa_change, exon_numbers, part, frame_shift, long_aa_change, aa_seq, aa_ref, cDNA)

                if len(num_list) == 0:
                    frame_shift = False
                    silent = False
                    missense = False
                    nonsense = False
                    ese = False
                    ese_finder = False
                    ess = False
                    type_ese = ''
                    statement1 = "This mutation is solely in the intronic region of the DMD gene."
                    statement2 = ''
                if (frame_shift == True and len(num_list) != 0) or mutype != "Point mutation":
                    if mutype != "Deletion/Insertion":
                        silent = False
                        missense = False
                        nonsense = False
                splice_test = splice_check(positions_in_genomic1, length_mutation, mut_genomic_dna, genomic_dna)
                if mutype == "Deletion" and length_mutation == 1:
                    mutype = "Point mutation (deletion)"
                if mutype == "Insertion" and length_mutation == 1:
                    mutype = "Point mutation (insertion)"
                ds = domain(num_list, domains)

                if "Deletion of exon" in mut:
                    if len(exon_ints) == 1:
                        if mut[len(mut)-2] == ",":
                            mut = mut[0:len(mut)-2]
                        else:
                            mut = mut
                    if len(exon_ints) > 1:
                        mut = "Deletion of exons ", str(min(exon_ints)),"-",str(max(exon_ints))
                        mut = ''.join(mut)
                if frame_shift and aa_change[0] != "STOP":
                    consequence = "<c style='color:red'>Frame Shift</c><br>"
                    consequence_statement = statement3
                if silent:
                    consequence = "<c style='color:orange'>Silent</c>, p.(=)"
                if missense:
                    consequence = "<c style='color:orange'>Missense</c><br>"
                    consequence_statement = statement1
                if nonsense or (frame_shift and aa_change[0] == "STOP"):
                    consequence = "<c style='color:red'>Nonsense</c><br>"
                    consequence_statement = statement1
                if (mutype == "Duplication" or mutype == "Insertion") and not frame_shift:
                    consequence_statement = "Insertion without frameshift. New amino acids incorporated, with remaining sequence intact."
                if mutype == "Deletion" and not frame_shift:
                    temp = 'Deletion without frame shift: '
                    temp += aa_longform("", mutype, frame_shift, num_list, length_mutation, aa_ref)
                    i=0
                    if PTC != '':
                        temp2 = "\n<br><c style='color:orange'>(Change at boundary: ", PTC, ")</c>"
                        temp2 = ''.join(temp2)
                        temp += temp2
                    if _change_size(length_mutation) > 31:
                        if PTC == '':
                            temp2 = "\n<br><c style='color:green'>(No change predicted at boundary of exon ",str(min(exon_ints)-1), " and exon ", str(max(exon_ints)+1), ")</c>"
                            temp2 = ''.join(temp2)
                            temp += temp2
                    consequence_statement = temp
                has_skip = any("<b>Exon" in item and "STOP CODON" not in item for item in posskip) and not part
                if (has_skip and frame_shift and _change_size(length_mutation)>30) or nonsense:
                    therapy = "<c style='color:green'>Possibly</c> - Please see 'Therapies' tab"
                else:
                    therapy = "<c style='color:orange'>Not currently</c> - Please see 'Therapies' tab"
                if len(splice_test) > 1:
                    splice_message = "<c style='color:red'><b>Splice site alteration predicted</b></c>"
                if (ese or ese_finder or ess) and (_change_size(length_mutation) < 30 or mutype=="Deletion/Insertion"):
                    motif_message = "<c style='color:red'><b>Changes to splice regulatory element(s) predicted</b></c>"
                if missense:
                    nsfp_message =''
                    if path_pred > 2 and path_pred < 6:
                        nsfp_message += "<c style='color:orange'><b>"
                    if path_pred <= 2:
                        nsfp_message += "<c style='color:green'><b>"
                    if path_pred >=6:
                        nsfp_message += "<c style='color:red'><b>"
                    nsfp_message += str(path_pred)
                    nsfp_message += "/8 </c></b><b> prediction algorithms indicate negative impact on protein function.</b><br>"
                
                if type(length_mutation)==list:
                    test_length = 1000 # max([x for x in length_mutation if type(x)==int])
                else:
                    test_length = length_mutation

                if test_length < 30 or mutype=="Deletion/Insertion":
                    insilico_message = "<i>Please check the 'In Silico Predictions' for more details</i>"
                if test_length >= 30 and mutype!="Deletion/Insertion":
                    insilico_message = "<i>In Silico predictions are not made for this mutation type.<br><br>Please see </i><b>'Mutation type'</b> and <b>'Predicted consequence'</b><i> for reading frame changes, and </i><b>'Reading-frame rule'</b><i> in resources for more information</i>"
                if 'Pathogenic' in CV:
                    cv += "<c style='color:red'>"
                if 'Benign' in CV:
                    cv += "<c style='color:green'>"
                cv += CV

                    #Splicing
            if test_length < 30:
                if missense:
                    if path_pred > 2 and path_pred < 6:
                        nsfp_score += "<c style='color:orange'>"
                    if path_pred <= 2:
                        nsfp_score += "<c style='color:green'>"
                    if path_pred >=6:
                        nsfp_score += "<c style='color:red'>"
                    nsfp_score += str(path_pred)
                    nsfp_score += "/8 </c>"
                sift = nsfp_results[1]
                polyphen = nsfp_results[2]
                lrt = nsfp_results[3]
                mutationtaster = nsfp_results[4]
                mutationassessor = nsfp_results[5]
                fathmm = nsfp_results[6]
                provean = nsfp_results[7]
                metasvm = nsfp_results[8]
                rescueese, esefinder, ess_message = _motif_results(ese, ese_finder, ess, type_ese)
                if len(splice_test)<7:
                    splice_message2 = "<c style='color:green'>No changes predicted</c>"
                if len(splice_test)>=7:
                    i=0
                    while i<len(splice_test)-6:
                        temp = """<td>%s</td><td>%s</td><td>%s</td><td>%s</td>""" % (str(splice_test[i+4]), str(splice_test[i+1]), str(splice_test[i+3]), str(splice_test[i+6]))
                        splice_result += [temp]
                        i += 7

            if test_length >= 30 or mutype == "Deletion/Insertion":
                large_deletion = True
                splice_message2 = "<c style='color:orange'><b>Predictions are not made for this type of mutation</b></c>"

        # ESEFinder predictions are based on changes in consensus scores after mutation according to matrices at the Cold Spring Harbor Laboratory: <a href='http://rulai.cshl.edu/cgi-bin/tools/ESE3/esefinder.cgi?process=matrices'>http://rulai.cshl.edu/cgi-bin/tools/ESE3/esefinder.cgi?process=matrices</a> <br>Specific binding sites predicted to be effected are listed in brackets following ESEFinder.<br><br>
        # Questions/Issues: <a href='mailto:dove.dmd.interpreter@gmail.com?Subject=DOVE%20Web%20App'>Contact Us</a>.<br>


        ##EXON SKIPPING
            if len(posskip)>0 and frame_shift:
                if part == True:
                    posskip = []
            if part and ex_input:
                print(part)
                posskip = []
                posskip += ["This variant includes a partial exon deletion."]
            elif not frame_shift:
                posskip = []
                posskip += ["<c style='color:gray'><b>There is no frameshift predicted.</b></c>"]
            elif _change_size(length_mutation) < 32:
                posskip = []
                posskip += ["This variant type (missense; nonsense; small insertion, deletion, indel; or splice-affecting) has not been clinically tested in <i>DMD</i> with exon skip therapy."]
            elif len(posskip) == 0 and _change_size(length_mutation) >= 32:
                posskip += ["There are no theoretical exon skips predicted to apply to this mutation."]

            if nonsense and not frame_shift:
                readthrough_elig = "<c style='color:green'><b>Eligible</b></c>"
            else:
                pass


        else:
            return {"status": "error", "success": False, "message": "No variant type or position detected."}


        if mutype != "Deletion" and mutype != "Deletion/Insertion" and mutype != "Duplication" and not intron_only:
            temp_cdna = "<em class='gray'>",cDNA[0:min(num_list)+243],"</em><em class='red'>",cDNA[min(num_list)+243:min(num_list)+243+length_mutation],"</em><em class='gray'>",cDNA[max(num_list)+243+length_mutation:len(cDNA)],"</em>"
        if mutype == "Point mutation (insertion)":
            temp_cdna = "<em class='gray'>",cDNA[0:max(num_list)+244],"</em><em class='red'>",cDNA[max(num_list)+244:max(num_list)+244+length_mutation],"</em><em class='gray'>",cDNA[max(num_list)+244+length_mutation:len(cDNA)],"</em>"
        if mutype == "Duplication" and not intron_only:
            temp_cdna = "<em class='gray'>",cDNA[0:min(num_list)+244],"</em><em class='green'>",cDNA[min(num_list)+244:min(num_list)+244+(length_mutation)],"</em><em class='red'>",cDNA[min(num_list)+244+(length_mutation):min(num_list)+244+(length_mutation*2)],"</em><em class='gray'>",cDNA[min(num_list)+244+(length_mutation*2):len(cDNA)],"</em>"
        if mutype == "Insertion" and not intron_only:
            temp_cdna = "<em class='gray'>",cDNA[0:min(num_list)+243],"</em><em class='red'>",cDNA[min(num_list)+244:min(num_list)+244+length_mutation],"</em><em class='gray'>",cDNA[max(num_list)+244+length_mutation:len(cDNA)],"</em>"
        if mutype == "Deletion" and not intron_only:
            fill = ''
            i = 0
            while i<length_mutation:
                fill += 'x'
                i+=1
            temp_cdna = "<em class='gray'>",cDNA[0:min(num_list)+244],"</em><em class='red'>",fill,"</em><em class='gray'>",cDNA[min(num_list)+244:len(cDNA)],"</em>"
        if intron_only:
            temp_refcdna = "<em class='color:gray'>",reference_cdna,"</em>"
            temp_cdna = temp_refcdna
            refcdna_for_print = ''.join(temp_refcdna)
        if mutype == "Deletion/Insertion" and not intron_only:
            i = 0
            fill = ''
            overall = length_mutation[0] - length_mutation[1]
            if overall > 0:
                while i<overall:
                    fill += 'x'
                    i += 1
                temp_cdna = "<em class='gray'>",cDNA[0:min(num_list)+243],"</em><em class='red'>",fill,"</em><em class='gray'>",cDNA[max(num_list)+243+1:len(cDNA)],"</em>"
            if overall <= 0:
                temp_cdna = "<em class='gray'>",cDNA[0:min(num_list)+243],"</em><em class='red'>",cDNA[min(num_list)+243:min(num_list)+243+max(length_mutation[0],length_mutation[1])],"</em><em class='gray'>",cDNA[min(num_list)+243+max(length_mutation[0],length_mutation[1]):len(cDNA)],"</em>"
            temp_refcdna = "<em class='gray'>",reference_cdna[0:min(num_list)+243],"</em><em class='green'>",reference_cdna[min(num_list)+243:min(num_list)+243+max(length_mutation[0],length_mutation[1])],"</em><em class='gray'>",reference_cdna[min(num_list)+243+max(length_mutation[0],length_mutation[1]):len(reference_cdna)],"</em>"
            refcdna_for_print = ''.join(temp_refcdna)

        cdna_for_print = ''.join(temp_cdna)

        if mutype != "Deletion/Insertion" and not intron_only:
            if mutype == "Point mutation (insertion)" or mutype == "Insertion":
                temp_refcdna = "<em class='color:gray'>",reference_cdna,"</em>"
                temp_cdna = temp_refcdna
                refcdna_for_print = ''.join(temp_refcdna)
            elif mutype == "Deletion":
                temp_refcdna = "<em class='gray'>",reference_cdna[0:min(num_list)+244]+"</em><em class='green'>"+reference_cdna[min(num_list)+244:min(num_list)+244+length_mutation]+"</em><em class='gray'>"+reference_cdna[min(num_list)+244+length_mutation:len(reference_cdna)]+"</em>"
            elif mutype == "Duplication":
                temp_refcdna = "<em class='gray'>",reference_cdna[0:min(num_list)+244]+"</em><em class='green'>"+reference_cdna[min(num_list)+244:min(num_list)+244+length_mutation]+"</em><em class='gray'>"+reference_cdna[min(num_list)+244+length_mutation:len(reference_cdna)]+"</em>"
            else:
                temp_refcdna = "<em class='gray'>",reference_cdna[0:min(num_list)+243],"</em><em class='green'>",reference_cdna[min(num_list)+243:min(num_list)+243+length_mutation],"</em><em class='gray'>",reference_cdna[min(num_list)+243+length_mutation:len(reference_cdna)],"</em>"
            refcdna_for_print = ''.join(temp_refcdna)
            try:
                refcdna_print_preview = refcdna_for_print[min(num_list)+17+243-100:min(num_list)+1+17+243+23+22+(length_mutation*2)+100]
                cdna_print_preview = cdna_for_print[min(num_list)+17+243-100:min(num_list)+1+17+243+22+21+(length_mutation*2)+100]
            except:
                refcdna_print_preview = refcdna_for_print[min(num_list)+17+243:min(num_list)+1+17+243+23+22+length_mutation]
                cdna_print_preview = cdna_for_print[min(num_list)+17+243:min(num_list)+1+17+243+22+21+length_mutation]
        if mutype == "Deletion/Insertion" and not intron_only:
            try:
                refcdna_print_preview = refcdna_for_print[min(num_list)+17+243-100:min(num_list)+1+17+243+23+22+max(length_mutation[0],length_mutation[1])+100]
                cdna_print_preview = cdna_for_print[min(num_list)+17+243-100:min(num_list)+1+17+243+22+21+max(length_mutation[0],length_mutation[1])+100]
            except:
                refcdna_print_preview = refcdna_for_print[min(num_list)+17+243:min(num_list)+1+17+243+23+22+max(length_mutation[0],length_mutation[1])]
                cdna_print_preview = cdna_for_print[min(num_list)+17+243:min(num_list)+1+17+243+22+21+max(length_mutation[0],length_mutation[1])]
        if intron_only:
            refcdna_print_preview = refcdna_for_print[0:200] + "</em>"
            cdna_print_preview = cdna_for_print[0:200] + "</em>"
            exon_numbers = "NA"

        if mutype == "Point mutation (deletion)":
            standard_hgvs_search = standard_hgvs[0:len(standard_hgvs)-1]
        else:
            standard_hgvs_search = standard_hgvs



        search_nums = ''
        search_nums += str(min(num_list)) + " "
        if min(num_list) != max(num_list):
            search_nums += str(max(num_list)) + " "
        if len(intron_list[0])>1:
            search_nums += str(intron_list[0][1]) + " "
        if len(intron_list[1])>1:
            search_nums += str(intron_list[1][1]) + " "

        # Example: https://databases.lovd.nl/shared/variants/DMD/unique?search_VariantOnTranscript/Exon=6&search_VariantOnTranscript/DNA=358%20530%20del
        leiden_base_link ="https://databases.lovd.nl/shared/variants/DMD/unique?"
        leiden_exon = f"search_VariantOnTranscript/Exon={' '.join([str(x) for x in exon_numbers])}"
        temp_nums = re.findall('\d+', standard_hgvs.split('c.')[-1])
        leiden_positions_type = f"search_VariantOnTranscript/DNA={'%20'.join([str(x) for x in temp_nums])}"
        if '>' in standard_hgvs:
            leiden_positions_type += f" {standard_hgvs.split('>')[-1]}"
        for kwd in ['del', 'ins', 'dup']:
            if kwd in standard_hgvs:
                leiden_positions_type += f"%20{kwd}"
        leiden_link = '&'.join([leiden_base_link, leiden_exon, leiden_positions_type])
        iframe = "<iframe src='"+leiden_link+ "'align = 'center' width = '100%' height = '800' style = 'background-color: white'></iframe>"

        if nsfp_score == '':
            nsfp_score = 'N/A'
        else:
            pass

        try:
            mv_results = mv_results[0]
            mv_results_formatted = pprint.pformat(mv_results, indent=4)
            mv_disable = False
        except:
            mv_results_formatted = "No myVariantInfo results available"
            mv_disable = True
    result = {
            "transcript": transcript,
            "user_inp": user_input,
            "mutype": mutype,
            "hgvs": standard_hgvs,
            "ghgvs": ghgvs,
            "ghgvs19": ghgvs19,
            "length_mutation": length_mutation,
            "exons": exon_numbers,
            "domains": ds,
            "therapy": therapy,
            "insilico_message": insilico_message,
            "splice_message": splice_message,
            "ese_message": ese_message,
            "consequence": consequence,
            "consequence_message": consequence_statement,
            "cv": cv,
            "leiden_link": leiden_link,
            "leiden_frame": iframe,
            "cdna_for_print": cdna_for_print, #full mutated sequence
            "cdna_print_preview": cdna_print_preview, #partial mutated
            "refcdna_for_print": refcdna_for_print, #full wt cdna
            "refcdna_print_preview": refcdna_print_preview, #wt preview
            "readthrough_elig": readthrough_elig,
            "posskip": posskip, #list of skips (empty if there are none)
            "sift": sift,
            "polyphen": polyphen,
            "lrt": lrt,
            "mutationtaster": mutationtaster,
            "mutationassessor": mutationassessor,
            "fathmm": fathmm,
            "provean": provean,
            "metasvm": metasvm,
            "esefinder": esefinder,
            "ess_message": ess_message,
            "rescueese": rescueese,
            "large_deletion": large_deletion,
            "nsfp_score": nsfp_score,
            "nsfp_message": nsfp_message,
            "splice_result": splice_result,
            "splice_message2": splice_message2,
            "motif_message": motif_message,
            "mv_results": mv_results,
            "mv_format": mv_results_formatted,
            "mv_disable": mv_disable,
    }
    result["frame_notes"] = _frame_notes(ex_input and not genomic_input)
    _apply_terminal_exon_rules(result)
    return {"status": "ok", "result": result}


def results():
    mut = request.form.get("mutation", "").strip()
    payload = interpret_variant(mut)
    if payload.get("status") == "triage":
        return render_template("index.html", triage=payload["triage"])
    if payload.get("status") != "ok":
        return render_template("index.html", success=False)
    return render_template("main.html", **payload["result"])


def _stringify_payload(value):
    if isinstance(value, Markup):
        return str(value)
    if isinstance(value, dict):
        return {k: _stringify_payload(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_stringify_payload(v) for v in value]
    return value


def api_interpret():
    mut = ""
    if request.is_json:
        payload = request.get_json(silent=True) or {}
        mut = str(payload.get("mutation", "")).strip()
    if not mut:
        mut = request.values.get("mutation", "").strip()

    payload = interpret_variant(mut)
    status = 200 if payload.get("status") in ("ok", "triage") else 400
    return jsonify(_stringify_payload(payload)), status

### BEGIN INTERPRETER FUNCTIONS
##Functions for input interpretation
def exoninput(mut): #entr): #entr variable for use with GUI input
	"""
	Returns a boolean. 
		ex_input: boolean of whether or not input is in exon notation.

	Determines whether or not the input corresponds to an exon input (i.e. exon numbers instead of nucleotide positions).
	""" 
	ex_input = False
	if "X" in mut.upper():
		ex_input = True
	return ex_input





def parse(inp, mutype, exon_positions, ex_input):
	"""
	Returns two lists of ints:
		nums: list of numbers in input corresponding to cDNA positions.
		introns: list of two lists:
			intron_positive: list of [[cdna position, intron position downstream from cdna]]
			intron_negative: list of [[cdna position, intron position upstream from cdna]]

	Takes the user input and interprets the numbers.
	Distinguishes between exon positions and intron positions.
	Returns the positions to num_list global variable (nums2 local) and the intron positions to intron_list global (intron local).
	"""
	i = 0
	temp = []
	intron_positive = []
	intron_negative = []
	nums = []
	introns = []
	strnums = []
	num = re.findall("[-+]?\d+[\.]?\d*", inp)
	if len(num) == 0:
		return nums, introns
	if mutype == "Invalid mutation":
		num = re.findall("\d+",inp)
		for item in num:
			nums += [int(item)]
		return nums, introns
	if not ex_input:
		while i<len(num):
			if '+' not in num[i] and '-' not in num[i]:
				if num[i] not in strnums:
					nums += [int(num[i])]
					strnums += [num[i]]
			test_neg = num[i],'-?'
			test_pos = num[i],'+?'
			test_neg = ''.join(test_neg)
			test_pos = ''.join(test_pos)
			if '+' in num[i]:
				intron_positive += [int(num[i-1]),int(num[i])]
			if '-' in num[i]:
				intron_negative += [int(num[i-1]),int(num[i])]
			if test_pos in inp:
				intron_positive += [int(num[i]),'?']
			if test_neg in inp:
				intron_negative += [int(num[i]),'?']
			i+=1
	if ex_input:
		num = re.findall("\d+", inp)
		for char in num:
			temp += [int(char)]
		if max(temp) < 80 and min(temp) > 0:
			ind = min(temp) - 1
			start = exon_positions[ind][1]
			if len(temp)>1:
				ind = max(temp) - 1
				end = exon_positions[ind][2]
			else:
				end = exon_positions[ind][2]
			nums += [min(start,end)]
			nums += [max(start,end)]
		else:
			pass
	introns = [intron_positive, intron_negative]
	return nums, introns




def type_inp(inp, ex_input):
	"""
	Returns two strings.
		muttype: string of mutation type
		search_term: string used to build HGVS notation.

	Looks for key character combinations in keyboard input to interpret what the mutation type is.
	If no keys are found, invalid mutation type is returned, and all other processes are aborted (user receives new prompt after being told the input was invalid).
	"""
	type_specified = False
	inp = inp.upper()
	if "DEL" in inp and "INS" in inp:
		muttype = "Deletion/Insertion"
		search_term = "delins"
		type_specified = True
		return muttype, search_term
	if "DEL" in inp:
		muttype = "Deletion"
		search_term = "del"
		type_specified = True
		return muttype, search_term
	if "DUP" in inp:
		muttype = "Duplication"
		search_term = 'dup'
		return muttype, search_term
	if "INS" in inp:
		muttype = "Insertion"
		search_term = "ins"
		type_specified = True
		return muttype, search_term
	if ">" in inp or "POINT" in inp or "TRANS" in inp:
		muttype = "Point mutation"
		search_term = ">"
		type_specified = True
		return muttype, search_term
	if "TO" in inp and not ex_input:
		muttype = "Point mutation"
		search_term = ">"
		type_specified = True
		return muttype, search_term
	else:
		muttype = "Invalid mutation"
		search_term = ""
		type_specified = False
		return muttype, search_term



def intron_count(ilst, nlst):
	"""
	Returns one boolean:
		result: true/false for intron only variant
	
	Iterates through ilist (list of characters presumed to be intron positions by parse()) to indicate the number of intron positions versus the number of exon-only positions.
	If there are only intron positions present, then intron_count() returns true, indicating the user input is a variant only occuring in the intron.
	"""
	result = False
	intron_count = 0
	for item in ilst:
		for subitem in item:
			if subitem != "?":
				intron_count += 1
	if len(ilst) == 0 and len(nlst) == 0:
		return result
	elif intron_count > 0 and len(nlst) != 0:
		if len(nlst) == 1:
			result = True
		elif len(nlst) != 1 and intron_count > 1:
			if (max(nlst)-min(nlst)) == 1:
				result = True
			else:
				pass
		else:
			pass
	elif len(nlst) == 0 and (len(ilst[0]) != 0 or len(ilst[1]) != 0):
		result = True
	else:
		pass
	return result




def HGVS(positions, positions2, mtype, search_term, leng, ex_input, intron_list, pm_change, pm_pre, genomic=False):
	"""
	Returns a single string:
		hgvs: string of standard notation for mutation.

	Converts the user input into proper HGVS.
	This will also work if incorrect HGVS has been entered.
	"""
	hgvs = 'c.'
	hgvs2 = 'na'
	notation = ''
	notation2 = ''
	if genomic:
		hgvs = 'ChrX:'
		hgvs2 = 'ChrX:'
		pm_change = complement(pm_change)
		pm_pre = complement(pm_pre)
	if mtype == 'Deletion/Insertion':
		try:
			leng = leng[0]-leng[1]
			if leng < 0:
				leng = leng*(-1)
		except:
			leng = leng
	if len(positions)!=0:
		if leng > 30 and ex_input:
			notation = str(min(positions)), "_" ,str(max(positions)), search_term #update to new HGVS notation
		if not genomic:
			if not ex_input and len(positions) > 1:
				notation = str(min(positions)),"_",str(max(positions)), search_term, pm_change
			if not ex_input and (len(intron_list[0])+len(intron_list[1]))>2:
				if len(intron_list[0]) ==0 and len(intron_list[1])==0:
					notation = str(min(positions)),"_",str(max(positions)), pm_pre, search_term, pm_change
				if len(intron_list[0]) != 0 or len(intron_list[1]) != 0:
					if min(positions) in intron_list[0]:
						if max(positions) in intron_list[0] and len(intron_list[0])>1:
							notation = str(min(positions)),"+",str(intron_list[0][1]),"_",str(max(positions)),"+",str(intron_list[0][-1]), pm_pre, search_term, pm_change
						if max(positions) in intron_list[1]:
							neg_offset = intron_list[1][1]
							notation = str(min(positions)),"+",intron_list[0][1],"_",str(max(positions)),"-",str(abs(neg_offset)), pm_pre, search_term, pm_change
						if max(positions) not in intron_list[0] and max(positions) not in intron_list[1]:
							notation = str(min(positions)),"+",intron_list[0][1],"_",str(max(positions)), pm_pre, search_term, pm_change
					if min(positions) in intron_list[1]:
						if max(positions) in intron_list[0]:
							neg_offset = intron_list[1][1]
							notation = str(min(positions)),"-",str(abs(neg_offset)),"_",str(max(positions)),"+",str(intron_list[0][1]), pm_pre, search_term, pm_change
						if max(positions) in intron_list[1] and len(intron_list[1])>1:
							neg_offset = intron_list[1][1]
							neg_offset2 = intron_list[1][-1]
							notation = str(min(positions)),"-",str(abs(neg_offset)),"_",str(max(positions)),"-",str(abs(neg_offset2)), pm_pre, search_term, pm_change
						if max(positions) not in intron_list[0] and max(positions) not in intron_list[1]:
							neg_offset = intron_list[1][1]
							notation = str(min(positions)),"-",str(abs(neg_offset)),"_",str(max(positions)), pm_pre, search_term, pm_change
					if max(positions) in intron_list[0] and min(positions) not in intron_list[0] and min(positions) not in intron_list[1]:
						if max(positions) in intron_list[0]:
							notation = str(min(positions)),"_",str(max(positions)),"+",str(intron_list[0][-1]), pm_pre, search_term, pm_change
						if max(positions) in intron_list[1]:
							notation = str(min(positions)),"_",str(max(positions)),"-",str(intron_list[0][-1]), pm_pre, search_term, pm_change
			if mtype == "Deletion/Insertion":
				notation = str(min(positions)),"_",str(max(positions)),"delins", pm_change
			# if len(positions) == 1:
			# 	if (len(intron_list[0])+len(intron_list[1])) == 1:
			# 		if len(intron_list[0]) == 2:
			# 			notation = str(positions[0]),"+",str(intron_list[0][1]), search_term, pm_change
			# 		if (len(intron_list[1])) == 2:
			# 			notation = str(positions[0]),"-", str(intron_list[1][1]), search_term, pm_change
			# 	if (len(intron_list[0])+len(intron_list[1])) == 0:
			# 		notation = str(positions[0]), search_term, pm_change
			if len(positions) == 1:
				if len(intron_list[0]) ==0 and len(intron_list[1]) == 0:
					if mtype != "Insertion":
						notation = str(positions[0]),pm_pre,search_term, pm_change
					else:
						notation = str(positions[0]),"_",str(positions[0]+1),search_term, pm_change
				elif len(intron_list[0]) != 0 and not genomic:
					notation = str(positions[0]),"+",str(intron_list[0][1]),pm_pre,search_term, pm_change
				elif len(intron_list[1]) != 0 and not genomic:
					notation = str(positions[0]),str(intron_list[1][1]),pm_pre,search_term, pm_change
				else:
					print("uncaught issue in HGVS()")
		else:
			if len(positions) == 1:
				notation = str(positions[0]),pm_pre,search_term, pm_change
				notation2 = str(positions2[0]),pm_pre,search_term,pm_change
			elif len(positions) > 1:
				notation = str(min(positions)),"_",str(max(positions)),pm_pre,search_term,pm_change
				notation2 = str(min(positions2)),"_",str(max(positions2)),pm_pre,search_term,pm_change
			else:
				print("uncaught issue in genomic HGVS()")
	notation = ''.join(str(item) for item in notation)
	notation2 = ''.join(str(item) for item in notation2)
	hgvs += notation
	hgvs2 += notation2
	return hgvs, hgvs2






def get_length(mutation, mutation_type, positions, mutation_inp, xon, dna=''):
	"""
	Returns one int and two strings:
		len_mut: integer, length of mutated sequence
		point_change: string, the mutant nucleotide(s)
		pre_change: string, the wild type nucleotide(s)

	Determines length of mutated DNA, returns: length of mutation (len_mut), the mutated nucleotides (point_change), the wildtype nucleotides at the mutated loci (pre_change)
	If numbers are available from input (ranges), they are subtracted to find the exact length.
	If there is no range, but rather the inserted sequence (ex. 456insTTT), then the number of characters following the key word is used to determine length.
	If the mutation type is a Deletion/Insertion, a list will be returned for len_mut (item 0) [deleted, inserted, total] as [int, int, str]
	"""
	len_mut = 0
	point_change = ''
	pre_change = ''
	if "Deletion/Insertion at Nucleotide position" in mutation_inp or "Point mutation at Nucleotide position" in mutation_inp or "Insertion at Nucleotide position" in mutation_inp:
		return 0,'', ''
	if mutation_type == "Deletion/Insertion":
		if "del" in mutation and "ins" in mutation:
			len_dele = (max(positions)+1) - min(positions)
		i = 0
		dele = ''
		ins = ''
		while i<len(mutation):
			if mutation[i] == ("l" or "L") and "delins" not in mutation:
				mut = mutation[i+1:]
				for char in mut:
					if char in "ATGCatgc":
						dele += char.upper()
					if char == "i" or char == "I":
						break
			if mutation[i] == ("s" or "S"):
				mut = mutation[i+1:]
				for char in mut:
					if char in "ATGCatgc":
						ins += char.upper()
					if char == "d" or char == "D":
						break
			i+=1
		dele = ''.join(dele)
		ins = ''.join(ins)
		if len(dele)!=0:
			total = len(ins)-len(dele)
			statement = "Total = ", str(total)
			statement = ''.join(statement)
			len_mut = [len(dele), len(ins), statement]
		if len(dele)==0:
			total = len(ins)-len_dele
			statement = "Total = ", str(total)
			statement = ''.join(statement)
			len_mut = [len_dele, len(ins), statement]
		point_change = ''.join(ins)
		pre_change = ''.join(dele)
	if mutation_type == "Point mutation":
		i = 0
		while i<len(mutation):
			if mutation[i] == ">":
				j=1
				while i-j > 0:
					if mutation[i-j] in "ATGCatgc":
						pre_change = mutation[i-j]
						break
					elif mutation[i-j] in "0123456789":
						pre_change = dna[positions[0] + 243]
						print("here: ", pre_change)
						break
					j-=1
				mut = mutation[i+1:]
				point_change = ''
				for char in mut:
					if char != ' ' and char not in "0123456789":
						point_change += char.upper()
						len_mut += 1
				point_change = ''.join(point_change)
			if mutation[i].upper() == "O":# and mutation[i-1].upper() != "T":
				j=2
				while i-j > 0:
					if mutation[i-j] in "ATGCatgc":
						pre_change = mutation[i-j]
						break
					elif mutation[i-j] in "0123456789":
						pre_change = dna[positions[0] + 243]
						print("here: ", pre_change)
						break
					j+=1   
				mut = mutation[i+1:]
				point_change = ''
				for char in mut:
					if char in "ATGCatgc":
						point_change += char.upper()
						len_mut += 1
				point_change = ''.join(point_change)
				i = len(mutation)
			else:
				i += 1
	if mutation_type == "Deletion" or mutation_type == "Duplication" or mutation_type == "Insertion":
		if len(positions) > 1 and mutation_type != "Insertion":
			len_mut = (max(positions)+1) - min(positions)
			return len_mut, point_change, pre_change
		else:
			if not xon:
				try:
					if mutation_type == "Deletion":
						trunc = mutation.index('del')
					if mutation_type == "Duplication":
						trunc = mutation.index('dup')
					if mutation_type == "Insertion":
						trunc = mutation.index('ins')
					mut = mutation[trunc+3:]
					for char in mut:
						if char in "ATGCatgc":
							len_mut += 1
							point_change += char.upper()
					if len_mut == 0:
						len_mut = 1
				except:
					len_mut = 1
		point_change = ''.join(point_change)
	point_change = point_change.upper()
	pre_change = pre_change.upper()
	return len_mut, point_change, pre_change




def frame(length, mutation_type, nums):
	"""
	Returns boolean (whether the mutated sequence is in frame or out of frame):
		fs: boolean, whether frameshift based on length of mutation.

	Uses the length of the mutated sequence to assign True or False to frame shift.
	Performs the first test of exon skip amenable test: does it correct the reading frame (length mutation + length skipped exon % 3).
	"""
	if mutation_type == "Point mutation":
		fs = False
		return fs
	if mutation_type == "Deletion/Insertion":
		overall = abs(length[0] - length[1])
		if overall%3 == 0:
			fs = False
		else:
			fs = True
	elif length%3 == 0:
		fs = False
	elif length%3 != 0:
		fs = True
	return fs




def exons(positions, ex_bounds, ex_input, mut, part, override=False):
	"""
	Returns list and a boolean:
		result: list of integers, exons directly effected by mutation.
		partial: boolean, does the mutation effect part of the exon

	Finds and stores the exon positions of the mutation from either:
	(1) The user input if they entered the mutation in exon format.
	(2) Comparison between the nucleotide positions (positions variable) and the exon position list (ex_bounds).
	First, direct matches are found to exon boundaries, then ranges are used.
	If ranges are used, the list is eliminated if all positions are in the same exon.
	"""
	partial = False
	if ex_input and override == False:
		result = re.findall("\d+", mut)
		return result, part
	exs = []
	result = []
	count_partial = 0
	for item in positions:
		for index, pos in enumerate(ex_bounds):
			if item <= pos[2] and item >= pos[1]:
				ind = index + 1
				exs += [ind]
	for char in exs:
		if char != 0 and char not in result:
			result += [char]
	for item in positions:
		i=0
		if partial:
			return result, partial 
		if not partial:
			partial = True
			while i<len(ex_bounds):
				if item in ex_bounds[i]:
					partial = False
				i += 1
	return result, partial


	
	
def _scored_splice_changes(ref_frag, mut_frag, window, side):
	"""
	Returns a flat list with 7 items per splice site whose MaxEnt score changed:
		[ref fragment, ref score, mutated fragment, mutated score, side, change, percent change]

	Each window of the reference fragment is compared with the same window of the mutated fragment.
	"""
	ref_windows = [ref_frag[i:i + window] for i in range(len(ref_frag) - window + 1)]
	mut_windows = [mut_frag[i:i + window] for i in range(len(ref_frag) - window + 1)]
	ref_scores = maxent(ref_windows, side)
	mut_scores = maxent(mut_windows, side)
	changes = []
	for index, (ref_score, mut_score) in enumerate(zip(ref_scores, mut_scores)):
		ref_value = float(ref_score)
		mut_value = float(mut_score)
		change = mut_value - ref_value
		if change == 0 or (ref_value <= 3 and mut_value <= 3):
			continue
		if ref_value == 0:
			percent_html = "<c style='color:red'>N/A</c>"
		else:
			percent_html = "<c style='color:red'>%+.2f%% </c>" % ((change / abs(ref_value)) * 100)
		changes += [ref_windows[index], ref_score, mut_windows[index], mut_score, "<b> %s </b>" % side, "%+.2f" % change, percent_html]
	return changes




def splice_check(gen_pos, length_mutation, mut_genomic_dna, genomic_dna):
	"""
	Returns a list (len=7):
		affected: list of the significantly changed splice site consensus sequences.
			[0:wildtype fragment (str), 1:wildtype maxent score (float), 2:mutated fragment (str), 3:mutated score (float), 4:acceptor/donor (str), 5:change in score (str), 6:percent change (str)]

	Get fragments of genomic sequence based on cDNA mutations, send to maxent for scoring
	for 5' mutations, take 3 exonic and 6 intronic nucleotides, for 3' (double-check this)
	"""
	affected = []
	cryptic = []
	side = "Neither"
	if type(length_mutation)==list:
		affected += ["Splice predictions are not made for this mutation type"]
		return affected
	else:
		test_length = length_mutation

	if test_length > 8:
			affected += ["Splice predictions are not made for this mutation type"]
			return affected
	else:
		donor_mfrag = mut_genomic_dna[min(gen_pos)-8:min(gen_pos)+9]
		acceptor_mfrag = mut_genomic_dna[min(gen_pos)-22:min(gen_pos)+23]
		donor_frag = genomic_dna[min(gen_pos)-8:min(gen_pos)+9]
		acceptor_frag = genomic_dna[min(gen_pos)-22:min(gen_pos)+23]
		affected += _scored_splice_changes(donor_frag, donor_mfrag, 9, 'Donor')
		affected += _scored_splice_changes(acceptor_frag, acceptor_mfrag, 23, 'Acceptor')
	if len(affected)==0:
		affected += ["False"]
	return affected




def cdna2gen(num_list, exon_positions, genomic_positions1, genomic_positions2, genomic_positions3, intron_list):
	"""
	Returns a list:
		gen_positions: list of ints, genomic positions corresponding to those in the num_list (cDNA positions).
	
	The length of the list will be the same as that of num_list.
	"""
	pos_gen1 = []
	pos_gen2 = []
	pos_gen3 = []
	for num in num_list:
		for line in exon_positions:
			if num >= line[1] and num <= line[2]:
				exon = line[0]
				difference_3 = num - (line[1])
				gen3 = genomic_positions1[exon][1]
				gen_position = gen3 + difference_3
				if len(intron_list[0]) != 0:
					if intron_list[0][0] == num and intron_list[0][1] != '?':
						gen_position = gen_position + intron_list[0][1] #+1 #+1 added 11/20/2017
				if len(intron_list[1]) != 0:
					if intron_list[1][0] == num and intron_list[1][1] != '?':
						gen_position = gen_position + intron_list[1][1] #+1 #+1 added 11/201/2017
				pos_gen1 += [gen_position]
	for num in num_list:
		for line in exon_positions:
			if num >= line[1] and num <= line[2]:
				exon = line[0]
				difference_3 = (line[2]) - num +1
				gen3 = genomic_positions2[exon][2]
				gen_position = gen3 + difference_3
				if len(intron_list[0]) != 0:
					if intron_list[0][0] == num and intron_list[0][1] != '?':
						gen_position = gen_position - intron_list[0][1] #-1 #-1 added 11/20/2017
				if len(intron_list[1]) != 0:
					if intron_list[1][0] == num and intron_list[1][1] != '?':
						gen_position = gen_position - intron_list[1][1] #-1 #-1 added 11/20/2017
				pos_gen2 += [gen_position]
	for num in num_list:
		for line in exon_positions:
			if num >= line[1] and num <= line[2]:
				exon = line[0]
				difference_3 = (line[2]) - num +1
				gen3 = genomic_positions3[exon][2]
				gen_position = gen3 + difference_3
				if len(intron_list[0]) != 0:
					if intron_list[0][0] == num and intron_list[0][1] != '?':
						gen_position = gen_position - intron_list[0][1] #-1 #-1 added 11/20/2017
				if len(intron_list[1]) != 0:
					if intron_list[1][0] == num and intron_list[1][1] != '?':
						gen_position = gen_position - intron_list[1][1] #-1 #-1 added 11/20/2017
				pos_gen3 += [gen_position]
	return pos_gen1, pos_gen2, pos_gen3  


def gen_point(genomic_position, pm, intron_only, length_mutation, NSFP):
	"""
	Returns a list and an int:
		result: list of strings (len=9), all scoring algorithm results.
			[0:genomic positions of assessed mutation, 1:sift, 2:polyphen, 3:lrt, 4:mutationtaster, 5:mutationaccessor, 6:fathmm, 7:provean, 8:svm]
				Each list item (except [0]): string of votes, followed by description of vote categories.
		pathogenic_prediction: integer, total number of scoring algorithms who predicted a significantly negative impact.

	Uses the genomic positions of the mutation, and the change at that location (single changes assessed) to search the latest NSFP database.
	"""
	hit = []
	result = []
	empty = ["0","Not missense","Not missense","Not missense","Not missense","Not missense","Not missense","Not missense","Not missense"], 0
	if type(length_mutation) != list:
		if intron_only or length_mutation > 1:
			return empty
	gen_position = genomic_position[0]
	for index, line in enumerate(NSFP):
		if int(line[1]) == int(gen_position) and line[3] == pm:
			hit = NSFP[index]
	if len(hit) == 0:
		return empty
	else:
		result = [str(gen_position)]
		pathogenic_prediction = 0
		ds = 0
		ts = 0
		for char in hit[4]:
			if char == 'D':
				ds += 1
			if char == 'T':
				ts += 1
		if ds >= ts and ds+ts!=0:
			pathogenic_prediction += 1
		sift = "<b><c style='color:red'>",str(ds),"</c>/<c style='color:green'>",str(ts),'</c></b> (Damaging/Tolerated)'
		sift = ''.join(sift)
		result += [sift]
		dp = 0
		pp = 0
		tp = 0
		for char in hit[5]:
			if char == 'D':
				dp += 1
			if char == 'P':
				pp += 1
			if char == 'B':
				tp += 1
		if dp + pp >= tp and dp+pp+tp!=0:
			pathogenic_prediction += 1
		polyphen = "<b><c style='color:red'>",str(dp),"</c>/<c style='color:orange'>",str(pp),"</c>/<c style='color:green'>",str(tp), '</c></b> (Probably damaging/Possibly damaging/Benign)'
		polyphen= ''.join(polyphen)
		result += [polyphen]
		dl = 0
		pl = 0
		tl = 0
		for char in hit[6]:
			if char == 'D':
				dl += 1
			if char == 'U':
				pl += 1
			if char == 'N':
				tl += 1
		if dl >= pl + tl and dl+pl+tl != 0:
			pathogenic_prediction += 1
		lrt = "<b><c style='color:red'>",str(dl),'</c>/',str(pl),"/<c style='color:green'>",str(tl), '</c></b> (Deleterious/Unknown/Neutral)'
		lrt= ''.join(lrt)
		result += [lrt]
		ddmt = 0
		dmt = 0
		pmt = 0
		tmt = 0
		for char in hit[7]:
			if char == 'A':
				ddmt += 1
			if char == 'D':
				dmt += 1
			if char == 'N':
				tmt += 1
			if char == 'P':
				pmt += 1
		if (ddmt + dmt)>=(tmt+pmt) and (ddmt+dmt+tmt+pmt)!=0:
			pathogenic_prediction += 1
		mt = "<b><c style='color:red'>",str(ddmt),'/',str(dmt),"</c>/<c style='color:green'>",str(tmt),'/',str(pmt),'</c></b> (Disease causing automatic/Disease causing/Polymorphism/Polymorphism automatic)'
		mt= ''.join(mt)
		result += [mt]
		ddma = 0
		dma = 0
		pma = 0
		tma = 0
		for char in hit[8]:
			if char == 'H':
				ddma += 1
			if char == 'M':
				dma += 1
			if char == 'L':
				pma += 1
			if char == 'N':
				tma += 1
		if (ddma+dma)>(pma+tma) and (ddma+dma+pma+tma)!=0:
			pathogenic_prediction += 1
		ma = "<b><c style='color:red'>",str(ddma),"</c>/<c style='color:orange'>",str(dma),"</c>/<c style='color:orange'>",str(pma),"</c>/<c style='color:green'>",str(tma),'</c></b> (High impact/Medium/Low/Neutral)'
		ma= ''.join(ma)
		result += [ma]
		df = 0
		tf = 0
		for char in hit[9]:
			if char == 'D':
				df += 1
			if char == 'T':
				tf += 1
		if df>tf and df+df != 0:
			pathogenic_prediction += 1
		fat = "<b><c style='color:red'>",str(df),"</c>/<c style='color:green'>",str(tf),'</c></b> (Damaging/Tolerated)'
		fat = ''.join(fat)
		result += [fat]
		dpr = 0
		tpr = 0
		for char in hit[10]:
			if char == 'D':
				dpr += 1
			if char == 'N':
				tpr += 1
		if dpr>tpr and dpr+tpr!=0:
			pathogenic_prediction += 1
		pro = "<b><c style='color:red'>",str(dpr),"</c>/<c style='color:green'>",str(tpr),'</c></b> (Damaging/Neutral)'
		pro = ''.join(pro)
		result += [pro]
		dsvm = 0
		tsvm = 0
		for char in hit[11]:
			if char == 'D':
				dsvm += 1
			if char == 'T':
				tsvm += 1
		if dsvm>tsvm and dsvm+tsvm!=0:
			pathogenic_prediction += 1
		svm = "<b><c style='color:red'>",str(dsvm),"</c>/<c style='color:green'>",str(tsvm),'</c></b> (Damaging/Tolerated)'
		svm = ''.join(svm)
		result += [svm]
		return result, pathogenic_prediction


def maxent(sequence, side):
	"""
	Returns a single string:
		nums: string, maxent scores as line-separated strings (ex. "3.145\n5.678\n1.456")

	Sequences can be sent in as a list, nums will be sent as line-separated scores.
	Uses a Perl script subprocess. The script is directly from the authors/publishers of the Maxent algorithm.
	"""
	if side == "Neither":
		return None
	script = "score3.pl" if side == "Acceptor" else "score5.pl"
	project_dir = os.path.dirname(interpreter_dir)
	# A file per call: concurrent requests must not read each other's sequences.
	with tempfile.NamedTemporaryFile("w", suffix=".txt") as sequences:
		sequences.write("\n".join(sequence) + "\n")
		sequences.flush()
		# The scoring scripts load their models relative to the project directory.
		completed = subprocess.run(
			["/usr/bin/perl", os.path.join("interpreter", script), sequences.name],
			cwd=project_dir,
			stdout=subprocess.PIPE,
			universal_newlines=True,
		)
	return [line.split()[-1] for line in completed.stdout.splitlines() if line.strip()]




def alter_cDNA(ref, positions, gen_pos, length, typ, pm_change, genomic_dna, intron_only):
	"""
	Returns two strings:
		seq: string, cDNA sequence.
		gen_seq: string, genomic sequence.

	Takes the cDNA reference sequence, and alters the sequence according to the position, length and type specified from the input and interpreted in earlier steps.
	The altered sequence is returned.
	"""
	start = min(positions) + 243
	start_gen = min(gen_pos)
	end = max(positions) + 243
	end_gen = max(gen_pos)
	if typ == 'Deletion':
		seq = ref[0:start] +  ref[(start+length):]
		seq = ''.join(seq)
		gen_seq = genomic_dna[0:start_gen] + genomic_dna[(end_gen + 1):]
		gen_seq = ''.join(gen_seq)
	if typ == 'Duplication':
		seq = ref[0:start] + ref[start:(start+length)] + ref[start:]
		seq = ''.join(seq)
		gen_seq = genomic_dna[0:start_gen] + genomic_dna[start_gen:end_gen+1] + genomic_dna[start_gen:]
		gen_seq = ''.join(gen_seq)
	if typ == 'Point mutation':
		seq = ref[0:start] + pm_change + ref[(start+length):]
		gen_seq = genomic_dna[0:start_gen] + pm_change + genomic_dna[(start_gen+1):]
		seq = ''.join(seq)
		gen_seq = ''.join(gen_seq)
	if typ == 'Insertion':
		seq = ref[0:start+1] + pm_change + ref[start+1:]
		gen_seq = genomic_dna[0:start_gen+1] + pm_change + genomic_dna[start_gen+1:]
		seq = ''.join(seq)
		gen_seq = ''.join(gen_seq)
	if typ == 'Deletion/Insertion':
		ins = pm_change
		seq = ref[0:start] + ins + ref[start + length[0]:]
		gen_seq = ref[0:start_gen] + ins + ref[start_gen + length[0]:]
		seq = ''.join(seq)
		gen_seq = ''.join(gen_seq)
	if intron_only:
		seq = ref
	return seq, gen_seq




def translate(sequence):
	"""
	Returns a single string:
		aa: string, amino acid sequence.

	The sequence will end with "*STOP*" -- this means that the stop index will be the first '*'
		The only exception to this is in frame duplications, or rare mutations near the end of the sequence which make the reading frame extend.
	Translates nucleotide sequence to corresponding amino acids.
	"""
	aa = ''
	i = 0
	if len(sequence) == 0:
		return aa
	while i<len(sequence)-3:
		codon = sequence[i:i+3]
		if codon[0] == "T":
			if codon[1] == "T":
				if codon[2] == "T" or codon[2] == "C":
					aa += "F"
				if codon[2] == "A" or codon[2] == "G":
					aa += "L"
			if codon[1] == "C":
				aa += "S"
			if codon[1] == "A":
				if codon[2] == "T" or codon[2] == "C":
					aa += "Y"
				else:
					aa += "*STOP*"
					i = len(sequence)
			if codon[1] == "G":
				if codon[2] == "T" or codon[2] == "C":
					aa += "C"
				if codon[2] == "G":
					aa += "W"
				if codon[2] == "A":
					aa += "*STOP*"
					i = len(sequence)
		if codon[0] == "C":
			if codon[1] == "T":
				aa += "L"
			if codon[1] == "C":
				aa += "P"
			if codon[1] == "A":
				if codon[2] == "A" or codon[2] == "G":
					aa += "Q"
				if codon[2] == "T" or codon[2] == "C":
					aa += "H"
			if codon[1] == "G":
				aa += "R"
		if codon[0] == "A":
			if codon[1] == "T":
				if codon[2] == "T" or codon[2] == "C" or codon[2] == "A":
					aa += "I"
				if codon[2] == "G":
					aa += "M"
			if codon[1] == "C":
				aa += "T"
			if codon[1] == "A":
				if codon[2] == "A" or codon[2] == "G":
					aa += "K"
				if codon[2] == "T" or codon[2] == "C":
					aa += "N"
			if codon[1] == "G":
				if codon[2] == "T" or codon[2] == "C":
					aa += "S"
				if codon[2] == "A" or codon[2] == "G":
					aa += "R"
		if codon[0] == "G":
			if codon[1] == "T":
				aa += "V"
			if codon[1] == "C":
				aa += "A"
			if codon[1] == "A":
				if codon[2] == "T" or codon[2] == "C":
					aa += "D"
				if codon[2] == "A" or codon[2] == "G":
					aa += "E"
			if codon[1] == "G":
				aa += "G"
		i += 3
	aa = ''.join(aa)
	return aa




def easy_align(ref, mut, mutype, frame_shift, single=False):
	"""
	Returns a list (len=variable), and two strings:
		changes: list of lists:
			each item (len=2): [str:new symbol, int:index]
		alignment: string, the aligned sequences with '-' indicating a misalignment and '*' indicating the first stop
		ptc: the proper notation for a premature stop codon (SymNum*)

	Directly aligns two sequences (ref and mut) position by position.
	Any discrepancies are stored in changes[].
	The sequence disagreements are returned (changes[]), as well as a sequence with only the agreeing members, unequal positions are marked with '-'.
	The alignment is terminated by the first encountered stop codon (represented by '*').
	"""
	changes = []
	ptc = ''
	lst = ['A','Ala','C','Cys','D','Asp','E','Glu','F','Phe','G','Gly','H','His','I','Ile','K','Lys','L','Leu','M','Met','N','Asn','P','Pro','Q','Gln','R','Arg','S','Ser','T','Thr','V','Val','W','Trp','Y','Tyr','-','-']
	alignment = ''
	i = 0
	lengths = [len(ref), len(mut)]
	if (mutype == "Duplication" or mutype == "Insertion") and not frame_shift:
		return changes, alignment, ptc
	while i < max(lengths):
		if i < len(ref):
			refsym = ref[i]
		if i >= len(ref):
			refsym = '-'
		if i < len(mut):
			mutsym = mut[i]
		if i >= len(mut):
			mutsym = '-'
		if mutsym == "*" and refsym != "*" and len(ref) > len(mut):
			changes += ['STOP', i+1]
			alignment += '*'
			alignment = ''.join(alignment)
			index_minus1 = lst.index(refsym)
			refsym = lst[index_minus1+1]
			ptc = refsym, str(i+1), "*"
			ptc = ''.join(ptc)
			return changes, alignment, ptc
		if refsym == "*" and mutsym != "*" and len(ref) < len(mut): #switched conditional to correct logic
			alignment += 'ext'
			alignment = ''.join(alignment)
			index = len(mut) - 3685
			changes += ['STOP', index]
			start_index = re.findall("\d+", changes[0])
			if len(start_index) == 0:
				return changes, alignment, ptc
			index_minus1 = lst.index(changes[0][0])
			start_aa1 = lst[index_minus1 + 1]
			index_minus1 = lst.index(changes[0][len(changes[0])-1])
			start_aa2 = lst[index_minus1 + 1]
			ext = "p.(",start_aa1, start_index[0], start_aa2, "ext*", str(index), ")"
			ext = ''.join(ext)
			return changes, alignment, ext
		if mutsym != refsym and i < 3685:
			change = refsym, str(i+1), mutsym
			change = ''.join(change)
			changes += [change]
			alignment+= "-"
			if single and mutsym != '-':
				index_minus1 = lst.index(refsym)
				refsym = lst[index_minus1+1]
				index_minus1 = lst.index(mutsym)
				mutsym = lst[index_minus1+1]
				ptc = refsym, str(i+1), mutsym
				ptc = ''.join(ptc)
				return changes, alignment, ptc
		if mutsym == refsym:
			alignment += mutsym
		i+=1
	if changes == []:
		changes = ['STOP', 3686]
	alignment = ''.join(alignment)
	return changes, alignment, ptc




def _exon_span(exon_positions, exon):
	"""Returns (first, last) c. positions of a 1-based exon number."""
	return exon_positions[exon - 1][1], exon_positions[exon - 1][2]


def _deletion_boundary_change(refcdna, aa_ref, start, end):
	"""
	Returns a string describing the protein change at the junction left by removing c.start..c.end.

	Translates the joined transcript and compares it with the reference, so the answer does not
	depend on the phase of the junction. The removed length must be a multiple of 3.
	"""
	cds = refcdna[244:]
	aa_skip = translate(cds[:start - 1] + cds[end:])
	removed_residues = (end - start + 1) // 3
	i = 0
	while i < len(aa_skip) and i < len(aa_ref) and aa_skip[i] == aa_ref[i]:
		i += 1
	if i >= len(aa_skip) or i >= len(aa_ref):
		return 'No amino acid change predicted'
	if aa_skip[i] == '*' and aa_ref[i] != '*':
		if i + removed_residues < len(aa_ref) and aa_ref[i + removed_residues] == '*':
			return 'No amino acid change predicted'
		return "<c style='color:red'><b>STOP CODON CREATED</b></c>"
	if i + removed_residues < len(aa_ref) and aa_skip[i] == aa_ref[i + removed_residues]:
		return 'No amino acid change predicted'
	return "%s%d%s" % (aa_ref[i], i + 1, aa_skip[i])


def _duplication_skip_outcome(refcdna, dup_start, dup_end, left_span=None, right_span=None):
	"""
	Returns a string describing a transcript carrying a tandem duplication after skipping flanking exons.

	The skipped exons lie outside the duplicated segment, so one copy of each is removed
	and both copies of the duplicated segment stay in the transcript.
	left_span and right_span are (first, last) c. positions of the exon skipped on each side.
	"""
	cds = refcdna[244:]
	upstream = cds[:dup_start - 1]
	duplicated = cds[dup_start - 1:dup_end]
	downstream = cds[dup_end:]
	removed = 0
	if left_span:
		upstream = upstream[:left_span[0] - 1] + upstream[left_span[1]:]
		removed += left_span[1] - left_span[0] + 1
	if right_span:
		downstream = downstream[:right_span[0] - dup_end - 1] + downstream[right_span[1] - dup_end:]
		removed += right_span[1] - right_span[0] + 1
	coding_length = CODING_LENGTH + len(duplicated) - removed
	residues_before_stop = translate(upstream + duplicated + duplicated + downstream).find('*')
	if residues_before_stop < coding_length // 3 - 1:
		return "<c style='color:red'><b>STOP CODON CREATED</b></c>"
	return 'Reading frame restored; duplicated exons retained'


def possible_skips(ex_ints, length, refcdna, frame_shift, exon_positions, mutype, num_list, aa_ref):
	"""
	Returns a list (len=variable) of strings:
		skips: list, each item is a single string containining possible skip or skip combination and the change at the boundary if the skip is performed.

	Tests whether:
	(1) The reading frame is corrected.
	(2) Changes (including nonsense) created at the border.
	by skipping either:
	(1) The exon bordering the left of the mutation.
	(2) The exon bordering the right of the mutation.
	(3) Both the exon bordering the rigth and left of the mutation.
	(4) Two exons to the left, or two exons to the right, of a deletion.

	Exons 1 and 79 are never offered: the first and last exons of a transcript cannot be skipped.
	"""
	if length < 32:
		return [""]
	if not frame_shift:
		return ["""There is no frame shift predicted, thus exon skipping to correct the reading frame is not predicted to have a therapeutic benefit."""]
	if len(ex_ints) == 0:
		return []
	if 1 in ex_ints:
		return [FIRST_EXON_SKIP_NOTE]
	if 79 in ex_ints:
		return [LAST_EXON_SKIP_NOTE]

	first_exon = 2
	last_exon = 78
	left = min(ex_ints) - 1
	left2 = min(ex_ints) - 2
	right = max(ex_ints) + 1
	right2 = max(ex_ints) + 2
	mutation_start = min(num_list)
	mutation_end = max(num_list)

	def size(exon):
		span = _exon_span(exon_positions, exon)
		return span[1] - span[0] + 1

	def entry(label, detail):
		return "<c style='color:green'><b>%s</b></c><br> (%s)" % (label, detail)

	skips = []
	if mutype == "Deletion":
		has_left = left >= first_exon
		has_left2 = left2 >= first_exon
		has_right = right <= last_exon
		has_right2 = right2 <= last_exon
		candidates = []
		if has_left:
			candidates.append(("Exon %d" % left, left, None))
		if has_right:
			candidates.append(("Exon %d" % right, None, right))
		if has_left and has_right:
			candidates.append(("Exons %d and %d" % (left, right), left, right))
		if has_left2:
			candidates.append(("Exon %d and %d" % (left2, left), left2, None))
		if has_right2:
			candidates.append(("Exon %d and %d" % (right, right2), None, right2))
		for label, left_limit, right_limit in candidates:
			start = _exon_span(exon_positions, left_limit)[0] if left_limit else mutation_start
			end = _exon_span(exon_positions, right_limit)[1] if right_limit else mutation_end
			if (end - start + 1) % 3 == 0:
				change = _deletion_boundary_change(refcdna, aa_ref, start, end)
				skips += [entry(label, "Change at boundary: %s" % change)]
	if mutype == "Duplication":
		if len(ex_ints) == 1:
			skips += ["<c style='color:green'><b>Exon %s</b></c> (Only tested <i>in vitro</i>)\n" % ex_ints[0]]
		left_span = _exon_span(exon_positions, left) if left >= first_exon else None
		right_span = _exon_span(exon_positions, right) if right <= last_exon else None
		if left_span and (length - size(left)) % 3 == 0:
			skips += [entry("Exon %d" % left, _duplication_skip_outcome(refcdna, mutation_start, mutation_end, left_span=left_span))]
		if right_span and (length - size(right)) % 3 == 0:
			skips += [entry("Exon %d" % right, _duplication_skip_outcome(refcdna, mutation_start, mutation_end, right_span=right_span))]
		if left_span and right_span and (length - size(left) - size(right)) % 3 == 0:
			skips += [entry("Exons %d and %d" % (left, right), _duplication_skip_outcome(refcdna, mutation_start, mutation_end, left_span, right_span))]
	if max(ex_ints) < 6:
		skips += ["""An internal ribosome entry site has been described downstream of this variant (<a target="_blank" href="http://www.ncbi.nlm.nih.gov/pmc/articles/PMC2663021/">PubMed</a>)."""]
	return skips




def ese_find(cdna, refcdna, ese_list, ess_list, gen_pos, genomic_dna, length_mutation, mut_genomic_dna):
	"""
	Returns a list: rese, ress, esef, ese_types, ess_types
		rese: boolean
		ress: boolean
		esef: boolean
		ese_types: list, ex. ["IgM_BRCA1", str(mx), perc]
		ess_types: list, EMPTY at this point.

	Checks for ESEs via two methods:
	(1) RESCUE-ESE:
		The mutated sequence (along with 5 positions flanking on either side since most consensus sequences are 6 bp long) is checked against the RESCUE-ESE list before and after mutation simulation.
		If there is an ESE before mutation, but not afterwards, the RESCUE-ESE is considered broken.
	(2) ESEFinder:
		The mutated sequence +/- 5 bp goes through scoring via 5 different matrices provided by ESEFinder.
		If there is an ESE above threshold (determined by ESEFinder) before mutation, which drops below threshold after mutation, it is considered broken.
	A boolean variable corresponding to T-Broken, F-Uneffected is returned for: RESCUE-ESE and ESEFinder repectively.
	ESEFinder variable is a list including the boolean results, as well as the specific type of consensus sequence effected.
	"""
	mut_min = min(gen_pos) - 5
	mut_max = max(gen_pos) + 5
	ref_seg = genomic_dna[mut_min:mut_max]
	ress = False
	rese = False
	esef = False
	ese_types = []
	ess_types = []
	if type(length_mutation) == list:
		length_mutation = max([x for x in length_mutation if type(x)==int])
	if length_mutation > 30:
		return rese, ress, esef, ese_types, ess_types
	mut_seg = mut_genomic_dna[mut_min:mut_max]
	count_ref = 0
	count_mut = 0
	for item in ese_list:
		if item in ref_seg:
			ind = ese_list.index(item)
			if ese_list[ind] not in mut_seg:
				rese = True
		count_ref +=1
	for item in ess_list:
		if item in mut_seg:
			ind = ess_list.index(item)
			if ess_list[ind] not in ref_seg and item != '':
				ress = True

	matrices = [
		(sf2_asf, 1.956, "SF2/ASF"),
		(igm_brca1, 1.867, "IgM_BRCA1"),
		(sc35, 2.383, "SC35"),
		(srp40, 2.670, "SRp40"),
		(srp55, 2.676, "SRp55"),
	]
	for matrix, threshold, name in matrices:
		motif_change = _largest_motif_change(matrix(ref_seg), matrix(mut_seg), threshold, name)
		if motif_change:
			esef = True
			ese_types += [motif_change]
	return rese, ress, esef, ese_types, ess_types




def _largest_motif_change(ref, mut, threshold, name):
	"""
	Returns [name, score change, percent change as HTML] for the largest change in a motif's
	score that crosses the threshold, or None if no such change exists.

	ref and mut are flat [fragment, score, fragment, score, ...] lists from a scoring matrix.
	"""
	changes = []
	i = 1
	while i < len(ref) and i < len(mut):
		if ref[i] != mut[i] and (ref[i] >= threshold or mut[i] >= threshold):
			changes += [(mut[i] - ref[i], ref[i])]
		i += 2
	if len(changes) == 0:
		return None
	change, ref_score = max(changes, key=lambda item: (abs(item[0]), item[0]))
	color = 'green' if change > 0 else 'red'
	if ref_score == 0:
		percent_text = 'N/A'
	else:
		percent_text = "%+.2f%%" % ((change / ref_score) * 100)
	change_text = "+%s" % change if change > 0 else str(change)
	return [name, change_text, "<c style='color:%s'>%s</c>" % (color, percent_text)]




def sf2_asf(frag):
	"""
	Returns a list of lists:
		positives: list of lists [test, score]
			test: string, DNA fragment
			score: float, matrix score

	ESEFinder positional scoring matrix.
	"""
	i = 0
	positives = []
	while i < len(frag) - 6:
		test = frag[i:i+7]
		score = 0
		scores = [[-1.14, 1.37, -0.21, -1.58], [0.62, -1.1, 0.17, -0.5],[-1.58,0.73,0.48, -1.58],[1.32,0.33,-1.58,-1.13],[-1.58,0.94,0.33,-1.58],[-1.58,-1.58,0.99,-1.13],[0.62,-1.58,-0.11,0.27]]
		position = 0
		while position < 7:
			if test[position] == "A":
				score += scores[position][0]
			if test[position] == "C":
				score += scores[position][1]
			if test[position] == "G":
				score += scores[position][2]
			if test[position] == "T":
				score += scores[position][3]
			position += 1
		positives += [test, score]
		i += 1
	return positives



def igm_brca1(frag):
	"""
	Returns a list of lists:
		positives: list of lists [test, score]
			test: string, DNA fragment
			score: float, matrix score

	ESEFinder positional scoring matrix.
	"""
	i = 0
	positives = []
	while i < len(frag) - 6:
		test = frag[i:i+7]
		score = 0
		scores = [[-1.58,1.55,-1.35,-1.55],[0.15,-0.53,0.44, -0.28],[-0.97,0.79,0.41,-1.28],[0.74,0.33,-0.98,-0.92],[-1.19,0.72,0.51,-1.09],[-0.75,-0.62,1.03,-0.52],[0.43,-0.99,0.00,0.20]]
		position = 0
		while position < 7:
			if test[position] == "A":
				score += scores[position][0]
			if test[position] == "C":
				score += scores[position][1]
			if test[position] == "G":
				score += scores[position][2]
			if test[position] == "T":
				score += scores[position][3]
			position += 1
		positives += [test, score]
		i+=1
	return positives




def sc35(frag):
	"""
	Returns a list of lists:
		positives: list of lists [test, score]
			test: string, DNA fragment
			score: float, matrix score

	ESEFinder positional scoring matrix.
	"""
	i = 0
	positives = []
	while i < len(frag) - 7:
		test = frag[i:i+8]
		score = 0
		scores = [[-0.88,-1.16,0.87,-1.18],[0.09,-1.58,0.45,-0.2],[-0.06,0.95,-1.36,0.38],[-1.58,1.11,-1.58,0.88],[0.09,0.56,-0.33,-0.2],[-0.41,0.86,-0.05,-0.86],[-0.06,0.32,-1.36,0.96],[0.23,-1.58,0.68,-1.58]]
		position = 0
		while position < 7:
			if test[position] == "A":
				score += scores[position][0]
			if test[position] == "C":
				score += scores[position][1]
			if test[position] == "G":
				score += scores[position][2]
			if test[position] == "T":
				score += scores[position][3]
			position += 1
		positives += [test, score]
		i+=1
	return positives



def srp40(frag):
	"""
	Returns a list of lists:
		positives: list of lists [test, score]
			test: string, DNA fragment
			score: float, matrix score

	ESEFinder positional scoring matrix.
	"""
	i = 0
	positives = []
	while i < len(frag) - 6:
		test = frag[i:i+7]
		score = 0
		scores = [[-0.13,0.56,-1.58,0.92],[-1.58,0.68,-0.14,0.37],[1.28,-1.12,-1.33,0.23],[-0.33,1.24,-0.48,-1.14],[0.97,-0.77,-1.58,0.72],[-0.13,0.13,0.44,-1.58],[-1.58,-0.05,0.8,-1.58]]
		position = 0
		while position < 7:
			if test[position] == "A":
				score += scores[position][0]
			if test[position] == "C":
				score += scores[position][1]
			if test[position] == "G":
				score += scores[position][2]
			if test[position] == "T":
				score += scores[position][3]
			position += 1
		positives += [test, score]
		i+=1
	return positives




def srp55(frag):
	"""
	Returns a list of lists:
		positives: list of lists [test, score]
			test: string, DNA fragment
			score: float, matrix score

	ESEFinder positional scoring matrix.
	"""
	i = 0
	positives = []
	while i < len(frag) - 5:
		test = frag[i:i+6]
		score = 0
		scores = [[-0.66,0.39,-1.58,1.22],[0.11,-1.58,0.72,-1.58],[-0.66,1.48,-1.58,-0.07],[0.11,-1.58,0.72,-1.58],[-1.58,-1.58,0.21,1.02],[0.61,0.98,-0.79,-1.58]]
		position = 0
		while position < 6:
			if test[position] == "A":
				score += scores[position][0]
			if test[position] == "C":
				score += scores[position][1]
			if test[position] == "G":
				score += scores[position][2]
			if test[position] == "T":
				score += scores[position][3]
			position += 1
		positives += [test, score]
		i+=1
	return positives




def aa_longform(aa, mutype, frame_shift, num_list, length_mutation, aa_ref):
	"""
	Returns a list (len=variable):
		aa_lchange: list of strings, changes ready to be printed individually (each item is a formatted string).

	Converts old notation (single-letter amino acid) to new notation (three-letter amino acid).
	Adds detail to nonsense mutations (the different accepted notations; Ter and *)
	Creates HGVS for amino acid deletions (i.e in-frame deletions)
	"""
	lst = ['A','Ala','C','Cys','D','Asp','E','Glu','F','Phe','G','Gly','H','His','I','Ile','K','Lys','L','Leu','M','Met','N','Asn','P','Pro','Q','Gln','R','Arg','S','Ser','T','Thr','V','Val','W','Trp','Y','Tyr','*','*']																							 
	if mutype == "Deletion" and not frame_shift:
		first_position = floor(floor(min(num_list)/3))
		if min(num_list)%3==2:
			first_position += 1
		last_position = first_position + floor(length_mutation/3)
		stop_position = aa_ref.index('*')
		first_position = min(first_position, stop_position)
		last_position = min(last_position, stop_position)
		first_aa = aa_ref[first_position]
		last_aa = aa_ref[last_position]
		first_aa_index = lst.index(first_aa)
		last_aa_index = lst.index(last_aa)
		first_aa_long = lst[first_aa_index + 1]
		last_aa_long = lst[last_aa_index + 1]
		if length_mutation > 3:
			temp = "p.(",first_aa_long,str(first_position),"_",last_aa_long,str(last_position),"del)"
		if length_mutation <= 3:
			temp = "p.(",first_aa_long,str(first_position),"del)"
		temp = ''.join(temp)
		return temp
	if len(aa) == 0:
		return ["Insertion/Duplication without frameshift"]
	if len(aa) == 1 and re.findall("\d+", aa[0]) == []:
		temp_ind = lst.index(aa[0])
		aa_lchange = lst[temp_ind+1]
		return aa_lchange
	if aa[0] == 'STOP':
		if int(aa[1])!= 3686:
			aa1 = aa_ref[int(aa[1])-1]
			temp_ind = lst.index(aa1)
			aa1 = lst[temp_ind+1]
			location = aa[1]
			temp = "<b>p.(",aa1, str(location), "*)</b><br>\nAlso known as p.(", aa1, str(location), "Ter) (", "<i>*Note that the p.", aa1, str(location),"X terminology is outdated*</i>)"
			temp =''.join(temp)
			return temp
		if int(aa[1]) == 3686:
			silent = "(=)"
			return silent
	nums = []
	sym_list = []
	for item in aa:
		if item != "STOP" and type(item)!= int and '-' not in item:
			num = re.findall("\d+", item)
			for char in num:
				nums += [char]
			ind1 = lst.index(item[0])
			ind2 = lst.index(item[len(item)-1])
			sym_list += [lst[ind1+1]]
			sym_list += [lst[ind2+1]]
	aa_lchange = []
	i = 0
	n = 0
	while i<len(sym_list)-1 and n<len(num_list):
		temp = sym_list[i],nums[n],sym_list[i+1]
		temp = ''.join(temp)
		aa_lchange += [temp]
		i+=2
		n+=1
	return aa_lchange




def drna(dna):
	"""
	Returns a single string:
		rna: string, a sequence with RNA symbols.
			If the sequence length is 3 and matches a stop codon, the codon, along with its name will be returned as a single string.
	
	Whenever a T is found in the input string (DNA), a U is added to the new sequence (RNA).
	"""
	rna = ''
	for char in dna:
		if char == "T":
			rna += 'U'
		else:
			rna += char
	if rna == 'UAG':
		rna = rna, ', Amber'
	if rna == 'UAA':
		rna = rna, ', Ochre'
	if rna == 'UGA':
		rna = rna, ', Opal/Umber'
	rna = ''.join(rna)
	return rna




def domain(num_list, domains):
	"""
	Returns a list (len=variable) of strings:
		dmns: list of strings, each domain directly effected by the mutation.

	First checks the domain positions against the amino acid positions taken by (cDNA position/3).
	Then the list of domains is built and check for redundancy (each domain should be shown once, followed by the subdomains within).
	"""
	temp_indexes = []
	temp_domains = []
	check_repeat = []
	indexes = []
	first_aa = min(num_list)/3
	last_aa = max(num_list)/3
	for i in range(2, len(domains), 6):
		if domains[i] <= last_aa and domains[i+1] >= first_aa:
			temp_indexes += [i]
	if len(temp_indexes) == 0:
		return ''
	i = 0
	while i<len(temp_indexes):
		if temp_indexes[i] not in indexes:
			indexes += [temp_indexes[i]]
		i+=1
	first_domain_index = min(indexes)
	last_domain_index = max(indexes)
	if last_domain_index != first_domain_index and last_domain_index-first_domain_index>6:
		number_of_domains = (last_domain_index-first_domain_index)/6
		indexes = [first_domain_index]
		i = 0
		counter = first_domain_index
		while i<number_of_domains:
			counter += 6
			indexes += [counter]
			i+=1
	for item in indexes:
		check_repeat = domains[item-2], domains[item-1]
		temp_domains += [check_repeat]
	i = 0
	temp = ''
	while i<len(temp_domains):
		tracker = 0
		if temp_domains[i][1] == '':
			if i == len(temp_domains)-1 or temp_domains[i][0] != temp_domains[i+1][0]:
				if temp_domains[i][0] not in temp:
					temp += str(temp_domains[i][0])
					temp +=  ".<br>\n"
			tracker += 1
		if temp_domains[i][1] != '' and temp_domains[i][0]:
			if temp_domains[i][0] not in temp:
				if temp and not temp.endswith("<br>\n"):
					temp += ".<br>\n"
				temp += temp_domains[i][0]
				temp += ': '
				tracker += 1
				temp += temp_domains[i][1]
			j=i+1
			while j < len(temp_domains):
				if temp_domains[i][0] == temp_domains[j][0]:
					if temp_domains[j][1] != '':
						temp += ", "
						tracker +=1							
						temp += temp_domains[j][1]
				j+=1 
		if tracker > 1:
			i+=tracker
		if tracker < 2:
			i+=1
	dmns = temp
	return dmns



def complement(a):
	"""
	Returns a single string: 
		result: string, the complement of the entered DNA sequence.
	"""
	result = ''
	for char in a:
		if char == "A":
			result += "T"
		if char == "T":
			result += "A"
		if char == "G":
			result += "C"
		if char == "C":
			result += "G"
	return result



def output_statements(mut, mutype, length, aa_change, exon_numbers, part, frame_shift, long_aa_change, aa_seq, aa_ref, mut_cdna):
	"""
	Returns 3 boolean, followed by 3 strings:
		silent: boolean, silent mutation?
		missense: boolean, missense mutation?
		nonsense: boolean, nonsense mutation?
		statement1: string, generally the primary, verbal description of the mutation.
		statement2: string, generally a verbal description of PTC/nonsense.
		statement3: string, only applicable for frameshift -- the HGVS notation for protein level change.

	Compilation of all of the possible output sequences.
	Difference combinations of output statements are chosen based on alignment results, mutation type, length etc.
	Mutation attributes (missense, nonsense, silent) [boolean] and output statements [string] are returned.
	"""
	statement1 = ''
	statement2 = ''
	statement3 = ''
	silent = False
	missense = False
	nonsense = False
	if mutype == "Deletion":
		if len(exon_numbers)>0:
			end_del = max(exon_numbers)
			start_del = min(exon_numbers)
			temp = 'empty'
			if len(exon_numbers)>1 or part == False:
				temp = str(start_del), " to ", str(end_del)
			temp = ''.join(temp)
			statement1 = temp
		if "STOP" in aa_change:
			stop_index = aa_change.index("STOP")
			stop_position = aa_change[stop_index + 1]
			if stop_position != 3761 - 75 and len(aa_change) == 2:
				nonsense = True
				nonsense_position = stop_position
				temp = "There is a premature stop codon (PTC) predicted at residue (no treatment) ", str(nonsense_position), ": ", long_aa_change,"\n<br><br>Stop codon created: (",drna(mut_cdna[(stop_position*3)-3+244:(stop_position*3)+244]),")"
				statement2 = ''.join(temp)
		if len(aa_change) > 2:
			missense = True
	if mutype == "Duplication":
		if len(exon_numbers)>0:
			end_del = max(exon_numbers)
			start_del = min(exon_numbers)
			temp = "The duplication is from exon ", str(start_del), " to ", str(end_del), "."
			temp = ''.join(temp)
			statement1 = temp
		if "STOP" in aa_change:
			stop_index = aa_change.index("STOP")
			stop_position = aa_change[stop_index + 1]
			if stop_position < 3761 - 75 and len(aa_change) == 2:
				nonsense = True
				nonsense_position = stop_position
				temp = "There is a premature stop codon (PTC) predicted at residue ", str(nonsense_position), " in exon ", str(exon_numbers[0]), ": ", long_aa_change, "\n<br><br>Stop codon created: (", drna(mut_cdna[(stop_position*3)-3+244:(stop_position*3)+244]),")"
				statement2 = ''.join(temp)
		if len(aa_change) > 2:
			missense = True
	if mutype == ("Point mutation") or mutype == ("Deletion/Insertion") or mutype == "Insertion":
		if "STOP" in aa_change:
			stop_index = aa_change.index("STOP")
			stop_position = aa_change[stop_index + 1]
			if stop_position < 3686 and len(aa_change) == 2 and missense == False and not frame_shift:
				nonsense = True
				nonsense_position = stop_position
				temp = long_aa_change, "\n<br><br>Stop codon created: (",drna(mut_cdna[(stop_position*3)-3+244:(stop_position*3)+244]),")" #"There is a premature stop codon (PTC) predicted at residue ", str(nonsense_position), " in exon ", str(exon_numbers[0]),": ", 
				statement1 = ''.join(temp)
			elif stop_position == 3761 - 75 and len(aa_change) == 2: #DOUBLE CHECK THIS
				silent = True
				temp = "The ", mut, " mutation is predicted to be a silent mutation in exon ", str(exon_numbers[0]), ": p.(=)"
				statement1 = ''.join(temp)
		if len(aa_change) == 1 and frame_shift == False:
			missense = True
			missense_change = aa_change[0]
			if mutype == "Deletion/Insertion" or length < 50:
				chngs = ''
				for item in long_aa_change:
					if item == 'STOP':
						break
					else:
						chng = "p.(",str(item),")"
						chng = ''.join(chng)
						chngs += chng
				temp =  chngs
				statement1 = ''.join(temp)

	if frame_shift and not nonsense:
		change = []
		if aa_change[0] == "STOP":
			statement1 = long_aa_change
		else:
			for item in long_aa_change:
				if type(item) == str:
					if '-' not in item:
						change += [item]
			if len(change)>0 and len(aa_seq) < len(aa_ref) and "STOP" in aa_change:
				stop_index = aa_change.index("STOP")
				change1 = change[0]
				start = re.findall("\d+", change1)
				start = int(start[0])
				end = int(aa_change[stop_index +1])
				shift_stop = (end - start) + 1
				temp = "p.(", change1, "fs*", str(shift_stop), ")"
				statement3 = ''.join(temp)
		# if len(change)>0 and len(aa_seq) > len(aa_ref):
		# 	statement3 = PTC
	return silent, missense, nonsense, statement1, statement2, statement3



def myVariantSearch(hg):
	"""
	Returns a list of myvariant.info hits, or None if the service could not be queried.

	ClinVar annotation is optional, so failures here are logged and never reach the user as an error.
	"""
	gene_symbol = "DMD"
	query = "'%s' AND '%s'" % (hg, gene_symbol)
	try:
		import myvariant
		mv = myvariant.MyVariantInfo()
		tempres = mv.query(query)
		return [item for item in tempres['hits'] if hg in str(item)]
	except Exception:
		logger.exception("myvariant.info lookup failed for %s", hg)
		return None


def testcv(entry):
	try:
		cs = entry['clinical_significance']
	except:
		cs = "Not available"
	try:
		le = entry['last_evaluated']
	except:
		le = "Not available"
	try:
		ac = entry['accession']
	except:
		ac = "Not available"
	return cs, le, ac


def ClinVar(mvr, hgvs):
	"""
	Returns a single string:
		result: string, the classification of the variant in clinvar and the referenced file's date of release.

	Uses the HGVS notation of mutation to search a static clinvar export.
	"""
	search_link = "<a href='https://www.ncbi.nlm.nih.gov/clinvar/?%s' target='_blank'> click here </a>" % urlencode({"term": hgvs})
	if mvr is None:
		return "ClinVar lookup via myVariant.info is currently unavailable, please %s to search ClinVar directly" % search_link
	hits = 0
	cv = ''
	for item in mvr:
		try:
			cv = item['clinvar']
		except:
			pass
	# if hits != 0:
	# 	cv_table = "Number of submitters: " + str(hits)
	# 	cv_table += """
	# 	<table style="width:100%">
	# 		<tr>
	# 			<th>Clinical Significance</th>
	# 			<th>Last Evaluated</th>
	# 			<th>Link to accession</th>
	# 		</tr>
	# 		"""
	# 	count = 0
	# 	while count<hits:
	# 		row = ''
	# 		if hits > 1:
	# 			try:
	# 				row = "<tr><td>%s</td><td>%s</td><td><a href='https://www.ncbi.nlm.nih.gov/clinvar/%s/' target='_blank'>Click</a></td></tr>" % (cv['hits'][count]['clinvar']['rcv'][0]['clinical_significance'],cv['hits'][count]['clinvar']['rcv'][0]['last_evaluated'], cv['hits'][count]['clinvar']['rcv'][0]['accession'])
	# 			except:
	# 				pass
	# 		if hits == 1:
	# 			row = "<tr><td>%s</td><td>%s</td><td><a href='https://www.ncbi.nlm.nih.gov/clinvar/%s/' target='_blank'>Click</a></td></tr>" % (cv['hits'][index]['clinvar']['rcv'][0]['clinical_significance'],cv['hits'][index]['clinvar']['rcv'][0]['last_evaluated'], cv['hits'][index]['clinvar']['rcv'][0]['accession'])				
	# 		cv_table += row
	# 		count += 1
	if len(cv)>0 and 'rcv' in cv:
		cv_table = """
		<table style="width:100%">
			<tr>
				<th>Clinical Significance</th>
				<th>Last Evaluated</th>
				<th>Link to accession</th>
			</tr>
			"""
		if type(cv['rcv']) == list:
			for item in cv['rcv']:
				clinsig, last_eval, access = testcv(item)
				row = "<tr><td>%s</td><td>%s</td><td><a href='https://www.ncbi.nlm.nih.gov/clinvar/%s/' target='_blank'>Click</a></td></tr>" % (clinsig, last_eval, access)				
				cv_table += row
				hits += 1
		else:
			clinsig, last_eval, access = testcv(cv['rcv'])
			row = "<tr><td>%s</td><td>%s</td><td><a href='https://www.ncbi.nlm.nih.gov/clinvar/%s/' target='_blank'>Click</a></td></tr>" % (clinsig, last_eval, access)
			cv_table += row
			hits += 1
		cv_table += "</table>"
		cv_table = "Number of submitters: " + str(hits) + cv_table
	else:
		cv_table = "Variant not found in ClinVar via myVariant.info, however, please <a href='https://www.ncbi.nlm.nih.gov/clinvar/?%s' target='_blank'> click here </a>to search ClinVar directly" % urlencode({"term": hgvs})
	return cv_table


def map_c2g(clist, exStart, exEnd, cStart, cEnd, strnd, chrom):
	"""
	does this provide help?
	"""
	#cnums for only numbers from cHGVS
	#other for everything after numbers in hgvs
	cnums = []
	other = []
	for item in clist:
		temp = re.findall("\d+", item)
		if len(temp) != 0:
			cnums += [temp[0]]
			ind = item.index(temp[len(temp)-1])
			therest = item[ind + len(temp[len(temp)-1]):]
			other += [therest]
		else:
			cnums += [-1]
	#gnums for only numbers for genomic
	gnums = []
	cum = []
	cumCount = 0
	cStart = int(cStart)
	cEnd = int(cEnd)
	if strnd == "-":
		temp = str(exStart)
		temp2 = str(exEnd)
		exStart = (temp2.split(","))[::-1]
		exEnd = (temp.split(","))[::-1]
		temp = cStart
		temp2 = cEnd
		cStart = temp2
		cEnd = temp
	else:
		exStart = (str(exStart).split(","))
		exEnd = (str(exEnd).split(","))
	while '' in exStart:
		exStart.remove('')
	while '' in exEnd:
		exEnd.remove('')
	i = 0
	while i<len(exStart) and i <len(exEnd):
		exStart[i] = int(exStart[i])
		exEnd[i] = int(exEnd[i])
		i += 1
	lengths = []
	if strnd == "+":
		i = 0
		if exEnd[0] > cStart: 
			lengths += [abs(exEnd[i] - cStart)]
			i += 1
		else:
			while exEnd[0] < cStart:
				exEnd.remove(exEnd[0])
				exStart.remove(exStart[0])
		while i <len(exEnd):
			lengths += [abs(exEnd[i] - exStart[i])]
			i += 1
	if strnd == "-":
		i = 0
		if exEnd[0] < cStart:
			lengths += [abs(exEnd[i] - cStart)]
			i += 1
		else:
			while exEnd[0] > cStart:
				exEnd.remove(exEnd[0])
				exStart.remove(exStart[0])
		while i <len(exEnd):
			lengths += [abs(exEnd[i] - exStart[i])]
			i += 1
	for item in lengths:
		cum += [cumCount]
		cumCount += item
	for item in cnums:
		found = False
##		if type(item) == list:
##			item = item[0]
		item = int(item)
		i = 0
		while i<len(cum)-1 and not found:
			if item > cum[i] and item < cum[i+1]:
				diff = abs(item-cum[i])
				if strnd == "-":
					temp = exStart[i] - diff + 1
				if strnd == "+":
					temp = exStart[i] + diff
				gnums += [temp]
				found = True
			i += 1
		if not found:
			if item > cum[len(cum)-1]:
				diff = abs(item-cum[len(cum)-1])
				if strnd == "-":
					temp = exStart[i] - diff + 1
				if strnd == "+":
					temp = exStart[i] + diff
				gnums += [temp]
				found = True
			else:
				gnums += [-1]
	gnote = []
	gother = []
	for item in other:
		gother += [rev_comp(item, False, False)]
	i = 0
	while i<len(gnums) and i <len(gother):
		gnote += ["%s:g.%s%s" % (chrom, gnums[i], gother[i])]
		i += 1
	return gnums, gnote

def get_exons(inf, sequence):
	starts = inf[9]
	stops = inf[10]
	codingStart = inf[6]
	codingStop = inf[7]
	strnd = inf[3]
	tStart = inf[4]
	tEnd =inf[5]
	temp = []
	temp2 = []
	starts = starts.split(",")
	stops = stops.split(",")
	for item in starts:
		if item != '':
			temp += [int(item)]
	for item in stops:
		if item != '':
			temp2 += [int(item)]
	if strnd == '-':
		starts = temp2[::-1]
		stops = temp[::-1]
		temp3 = codingStart
		temp4 = codingStop
		codingStart = temp4
		codingStop = temp3
		temp4 = tStart
		temp3 = tEnd
		tEnd = temp4
		tStart = temp3
	else:
		starts = temp
		stops = temp2
	codingStop = int(codingStop)
	codingStart = int(codingStart)
	codingSeq = sequence[abs(codingStart-tStart):len(sequence)-abs(tEnd-codingStop)]
	if strnd == "+":
		codingSeq = codingSeq[1:]
	lengths = []
	exons = []
	exons_styled = []
	i = 0
	length_cum = 0
	while stops[0] < codingStart and strnd == "+":
		lengths += [abs(int(starts[0]) - int(stops[0]))]
		starts.remove(starts[0])
		stops.remove(stops[0])
	while i<len(starts) and i<len(stops):
		if starts[i] < codingStart and strnd == "+":
			starts[i] = starts[i] + abs(codingStart - starts[i])
		if i<len(starts)-1:
			length_gap = abs(stops[i] - starts[i+1])
		temp_length = abs(stops[i]-starts[i])
		if strnd == "-" and i == 0:
			temp_length -= abs(codingStart-tStart)
		if temp_length < 0:
			temp_length = abs(stops[i]-starts[i])
		lengths += [temp_length]
		temp_start = length_cum
		temp_end = length_cum + temp_length
		# if strnd == "-":
		# 	temp_end +=1
		if i<len(starts)-1:
			exons += [codingSeq[temp_start: temp_end]]
			exons_styled += ["<c class='exon' id='exon%s' style='color:%s'>%s</c>" % (str(i+1),'gray', codingSeq[temp_start: temp_end])]
		else:
			exons += [codingSeq[temp_start: ]]
			exons_styled += ["<c class='exon' id='exon%s' style='color:%s'>%s</c>" % (str(i+1),'gray', codingSeq[temp_start: ])]
		length_cum += (temp_length + length_gap)
		i += 1
	total_length = abs(sum(lengths))
	exons_styled = ''.join(exons_styled)
	return lengths, exons, exons_styled
### END INTERPRETER FUNCTIONS
