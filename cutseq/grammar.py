"""General ``-a`` scheme engine for cutseq (full-library grammar).

The legacy scheme is a fixed-slot string parsed by ``BarcodeConfig``. This
module is the (new) grammar engine: it uses the *same* element vocabulary
(adapters, inline barcodes, ``N`` captures, ``X`` masks) but takes a
space-separated, ordered full-library template (see grammar below).

Grammar (space-free tokens, every character shell-safe)::

    ac.gt...     read-EXTERNAL sequencing primer (lowercase) -> skipped; read starts after
    AC.GT...     read-internal fixed run (uppercase):
                      adjacent to a lowercase edge   -> INLINE barcode (match & capture)
                      NOT adjacent to a lowercase edge -> APAPTER (match & trim)
    NNNN  / N<n> random bases                        -> capture into read name
    XXXX  / X<n> mask                                -> trim (not captured)
    AAA...AAA    variable poly-A/T tail             -> trim whole 3' run (>= min)
    TTT...TTT
    : | + | -    insert (keep) + R1/R2 split        -> unstranded / sense / antisense

The whole scheme is written as a *top-strand molecular map*, 5' -> 3', the
same way you would draw the library on the board: the sequence of R1 at its 5'
end is on the left of the insert marker, and the molecule continues to the 3'
end on the right. Concretely:

- The tokens **left of the insert marker** apply to R1 in written order (R1
  sequences the top strand 5' -> 3', so R1 sees them as-is).
- The tokens **right of the insert marker** are the top-strand 3' continuation
  written 5' -> 3' (i.e. read from the insert toward p7). R2 sequences the
  bottom strand, so R2 5' -> 3' is the *reverse complement, in reversed
  order*, of that right-hand part; the engine derives it automatically. That
  is why a right-hand ``AGATCGGAAGAGCACACGTC`` is matched on R2 as its
  reverse complement ``GACGTGTGCTCTTCCGATCT``.

The ``:``/``+``/``-`` marker carries only *strand semantics* (unstranded /
sense / antisense); it does not change what gets trimmed, because adapter
trimming is orientation-agnostic. It is consulted only by ``--auto-rc``
(single-end) to decide whether to reverse-complement the output reads.

Captures are numbered ``barcode1, barcode2, ...`` in written order (a YAML
scheme may set a ``label:``). Labels are metadata (dry-run/JSON) and are also
how ``--rename`` templates resolve positional ``{1}`` / ``{2}`` references; by
default the captured bases are appended to the read name in physical order
(see ``--rename``).
"""

import re
from collections import defaultdict
from pathlib import Path

import cutadapt.modifiers as _mods
from cutadapt.adapters import (
    BackAdapter,
    PrefixAdapter,
    RightmostFrontAdapter,
    SuffixAdapter,
)
from cutadapt.qualtrim import poly_a_trim_index

# --- parsing ---------------------------------------------------------------

# unanchored poly-tail form so a poly tail may be followed by further tokens.
# Accept the canonical ``B...B`` (3-dot) form and the ``B..B`` (2-dot) alias.
_POLY_RUN_RE = re.compile(r"([ACGT])\1*\.{2,}\1*")

MIN_POLY_LEN = 3  # minimum run length a dot-form poly tail (``B...B``) expands to


class _Token:
    __slots__ = ("kind", "value", "label", "index", "options")

    def __init__(self, kind, value, label=None, options=None):
        self.kind = kind  # adp (adapter/inline) | inline (lowercase) | capture | mask | polytail
        self.value = value  # seq / length / (base,) as appropriate
        self.label = label  # capture label
        self.index = None  # written capture ordinal (fixes name tag order)
        self.options = (
            options or {}
        )  # per-part extras (max_errors, min_overlap, min_len...)


_INSERT = frozenset(":+-")


def _validate_case_separation(scheme):
    """Enforce the strict clean lower/upper-case separation rule.

    The confirmed grammar treats a LOWERCASE ``ACGT`` run as a read-EXTERNAL
    region (sequencing primer / flowcell / outer edge: skipped, read starts
    after it) and an UPPERCASE run as read-internal INSERT region.  So case is
    never mixed INSIDE one feature.  Two violations are rejected with a clear
    ``ValueError``:

    * a lowercase ``n``/``x`` (coverage markers must be the uppercase
      ``N``/``X``), and
    * a maximal run of base letters (``A/a/C/c/G/g/T/t``) whose case flips MORE
      THAN ONCE — e.g. ``ACtaGT`` (upper->lower->upper) or ``nnAGCnn``
      (lower->upper->lower).  A single clean transition (``ATCCAC...cagt``,
      ``atcacgAGATCG...``) is a legitimate lower|upper block boundary and is
      allowed; flipping a second time within one contiguous run means the user
      wrote one feature with mixed case.
    """
    for run in re.findall(r"[ACGTacgt]+", scheme):
        transitions = 0
        prev_upper = None
        for ch in run:
            cur_upper = ch.isupper()
            if prev_upper is not None and cur_upper != prev_upper:
                transitions += 1
                if transitions > 1:
                    raise ValueError(
                        "cutseq: scheme mixes case inside one contiguous "
                        f"feature ({run!r}); case must not flip more than once "
                        "in a run. Write each adapter/inline-barcode either all "
                        "uppercase or all lowercase — a lowercase ACGT run is a "
                        "read-external sequencing primer (skipped), an uppercase "
                        "run is read-internal (adapter / inline barcode)."
                    )
            prev_upper = cur_upper
    m = re.search(r"[nx]", scheme)
    if m:
        raise ValueError(
            "cutseq: lowercase 'n'/'x' is not a valid coverage marker in the "
            f"scheme (at byte {m.start()}); use uppercase 'N' (UMI capture) or "
            "'X' (mask) instead."
        )


def _reclassify_inline_from_lowercase_edges(left, right):
    """Reclassify an uppercase run directly adjacent to a lowercase edge as an
    INLINE barcode.

    Within the read-internal INSERT region (between the two read-external
    lowercase runs), a fixed uppercase ``ACGT`` run that sits IMMEDIATELY next to
    a lowercase edge — the first thing after a left lowercase run, or the last
    thing before a right lowercase run — is an inline barcode (matched &
    captured).  A fixed uppercase run NOT adjacent to a lowercase edge is an
    APAPTER (matched & trimmed).  This determines inline barcodes from the
    grammar's lowercase edges instead of the old primer-DB auto-detection.

    Runs after ``_auto_detect_inline`` so a DB-recognised barcode+primer split
    is preserved, then the structural lowercase-edge rule is applied.
    """
    def _reclassify(side, before):
        for i, t in enumerate(side):
            if t.kind != "adp":
                continue
            if before:
                if i == 0 or side[i - 1].kind != "inline":
                    continue
            else:
                if i == len(side) - 1 or side[i + 1].kind != "inline":
                    continue
            side[i] = _Token("inline", t.value, t.label, options=t.options)

    _reclassify(left, True)
    _reclassify(right, False)


def _scan_polytail(s, i):
    """If a dot-delimited poly-A/T tail (``B...B``) starts at ``i``, return
    ``(end_index, base)``, else ``None``. Unanchored so a tail may be followed
    by further tokens (e.g. ``AAA...AAATTT``)."""
    m = _POLY_RUN_RE.match(s[i:])
    if m:
        return i + m.end(), m.group(1)
    return None


def _scan_run_or_num(s, i, ch):
    """Scan an ``N``/``X`` token from index ``i``.
    ``ch`` is one of ``N`` (capture) / ``X`` (mask). Returns ``(_Token, end)``.
    """
    j = i
    n = len(s)
    # numeric shorthand: N8 / X3 (digits follow the letter)
    if j + 1 < n and s[j + 1].isdigit() and not s[j + 1 : j + 2].isalpha():
        k = j + 1
        while k < n and s[k].isdigit():
            k += 1
        length = int(s[j + 1 : k])
        if length < 1:
            raise ValueError(
                f"cutseq: {ch} capture/mask length must be >= 1 "
                f"(got {length} at index {j})"
            )
        kind = "capture" if ch == "N" else "mask"
        return _Token(kind, length), k
    while j < n and s[j] == ch:
        j += 1
    kind = "capture" if ch == "N" else "mask"
    return _Token(kind, j - i), j


def tokenize(scheme):
    """Split a space-free scheme into a list of ``_Token`` objects.

    Tokens are delimited by character-class transitions (no whitespace
    allowed): lowercase runs -> read-external sequencing primer (``inline``
    kind, skipped; the read starts after it), uppercase runs -> adapter / inline
    barcode (``adp``, reclassified to ``inline`` when adjacent to a lowercase
    edge), ``N``/``X`` (+ optional length) -> capture/mask, ``: + -`` -> insert
    marker, and ``A...A``-style dot-delimited runs -> poly-A/T tail.

    Strict case-mix validation is enforced up front (see
    ``_validate_case_separation``).
    """
    _validate_case_separation(scheme)
    tokens = []
    i = 0
    n = len(scheme)
    while i < n:
        ch = scheme[i]
        if ch in _INSERT:
            tokens.append(_Token("insert", ch))
            i += 1
        elif ch in "Xx":
            tok, i = _scan_run_or_num(scheme, i, "X")
            tokens.append(tok)
        elif ch in "Nn":
            tok, i = _scan_run_or_num(scheme, i, "N")
            tokens.append(tok)
        elif ch in "ACGT":
            # Numeric shorthand for a homopolymer adapter: `A12` -> 12 As.
            if i + 1 < n and scheme[i + 1].isdigit():
                k = i + 1
                while k < n and scheme[k].isdigit():
                    k += 1
                length = int(scheme[i + 1 : k])
                if length < 1:
                    raise ValueError(
                        f"cutseq: homopolymer adapter length must be >= 1 "
                        f"(got {length} for {ch} at index {i})"
                    )
                tokens.append(_Token("adp", ch * length))
                i = k
                continue
            # A poly tail may start here directly (e.g. `AAA...AAAGGG`).
            pt = _scan_polytail(scheme, i)
            if pt is not None:
                end, base = pt
                tokens.append(_Token("polytail", base))
                i = end
                continue
            # Otherwise scan the maximal uppercase run.
            j = i
            while j < n and scheme[j] in "ACGT":
                j += 1
            # If the run is directly followed by a poly-tail (dot-delimited)
            # homopolymer, split it off: the trailing homopolymer run of the
            # preceding uppercase bases is the poly-tail's leading run (e.g.
            # `ACGTAAA...AAA` -> adapter `ACGT` + poly-A `AAA...AAA`).
            if j < n and scheme[j] == ".":
                base = scheme[j - 1]
                k = j
                while k > i and scheme[k - 1] == base:
                    k -= 1
                m = _POLY_RUN_RE.match(scheme[k:])
                if m:
                    if k > i:
                        tokens.append(_Token("adp", scheme[i:k]))
                    tokens.append(_Token("polytail", m.group(1)))
                    i = k + m.end()
                    continue
            tokens.append(_Token("adp", scheme[i:j]))
            i = j
        elif ch in "acgt":
            j = i
            while j < n and scheme[j] in "acgt":
                j += 1
            tokens.append(_Token("inline", scheme[i:j]))
            i = j
        elif ch == ">":
            # `>SEQUENCE` declares a 3' read-through (BackAdapter) adapter.
            j = i + 1
            while j < n and scheme[j] in "ACGT":
                j += 1
            if j == i + 1:
                raise ValueError(
                    f"cutseq: empty back adapter '>' at position {i} in scheme"
                )
            tokens.append(_Token("back", scheme[i + 1 : j]))
            i = j
        else:
            raise ValueError(f"cutseq: cannot parse scheme character {ch!r} at {i}")
    return tokens


def parse_scheme(scheme, auto_inline=True):
    """Parse a full-library scheme.

    Returns ``(orientation, left, right)``: *left* are tokens written before
    the insert marker (applied to R1), *right* are tokens written after it
    (applied to R2 as reverse-complemented, reversed sequence). *orientation*
    is one of ``':'``, ``'+'``, ``'-'`` or ``None`` (no insert marker).

    An uppercase fixed run directly adjacent to a lowercase edge is reclassified
    as an inline barcode (matched & captured); an uppercase run NOT adjacent to a
    lowercase edge is a plain adapter (matched & trimmed).  The grammar's
    lowercase edges — not a primer database—determine inline barcodes.
    """
    orientation = None
    left, right = [], []
    side = left
    for tok in tokenize(scheme):
        if tok.kind == "insert":
            if orientation is not None:
                raise ValueError("cutseq: multiple insert markers in scheme")
            orientation = tok.value
            side = right
            continue
        side.append(tok)
    # The grammar's lowercase edges, not the primer DB, determine an inline
    # barcode: an uppercase run immediately adjacent to a lowercase edge (the
    # read-external boundary) is an inline barcode (matched & captured).  The
    # old primer-DB ``_auto_detect_inline`` is no longer relied on.
    _reclassify_inline_from_lowercase_edges(left, right)
    _mark_outer_primers(left, right)
    return orientation, left, right


def _mark_outer_primers(left, right):
    """Mark an OUTERMOST lowercase run of each side as a sequencing primer.

    A lowercase ``ACGT`` run (``inline``) that sits at the OUTERMOST position of
    a side is a sequencing-primer / read-external region: the read starts AFTER
    it, so it is skipped (never matched/captured as an inline barcode) instead of
    gating the downstream ``N``/``X`` tokens.  Only the very first token of the
    left arm and the very last token of the right arm are examined — the R1 and
    R2 outer positions; a lowercase run elsewhere stays an ordinary inline
    barcode (matched & captured).  A side whose outermost token is already
    UPPERCASE (an ``adp``) is untouched.

    The marker is `tok.options["primer"] = True`; callers (compile_tokens,
    readplan._resolve_boundary, assign_labels/_capture_meta) consult it.
    """
    def _mark(tok):
        if tok.kind == "inline":
            tok.options = {**tok.options, "primer": True}

    if left:
        _mark(left[0])
    if right:
        _mark(right[-1])
    _diagnose_lowercase_runs(left + right)


_logged_primer_runs = set()


def _diagnose_lowercase_runs(tokens):
    """Emit a diagnostic log for every lowercase read-external run.

    The built-in ``SEQUENCING_PRIMERS`` list is a KNOWLEDGE BASE / diagnostic
    only — it never changes trimming or matching.  For a lowercase ``acgt`` run
    (a read-external sequencing primer / flowcell / outer edge, skipped by the
    read plan) this logs whether it matches a known primer (``is_known_primer``)
    or is not in the list (so the user can confirm it is a genuine external
    region).  Each unique run sequence is logged once per process so repeated
    parses do not spam the log.
    """
    import logging

    from .primers import primer_name

    for t in tokens:
        if t.kind != "inline":
            continue
        seq = t.value
        if seq in _logged_primer_runs:
            continue
        _logged_primer_runs.add(seq)
        names = primer_name(seq)
        if names:
            logging.info(
                "lowercase run %r looks like known sequencing primer: %s; "
                "treated as a read-external region (skipped).",
                seq, ", ".join(names),
            )
        else:
            logging.info(
                "lowercase run %r is not in the known primer list; confirm it "
                "is a sequencing primer / external region (read starts after it).",
                seq,
            )


def _is_primer(tok):
    """True if *tok* is an outermost lowercase sequencing primer that should be
    skipped as a read-external boundary rather than matched/captured as an
    inline barcode."""
    return tok.kind == "inline" and bool(tok.options.get("primer"))


def assign_labels(tokens):
    """Assign a capture label and written ordinal to each capture/inline token.

    Labels already set at parse time (e.g. a YAML part's ``label:`` field) are
    preserved; unlabeled parts get the deterministic ``barcode{n}`` default
    (``n`` is the 1-based written capture index). These labels drive position
    resolution in ``--rename`` templates (``{1}`` -> first) and show up in
    dry-run / JSON output.

    Every capture/inline label must be unique across the whole scheme (both
    arms). A duplicate — whether two explicit labels, an auto default that
    collides with an explicit ``barcode{n}``, or two auto defaults — raises an
    actionable ``ValueError`` naming the two positions, so a captured segment is
    never silently overwritten by another. The written ordinal (``index``) is
    preserved positionally so ``{N}`` references stay unaffected.
    """
    used = {}
    n = 0
    for t in tokens:
        # An outermost lowercase sequencing primer is skipped (not captured), so
        # it must not consume a capture ordinal / default label.
        if t.kind in ("capture", "inline") and not _is_primer(t):
            t.index = n
            label = t.label if t.label is not None else f"barcode{n + 1}"
            if label in used:
                raise ValueError(
                    f"cutseq: duplicate capture/UMI label '{label}' is used by "
                    f"capture/inline parts at positions {used[label] + 1} and "
                    f"{n + 1}; give each captured N/inline part a unique "
                    f"'label:' in the scheme."
                )
            used[label] = n
            t.label = label
            n += 1


# --- YAML-part scheme (``-A file.yaml``) -----------------------------------

_OPT_KEYS = {
    "max_errors",
    "min_overlap",
    "min_len",
    "read_wildcards",
    "adapter_wildcards",
    "indels",
    "force_anywhere",
}


def parse_scheme_parts(data):
    """Parse a YAML scheme into ``(orientation, left, right)``.

    ``data`` is the decoded document; it may be a bare list of parts, or a dict
    with a ``parts`` list. Parts look like::

        - type: adapter
          seq: AGTTCTACAGTCCGACGATC
          max_errors: 0.2
        - type: insert        # R1/R2 split marker: value is '+', '-' or ':'
          value: "+"
        - type: adapter
          seq: AGATCGGAAGAGCACACGTC

    ``type`` maps to the grammar kinds: ``adapter`` -> adp, ``inline`` -> inline,
    ``capture`` -> capture (N), ``mask`` -> mask (X), ``polytail`` -> polytail,
    ``insert`` -> R1/R2 insert marker. For ``adapter``/``inline`` a ``seq`` field
    is required; for ``capture``/``mask`` a ``length``; for ``polytail`` a
    ``base``; for ``insert`` a ``value`` (one of ``+``/``-``/``:``). Per-part
    settings -- ``max_errors``, ``min_overlap``, ``min_len``, ``read_wildcards``,
    ``adapter_wildcards``, ``indels``, ``force_anywhere`` -- are carried through
    to the modifier.

    Parts before the ``insert`` part belong to R1 (left); parts after it belong
    to R2 (right). Without an ``insert`` part, all parts apply to a single read.
    """
    if isinstance(data, dict):
        raw_parts = data.get("parts")
    else:
        raw_parts = data
    if not isinstance(raw_parts, list) or not raw_parts:
        raise ValueError("cutseq: YAML scheme needs a non-empty 'parts' list")

    orientation = None
    left, right = [], []
    side = left
    for i, part in enumerate(raw_parts):
        if not isinstance(part, dict):
            raise ValueError(f"cutseq: part #{i} must be a mapping")
        typ = part.get("type")
        if typ is None:
            raise ValueError(f"cutseq: part #{i} is missing 'type'")
        if typ == "insert":
            if orientation is not None:
                raise ValueError(f"cutseq: multiple 'insert' parts (at #{i})")
            orientation = part.get("value")
            if orientation not in _INSERT:
                raise ValueError(
                    f"cutseq: insert part #{i} 'value' must be '+', '-' or ':'"
                )
            side = right
            continue
        options = {k: part[k] for k in _OPT_KEYS if k in part}
        label = part.get("label")
        if typ == "adapter":
            seq = part.get("seq")
            if not isinstance(seq, str) or not seq:
                raise ValueError(f"cutseq: adapter part #{i} needs non-empty string 'seq'")
            tok = _Token("adp", seq, label, options)
        elif typ == "adapter_back":
            seq = part.get("seq")
            if not isinstance(seq, str) or not seq:
                raise ValueError(f"cutseq: adapter_back part #{i} needs non-empty string 'seq'")
            tok = _Token("back", seq, label, options)
        elif typ == "inline":
            seq = part.get("seq")
            if not isinstance(seq, str) or not seq:
                raise ValueError(f"cutseq: inline part #{i} needs non-empty string 'seq'")
            tok = _Token("inline", seq, label, options)
        elif typ == "capture":
            length = part.get("length")
            if isinstance(length, bool) or not isinstance(length, int) or length < 1:
                raise ValueError(f"cutseq: capture part #{i} needs positive integer 'length'")
            tok = _Token("capture", length, label, options)
        elif typ == "mask":
            length = part.get("length")
            if isinstance(length, bool) or not isinstance(length, int) or length < 1:
                raise ValueError(f"cutseq: mask part #{i} needs positive integer 'length'")
            tok = _Token("mask", length, label, options)
        elif typ == "polytail":
            base = part.get("base")
            if not isinstance(base, str) or len(base) != 1 or base not in "ACGT":
                raise ValueError(
                    f"cutseq: polytail part #{i} 'base' must be a single uppercase base (A/C/G/T)"
                )
            tok = _Token("polytail", base, None, options)
        else:
            raise ValueError(f"cutseq: unknown part type {typ!r} at #{i}")
        side.append(tok)
    return orientation, left, right


# --- compile: lazy token graph -> cutadapt-native modifiers -----------------


_ADAPTER_KW = (
    "max_errors",
    "min_overlap",
    "read_wildcards",
    "adapter_wildcards",
    "indels",
    "force_anywhere",
)


# --- labeled-capture recording ----------------------------------------------
#
# `read` and `info` objects are fixed cutadapt C types that forbid new
# attributes, so when a ``--name-format`` template needs individual captures
# (``{capture1}`` / ``{label}`` / ``{r1.capture1.rc}`` ...) the capture cutters
# record each captured sequence into this per-read registry, keyed by
# ``id(info)``. The renamer — the *last* modifier in the chain, running on the
# same ``info`` in the same pipeline pass — consumes the entry, so each entry
# lives for exactly one read. Dict access is GIL-safe across threads.

_RENAME_NEEDS_CAPTURES = False
_capture_registry: dict = {}


def _record_capture(info, label, seq):
    """Record a captured sequence under ``label`` for the read's ``info``."""
    if not _RENAME_NEEDS_CAPTURES or not label or not seq:
        return
    d = _capture_registry.get(id(info))
    if d is None:
        d = {}
        _capture_registry[id(info)] = d
    d[label] = seq


def _consume_captures(info):
    """Return (and remove) the captured sequences recorded for ``info``."""
    return _capture_registry.pop(id(info), {})


class _ConditionalCutter(_mods.SingleEndModifier):
    """Like legacy ``ConditionalCutter``: trim n bases only if an adapter was
    matched or the read is long enough. cutadapt 5.2 has no native equivalent.

    When ``requires_adapter`` is set (the adapter that precedes this cutter in
    the same chain), the cut is *strictly* gated on that specific adapter
    having matched on this read — so read-through captures only fire when the
    walk actually reached them, and 5' barcode captures only fire when the
    outer adapter matched. Cutadapt rebuilds adapter objects per match, so the
    gate compares the matched adapter's *sequence* rather than object identity.
    Without it, the legacy lenient guard (any match OR read long enough) is
    kept for compatibility.
    """

    def __init__(
        self,
        length,
        force_trim_min_length=50,
        conditional=True,
        capture=False,
        label=None,
        requires_adapter=None,
    ):
        self.length = length
        self.force_trim_min_length = force_trim_min_length
        self.conditional = conditional
        self.capture = capture
        self.label = label
        self.requires_adapter = requires_adapter
        self.requires_seq = (
            requires_adapter.sequence if requires_adapter is not None else None
        )

    def __call__(self, read, info):
        if self.length == 0:
            return read
        if self.conditional:
            req = self.requires_seq
            if req is not None:
                # strict per-chain gate: fire only if the preceding adapter
                # (by sequence) matched on THIS read's walk
                matches = info.matches
                if not matches:
                    return read
                hit = False
                for m in matches:
                    if getattr(m.adapter, "sequence", None) == req:
                        hit = True
                        break
                if not hit:
                    return read
            elif not info.matches and len(read.sequence) < self.force_trim_min_length:
                return read
        if self.length > 0:
            if self.capture:
                cut = read.sequence[: self.length]
                info.cut_prefix = cut
                _record_capture(info, self.label, cut)
            return read[self.length :]
        if self.capture:
            cut = read.sequence[self.length :]
            info.cut_suffix = cut
            _record_capture(info, self.label, cut)
        return read[: self.length]

    def __repr__(self):
        name = f"ConditionalCutter(length={self.length}"
        if self.label:
            name += f", name={self.label}"
        return name + ")"


class _PolyRunTrim(_mods.SingleEndModifier):
    """Trim a 5'-anchored homopolymer run of *base* from the current read start.

    The poly is a variable-length run (e.g. a 3'-capture poly-A after the TSO
    scaffold). Cut through the run and stop at the first base that breaks it,
    tolerating sparse miscalls inside the run. This reuses cutadapt's C
    implementation (``poly_a_trim_index``) rather than a Python scan: a fixed
    adapter cannot consume a variable-length run and a rightmost search
    over-trims when the insert repeats the run base.
    """

    def __init__(self, base, max_errors=0.2, min_overlap=3):
        self.base = base
        self.max_errors = max_errors
        self.min_overlap = min_overlap
        self.trimmed_bases = defaultdict(int)

    def __repr__(self):
        return f"PolyRunTrim({self.base}, errors={self.max_errors})"

    def __call__(self, read, info):
        s = read.sequence
        if len(s) < self.min_overlap:
            return read
        cut = _poly_head_trim_index(s, self.base)
        if cut < self.min_overlap:
            return read
        self.trimmed_bases[cut] += 1
        return read[cut:]


class _InlineCapture(_mods.SingleEndModifier):
    """Inline-barcode cutter that also records the barcode under its label so a
    ``--rename`` template can reference it (``{3}`` / a capture label).

    The recorded value is the barcode sequence *as read* on the actual bases
    (extracted from ``info.original_read``), so it reflects read errors too.
    Kept as a thin wrapper so all existing ``_is_inline`` / ``adapters``
    introspection keeps working.
    """

    def __init__(self, cutter, label, seq, three_prime=False):
        self._cutter = cutter
        self.label = label
        self.seq = seq  # declared (fallback) sequence
        self.three_prime = three_prime
        self._is_inline = True
        self.adapters = self._cutter.adapters
        for a in self.adapters:
            a._cs_label = label

    def _actual_seq(self, read, info):
        label = self.label
        m = None
        for cand in reversed(info.matches):
            if getattr(cand.adapter, "_cs_label", None) == label:
                m = cand
                break
        if m is None:
            return None
        try:
            length = m.removed_sequence_length()
        except Exception:
            length = len(self.seq)
        if length <= 0:
            return self.seq
        # `read` is the read just before this inline cut: the barcode sits at
        # its 5' (PrefixAdapter) or 3' (SuffixAdapter) end.
        if self.three_prime:
            return read.sequence[-length:]
        return read.sequence[:length]

    def __call__(self, read, info):
        n_before = len(info.matches)
        out = self._cutter(read, info)
        if out is not None and _RENAME_NEEDS_CAPTURES and len(info.matches) > n_before:
            actual = self._actual_seq(read, info)
            if actual is not None:
                _record_capture(info, self.label, actual)
        return out

    def __repr__(self):
        return f"InlineCapture({self.label}={self.seq})"


def _wrap_inline_capture(mod, tok, three_prime=False):
    """Wrap an inline AdapterCutter in ``_InlineCapture`` iff it has a label."""
    if tok.label:
        return _InlineCapture(mod, tok.label, tok.value, three_prime)
    mod._is_inline = True
    return mod


def _adapter_kw(options):
    return {
        k: options[k] for k in _ADAPTER_KW if k in options and options[k] is not None
    }


class _Ctx:
    """Compilation context shared by token emitters."""

    __slots__ = ("conditional", "force_trim_min_length", "force_anywhere")

    def __init__(
        self, conditional=True, force_trim_min_length=50, force_anywhere=False
    ):
        self.conditional = conditional
        self.force_trim_min_length = force_trim_min_length
        self.force_anywhere = force_anywhere


def _emit_adp_five(tok, ctx, prev=None):
    kw = {"max_errors": 0.2, "min_overlap": 10, **_adapter_kw(tok.options)}
    return _mods.AdapterCutter([RightmostFrontAdapter(tok.value, **kw)])


def _emit_adp_three(tok, ctx, prev=None):
    kw = {
        "max_errors": 0.2,
        "min_overlap": 3,
        "force_anywhere": ctx.force_anywhere,
        **_adapter_kw(tok.options),
    }
    return _mods.AdapterCutter([BackAdapter(tok.value, **kw)])


def _emit_back_five(tok, ctx, prev=None):
    return _mods.AdapterCutter([BackAdapter(tok.value, **_adapter_kw(tok.options))])


def _emit_inline_five(tok, ctx, prev=None):
    kw = {"max_errors": 0.2, **_adapter_kw(tok.options)}
    mod = _mods.AdapterCutter([PrefixAdapter(tok.value, **kw)])
    return _wrap_inline_capture(mod, tok)


def _emit_inline_three(tok, ctx, prev=None):
    return _ConditionalCutter(
        -len(tok.value), ctx.force_trim_min_length, conditional=False
    )


def _emit_inline_se_three(tok, ctx, prev=None):
    mod = _mods.AdapterCutter([SuffixAdapter(tok.value, max_errors=0.2)])
    return _wrap_inline_capture(mod, tok, three_prime=True)


def _emit_capture_five(tok, ctx, prev=None):
    return _ConditionalCutter(
        tok.value,
        ctx.force_trim_min_length,
        conditional=prev is not None,
        capture=True,
        label=tok.label,
        requires_adapter=prev,
    )


def _emit_capture_three(tok, ctx, prev=None):
    return _ConditionalCutter(
        -tok.value,
        ctx.force_trim_min_length,
        conditional=ctx.conditional,
        capture=True,
        label=tok.label,
        requires_adapter=prev,
    )


def _emit_capture_se_three(tok, ctx, prev=None):
    return _ConditionalCutter(
        -tok.value,
        ctx.force_trim_min_length,
        conditional=False,
        capture=True,
        label=tok.label,
    )


def _emit_mask_five(tok, ctx, prev=None):
    return _ConditionalCutter(
        tok.value,
        ctx.force_trim_min_length,
        conditional=prev is not None,
        label=tok.label,
        requires_adapter=prev,
    )


def _emit_mask_three(tok, ctx, prev=None):
    return _ConditionalCutter(
        -tok.value,
        ctx.force_trim_min_length,
        conditional=ctx.conditional,
        label=tok.label,
        requires_adapter=prev,
    )


def _emit_mask_se_three(tok, ctx, prev=None):
    return _ConditionalCutter(
        -tok.value, ctx.force_trim_min_length, conditional=False, label=tok.label
    )


def _emit_polytail_five(tok, ctx, prev=None):
    base = tok.value
    kw = {"max_errors": 0.2, "min_overlap": 3, **_adapter_kw(tok.options)}
    # run-anchored, not a global rightmost search: don't over-trim the insert
    return _PolyRunTrim(base, **kw)


def _emit_polytail_r2_five(tok, ctx, prev=None):
    """R2-mirrored poly tail (e.g. the RT-primer poly-T after the UMI on the
    spatial barcode cassette): the run sits at the current read 5' once the
    cassette is trimmed, so it is a variable-length head. ``PolyATrimmer``
    trims that head natively; a fixed ``TTT`` adapter cannot (variable run
    length) and a rightmost search over-trims T-rich inserts."""
    return _mods.PolyATrimmer(revcomp=True)


def _emit_polytail_three(tok, ctx, prev=None):
    return _mods.AdapterCutter(
        [
            BackAdapter(
                _poly_seq(tok),
                read_wildcards=True,
                max_errors=0.2,
                min_overlap=3,
                force_anywhere=ctx.force_anywhere,
            )
        ]
    )


# Token-kind registry: kind -> (five_emitter, three_emitter, se_three_emitter).
#   five       = written-side 5' emission (FrontAdapter / positive cuts)
#   three      = paired-end mirrored 3' emission (BackAdapter / negative cuts)
#   se_three   = single-end 3' emission on the same read
# A None emitter means the token is not emitted on that side. Adding a new
# token kind is one registry entry plus one phase entry below.
_EMITTERS = {
    "adp": (_emit_adp_five, _emit_adp_three, _emit_adp_three),
    "back": (_emit_back_five, None, _emit_back_five),
    "inline": (_emit_inline_five, _emit_inline_three, _emit_inline_se_three),
    "capture": (_emit_capture_five, _emit_capture_three, _emit_capture_se_three),
    "mask": (_emit_mask_five, _emit_mask_three, _emit_mask_se_three),
    "polytail": (_emit_polytail_five, _emit_polytail_three, _emit_polytail_three),
}

# Paired-end phase order (legacy pipeline order). "by_end" pairs adapters on
# both reads (5' front then 3' read-through); "own" emits the read's own 3'
# read-through; "side" emits written-side (left) tokens on both reads before
# right-side tokens, inside each inline/capture/mask phase.
_PAIRED_PHASES = (
    ("adp", "by_end"),
    ("back", "own"),
    ("inline", "side"),
    ("capture", "side"),
    ("mask", "side"),
    ("polytail", "side"),
)

_SINGLE_KINDS = ("adp", "back", "inline", "capture", "mask", "polytail")


def _poly_seq(tok):
    return tok.value * max(tok.options.get("min_len") or MIN_POLY_LEN, 1)


_POLY_HEAD_TRANS = {b: str.maketrans(b + "T", "T" + b) for b in "ACG"}
_POLY_TAIL_TRANS = {b: str.maketrans(b + "A", "A" + b) for b in "CGT"}


def _poly_head_trim_index(seq, base):
    """Index where a 5' run of *base* on *seq* ends (0 = no run to trim).

    Reuses cutadapt's C ``poly_a_trim_index(revcomp=True)`` — the native 5'
    poly-T-head trimmer — by mapping *base*<->T so the run of interest becomes
    a T-head (the mapping is length-preserving, so the returned index applies
    verbatim to the original sequence). C-speed, no Python scan.
    """
    if base == "T":
        return poly_a_trim_index(seq, revcomp=True)
    table = _POLY_HEAD_TRANS.get(base)
    if table is None:
        table = str.maketrans(base + "T", "T" + base)
        _POLY_HEAD_TRANS[base] = table
    return poly_a_trim_index(seq.translate(table), revcomp=True)


def _poly_tail_trim_index(seq, base):
    """Index where the 3'-terminal run of *base* on *seq* begins (``len(seq)``
    when there is no 3' run). Mirrors ``_poly_head_trim_index`` but for the 3'
    end: cutadapt's ``poly_a_trim_index(revcomp=False)`` finds a 3' poly-A
    tail, so we map *base*<->A first (length-preserving)."""
    if base == "A":
        return poly_a_trim_index(seq, revcomp=False)
    table = _POLY_TAIL_TRANS.get(base)
    if table is None:
        table = str.maketrans(base + "A", "A" + base)
        _POLY_TAIL_TRANS[base] = table
    return poly_a_trim_index(seq.translate(table), revcomp=False)


def _mark_poly_front(tokens):
    """Tag the leading 5' homopolymer run (first token, or directly after the
    outer adapter) with ``front`` so it trims anchored (mirrors how ``adp``
    positions its 5' adapter). Any later 5'-side poly run is the 3'-capture
    poly-A after the scaffold and trims rightmost instead."""
    if tokens and tokens[0].kind != "polytail":
        i = 1 if len(tokens) > 1 and tokens[0].kind == "adp" else None
    else:
        i = 0 if tokens and tokens[0].kind == "polytail" else None
    if i is not None and i < len(tokens) and tokens[i].kind == "polytail":
        tokens[i].options = {**tokens[i].options, "front": True}


def _side(tokens, kind):
    return [t for t in tokens if t.kind == kind]


def _chain_emit(items, ctx, r2=False):
    """Emit a chain of modifiers, threading the immediately-preceding adapter
    (identity) into each following emitter so captures/masks can gate on the
    walk having reached them (used by ``--require-cassette`` and the strict
    read-through trimming fix). ``items`` is ``(token, emitter)`` pairs."""
    mods = []
    prev = None
    for t, em in items:
        # An outermost lowercase sequencing primer is skipped entirely: the read
        # starts AFTER it, so it emits no adapter/capture and does NOT gate the
        # downstream UMI/mask (the following token sees prev=None -> unconditional).
        if _is_primer(t):
            continue
        tok = _for_r2(t) if r2 else t
        m = em(tok, ctx, prev)
        adps = getattr(m, "adapters", ())
        if isinstance(adps, (list, tuple)):
            if adps:
                prev = adps[0]
        else:
            it = iter(adps)
            try:
                prev = next(it)
            except StopIteration:
                pass
        mods.append(m)
    return mods


def compile_tokens(
    orientation,
    left,
    right,
    paired=True,
    conditional_cutter=True,
    force_trim_min_length=50,
    force_anywhere=False,
    _plan_out=None,
):
    """Compile the parsed token graph into ``(r1_mods, r2_mods)``.

    Each token describes one physical end of the molecule, so it applies to
    both reads: written-side at the 5' end (FrontAdapter / positive
    unconditional cuts) and mirrored at the other read's 3' end (read-through
    BackAdapter / negative conditional cuts). Phase order matches legacy:
    adapters (front then read-through), explicit back, inline, captures, then
    masks — with written-side (left) tokens before mirrored (right) tokens
    inside the inline/capture/mask phases. R2 is the reverse complement of
    R1's side, read out-to-in (standard Illumina paired-end).

    When BOTH outer adapters are genuine sequencing-site records (a read-plan
    scheme) the per-token both-ends emission is REPLACED by the read-plan
    engine (``readplan.compile_read_plan``): each read starts at the binding
    boundary, read-start cuts are unconditional, and read-through cuts are
    gated on the far binder matching — never on ``len >= 50``.
    """
    ctx = _Ctx(conditional_cutter, force_trim_min_length, force_anywhere)

    if paired and orientation is not None:
        from .readplan import compile_read_plan

        built = compile_read_plan(orientation, left, right, ctx)
        if built is not None:
            r1_mods, r2_mods, plan = built
            if _plan_out is not None:
                _plan_out["plan"] = plan
            # Build the legacy per-token chain for any side that was NOT a read
            # plan (one recognised side coexists with a read-visible other side),
            # so the two mix correctly in the final paired modifier list.
            legacy1 = _compile_legacy_read1(left, right, ctx)
            legacy2 = _compile_legacy_read2(left, right, ctx)
            if plan.r1_is_plan:
                m1 = r1_mods
            else:
                m1 = legacy1
            if plan.r2_is_plan:
                m2 = r2_mods
            else:
                m2 = legacy2
            return m1, m2

    _mark_poly_front(left)
    _mark_poly_front(right)
    rev_right = list(reversed(right))

    if not paired or orientation is None:
        # Single-end: the scheme is a top-strand molecular map of the single
        # read. Left-side tokens are applied 5' -> 3' in written order; the
        # right-side tokens are the molecule's 3' continuation, so they are
        # read from the 3' end inward -- i.e. in REVERSED written order.
        # A recognised R1 site at the left ALSO starts the read downstream, so
        # single-end routing honours a read plan for R1 when present.
        from .readplan import compile_read_plan

        built_se = compile_read_plan(orientation, left, right, ctx)
        # A read plan needs an insert marker to locate the read start; a flat
        # single-end scheme (orientation None, e.g. a legacy TSO primer + barcode
        # read) stays on the legacy per-token path.
        if built_se is not None and orientation is not None and built_se[2].r1_is_plan:
            return built_se[0], []
        r1 = []
        r1.extend(_chain_emit([(t, _EMITTERS[t.kind][0]) for t in left], ctx))
        r1.extend(_chain_emit([(t, _EMITTERS[t.kind][2]) for t in rev_right], ctx))
        return r1, []

    mods1 = _chain_emit([(t, _EMITTERS[t.kind][0]) for t in left], ctx)
    mods1.extend(_chain_emit([(t, _EMITTERS[t.kind][1]) for t in rev_right], ctx))
    mods2 = _chain_emit(
        [(t, (_r2_five_emitter(t.kind))) for t in rev_right], ctx, r2=True
    )
    # Non-front left poly-A mirrors to the RT-primer poly-T head on R2 (after UMI).
    for t in left:
        if t.kind == "polytail" and not t.options.get("front") and t.value == "A":
            mods2.append(_emit_polytail_r2_five(t, ctx))
    mods2.extend(_chain_emit([(t, _EMITTERS[t.kind][1]) for t in left], ctx, r2=True))
    return mods1, mods2


def _scheme_has_readplan(orientation, left, right, ctx=None):
    """True if the scheme resolves to a read plan with at least one recognised
    primer side (used by :meth:`CompiledScheme.r2_arm_adapters` and the
    dry-run / summary reporting)."""
    from .readplan import compile_read_plan

    if ctx is None:
        ctx = _Ctx(True, 50, False)
    built = compile_read_plan(orientation, left, right, ctx)
    return built is not None and (built[2].r1_is_plan or built[2].r2_is_plan)


def _compile_legacy_read1(left, right, ctx):
    """Legacy per-token modifier chain for R1 (used when R1 is NOT a read plan)."""
    rev_right = list(reversed(right))
    mods = _chain_emit([(t, _EMITTERS[t.kind][0]) for t in left], ctx)
    mods.extend(_chain_emit([(t, _EMITTERS[t.kind][1]) for t in rev_right], ctx))
    return mods


def _compile_legacy_read2(left, right, ctx):
    """Legacy per-token modifier chain for R2 (used when R2 is NOT a read plan)."""
    rev_right = list(reversed(right))
    mods = _chain_emit(
        [(t, (_r2_five_emitter(t.kind))) for t in rev_right], ctx, r2=True
    )
    for t in left:
        if t.kind == "polytail" and not t.options.get("front") and t.value == "A":
            mods.append(_emit_polytail_r2_five(t, ctx))
    mods.extend(_chain_emit([(t, _EMITTERS[t.kind][1]) for t in left], ctx, r2=True))
    return mods


def _r2_five_emitter(kind):
    """Five-emitter selection for the R2 (reverse-complement) 5' chain.

    A poly-T on the written right side is the RT-primer/T-cell poly-T that sits
    between the UMI and the insert in the R2 read. After the cassette is
    trimmed the run is the read's (current) 5' head, so it is trimmed through
    the run by cutadapt's native ``PolyATrimmer`` rather than a fixed-length
    adapter (which cannot consume a variable-length run) or a rightmost-search
    adapter (which over-trims T-rich inserts)."""
    if kind == "polytail":
        return _emit_polytail_r2_five
    return _EMITTERS[kind][0]


class _FastSingleEndRenamer:
    """Fast, picklable single-end renamer for the default cutseq templates.

    cutadapt's generic ``Renamer`` builds a full variable dict (comment,
    header, adapter_name, match_sequence, ...) plus a ``SimpleNamespace`` per
    read on every call even when the template uses just
    ``id``/``cut_prefix``/``cut_suffix``. The default cutseq templates only use
    those, so we compute them directly. This is a module-level class (not a
    closure) so it pickles for cutadapt's multiprocessing runner.
    """

    def __init__(self, has_captures):
        self.has_captures = bool(has_captures)
        self._template = "{id}_{cut_prefix}{cut_suffix}" if has_captures else "{id}"

    def __call__(self, read, info):
        read.name = read.name.split(maxsplit=1)[0]
        if self.has_captures:
            p = info.cut_prefix if info.cut_prefix else ""
            s = info.cut_suffix if info.cut_suffix else ""
            read.name = f"{read.name}_{p}{s}"
        return read


class _FastPairedEndRenamer(_mods.PairedEndModifier):
    """Fast, picklable paired-end renamer for the default cutseq templates."""

    def __init__(self, has_captures):
        self.has_captures = bool(has_captures)
        self._template = (
            "{id}_{r1.cut_prefix}{r2.cut_prefix}" if has_captures else "{id}"
        )

    def __call__(self, read1, read2, info1, info2):
        id1 = read1.name.split(maxsplit=1)[0]
        id2 = read2.name.split(maxsplit=1)[0]
        if not self.has_captures:
            read1.name = id1
            read2.name = id2
        else:
            p1 = info1.cut_prefix if info1.cut_prefix else ""
            p2 = info2.cut_prefix if info2.cut_prefix else ""
            read1.name = f"{id1}_{p1}{p2}"
            read2.name = f"{id2}_{p1}{p2}"
        return read1, read2


# --- labeled-capture template engine ----------------------------------------
#
# `--rename` / `--name-format` extends cutadapt's template variables with
# per-capture references so individual captured UMIs / inline barcodes can be
# placed anywhere in the read name, e.g.::
#
#     --rename '{id}_BC1:{1}_BC2:{2}_umi:rc({3})'
#
# - ``{1}`` .. ``{N}``  the i-th captured part, in scheme written order
#   (N-captures and inline barcodes counted together). ``N`` is 1-based.
# - ``{label}``         the capture whose label is ``label`` (YAML ``label:``).
# - transforms may be applied as functions that nest and take numeric
#   arguments: ``rc({1})``, ``upper(RC({1}))``, ``left({2}, 6)``,
#   ``slice({1}, 1, 4)`` ... (see ``_FUNCS`` below).
# - paired mode: ``{r1.1}`` / ``{r2.1}`` force a side; an unprefixed capture
#   resolves to its *anchor* read (left-side captures anchor
#   to R1, right-side to R2) so both mates get the same value.
#
# cutadapt's native variables (``{id} {header} {comment} {cut_prefix}
# {cut_suffix} {adapter_name} {match_sequence} {rc}``) keep working and can be
# mixed in the same template. When no capture reference is used the template is
# left to cutadapt's native renamer (byte-identical); when captures are
# referenced a small internal engine handles them.

# Transform functions usable in --rename/--name-format templates, with the
# number of numeric arguments they take AFTER the capture reference:
#   rc(x)      reverse complement
#   rev(x)     reverse the sequence (no complement)
#   comp(x)    complement only (no reverse)
#   canon(x)   canonical UMI form: lexicographic min(x, rc(x))
#   upper(x)   uppercase
#   lower(x)   lowercase
#   len(x)     length of the capture (as digits)
#   left(x, k)  first k bases (k<0: drop last |k|)
#   right(x, k) last k bases (k<0: drop first |k|)
#   slice(x, a, b) 1-based INCLUSIVE range (Python-style negative allowed)
# All names are case-insensitive and calls may nest: upper(RC({1})).
_FUNCS = {
    "rc": 0,
    "rev": 0,
    "comp": 0,
    "canon": 0,
    "upper": 0,
    "lower": 0,
    "len": 0,
    "left": 1,
    "right": 1,
    "slice": 2,
}
_NATIVE_VARS = frozenset(
    {
        "id",
        "header",
        "comment",
        "cut_prefix",
        "cut_suffix",
        "adapter_name",
        "match_sequence",
        "rc",
    }
)


def _capture_meta(left, right):
    """Return ``(labels, anchors)`` for the scheme's capture/inline parts.

    ``labels`` are the effective capture labels in scheme WRITTEN order (left /
    R1 arm parts first, then right / R2 arm parts). ``anchors`` is ``0`` for a
    part whose anchor read is R1 (left side) and ``1`` for R2 (right side).

    Duplicate labels — explicit or an auto default that collides with an
    explicit one when ``assign_labels`` was bypassed — raise an actionable
    ``ValueError``, so a ``--rename`` template or the default renamer never
    silently overwrites one captured segment with another.
    """
    parts = (left or []) + (right or [])
    caps = [
        t for t in parts
        if t.kind in ("capture", "inline") and not _is_primer(t)
    ]
    labels = [t.label or f"barcode{i + 1}" for i, t in enumerate(caps)]
    seen = {}
    for i, lb in enumerate(labels):
        if lb in seen:
            raise ValueError(
                f"cutseq: duplicate capture/UMI label '{lb}' at scheme capture "
                f"positions {seen[lb] + 1} and {i + 1}; give each captured "
                f"N/inline part a unique 'label:' in the scheme."
            )
        seen[lb] = i
    left_set = set(left or [])
    anchors = [0 if t in left_set else 1 for t in caps]
    return labels, anchors


def _parse_nodes(s):
    """Tokenize a --rename template into a node list.

    Nodes are ``("lit", text)``, ``("ref", varname)`` or
    ``("apply", func, inner)`` where ``func`` is one of the ``_FUNCS`` keys
    (lowercased) and ``inner`` is the balanced string between its parentheses —
    e.g. ``rc({1})`` -> ``("apply", "rc", "{1}")`` or ``upper(RC({1}))`` ->
    ``("apply", "upper", "RC({1})")``.
    """
    nodes = []
    i, n = 0, len(s)
    lit = []

    def flush():
        if lit:
            nodes.append(("lit", "".join(lit)))
            lit.clear()

    while i < n:
        ch = s[i]
        if ch == "{":
            try:
                j = s.index("}", i)
            except ValueError:
                raise ValueError("cutseq: unbalanced '{' in --rename template")
            flush()
            nodes.append(("ref", s[i + 1 : j].strip()))
            i = j + 1
            continue
        # function names are matched case-insensitively (rc / RC / Rc ...)
        # Only recognize transform function names when not preceded by an
        # alphanumeric character so e.g. "xlen({1})" stays literal while
        # "{id}_rc({1})" / "{id}_left({1},6)" still work.
        if i == 0 or not s[i - 1].isalnum():
            low = s[i : i + 16].lower()
            fn = next((f for f in _FUNCS if low.startswith(f + "(")), None)
        else:
            fn = None
        if fn is not None:
            open_p = s.index("(", i)
            depth = 0
            j = open_p
            while j < n:
                if s[j] == "(":
                    depth += 1
                elif s[j] == ")":
                    depth -= 1
                    if depth == 0:
                        break
                j += 1
            if j >= n:
                raise ValueError("cutseq: unbalanced '(' in --rename template")
            flush()
            nodes.append(("apply", fn, s[open_p + 1 : j].strip()))
            i = j + 1
            continue
        lit.append(ch)
        i += 1
    flush()
    return nodes


def _ref_field(varname, xforms, labels, anchors, anchor_label, n_caps, is_paired):
    """Compile one ``{...}`` reference into an internal field.

    Recognizes ``{1}``-style positional captures, capture labels, native
    cutadapt variables, and an optional ``r1.``/``r2.`` side prefix.
    ``xforms`` is a list of ``(name, args)`` transforms already accumulated.
    Returns ``[kind, side, key, xforms]``.
    """
    side = None
    v = varname
    for pre, s in (("r1.", 0), ("r2.", 1)):
        if v.startswith(pre):
            side, v = s, v[len(pre) :]
            break
    if v.isdigit():
        n = int(v) - 1
        if not (0 <= n < n_caps):
            raise ValueError(
                f"cutseq: '{{{varname}}}' references capture {int(v)} but the "
                f"scheme has only {n_caps} capture/inline part(s)."
            )
        if side is None and is_paired:
            side = anchors[n]  # anchor read -> same value on both mates
        return ["capture", side, labels[n], list(xforms)]
    if v in anchor_label:
        if side is None and is_paired:
            side = anchor_label[v]
        return ["capture", side, v, list(xforms)]
    if v in _NATIVE_VARS:
        return [v, side, v, list(xforms)]
    raise ValueError(
        f"cutseq: unknown template variable '{{{varname}}}'; known: "
        f"id, header, comment, cut_prefix, cut_suffix, adapter_name, "
        f"match_sequence, rc, captures as {{1}}..{{{n_caps}}}, or a capture "
        f"label ({', '.join(labels) if labels else 'none'})"
    )


def _compile_apply(node, labels, anchors, anchor_label, n_caps, is_paired):
    """Compile a transform call that may nest or take numeric arguments.

    ``rc({1})``, ``upper(RC({1}))``, ``left({1}, 6)`` ... Transforms compose
    inner-first (outer-last), matching the written nesting order.
    """
    fn, inner = node[1], node[2]
    arity = _FUNCS[fn]
    # Split on top-level commas only so nested multi-arg calls work
    # (e.g. left(slice({1}, 1, 4), 2)).
    parts = []
    depth = 0
    buf = []
    for ch in inner:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
    parts.append("".join(buf).strip())
    if not parts or not parts[0]:
        raise ValueError(
            f"cutseq: '{fn}({inner})' needs a capture reference as its first "
            f"argument, e.g. rc({{1}})"
        )
    first_nodes = _parse_nodes(parts[0])
    if len(first_nodes) == 1 and first_nodes[0][0] == "apply":
        # nested transform: inner(fn) -> compose it, then apply this fn outside
        field = _compile_apply(
            first_nodes[0], labels, anchors, anchor_label, n_caps, is_paired
        )
    elif len(first_nodes) == 1 and first_nodes[0][0] == "ref":
        field = _ref_field(
            first_nodes[0][1], [], labels, anchors, anchor_label, n_caps, is_paired
        )
    else:
        raise ValueError(
            f"cutseq: '{fn}({inner})' first argument must be a single capture "
            f"reference, e.g. rc({{1}})"
        )
    args = []
    for a in parts[1:]:
        try:
            args.append(int(a))
        except ValueError:
            raise ValueError(
                f"cutseq: '{fn}({inner})' argument {a!r} must be an integer"
            )
    if len(args) != arity:
        raise ValueError(
            f"cutseq: '{fn}()' takes {arity} numeric argument(s) after the "
            f"capture, got {len(args)} ({inner})"
        )
    field[3].append((fn, tuple(args)))
    return field


def _compile_nodes(nodes, labels, anchors, anchor_label, n_caps, is_paired):
    """Flatten parsed nodes into ``("lit", text)`` / ``("ref", kind, side,
    key, xforms)`` fields. Returns ``(fields, uses_captures)``."""
    fields = []
    uses = False
    for node in nodes:
        if node[0] == "lit":
            fields.append(("lit", node[1]))
            continue
        if node[0] == "ref":
            f = _ref_field(
                node[1], (), labels, anchors, anchor_label, n_caps, is_paired
            )
        else:
            f = _compile_apply(node, labels, anchors, anchor_label, n_caps, is_paired)
        kind, side, key, xforms = f
        fields.append(("ref", kind, side, key, tuple(xforms)))
        uses = uses or kind == "capture"
    return fields, uses


def _compile_template(template, is_paired, left, right):
    """Parse a --rename template into ``(fields, uses_captures)``.

    The template mixes literal text, cutadapt's native variables, and capture
    references ``{1}``/``{2}`` (or a capture label), optionally transformed by
    ``rc(...)``/``upper(...)``/``lower(...)``. ``uses_captures`` is True when
    any capture part is referenced (this turns on capture recording).
    """
    labels, anchors = _capture_meta(left, right)
    anchor_label = dict(zip(labels, anchors))
    return _compile_nodes(
        _parse_nodes(template),
        labels,
        anchors,
        anchor_label,
        len(labels),
        is_paired,
    )


def _native_value(kind, read, info):
    """Value of a native cutadapt template variable for one read."""
    if kind == "id":
        nm = read.name
        if " " not in nm and "\t" not in nm:
            return nm
        return nm.split(maxsplit=1)[0]
    if kind == "header":
        return read.name
    if kind == "comment":
        nm = read.name
        if " " not in nm and "\t" not in nm:
            return ""
        fields = nm.split(maxsplit=1)
        return fields[1] if len(fields) == 2 else ""
    if kind == "cut_prefix":
        return info.cut_prefix or ""
    if kind == "cut_suffix":
        return info.cut_suffix or ""
    if kind == "adapter_name":
        return info.matches[-1].adapter.name if info.matches else "no_adapter"
    if kind == "match_sequence":
        if not info.matches:
            return ""
        m = info.matches[-1]
        try:
            return m.match_sequence()
        except AttributeError:
            return m.removed_sequence() if hasattr(m, "removed_sequence") else ""
    if kind == "rc":
        return "rc" if getattr(info, "is_rc", False) else ""
    return ""


def _xform_slice(v, args):
    a, b = args
    if a == 0 or b == 0:
        return ""
    n = len(v)
    i = (a - 1) if a > 0 else (n + a)
    j = b if b > 0 else (n + b + 1)
    if i < 0:
        i = 0
    if j < 0:
        j = 0
    return v[i:j]


_XFORM_FUNCS = {
    "rc": lambda v, args: v.translate(_COMP_TABLE)[::-1],
    "rev": lambda v, args: v[::-1],
    "comp": lambda v, args: v.translate(_COMP_TABLE),
    "canon": lambda v, args: min(v, v.translate(_COMP_TABLE)[::-1]),
    "upper": lambda v, args: v.upper(),
    "lower": lambda v, args: v.lower(),
    "len": lambda v, args: str(len(v)),
    "left": lambda v, args: v[: args[0]] if args[0] else "",
    "right": lambda v, args: v[-args[0] :] if args[0] else "",
    "slice": _xform_slice,
}


def _apply_xforms(value, xforms):
    """Apply a list of ``(name, args)`` transforms in order (inner-first).

    Each transform is a plain C-accelerated str operation (translate is C,
    upper/lower are C), dispatched with a single dict lookup. The common
    no-transform case short-circuits without a loop."""
    for name, args in xforms:
        value = _XFORM_FUNCS[name](value, args)
    return value


def _resolve_field_value(kind, key, read, info, caps):
    if kind == "capture":
        return caps.get(key, "")
    return _native_value(kind, read, info)


class _CaptureRenamer:
    def __setstate__(self, state):
        # Spawned workers import grammar with capture recording disabled.
        global _RENAME_NEEDS_CAPTURES
        self.__dict__.update(state)
        _RENAME_NEEDS_CAPTURES = True


class _LabeledRenamer(_CaptureRenamer):
    """Pseudo-renamer (single-end) that resolves a parsed template."""

    def __init__(self, fields, template):
        self._fields = fields
        self._template = template

    def __call__(self, read, info):
        caps = _consume_captures(info)
        parts = []
        for f in self._fields:
            if f[0] == "lit":
                parts.append(f[1])
                continue
            kind, key, xforms = f[1], f[3], f[4]  # side irrelevant single-end
            value = _resolve_field_value(kind, key, read, info, caps)
            parts.append(_apply_xforms(value, xforms) if xforms else value)
        read.name = "".join(parts)
        return read


class _LabeledPairedEndRenamer(_CaptureRenamer, _mods.PairedEndModifier):
    """Paired-end renamer that resolves a parsed template per read."""

    def __init__(self, fields, template):
        self._fields = fields
        self._template = template

    def _render_name(self, profile, local):
        parts = []
        r1p, r2p = profile
        for f in self._fields:
            if f[0] == "lit":
                parts.append(f[1])
                continue
            kind, side, key, xforms = f[1], f[2], f[3], f[4]
            if side == 0:
                read, info, caps = r1p
            elif side == 1:
                read, info, caps = r2p
            else:
                read, info, caps = local
            value = _resolve_field_value(kind, key, read, info, caps)
            parts.append(_apply_xforms(value, xforms) if xforms else value)
        return "".join(parts)

    def __call__(self, read1, read2, info1, info2):
        caps1 = _consume_captures(info1)
        caps2 = _consume_captures(info2)
        r1p = (read1, info1, caps1)
        r2p = (read2, info2, caps2)
        read1.name = self._render_name((r1p, r2p), r1p)
        read2.name = self._render_name((r1p, r2p), r2p)
        return read1, read2


# --- default (no --rename) multisegment renamer ------------------------------
#
# Without ``--rename`` the default must concatenate EVERY captured segment
# (``N`` UMIs + inline barcodes) in scheme WRITTEN order — not the physical
# R2-execution ``cut_prefix``/``cut_suffix`` order that the legacy fast path
# uses. The legacy ``cut_*`` attributes aggregate every trimmed segment in
# whichever order cutadapt walked the arm, which differs from the scheme's
# written order and, for paired libraries, only reflects each mate's 5' trim.
#
# Instead these renamers read the per-read capture registry (see
# ``_record_capture`` / ``_consume_captures``) and assemble it in written order
# using each part's ANCHOR read (left -> R1, right -> R2), so a logical capture
# appears exactly ONCE, never as a read-through mirror duplicate.
#
# Completeness policy (default, all-or-nothing): if ANY required anchor capture
# is missing/incomplete the ENTIRE combined suffix is empty (``id_``) — never a
# partial, plausible-looking concat. This matches the legacy single-capture
# contract (missing -> ``id_``) and keeps a partial barcode from being mistaken
# for a full one. (Explicit ``--rename`` templates keep the ordinary per-slot
# empty-on-missing behaviour.)
#
# Both are module-level classes (not closures) with plain tuple state so they
# pickle for cutadapt's multiprocessing runner.


def _capture_join_template(labels):
    """Human-introspectable template that mirrors the default written-order join."""
    if not labels:
        return "{id}"
    return "{id}_" + "".join("{" + str(i + 1) + "}" for i in range(len(labels)))


class _DefaultMetadataSingleEndRenamer(_CaptureRenamer):
    """Single-end default renamer: join every capture in scheme written order."""

    def __init__(self, labels):
        self._labels = tuple(labels)
        self._template = _capture_join_template(labels)

    def __call__(self, read, info):
        id_ = read.name.split(maxsplit=1)[0]
        caps = _consume_captures(info)
        if not self._labels:
            read.name = id_
            return read
        parts = []
        complete = True
        for label in self._labels:
            value = caps.get(label)
            if not value:
                complete = False
                break
            parts.append(value)
        read.name = f"{id_}_{''.join(parts) if complete else ''}"
        return read


class _DefaultMetadataPairedEndRenamer(_CaptureRenamer, _mods.PairedEndModifier):
    """Paired-end default renamer: join every capture in written order, taking
    each value from its anchor read (left -> R1, right -> R2) so a logical
    capture is written once, not as a read-through mirror duplicate."""

    def __init__(self, labels, anchors):
        self._labels = tuple(labels)
        self._anchors = tuple(anchors)
        self._template = _capture_join_template(labels)

    def __call__(self, read1, read2, info1, info2):
        id1 = read1.name.split(maxsplit=1)[0]
        id2 = read2.name.split(maxsplit=1)[0]
        caps1 = _consume_captures(info1)
        caps2 = _consume_captures(info2)
        if not self._labels:
            read1.name = id1
            read2.name = id2
            return read1, read2
        parts = []
        complete = True
        for label, anchor in zip(self._labels, self._anchors):
            source = caps2 if anchor == 1 else caps1
            value = source.get(label)
            if not value:
                complete = False
                break
            parts.append(value)
        suffix = "".join(parts) if complete else ""
        read1.name = f"{id1}_{suffix}"
        read2.name = f"{id2}_{suffix}"
        return read1, read2


def make_renamer(paired, has_captures=False, name_format=None, left=None, right=None):
    """Native cutadapt renamer. Appends captured ``N`` UMIs to the read name
    only when the scheme declares capture tokens (legacy naming). Single-end
    UMIs sit at the 3' end, so both cut_prefix and cut_suffix are appended.

    ``name_format`` overrides the template entirely. It may reference
    individual captures positionally — ``{1}``, ``{2}`` ... — with transform
    functions (``rc()``, ``upper()``, ``slice()``, ... see the engine docs),
    e.g. ``--rename '{id}_BC1:{1}_BC2:{2}_umi:rc({3})'``. ``left``/``right``
    are the parsed scheme sides, used to resolve captures to their anchor
    read and to build the default multisegment name below.

    When ``left``/``right`` are supplied (the CompiledScheme / CLI path) the
    DEFAULT concatenates ALL capture + inline segments in scheme WRITTEN order
    via the per-read registry, subject to the all-or-nothing completeness
    policy (any required anchor capture missing -> empty suffix, ``id_``). Only
    when the parts are absent (``left is None and right is None``, the legacy
    external API) is the historical ``cut_prefix``/``cut_suffix`` fast path
    used, preserving the ``_template`` contract the existing tests rely on.
    """
    global _RENAME_NEEDS_CAPTURES
    if name_format is not None:
        if not name_format.strip():
            raise ValueError("cutseq: --rename template cannot be empty")
        fields, uses_captures = _compile_template(name_format, paired, left, right)
        if not uses_captures:
            _RENAME_NEEDS_CAPTURES = False
            return (
                _mods.PairedEndRenamer(name_format)
                if paired
                else _mods.Renamer(name_format)
            )
        _RENAME_NEEDS_CAPTURES = True
        if paired:
            return _LabeledPairedEndRenamer(fields, name_format)
        return _LabeledRenamer(fields, name_format)

    # Scheme metadata supplied (CompiledScheme / CLI): default concatenates ALL
    # captured segments (N + inline) in scheme written order. Metadata-free
    # callers (legacy external API) fall through to the fast ``cut_*`` path.
    if left is not None and right is not None:
        labels, anchors = _capture_meta(left, right)
        has_segments = bool(labels)
        _RENAME_NEEDS_CAPTURES = has_segments
        if has_segments:
            if paired:
                return _DefaultMetadataPairedEndRenamer(labels, anchors)
            return _DefaultMetadataSingleEndRenamer(labels)
        return _FastPairedEndRenamer(False) if paired else _FastSingleEndRenamer(False)

    # Metadata-free legacy fallback (existing external API). Keeps the exact
    # historical ``cut_prefix``/``cut_suffix`` fast path and ``_template``.
    _RENAME_NEEDS_CAPTURES = False
    if paired:
        return _FastPairedEndRenamer(has_captures)
    return _FastSingleEndRenamer(has_captures)


class CompiledScheme:
    """A parsed library scheme that compiles lazily to cutadapt modifiers.

    Holds the token graph (``orientation``, ``left``, ``right``) plus the
    compile-affecting settings. ``modifiers()`` builds the cutadapt modifier
    lists for the single/paired pipeline on demand; ``renamer()`` builds the
    native name renamer. Adding a token kind is one entry in ``_EMITTERS``
    plus one phase entry — no changes needed here.
    """

    def __init__(
        self,
        orientation,
        left,
        right,
        conditional_cutter=True,
        force_trim_min_length=50,
        force_anywhere=False,
    ):
        self.orientation = orientation
        self.left = left
        self.right = right
        self.conditional_cutter = conditional_cutter
        self.force_trim_min_length = force_trim_min_length
        self.force_anywhere = force_anywhere
        # Assign capture labels eagerly so dry-run/JSON show what each capture
        # is and so {N} positional references can resolve (labels default to
        # barcode1, barcode2, ...; YAML `label:` fields are preserved).
        assign_labels(self.left + self.right)

    @property
    def has_captures(self):
        return any(t.kind == "capture" for t in self.left + self.right)

    @property
    def has_inline(self):
        return any(t.kind == "inline" for t in self.left + self.right)

    def summary(self):
        """A small JSON-safe dict describing the compiled scheme (used in the
        JSON report's ``barcode`` field)."""
        return {
            "orientation": self.orientation,
            "parts": [
                {"kind": t.kind, "value": t.value, "label": t.label}
                for t in self.left + self.right
            ],
        }

    def modifiers(self, paired=True):
        """Return ``(r1_mods, r2_mods)`` lists of cutadapt modifier callables."""
        cache = getattr(self, "_mods_cache", None)
        if cache is None:
            cache = {}
            self._mods_cache = cache
        if paired in cache:
            return cache[paired]
        plan_out = {}
        mods1, mods2 = compile_tokens(
            self.orientation,
            self.left,
            self.right,
            paired=paired,
            conditional_cutter=self.conditional_cutter,
            force_trim_min_length=self.force_trim_min_length,
            force_anywhere=self.force_anywhere,
            _plan_out=plan_out,
        )
        # Cache the inline-barcode Adapter objects and the exact ReadPlan from
        # THIS compile so inline_adapters() / r2_arm_adapters() return the exact
        # same instances the pipeline uses (Adapter equality is identity-based).
        cache[paired] = (mods1, mods2)
        self._inline_cache = getattr(self, "_inline_cache", {})
        self._inline_cache[paired] = self._collect_inline(mods1, mods2)
        self._plan_cache = getattr(self, "_plan_cache", {})
        self._plan_cache[paired] = plan_out.get("plan")
        return mods1, mods2

    @staticmethod
    def _collect_inline(mods1, mods2):
        def _grab(mods):
            out = []
            for m in mods:
                if getattr(m, "_is_inline", False):
                    out.extend(getattr(m, "adapters", ()))
            return out

        return _grab(mods1), _grab(mods2)

    def renamer(self, paired=True, name_format=None):
        """Return a renamer (see ``make_renamer``). ``name_format`` may
        reference individual captures such as ``{1}`` / ``rc({1})``."""
        return make_renamer(
            paired, self.has_captures, name_format, left=self.left, right=self.right
        )

    def inline_adapters(self, paired=True):
        """Return ``(r1_adps, r2_adps)`` — the inline-barcode Adapter objects
        used by the compiled 5' AdapterCutter steps (empty lists if the scheme
        has no inline barcodes). These are the exact objects recorded in
        ``info.matches``, so they can drive ``--ensure-inline-barcode``
        filtering without re-deriving sequence identity."""
        cache = getattr(self, "_inline_cache", {})
        if paired not in cache:
            self.modifiers(paired)
        return cache[paired]

    def r2_arm_adapters(self, paired=True):
        """The Adapter objects of the R2 5' arm (the spatial barcode cassette:
        for DBiT-style schemes, handle -> barcode -> linker -> barcode ->
        linker -> UMI, read out on R2). Taken from the *same* cached compile
        the pipeline uses, so identity-based ``info.matches`` checks work.
        Returns ``[]`` for single-end (no R2).

        For a read-plan scheme this returns the R2 own-arm read-visible
        milestone adapters (the insert-adjacent adapter/linker the R2 arm must
        actually carry), so ``--require-cassette``/``NoCassette`` checks real
        own-arm milestones rather than blankly assuming the cassette is absent.
        """
        if not paired or not self.right:
            return []
        mods1, mods2 = self.modifiers(paired)
        plan = getattr(self, "_plan_cache", {}).get(paired)
        if plan is not None and plan.r2_is_plan:
            # Return the EXACT cached executor own-arm (read-start) adapter
            # objects the R2 read actually matches with, so NoCassette compares
            # operation identity (a same-sequence read-through of the opposite
            # arm must NOT satisfy a missing own scaffold).
            out = list(getattr(plan, "r2_own_arm_adapters", []) or [])
            return out
        out = []
        for m in mods2[: len(self.right)]:
            adps = getattr(m, "adapters", ())
            if isinstance(adps, (list, tuple)):
                if adps:
                    out.append(adps[0])
            else:
                try:
                    out.append(next(iter(adps)))
                except StopIteration:
                    pass
        return out


def rc(seq):
    return _rc(seq)


def _for_r2(tok):
    """Return the token as it should be applied to R2 (reverse-complemented).

    R2 is the RC of the top-strand 3' side, so adapters/inline barcodes are
    reverse-complemented. Captures (N) and masks (X) are length-based and RC is
    the identity for them; poly tails are unchanged.
    """
    if tok.kind in ("adp", "back", "inline"):
        return _Token(tok.kind, _rc(tok.value), tok.label, options=tok.options)
    return tok


# Base-complement translation table (built once; str.translate is a C call).
_COMP_TABLE = str.maketrans("ACGTacgt", "TGCAtgca")


def _rc(seq):
    return str(seq).translate(_COMP_TABLE)[::-1]


def build_modifiers(
    scheme, paired=True, conditional_cutter=True, force_trim_min_length=50,
):
    """Compile a library-grammar scheme into ``(r1_mods, r2_mods, orientation)``."""
    orientation, left, right = parse_scheme(scheme)
    return build_modifiers_from_parts(
        orientation,
        left,
        right,
        paired,
        conditional_cutter,
        force_trim_min_length,
    )


def build_modifiers_from_parts(
    orientation,
    left,
    right,
    paired=True,
    conditional_cutter=True,
    force_trim_min_length=50,
):
    """Compile parsed part tokens into ``(r1_mods, r2_mods, orientation)``."""
    assign_labels(left + right)
    r1, r2 = compile_tokens(
        orientation, left, right, paired, conditional_cutter, force_trim_min_length,
    )
    return r1, r2, orientation


def load_scheme_file(path):
    """Load a ``-A`` scheme value: a built-in / inline string or a YAML file.

    Returns ``(is_yaml, value)`` where ``value`` is either the scheme string or
    the ``(orientation, left, right)`` token triple.
    """
    p = path if isinstance(path, (str, bytes)) else ""
    low = str(p).lower()
    if low.endswith((".yaml", ".yml")):
        if not Path(p).exists():
            raise ValueError(f"cutseq: YAML scheme file not found: {p}")
        try:
            import yaml
        except ImportError:  # pragma: no cover
            raise ValueError("cutseq: YAML scheme files require 'pyyaml'")
        with open(p, "r", encoding="utf-8") as fh:
            data = yaml.safe_load(fh)
        return True, parse_scheme_parts(data)
    if isinstance(p, str):
        try:
            existing = Path(p).exists()
        except OSError:
            existing = False
        if existing:
            try:
                import yaml
            except ImportError:  # pragma: no cover
                raise ValueError("cutseq: YAML scheme files require 'pyyaml'")
            with open(p, "r", encoding="utf-8") as fh:
                data = yaml.safe_load(fh)
            return True, parse_scheme_parts(data)
    return False, path
