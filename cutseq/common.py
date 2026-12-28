import logging
from functools import lru_cache
from importlib import resources

try:
    import tomllib  # Python 3.11+
except ImportError:
    import tomli as tomllib  # Python < 3.11

# This is the common module for cutseq
# It will contain shared classes and functions


@lru_cache(maxsize=1)
def _load_adapter_meta() -> dict:
    """Load the full adapters.toml (all sections + fields)."""
    try:
        return tomllib.loads(
            resources.files("cutseq")
            .joinpath("adapters.toml")
            .read_text(encoding="utf-8")
        )
    except Exception as e:
        logging.error(f"Error loading or parsing 'adapters.toml': {e}")
        raise e


def _resolve_alias(adapter_info: dict, name: str):
    """Follow ``alias_of`` chains safely (cycle-protected). Returns target dict
    with a ``scheme`` key, or ``None`` if dangling/cyclic."""
    seen = set()
    cur = name
    while cur and cur not in seen:
        seen.add(cur)
        entry = adapter_info.get(cur)
        if not isinstance(entry, dict):
            return None
        if "scheme" in entry:
            return entry
        cur = entry.get("alias_of")
    return None


def load_adapters() -> dict:
    """Loads adapter definitions from the 'adapters.toml' file.

    Each ``[NAME]`` section with a ``scheme`` becomes a built-in name.
    A section with only ``alias_of = "TARGET"`` (and no scheme) resolves to
    the target's scheme (following multi-hop chains), so legacy names keep
    working after renames. Dangling or cyclic aliases are skipped safely.
    """
    adapter_info = _load_adapter_meta()
    out = {}
    for k, v in adapter_info.items():
        if not isinstance(v, dict):
            continue
        if "scheme" in v:
            out[k] = v["scheme"]
        elif v.get("alias_of"):
            tgt = _resolve_alias(adapter_info, v["alias_of"])
            if tgt is not None:
                out[k] = tgt["scheme"]
            else:
                logging.warning(
                    f"Skipping dangling/cyclic adapter alias '{k}' -> '{v.get('alias_of')}'"
                )
    return out


@lru_cache(maxsize=1)
def load_adapters_no_auto_inline() -> frozenset:
    """Names of built-in schemes that must skip inline-barcode auto-detection.

    Migrated SCG/seqspec schemes are fully typed (barcode/UMI/adapter roles
    are explicit in the grammar), so cutseq's ``auto_inline`` heuristic — which
    reclassifies an uppercase run between two sequencing primers as an inline
    barcode — would mislabel genuine structural linkers. Each such scheme
    declares ``auto_inline = false`` in adapters.toml; this returns the set of
    uppercased names that carry that flag (resolving ``alias_of`` chains).
    """
    adapter_info = _load_adapter_meta()
    out = set()
    for k, v in adapter_info.items():
        if not isinstance(v, dict):
            continue
        marked = v.get("auto_inline") is False
        if marked and "scheme" in v:
            out.add(k.upper())
        elif marked and v.get("alias_of"):
            tgt = _resolve_alias(adapter_info, v["alias_of"])
            if tgt is not None:
                out.add(k.upper())
    return frozenset(out)


BUILDIN_ADAPTERS = load_adapters()

_FQ_SUFFIXES = tuple(
    f"{base}.{ext}".lower()
    for ext in (
        "fastq.gz", "fq.gz", "fastq.bz2", "fq.bz2", "fastq.xz", "fq.xz",
        "fastq", "fq", "fasta.gz", "fa.gz", "fasta", "fa",
    )
    for base in ("_R1_001", "_R2_001", "_R1", "_R2", "_1", "_2", "")
)


def remove_fq_suffix(f):
    """
    Removes common FASTQ/FASTA file extensions from a filename.

    This function attempts to remove suffixes like '_R1.fastq.gz', '.fq',
    '.fq.bz2', '.fa.gz', etc., to derive a base filename. It prioritizes
    longer, more specific suffixes and matches case-insensitively.
    """
    low = f.lower()
    for suffix in _FQ_SUFFIXES:
        if low.endswith(suffix):
            return f[: len(f) - len(suffix)]
    return f


def print_builtin_adapters():
    """
    Print all built-in adapter names and their schemes in a well-organized, pretty table.
    """
    from textwrap import wrap

    if not BUILDIN_ADAPTERS:
        print("\nNo built-in adapter schemes found.\n")
        return

    meta = _load_adapter_meta()
    labels = {}
    for name in BUILDIN_ADAPTERS:
        entry = meta.get(name, {})
        if entry.get("alias_of"):
            labels[name] = f"{name}  (alias -> {entry['alias_of']})"
        else:
            labels[name] = name

    print("\nBuilt-in adapter schemes:\n")
    # Find the max width for name and scheme for alignment
    max_name_len = max(len(labels[n]) for n in BUILDIN_ADAPTERS)
    max_scheme_len = max(len(scheme) for scheme in BUILDIN_ADAPTERS.values())
    # Header
    print(f"{'Name'.ljust(max_name_len)}   {'Scheme'}")
    print(f"{'-' * max_name_len}   {'-' * max(30, min(max_scheme_len, 100))}")
    # Print each adapter, wrapping long schemes
    for name, scheme in BUILDIN_ADAPTERS.items():
        wrapped_scheme = wrap(scheme, width=100)
        print(f"{labels[name].ljust(max_name_len)}   {wrapped_scheme[0]}")
        for cont in wrapped_scheme[1:]:
            print(f"{' ' * max_name_len}   {cont}")
    print(
        "\nUse the adapter name or a custom grammar scheme with -A/--adapter-scheme (-a is an alias).\n"
    )
