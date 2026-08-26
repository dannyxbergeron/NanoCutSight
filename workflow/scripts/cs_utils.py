"""Shared helpers for the mutation/base-statistics scripts.

``iterate_cs_tags`` parses a minimap2 ``cs:Z:`` long-form tag into a stream of
normalized events, and ``read_fasta`` reads a single-record reference FASTA.
Centralizing these removes three near-identical copies of the cs parser and
four copies of the FASTA reader that previously lived in the individual
scripts.

Note: ``get_wt_percentage.py`` intentionally keeps its own parser. Its
reference-position accounting for substitutions differs from the one here, and
changing it would alter the published wild-type-percentage numbers.
"""


# minimap2 long-form ``cs`` tag operators: ``=`` (match, followed by the actual
# bases), ``*`` (substitution, two bases), ``-`` (deletion), ``+`` (insertion).
_CS_FLAGS = frozenset('=*-+')


def iterate_cs_tags(start, cs):
    """Yield normalized events from a minimap2 ``cs:Z:`` long-form tag.

    Parameters
    ----------
    start : int
        0-based reference start position of the alignment (PAF column 8).
    cs : str
        The ``cs`` tag content with the ``cs:Z:`` prefix already stripped.

    Yields
    ------
    tuple
        One tuple per alignment event:

        * ``('match', ref_pos, base)``        - one per matched base
        * ``('sub', ref_pos, query_base)``    - one per substitution
          (``query_base`` upper-cased)
        * ``('del', start_ref_pos, seq)``     - one per deletion run
          (``start_ref_pos`` is the first deleted reference base)
        * ``('ins', ref_pos, seq)``           - one per insertion run
          (``ref_pos`` is the last reference base before the insertion)

    A substitution advances the reference position by one and consumes two cs
    characters, matching the original per-script parsers.
    """
    ref_pos = start
    read_pos = 0
    n = len(cs)
    cur_flag = '='
    run_seq = []          # buffered bases of the current '-' / '+' run
    run_start = ref_pos   # reference position where the current run began

    while read_pos < n:
        char = cs[read_pos]
        if char in _CS_FLAGS:
            # A new operator ends the previous indel run.
            if cur_flag == '-' and run_seq:
                yield ('del', run_start, ''.join(run_seq))
            elif cur_flag == '+' and run_seq:
                yield ('ins', run_start, ''.join(run_seq))
            cur_flag = char
            run_seq = []
            run_start = ref_pos
        elif cur_flag == '=':
            yield ('match', ref_pos, char)
            ref_pos += 1
        elif cur_flag == '*':
            yield ('sub', ref_pos, cs[read_pos + 1].upper())
            ref_pos += 1
            read_pos += 1            # consume the query-base character
        elif cur_flag == '-':
            run_seq.append(char)
            ref_pos += 1
        elif cur_flag == '+':
            run_seq.append(char)
        read_pos += 1

    # Trailing indel run at the end of the tag.
    if cur_flag == '-' and run_seq:
        yield ('del', run_start, ''.join(run_seq))
    elif cur_flag == '+' and run_seq:
        yield ('ins', run_start, ''.join(run_seq))


def read_fasta(path, prepend_dash=False):
    """Read a single-record FASTA and return its sequence as a string.

    Header lines (starting with ``>``) are skipped and all remaining lines are
    concatenated. If ``prepend_dash`` is true, a ``-`` is prepended so that
    1-based positions can be indexed directly (``seq[1]`` is the first base);
    this mirrors the convention used by ``extract_mutations.py``.
    """
    with open(path, 'r') as f:
        bases = [line.strip() for line in f if not line.startswith('>')]
    seq = ''.join(bases)
    if prepend_dash:
        seq = '-' + seq
    return seq
