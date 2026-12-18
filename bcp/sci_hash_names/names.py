"""The dot rule that turns a hash sample sheet name into a hash identifier."""

from __future__ import annotations

import re

# Every character that is not a letter or a digit becomes a dot. ``\w`` on a
# Python 3 ``str`` pattern is Unicode-aware, so letters of any alphabet are
# kept (``17β-estradiol`` -> ``17β.estradiol``). ``\w`` also matches ``_``,
# which must become a dot, hence the second branch. Names that start with a
# digit are left as they are: no prefix is added.
_NOT_LETTER_OR_DIGIT = re.compile(r"[^\w]|_")


def dot_name(name: str) -> str:
    """Return the hash identifier for a hash sample sheet name."""
    return _NOT_LETTER_OR_DIGIT.sub(".", name)


def has_non_ascii(text: str) -> bool:
    """True when ``text`` has a character outside plain ASCII."""
    return not text.isascii()
