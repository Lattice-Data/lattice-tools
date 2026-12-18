"""Hash identifier per sample for sci (plate) experiments.

Maps each ``sample_name`` of a Lattice metadata sheet to the name the lab's hash
matrix uses for that sample, by way of the lab's hash sample sheets in S3.
See ``README.md`` in this folder.
"""

# Every file this package reads or writes is UTF-8, stated at each call. The
# machine's default encoding is never used: hash names can carry Greek letters.
ENCODING = "utf-8"
