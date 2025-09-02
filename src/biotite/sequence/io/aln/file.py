# This source code is part of the Biotite package and is distributed
# under the 3-Clause BSD License. Please see 'LICENSE.rst' for further
# information.

__name__ = "biotite.sequence.io.aln"
__author__ = "Patrick Kunzmann"
__all__ = ["ClustalFile"]

from collections import OrderedDict
from collections.abc import MutableMapping
from biotite.file import InvalidFileError, TextFile, wrap_string

class ClustalFile(TextFile, MutableMapping):
    """
    This class represents a file in Clustal ALN format.

    A Clustal file contains a header line, followed by blocks of aligned
    sequences. Each sequence is identified by a name, and the alignment
    is represented as blocks of lines.

    This class is used in a dictionary-like manner, implementing the
    :class:`MutableMapping` interface:
    Sequence names are used as keys, and strings containing the aligned
    sequences are the corresponding values.

    Parameters
    ----------
    chars_per_line : int, optional
        The number of characters in a line containing sequence data
        after which a line break is inserted when writing.
        Default is 60.

    Examples
    --------
    >>> file = ClustalFile()
    >>> file["seq1"] = "ATGC--A"
    >>> file["seq2"] = "ATGCGGA"
    >>> print(file["seq1"])
    ATGC--A
    >>> print(dict(file.items()))
    {'seq1': 'ATGC--A', 'seq2': 'ATGCGGA'}
    >>> file.write("test.aln")
    """

    def __init__(self, chars_per_line=60):
        super().__init__()
        self._chars_per_line = chars_per_line
        self._entries = OrderedDict()

    @classmethod
    def read(cls, file, chars_per_line=60):
        """
        Read a Clustal ALN file.

        Parameters
        ----------
        file : file-like object or str
            The file to be read.
            Alternatively a file path can be supplied.
        chars_per_line : int, optional
            The number of characters in a line containing sequence data
            after which a line break is inserted when writing.
            Default is 60.

        Returns
        -------
        file_object : ClustalFile
            The parsed file.
        """
        file = super().read(file, chars_per_line)
        file._find_entries()
        return file

    def __setitem__(self, header, seq_str):
        if not isinstance(header, str):
            raise IndexError("'ClustalFile' only supports sequence name strings as keys")
        if not isinstance(seq_str, str):
            raise TypeError("'ClustalFile' only supports sequence strings as values")
        self._entries[header] = seq_str

    def __getitem__(self, header):
        if not isinstance(header, str):
            raise IndexError("'ClustalFile' only supports sequence name strings as keys")
        return self._entries[header]

    def __delitem__(self, header):
        del self._entries[header]

    def __len__(self):
        return len(self._entries)

    def __iter__(self):
        return iter(self._entries)

    def __contains__(self, identifier):
        return identifier in self._entries

    def _find_entries(self):
        """
        Parse the lines of the Clustal file and fill _entries.
        """
        # Skip first line(s) which are blank or start with CLUSTAL
        lines = [line.rstrip("\n") for line in self.lines if line.strip()]
        if not lines or not lines[0].upper().startswith("CLUSTAL"):
            raise InvalidFileError("First line of file does not start with 'CLUSTAL'")
        seq_dict = OrderedDict()
        # Remove CLUSTAL and blank lines
        block_lines = [line for line in lines[1:] if line.strip() and not line.startswith(" ") and not line.startswith("*")]
        # Parse blocks
        # while block_lines:
        #     block = []
        #     # Find next block (separated by blank lines)
        #     while block_lines and block_lines[0].strip():
        #         block.append(block_lines.pop(0))
        #     while block_lines and not block_lines[0].strip():
        #         block_lines.pop(0)
            # Parse lines in block
        for line in block_lines:
            parts = line.split()
            if len(parts) < 2:
                continue
            name, seq = parts[0], parts[1]
            if name not in seq_dict:
                seq_dict[name] = []
            seq_dict[name].append(seq)
        # Concatenate blocks
        self._entries = OrderedDict((name, "".join(seq_list)) for name, seq_list in seq_dict.items())

    def write(self, file):
        """
        Write the alignment data to a Clustal ALN file.

        Parameters
        ----------
        file : file-like object or str
            The file to be written to.
            Alternatively a file path can be supplied.
        """
        # Prepare blocks
        names = list(self._entries.keys())
        seqs = list(self._entries.values())
        aln_len = max(len(seq) for seq in seqs) if seqs else 0
        block_size = self._chars_per_line
        lines = ["CLUSTAL W alignment\n"]
        for block_start in range(0, aln_len, block_size):
            for name, seq in zip(names, seqs):
                block_seq = seq[block_start:block_start+block_size]
                lines.append(f"{name} {block_seq}")
            lines.append("")  # Blank line between blocks
        self.lines = lines
        super().write(file)
