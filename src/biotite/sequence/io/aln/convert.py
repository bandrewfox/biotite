
# This source code is part of the Biotite package and is distributed
# under the 3-Clause BSD License. Please see 'LICENSE.rst' for further
# information.

__name__ = "biotite.sequence.io.aln"
__author__ = "Patrick Kunzmann"

from collections import OrderedDict
from biotite.sequence.io import fasta
from biotite.sequence.io.fasta.convert import _convert_to_sequence

__all__ = [
	"get_sequence",
	"get_sequences",
	"set_sequence",
	"set_sequences",
	"get_alignment",
	"set_alignment",
]


def get_sequence(aln_file, header=None, seq_type=None):
	"""
	same as fasta.get_sequence() except it removes gaps before converting to seqs
	"""
	if header is not None:
		seq_str = aln_file[header]
	else:
		seq_str = None
		for seq_str in aln_file.values():
			break
		if seq_str is None:
			raise ValueError("File does not contain any sequences")
	return _convert_to_sequence(seq_str.replace("-", ""), seq_type)


def get_sequences(aln_file, seq_type=None):
	"""
	same as fasta.get_sequences() except it removes gaps before converting to seqs
	"""
	seq_dict = OrderedDict()
	for header, seq_str in aln_file.items():
		seq_dict[header] = _convert_to_sequence(seq_str.replace("-", ""), seq_type)
	return seq_dict


def set_sequence(aln_file, sequence, header=None, as_rna=False):
	fasta.set_sequence(aln_file, sequence, header, as_rna)


def set_sequences(aln_file, sequence_dict, as_rna=False):
	fasta.set_sequences(aln_file, sequence_dict, as_rna)


def get_alignment(aln_file, additional_gap_chars=('_',), seq_type=None):
	return fasta.get_alignment(aln_file, additional_gap_chars, seq_type)


def set_alignment(aln_file, alignment, seq_names):
	fasta.set_alignment(aln_file, alignment, seq_names)
