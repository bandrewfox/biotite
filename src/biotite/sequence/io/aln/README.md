# README for the aln Package

The `aln` package provides functionality for importing and exporting Clustal formatted alignment objects. It includes the `ClustalFile` class for handling Clustal files and conversion functions for transforming between Clustal format and other sequence alignment formats.

## ClustalFile Class

The `ClustalFile` class allows you to read from and write to Clustal formatted alignment files. It provides a dictionary-like interface for accessing alignment entries.

### Example Usage

```python
from io.aln.file import ClustalFile

# Create a ClustalFile object
clustal_file = ClustalFile()

# Read a Clustal file
clustal_file.read("example.clustal")

# Access alignment entries
for index in range(len(clustal_file)):
    print(clustal_file[index])

# Modify an entry
clustal_file[0] = "New alignment entry"

# Write to a Clustal file
clustal_file.write("output.clustal")
```

## Conversion Functions

The package also includes functions to convert between Clustal format and other formats, such as FASTA.

### Example Conversion

```python
from io.aln.convert import clustal_to_fasta, fasta_to_clustal

# Convert Clustal to FASTA
fasta_data = clustal_to_fasta("example.clustal")

# Convert FASTA to Clustal
clustal_data = fasta_to_clustal("example.fasta")
```

## Installation

To use the `aln` package, ensure that it is included in your Python path. You can then import the necessary classes and functions as shown in the examples above.

## License

This package is distributed under the 3-Clause BSD License. Please see the LICENSE file for more information.