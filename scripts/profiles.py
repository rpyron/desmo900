"""FASTA and nucleotide profile helpers shared by locus matching and merging."""
import numpy as np


def records(data):
    names, seqs = [], []
    for entry in data.strip().split(b'>')[1:]:
        header, *lines = entry.splitlines()
        names.append(header.decode().strip())
        seqs.append(b''.join(lines).upper())
    if not names or len(names) != len(set(names)) or len(set(map(len, seqs))) != 1:
        raise ValueError("Expected an aligned FASTA with unique headers")
    matrix = np.frombuffer(b''.join(seqs), dtype='S1').reshape(len(names), -1)
    return names, matrix


def consensus(matrix):
    counts = np.array([(matrix.view('u1') == b).sum(axis=0) for b in b'ACGT'])
    letters = np.frombuffer(b'ACGT', dtype='S1')[counts.argmax(axis=0)]
    letters[counts.max(axis=0) == 0] = b'N'
    return letters.tobytes()
