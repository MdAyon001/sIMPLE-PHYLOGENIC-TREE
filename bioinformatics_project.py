""""
Bioinformatics Project: Phylogenetic Analysis of Orchid ITS Sequences
-------------------------------------------------------------------

This script performs a simple phylogenetic analysis of internal transcribed
spacer (ITS) sequences from several orchid species.  ITS regions lie between
the 18S, 5.8S and 28S ribosomal RNA genes and exhibit enough variability to
resolve evolutionary relationships among closely related species.  They are
commonly used in molecular phylogenetics because they are easy to amplify
using conserved flanking primers and they accumulate mutations quickly【705427045146248†L166-L179】.

The data used here originates from the ``ls_orchid.fasta`` example in the
Biopython documentation.  Each record contains the ITS1, 5.8S and ITS2
regions for a species in the genus ``Cypripedium`` (lady slipper orchids).  To
keep the analysis tractable for a beginner‐level project, only the first
eight sequences are included.  See the Biopython source tree for the full
dataset.

Steps performed in this script:

1.  Define the FASTA records for eight orchid species as a multi-line
    string and write them to a local FASTA file.  Each record contains
    a header with the GenBank accession and a brief description, followed by
    the nucleotide sequence.
2.  Use Biopython's ``SeqIO`` parser to read the FASTA file into a list of
    ``SeqRecord`` objects.
3.  Compute pairwise evolutionary distances between all sequences.  This is
    done by aligning each pair with a simple global alignment scoring matches
    as 1 and mismatches/gaps as 0.  The distance is defined as
    ``1 - (identity)`` where ``identity = matches/alignment_length``.
4.  Construct a phylogenetic tree from the distance matrix using the
    Neighbor Joining algorithm (a popular method that does not assume a
    constant evolutionary rate) via Biopython's ``DistanceTreeConstructor``.
5.  Output a textual representation of the tree and also render it to a
    PNG image using ``matplotlib`` and ``Bio.Phylo``.  The figure is saved
    to ``phylo_tree.png`` in the current directory.

The resulting tree illustrates how the sequences cluster based on their
sequence similarity.  Closely related species appear on neighbouring
branches, while more divergent sequences are placed further apart.  This
project demonstrates basic skills in sequence parsing, pairwise alignment,
distance matrix calculation and tree construction using Python.  It can be
extended by including more taxa, experimenting with different alignment
parameters, or applying alternative tree-building methods.
"""

from __future__ import annotations

import os
from typing import List

from Bio import SeqIO, pairwise2, Phylo
from Bio.SeqRecord import SeqRecord
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
import matplotlib.pyplot as plt


def write_fasta(filename: str) -> None:
    """Write the sample orchid sequences to a FASTA file.

    The sequences are defined inline to avoid any network dependencies.  Each
    record contains the ITS1, 5.8S rRNA and ITS2 regions for a single
    species.  If the file already exists it will be overwritten.

    Args:
        filename: Path to the FASTA file to create.
    """
    fasta_content = """
>gi|2765658|emb|Z78533.1|CIZ78533 C.irapeanum 5.8S rRNA gene and ITS1 and ITS2 DNA
CGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTGATGAGACCGTGGAATAAACGATCGAGTG
AATCCGGAGGACCGGTGTACTCAGCTCACCGGGGGCATTGCTCCCGTGGTGACCCTGATTTGTTGTTGGG
CCGCCTCGGGAGCGTCCATGGCGGGTTTGAACCTCTAGCCCGGCGCAGTTTGGGCGCCAAGCCATATGAA
AGCATCACCGGCGAATGGCATTGTCTTCCCCAAAACCCGGAGCGGCGGCGTGCTGTCGCGTGCCCAATGA
ATTTTGATGACTCTCGCAAACGGGAATCTTGGCTCTTTGCATCGGATGGAAGGACGCAGCGAAATGCGAT
AAGTGGTGTGAATTGCAAGATCCCGTGAACCATCGAGTCTTTTGAACGCAAGTTGCGCCCGAGGCCATCA
GGCTAAGGGCACGCCTGCTTGGGCGTCGCGCTTCGTCTCTCTCCTGCCAATGCTTGCCCGGCATACAGCC
AGGCCGGCGTGGTGCGGATGTGAAAGATTGGCCCCTTGTGCCTAGGTGCGGCGGGTCCAAGAGCTGGTGT
TTTGATGGCCCGGAACCCGGCAAGAGGTGGACGGATGCTGGCAGCAGCTGCCGTGCGAATCCCCCATGTT
GTCGTGCTTGTCGGACAGGCAGGAGAACCCTTCCGAACCCCAATGGAGGGCGGTTGACCGCCATTCGGAT
GTGACCCCAGGTCAGGCGGGGGCACCCGCTGAGTTTACGC
>gi|2765657|emb|Z78532.1|CCZ78532 C.californicum 5.8S rRNA gene and ITS1 and ITS2 DNA
CGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTGTTGAGACAACAGAATATATGATCGAGTG
AATCTGGAGGACCTGTGGTAACTCAGCTCGTCGTGGCACTGCTTTTGTCGTGACCCTGCTTTGTTGTTGG
GCCTCCTCAAGAGCTTTCATGGCAGGTTTGAACTTTAGTACGGTGCAGTTTGCGCCAAGTCATATAAAGC
ATCACTGATGAATGACATTATTGTCAGAAAAAATCAGAGGGGCAGTATGCTACTGAGCATGCCAGTGAAT
TTTTATGACTCTCGCAACGGATATCTTGGCTCTAACATCGATGAAGAACGCAGCTAAATGCGATAAGTGG
TGTGAATTGCAGAATCCCGTGAACCATCGAGTCTTTGAACGCAAGTTGCGCTCGAGGCCATCAGGCTAAG
GGCACGCCTGCCTGGGCGTCGTGTGTTGCGTCTCTCCTACCAATGCTTGCTTGGCATATCGCTAAGCTGG
CATTATACGGATGTGAATGATTGGCCCCTTGTGCCTAGGTGCGGTGGGTCTAAGGATTGTTGCTTTGATG
GGTAGGAATGTGGCACGAGGTGGAGAATGCTAACAGTCATAAGGCTGCTATTTGAATCCCCCATGTTGTT
GTATTTTTTCGAACCTACACAAGAACCTAATTGAACCCCAATGGAGCTAAAATAACCATTGGGCAGTTGA
TTTCCATTCAGATGCGACCCCAGGTCAGGCGGGGCCACCCGCTGAGTTGAGGC
>gi|2765656|emb|Z78531.1|CFZ78531 C.fasciculatum 5.8S rRNA gene and ITS1 and ITS2 DNA
CGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTGTTGAGACAGCAGAACATACGATCGAGTG
AATCCGGAGGACCCGTGGTTACACGGCTCACCGTGGCTTTGCTCTCGTGGTGAACCCGGTTTGCGACCGG
GCCGCCTCGGGAACTTTCATGGCGGGTTTGAACGTCTAGCGCGGCGCAGTTTGCGCCAAGTCATATGGAG
CGTCACCGATGGATGGCATTTTTGTCAAGAAAAACTCGGAGGGGCGGCGTCTGTTGCGCGTGCCAATGAA
TTTATGACGACTCTCGGCAACGGGATATCTGGCTCTTGCATCGATGAAGAACGCAGCGAAATGCGATAAG
TGGTGTGAATTGCAGAATCCCGCGAACCATCGAGTCTTTGAACGCAAGTTGCGCCCGAGGCCATCAGGCT
AAGGGCACGCCTGCCTGGGCGTCGTGTGCTGCGTCTCTCCTGATAATGCTTGATTGGCATGCGGCTAGTC
TGTCATTGTGAGGACGTGAAAGATTGGCCCCTTGCGCCTAGGTGCGGCGGGTCTAAGCATCGGTGTTCTG
ATGGCCCGGAACTTGGCAGTAGGTGGAGGATGCTGGCAGCCGCAAGGCTGCCGTTCGAATCCCCCGTGTT
GTCGTACTCGTCAGGCCTACAGAAGAACCTGTTTGAACCCCCAGTGGACGCAAAACCGCCCTCGGGCGGT
GATTTCCATTCAGATGCGACCCCAGTCAGGCGGGCCACCCGTGAGTAA
>gi|2765655|emb|Z78530.1|CMZ78530 C.margaritaceum 5.8S rRNA gene and ITS1 and ITS2 DNA
CGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTGTTGAAACAACATAATAAACGATTGAGTG
AATCTGGAGGACTTGTGGTAATTTGGCTCGCTAGGGATATCCTTTTGTGGTGACCATGATTTGTCATTGG
GCCTCATTGAGAGCTTTCATGGCGGGTTTGAACCTCTAGCACGGTCCAGTTTGCACCAAGGTATATAAAG
AATCACCGATGAATGACATTATTGCCCCACACAACGTCGGAGGTGTGGTGTGTTAATGTTCATTCCAATG
AATTTTGATGACTCTCGGCAGACGGATATCTTGACTCTTGCATCGATGAAGAACGCACCGAAATGTGATA
AGTGGTGTGAATTGCAGAATCCCGTGAACCATCGAGTCTTTGAACGCAAGTTGCGCCCGAGGCCATCAGG
CTAAGGGCACGCCTGCCTGGGCGTCGTATGTTTTATCTCTCCTTCCAATGCTTGTCCAGCATATAGCTAG
GCCATCATTGTGTGGATGTGAAAGATTGGCCCCTTGTGCTTAGGTGCGGTGGGTCTAAGGATATGTGTTT
TGATGGTCTGAAACTTGGCAAGAGGTGGAGGATGCTGGCAGCCGCAAGGCTATTGTTTGAATCCCCCATG
TTGTCATGTTTGTTGGGCCTATAGAACAACTTGTTTGGACCCTAATTAAGGCAAAACAATCCTTGGGTGG
TTGATTTCCAATCAGATGCGACCCCAGTCAGGGGGCCACCCCAT
>gi|2765654|emb|Z78529.1|CLZ78529 C.lichiangense 5.8S rRNA gene and ITS1 and ITS2 DNA
ACGGCGAGCTGCCGAAGGACATTGTTGAGACAGCAGAATATACGATTGAGTGAATCTGGAGGACTTGTGG
TTATTTGGCTCGCTAGGGATTTCCTTTTGTGGTGACCATGATTTGTCATTGGGCCTCATTGAGAGCTTTC
ATGGCGGGTTTGAACCTCTAGCACGGTGCAGTTTGCACCAAGGTATATAAAGAATCACCGATGAATGACA
TTATTGTCAAAAAAGTCGGAGGTGTGGTGTGTTATTGGTCATGCCAATGAATTGTTGATGACTCTCGCCG
AGGGATATCTTGGCTCTTGCATCGATGAAGAATCCCACCGAAATGTGATAAGTGGTGTGAATTGCAGAAT
CCCGTGAACCATCGAGTCTTTGAACGCAAGTTGCGCCCGAGGCCATCAGGCTAAGGGCACGCCTGCCTGG
GCGTCGTATGTTTTATCTCTCCTTCCAATGCTTGTCCAGCATATAGCTAGGCCATCATTGTGTGGATGTG
AAAGATTGGCCCCTTGTGCTTAGGTGCGGTGGGTCTAAGGATATGTGTTTTGATGGTCTGAAACTTGGCA
AGAGGTGGAGGATGCTGGCAGCCGCAAGGCTATTGTTTGAATCCCCCATGTTGTCATATTTGTTGGGCCT
ATAGAACAACTTGTTTGGACCCTAATTAAGGCAAAACAATCCTTGGGTGGTTGATTTCCAATCAGATGCG
ACCCCAGTCAGCGGGCCACCAGCTGAGCTAAAA
>gi|2765652|emb|Z78527.1|CYZ78527 C.yatabeanum 5.8S rRNA gene and ITS1 and ITS2 DNA
CGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTGTTGAGACAGTAGAATATATGATCGAGTG
AATCTGGATGACCTGTGGTTACTCGGCTCGCCTGATTTGTTGTTGGGCTTCCTTAGGAGCTTACATGGCG
GGTTTGAACCTCTACCACGGTGCAGTTTGCGCCAAGTCATATGAAGCATAACTGCAAATGGCACTACTGT
CACCAAAAGTTGGAGTGGCAGTGTGTTATTGCATGCGCTAATGGATTTTTGATGACTCTCGGCCAACGGA
TATCTGGCTCTTTGCATCGATGAAGGAACGCAGCGAAATGCGATAAGTGGTGTGAATTGCAGAATCCCGC
GAACCATCGAGTCTTTGAACGCAAGTTGCGCCCGAGGCCATCAGGCTAAGGGCACGCCTGCCTGGGCGTC
GTGTATCGCATCTCTCTTGCCAATGCTTACCCGGCATACAACTAGGCTGGCATTGGGTGGATGTGAAAGA
TTGGCCCCTTGTGCCTAGGTGCGGTGGGTCTAAGGATTGATGTTTTGATGGATCGAAACCTGGCAGGAGG
TGGAGGATGCTGGAAGCCGCAAGGCTGTCGTTCGAATCCCCCATGTTGTCATATTTGTCGAACCTATAAA
AGAACATGCTTGAACCCCAATGGATTGTAAAATGACCCTTGGCGGTTGATTTCCATTTAGATGCGACCCC
AGGTCAGGCGGGCCACCC
>gi|2765651|emb|Z78526.1|CGZ78526 C.guttatum 5.8S rRNA gene and ITS1 and ITS2 DNA
CGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTGTTGAGACAGTAGAATATATGATCGAGTG
AATCTGGAGGACCTGTGGTTACTCGGCTCCCCTGATTTGTTGTTGGGCTTCCTTAGGAGCTTACATGCCG
GGTTTGAACCTCTACCACGGTGCAGTTTGCGCCAAGTCATATGAAGCATAACTGAACAATGGCATTATTG
TCACCAAAAGTTGGAGTGGCAGTGTGCTATTGCATGCGCTAATGGATTTTTGATGACTCTCGCCAACGGA
TATCTTGGCTCTTGCATCGATGAAGAACCCAGCGAAATGCGATAAGTGGTGTGAATTGCAGAATCCCGCG
AACCATCGAGTCTTTGAACGCAAGTTGCGCCCGAGGCCATCAGGCTAAGGGCACGCCTGCCTGGGCGTCG
TGTATCGCATCTCTCTTGCCAATGCTTACCCGGCATACAACTAGGCTGGCATTGTGCGGATGTGAAAGAT
TGGCCCCTTGTGCCTAGGTGCGGTGGGTCTAAGGATTGATGTTTTGATGGATCGAAACCTGGCAGGAGGT
GGAGGATGCTGGAAGCCGCAAGGCTGTCGTTCGAATCCCCCATGTTGTCATATTTGTCGAACCTATAAAA
GAACATGCTTGAACCCCAATGGATGTAAAATGACCCTTGGCGGTTGATTTCCATTTAGATGCGACCCCAG
GTCAGGCGGGGCCACCCGCTGAGTTTATGT
>gi|2765650|emb|Z78525.1|CAZ78525 C.acaule 5.8S rRNA gene and ITS1 and ITS2 DNA
TGTTGAGATAGCAGAATATACATCGAGTGAATCCGGAGGACCTGTGGTTATTCGGCTTGCCGAGGGCTTT
GCTTTTGTGGTGACCCAAATTTGTCGTTGGGCCTCCTCGGGAGCTTTCATGGCAGGTTTCAAACTCTAGC
ACGGCACAGTTTGTGCCAAGTCATATGAAGCATCACCGACAAATGACATTATTGTCAAAAAAGTTGGAGG
GGCGGTGTCCTCCTGTGCATGCCGAATATAATTTTGATGACTCTCGACAAGCGGATATCTTGGCTCTTGC
ATCGGATGAAGAACCCAGCGAAATGCGATAAGTGGTGTGAATTGCAAGATCCCGTGAACCATCGAGTCTT
TTGAACGCAAGTTGCGCCCGAGGCCATCAGGCTAAGGGCACGCCTGCCTGGGCGTCGTGTGTTGTGTCTC
TCTTGCCAATGCCTGTCCATATATCTAGGCTTGCATTGTGCGGATGCGAAAGATTGGCCCCTTGTGCCTT
GGCGCGTTGGGTCTAAGGAATGTTTTGATGGCCCGAAACTTGGCAGGAGGTGGAGGACATTGGCTGCCAC
AAGGTTGTCATTTAAATCCCCCATGTTATCGTATTTATCGGACCTATATAATAACTTGTTTGAACCCCAG
TGGAGGCAAAATGACCCTTGGATGGTTGACTGCCATTCATATGCGACCCCAGGTCAGGCGGGCCACCCGC
TGCA
""".strip()
    # Ensure the output directory exists
    out_dir = os.path.dirname(filename)
    if out_dir and not os.path.exists(out_dir):
        os.makedirs(out_dir, exist_ok=True)
    with open(filename, "w") as handle:
        handle.write(fasta_content)


def compute_distance_matrix(records: List[SeqRecord]) -> DistanceMatrix:
    """Compute a pairwise distance matrix for the given sequences.

    Distances are computed using a simple identity-based metric: sequences are
    aligned globally (Needleman–Wunsch) with matches scored as 1 and all
    mismatches/gaps as 0.  The identity between two sequences is
    ``score/alignment_length``, and the distance is ``1 - identity``.

    Args:
        records: A list of SeqRecord objects.

    Returns:
        A Biopython DistanceMatrix containing the lower triangle of the
        distance matrix (excluding the diagonal).
    """
    names = [rec.id for rec in records]
    # Build a lower triangular distance matrix including diagonal zeros.  Each row i
    # will have length i+1: distances to sequences 0..i-1 followed by a zero for
    # the diagonal element.  Biopython expects this format when constructing
    # a DistanceMatrix【35875964422488†L420-L441】.
    matrix: List[List[float]] = []
    for i, rec_i in enumerate(records):
        row: List[float] = []
        for j in range(i):
            rec_j = records[j]
            # Perform a global alignment scoring matches as 1 and other events as 0
            aln = pairwise2.align.globalxx(str(rec_i.seq), str(rec_j.seq), one_alignment_only=True)[0]
            aln1, aln2, score, begin, end = aln
            alignment_length = len(aln1)
            identity = score / alignment_length
            distance = 1.0 - identity
            row.append(distance)
        # Append zero for the diagonal element (distance to itself)
        row.append(0.0)
        matrix.append(row)
    return DistanceMatrix(names, matrix)


def build_tree(distance_matrix: DistanceMatrix):
    """Build a phylogenetic tree from a distance matrix using Neighbor Joining.

    Args:
        distance_matrix: A symmetric matrix of pairwise distances.

    Returns:
        A Biopython Phylo tree object.
    """
    constructor = DistanceTreeConstructor()
    tree = constructor.nj(distance_matrix)
    return tree


def main():
    # Step 1: write the FASTA file into a subdirectory "data"
    fasta_dir = os.path.join(os.path.dirname(__file__), "data")
    fasta_path = os.path.join(fasta_dir, "orchid_sequences.fasta")
    write_fasta(fasta_path)

    # Step 2: read sequences
    records = list(SeqIO.parse(fasta_path, "fasta"))
    if len(records) < 2:
        raise ValueError("Need at least two sequences to build a phylogenetic tree.")

    # Step 3: compute distances
    distance_matrix = compute_distance_matrix(records)

    # Step 4: build tree
    tree = build_tree(distance_matrix)

    # Step 5: output tree in Newick format
    print("\nPhylogenetic tree (Newick):")
    print(tree.format("newick"))

    # Draw the tree to a PNG file in the "output" directory
    output_dir = os.path.join(os.path.dirname(__file__), "output")
    os.makedirs(output_dir, exist_ok=True)
    output_image = os.path.join(output_dir, "phylo_tree.png")
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(1, 1, 1)
    Phylo.draw(tree, do_show=False, axes=ax)
    plt.tight_layout()
    fig.savefig(output_image, dpi=300)
    plt.close(fig)
    print(f"Tree image saved to {output_image}")


if __name__ == "__main__":
    main()