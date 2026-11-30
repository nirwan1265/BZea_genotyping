"""kintro: alignment-free introgression calling in pooled low-coverage sequencing.

Each 100-kb window of a pool is scored by the share of the recurrent parent's single-copy k-mers its reads
contain, relative to recurrent-parent control samples at the same depth, and a three-state HMM along the genetic
map calls each window B73 (all plants homozygous recurrent parent), SEG (the pool segregates) or DONOR (all plants
homozygous donor).
"""
__version__ = "0.1.0"
STATES = ("B73", "SEG", "DONOR")
