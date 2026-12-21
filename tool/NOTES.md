# Orthologs

## Algorithm

The tool reads a flat, uncompressed tar archive of `.faa` FASTA files and
assigns every protein to exactly one orthogroup. It is a single C++17
program (`orthologs.cpp`) using only the standard library and OpenMP for
parallel alignment scoring; no external alignment, clustering, or
orthology program is called, linked, or vendored.

Candidate pairs are generated with two complementary exact seeds, using
distinct k-mers per protein and ignoring k-mers containing ambiguous
residues: (a) pairs sharing at least two distinct 5-mers, and (b) pairs
sharing at least one di-seed, i.e. two 3-mers occurring at distance
4–8 in both sequences. The di-seed rescues diverged homologues that
share no 5-mer at all.

Each candidate pair is scored with a local affine-gap Smith–Waterman
alignment (Gotoh dynamic programming, two-row implementation) using
gap open −6 and gap extension −1. The substitution matrix is
hand-designed for this tool, not taken from or fitted to any external
matrix: identical residues score 4; chemically close pairs (for example
I/L, I/V, L/V, L/M, F/Y, S/T, N/Q, D/E, K/R) score +1 or +2;
hydrophobic cross pairs score 0; polar/charged cross pairs score −1;
most dissimilar pairs and any pair involving an unknown residue score
−2.

Pairs are normalised by `score / min(len_i, len_j)`. Clustering uses a
rank-and-threshold rule on each protein's neighbour list, sorted by
normalised score with ties broken by protein index: an edge is kept
when it is among the two best neighbours with normalised score at
least 0.4, or among the three best neighbours with normalised score at
least 0.5. Connected components of the kept edges are the orthogroups;
proteins with no kept edge become singletons. The rank cap is essential:
a plain score threshold chains unrelated families together through
short, spuriously well-scoring proteins, whereas the top-rank rule
keeps only each protein's strongest homologues.

Output is deterministic. Candidates are sorted before scoring, scores
are stored per candidate index so parallel evaluation cannot change
results, neighbour ties break by index, and groups are emitted sorted
by protein id with group ids assigned in that order.

## Workflow

Build (only needed on first use; `run.sh` builds automatically when the
binary is missing or older than the source):

```sh
sh orthologs/build.sh
```

Run:

```sh
orthologs/run.sh <proteomes.tar> <out.tsv> <threads>
```

`run.sh` writes a headerless, tab-separated `group_id` and `protein_id`
for every protein exactly once. Build artifacts (`orthologs_bin`) are
written inside the `orthologs/` directory itself. The declared
execution profile in `tool.json` is CPU / protein only.

Local validation used the supplied development set only:

```sh
orthologs/run.sh ../dev/mini/proteomes.tar exp/final_pred.tsv 8
python3 ../score.py ../dev/mini/ids.txt ../dev/mini/truth.tsv exp/final_pred.tsv
```

## References

- Smith, T. F. & Waterman, M. S. (1981). Identification of common
  molecular subsequences. *Journal of Molecular Biology* 147, 195–197.
  Local alignment scoring used here.
- Gotoh, O. (1982). An improved algorithm for the calculation of
  optimal alignments of two dependent sequences. *Journal of Molecular
  Biology* 162, 705–708. Affine-gap dynamic programming used here.
- The substitution matrix, seed design, normalisation, and clustering
  thresholds are original design choices for this tool, developed and
  tuned only on the supplied development set; no published matrix,
  fitted model, or pretrained weights are used.

## Development results

Measured on `../dev/mini/` (6 proteomes, 626 proteins, 100 truth
groups of sizes 4–8, no singletons; scored with `../score.py`):

- Final tool, 8 threads: weighted pair F1 **0.9925**, weighted pair
  precision **1.0000**, weighted pair recall **0.9851**, 96 of 100
  reference families exactly recovered, 105 predicted groups, 4
  split-only families, 0 fused families. Runtime 4.8 s including
  scoring (binary already built).
- Fresh build from a clean copy, 4 threads: identical output file,
  6.2 s including compilation.
- Determinism: outputs with 1 thread and with 8 threads are
  byte-identical, and a repeated 8-thread run is byte-identical.
- Ablations on the same development set (same clustering rule unless
  stated): 5-mer seeds only, affine −6/−1, top-3 at 0.5 gave F1
  0.9805; adding di-seed candidates raised this to 0.9925 with the
  final rank rule. Gap open −8/extension −1 gave 0.9886 and
  −4/−1 gave 0.8909, so −6/−1 was retained. A plain normalised-score
  threshold without the rank cap collapsed precision (for example
  0.12 at threshold 0.5), confirming the rank rule is load-bearing.
- The four remaining split families each lose a single highly diverged
  protein whose best true normalised score is 0.24–0.38, overlapping
  spurious scores for short proteins; no threshold change recovered
  them without introducing false joins.

## Limits

- Performance is measured only on the small development set (626
  proteins). Runtime and memory on much larger proteomes, many more
  taxa, or families with many in-paralogues are unmeasured; candidate
  generation is quadratic in the number of proteins sharing a seed,
  so very large or highly repetitive inputs may be slower than the
  development timing suggests.
- The development set contains no singleton proteins and no families
  of size 2–3; behaviour on singletons and small families in hidden
  data is unmeasured, although singletons are emitted correctly by
  construction when no edge is kept.
- The substitution matrix and thresholds are hand-set and tuned only
  on the development set. They may transfer imperfectly to organisms
  or protein families with very different divergence or composition.
- Only flat, uncompressed tar archives of `.faa` files are supported,
  as specified; compressed archives, other formats, and species-tree
  information are not handled.
- No second-stage profile or cluster-merging rescue is implemented:
  proteins whose true homologues score below the thresholds (as in the
  four split development families) remain singletons or in split
  groups rather than being merged by a weaker, riskier criterion.
