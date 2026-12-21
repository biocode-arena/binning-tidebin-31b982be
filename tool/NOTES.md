TideBin 0.1.0 — deterministic metagenomic contig binning from sequence
composition, coverage profiles, and optional paired-end mate links.

## Algorithm

TideBin combines two per-contig feature views. First, canonical
tetranucleotide frequencies (TNF): the 136 reverse-complement equivalence
classes of 4-mers, counted with NumPy and normalised to frequencies.
Second, log2 coverage per sample, taken from the mean columns of the
supplied depth table (the variance columns are not used). Contigs absent
from the depth table, or with non-positive coverage in a sample, are
handled by falling back to the available samples and, if none are
available, by TNF alone.

Distances between contigs are length-scaled. For two contigs of lengths
L_i and L_j, the expected squared TNF distance for contigs from the same
genome is modelled as A_TNF * (1/L_i + 1/L_j) + 2 * B_TNF, and the
expected squared log2-coverage distance as s * (A_COV * (1/L_i + 1/L_j) +
2 * B_COV^2), where s is the number of samples. Dividing the observed
squared distances by these expectations gives a dimensionless distance
that is comparable across contig lengths and sample counts. The fitted
constants are A_TNF = 3.3, B_TNF = 8.0e-5, A_COV = 13.0 and B_COV = 0.03;
they were fitted on the supplied development assembly only.

Core contigs (length at least 5000 bp, with adaptive fallbacks of 2000,
1000 and 0 bp if too few contigs qualify, capped at 4000 core contigs)
are clustered by average-linkage hierarchical clustering on the scaled
distance, cut at 2.0. Clusters are then merged when their centroids are
close in both features, and all contigs are assigned to the nearest
centroid using distance-ratio scores. Assignment allows a copy-number
shift of 0 to 3 in log2 coverage (penalties 0, 1, 2, 3), and requires an
absolute score below 12.0 and a margin of at least 0.5 over the
second-best bin; contigs failing the gate remain unassigned. Two rounds
of centroid merging and assignment are performed.

If a BAM manifest is supplied (not a single dash), paired-end mate links
between contigs are parsed directly from the BAM files (BGZF/BAM binary
format, standard library only; adjacent .bai indices are not needed).
Only primary, properly paired alignments with MAPQ at least 10 count,
capped at 3 supporting pairs per neighbour pair. Link support can move a
contig to a strongly linked bin (LINK_BETA = 2.5), including an
exclusive-link rule for contigs whose links point overwhelmingly to one
other bin. If the manifest is a dash, or a BAM cannot be parsed, binning
proceeds on features alone. Bin IDs are renumbered deterministically by
decreasing total bin length, then by smallest contig ID.

No randomness is used anywhere: there are no random seeds, and all ties
are broken by fixed ordering rules. The threads argument is accepted for
interface compatibility but ignored; the implementation is
single-threaded and deterministic.

## Workflow

Run:

    binner/run.sh <contigs.fna> <depth.tsv> <bams_manifest> <out.tsv> <threads>

The launcher resolves its own directory and invokes `python3 bin.py`
(falling back to /opt/nbb-agent-env/bin/python3 if `python3` is not on
the PATH), passing the arguments through unchanged. `bin.py` reads the
FASTA and depth table, computes TNF and coverage features, clusters core
contigs, merges and assigns, optionally refines with BAM mate links, and
writes tab-separated contig and bin IDs, one row per assigned contig.
Contigs may remain unassigned. Only NumPy (and SciPy primitives where
used) are used for array and clustering operations; all biology-specific
logic is implemented in `bin.py`. No prebuilt binaries, fitted models,
pretrained weights, or competing programs or libraries are included.

## References

- Teeling H, Waldron L, Wuyts J, et al. (2004). Tetranucleotide
  frequency signatures: an alternative for 16S rRNA gene analysis in
  microbial ecology. Nature Reviews Microbiology 2: 463-467.
- Wu Y-W, Tang Y-H, Wang J (2014). Complete microbial population
  genomes recovered from metagenome data. Nucleic Acids Research
  42: 12961-12971 (MetaBAT: coverage and tetranucleotide features).
- Kang D, Froula J, Egan R, Wang Z (2015). MetaBAT, an accurate
  ultralow-cost metagenome binning algorithm. Nature Methods
  12: 553-558.
- Alneberg A, Bjarnason R, Bru K, et al. (2014). Binning and
  assembly of metagenomic reads using iterative refinement and
  maximum likelihood. Nature Methods 11: 1144-1146.
- Li H, Handsaker B, Wysoker A, et al. (2009). The Sequence Alignment
  Map format and SAMtools. Bioinformatics 25: 2078-2079 (BAM format).

## Development results

All measurements below were made on the supplied development set only
(`../dev/mini/`: 187 contigs, 9,709,845 bp, 6 genomes, 4 Illumina
150 bp paired-end BAMs), scored locally with `../score.py`
(GradeBins-style score; 1.0 is perfect). Commands were run from the
work directory with 4 threads requested.

- Full development set, all 4 samples and all 4 BAMs:
  `./binner/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv
  ../dev/mini/bams /tmp/opencode/test1/out.tsv 4`
  Result: normalized score 1.0000 (100.0 points), 6 bins, 187 of 187
  contigs assigned, 0 bad contigs. Wall time 6.5 s. A repeat run
  produced byte-identical output.
- Single sample (S1 only, depth table restricted to S1 and manifest
  listing only `bam/S1.bam`):
  Result: normalized score 0.9982 (99.82 points), 6 bins, 184 of 187
  contigs assigned. Wall time 2.3 s.
- No BAMs (manifest containing a single dash, all 4 samples):
  Result: normalized score 0.9962 (99.62 points), 6 bins, 182 of 187
  contigs assigned. Wall time 0.7 s.

The dispersion constants and thresholds were fitted on this development
set only; no hidden truth or development answers are embedded in the
submitted code beyond those fitted constants. Performance on any other
dataset, including hidden test sets, is unmeasured.

## Limits

- The length-scaled dispersion constants and thresholds were fitted on
  a single small development assembly (6 genomes, 4 samples); they may
  not transfer unchanged to assemblies with many more genomes, very
  uneven abundances, or different sequencing error profiles. This is
  unmeasured.
- Mate-link refinement depends on paired-end reads spanning contig
  boundaries; it gives no benefit for single-end data or when the
  manifest is a dash. BAM parsing is read-only and sequential; very
  large BAM collections may be slow. Runtime and memory scaling on
  large assemblies are unmeasured.
- Short contigs carry weak TNF signal and are assigned mainly by
  coverage and mate links; some may remain unassigned by design when
  the assignment gate is not met.
- The implementation is single-threaded and ignores the threads
  argument; parallel speed-up is unmeasured and not implemented.
- Contigs absent from the depth table, duplicate FASTA IDs, and
  malformed BAM blocks are handled defensively (skipped or feature-only
  fallback), but such inputs are outside the specified format and their
  behaviour is unmeasured.
