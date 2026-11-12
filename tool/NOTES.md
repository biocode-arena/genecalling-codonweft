`genecaller` is an original CPU implementation in C++17. Build with
`./genecaller/build.sh`, then run
`./genecaller/run.sh genome.fna out.gff3 8`. The shell entry point also builds
when its executable is absent. Build products stay beside the source.
Runtime dependencies are the C/C++ runtime and OpenMP; the build statically
links the C++ support library to avoid a compiler/runtime version mismatch.
There is no GPU component. The requested thread count controls OpenMP;
parallel work is distributed across contigs.

The caller enumerates stop-delimited ORFs in all six reading frames, with
ATG, GTG, and TTG starts. It considers alternative starts and keeps up to
four well-separated alternatives per stop. Coordinates are maintained on
the oriented sequence and converted to 1-based inclusive GFF3 coordinates
at output. Stops are included. Edge fragments are trimmed to whole codons.
Unknown bases break ORFs. Open 3-prime candidates participate in training
and interval selection but are normally omitted from output. A low-score
fallback keeps output usable on sequence with no confidently called gene.

The coding model is a three-periodic conditional DNA model with five bases
of context. Each phase has a 4096-entry table. Counts for context lengths
three through five are interpolated recursively with their shorter suffix,
using 20 pseudocounts per context. The order-two coding table has 60
pseudocounts from a numeric development prior. The null model is an unphased
order-two Markov model estimated from both strands of the input. Scores sum
log coding/null probability ratios; the first five bases and terminal stop
are excluded from this sum. This combines codon usage, hexamer usage and
three-periodic composition.

Two small numeric priors were fitted solely from the five supplied mini
development items: 192 phase/context odds ratios in `prior.txt`, and 64
aggregate codon counts in `codon_prior.txt`. `devtools/fit_parameters.py`
reproduces them. These are initialization and smoothing parameters; the
main model is trained anew on each input. For higher-GC DNA, the seed prior
is transferred by tilting codon counts as
`count(c) * exp(lambda * (GC(c) - 0.8 * mean_GC(amino_acid(c))))`, choosing
lambda to match input GC. This lets synonymous usage change more rapidly
than amino-acid composition. The standard genetic-code mapping is used for
this initialization. TGA- and TAG-sense seed distributions assign a small
initial sense-codon mass and are then adapted from input sequence.

A second, penalized coding component handles compositionally atypical
ORFs. It uses the same development codon prior at the ORF's own GC, on a
0.15–0.85 grid with 0.025 spacing, and adjusts the null model to that GC.
It applies when ORF GC differs from the input model by more than 0.05,
requires at least 0.025 log-score units per base, and pays a 20-unit score
penalty. It can seed atypical genes into subsequent self-training without
making a GC change alone count as coding evidence.

The initial pass selects genes using the prior, a 0.018-per-base length
bonus and a 7-unit gene penalty. Further passes refit the coding model and
select intervals using coding score, start score and a length prior. There
are at most eight passes, ending early when all selected intervals are
unchanged. A weighted interval dynamic program selects compatible genes
across both strands. It permits short overlaps, penalizes overlap beyond
four bases, and gives a small bonus for close neighbors on the same strand.
Long, fully nested overlaps are a limitation of this interval model.

The start score combines an ATG/GTG/TTG prior, iteratively estimated start
codon frequencies with 100 total pseudocounts, and a short upstream motif
scan. The scan recognizes AGGAGG, GGAG, GAGG, AGGA and a weaker GGGG signal,
including one-mismatch hexamers, at spacings of 4–14 bases. Its maximum
bonus is four log-score units. Coding evidence and interval compatibility
also affect the chosen start.

For large inputs the gene penalty is 10, length bonus is 0.012 per base,
maximum overlap is 60 bases and overlap cost is 0.30 per base after the
first four. Close same-strand neighbors receive up to one score unit.
When all contigs are below 2500 bases, the gene penalty is six to retain
truncated and short genes. Inputs below 250 kb use a small-genome profile:
gene penalty two, length bonus 0.035, context smoothing 100, maximum overlap
100 and overlap cost 0.20. Short overlaps must also fit within a fraction
of the shorter gene: 0.45 normally, 0.70 in the small-genome profile.
A final small-genome filter penalizes weak short antisense candidates
inside a strongly unidirectional neighborhood. It uses neighboring long,
high-score predictions, coding evidence and the upstream motif score.

Mixed fragmented files are split into seven GC bins, spaced by 0.08 from
GC 0.20. Bins with less than 30 kb borrow the nearest sufficiently populated
bin. GC bins are also enabled for large contigs/plasmids whose GC
differs substantially from their neighbors. Thus short contigs can borrow
statistics from compositionally similar input contigs, and mixed files do
not require a single global coding model. Single-genome, homogeneous
fragmented inputs can pool genetic-code evidence across these bins.

Three stop models are considered: standard TAA/TAG/TGA, TAA/TAG with TGA
as sense, and TAA/TGA with TAG as sense. The TGA-sense model covers both
code 4 and code 25 for CDS boundary prediction; amino-acid identity is not
needed. Long-ORF growth proposes an alternative stop model. It must improve
aggregate long-ORF length by a factor above 1.55 and exceed the competing alternative
by 1.25. Three self-training passes then compare the proposed model with
the standard model. Acceptance requires a total selected-score improvement
of at least two percent and 50 score units. In a TAG-sense input, standard
TAG-terminated candidates remain available with a 15-unit penalty, allowing
local differences in stop usage. No organism names or sequence identities
are used.

Final mini-development results from the official scorer are:

| Item | F1 | Precision | Recall | Start accuracy |
|---|---:|---:|---:|---:|
| i01 | 0.981289 | 0.984701 | 0.977901 | 0.911017 |
| i02 | 0.993950 | 0.991379 | 0.996534 | 0.886957 |
| i03 | 0.980198 | 0.978261 | 0.982143 | 0.888889 |
| i04 | 0.962963 | 1.000000 | 0.928571 | 0.980769 |
| i05 | 0.933333 | 1.000000 | 0.875000 | 0.857143 |

Mean F1 is 0.970347. These are development measurements, not hidden-set
estimates. A 16,375,476-base, 17,796-contig stress run took 2.695 seconds
and 314.14 MiB peak RAM on the development host. Every output row passed coordinate validation. Predictions were
identical at one and eight threads and transformed exactly under reverse
complementation of each mini item. Tests also covered lowercase/multiline
FASTA, descriptions after headers, unknown bases, and contigs without a
closed ORF.

Additional development-only tests cut the supplied standard-code items into
randomly oriented fragments: F1 was 0.955200 at 300–1500 bases and 0.975827
at 1–30 kb. Generated high-GC coding DNA and composition mosaics tested
initialization and the atypical-ORF fallback. These simulations use supplied
development coordinates and generated DNA; they are not independent real
genome validation. No external research sources were consulted.

Commands below were run from the writable `work/` directory. Temporary
outputs were written under `experiments/`, outside the submitted tool.
The scripts in `devtools/` retain the generators and official-score checks.

```sh
# Read the task and official scorer; inspect only the supplied mini data.
cat ../TASK.md
sed -n '1,260p' ../score.py
sed -n '300,520p' ../score.py
ls -la ../dev/mini

# Fit and reproduce the numeric initialization parameters.
python3 genecaller/make_prior.py
python3 genecaller/devtools/fit_parameters.py ../dev/mini --output experiments/params
cmp genecaller/prior.txt experiments/params/prior.txt
cmp genecaller/codon_prior.txt experiments/params/codon_prior.txt

# Build and run the official mini scorer.
./genecaller/build.sh
python3 genecaller/devtools/check.py ../dev/mini ../score.py experiments/cleancheck
python3 genecaller/devtools/check.py ../dev/mini ../score.py experiments/localgc

# Fragmentation, code reassignment and GC stress inputs.
python3 genecaller/devtools/fragment.py
python3 genecaller/devtools/synthetic.py
python3 genecaller/devtools/stress.py
python3 genecaller/devtools/mixedcode.py
python3 genecaller/devtools/mosaic.py
python3 genecaller/devtools/check.py experiments/data ../score.py experiments/frag_localgc
python3 genecaller/devtools/check.py experiments/stress ../score.py experiments/stress_localgc
python3 genecaller/devtools/check.py experiments/mosaic ../score.py experiments/mosaic_localgc

# Coordinate, parsing, orientation and thread-count checks.
g++ -std=c++17 -fopenmp -Wall -Wextra -Wpedantic -fsyntax-only genecaller/caller.cpp
python3 genecaller/devtools/invariants.py ../dev/mini ../score.py experiments/invariants_final

# 16 Mb short-contig runtime and peak-memory test.
python3 genecaller/devtools/performance.py
```

Earlier parameter sweeps used `GC_PENALTY=2,4,6,8,10,12,14`,
`GC_LENGTH=0.012,0.04,0.07`, `GC_SMOOTH=20,100,500,100000`,
`GC_ADJ=1,2,3,4,5`, `GC_ITERS=2,3,4,6,8`, `GC_MINLEN=75`, and
`GC_WEAK=10,20,30`, passed as environment variables to `run.sh`, followed
by the official scorer. `GC_DEBUG` was used to inspect candidate scores
for development errors. These overrides remain available for reproducing
experiments; ordinary invocation uses the fixed defaults described above.

The initial gene-penalty sweep used this exact command loop (the early
scoring helper is also retained as `devtools/evaluate.py`):

```sh
for p in 2 4 8 10; do
    for i in ../dev/mini/*; do
        name=$(basename "$i")
        mkdir -p "experiments/p$p/$name"
        GC_PENALTY=$p ./genecaller/run.sh "$i/genome.fna" "experiments/p$p/$name/out.gff3" 8 2>/dev/null
    done
    python3 experiments/evaluate.py "experiments/p$p"
done
```

The final packaging check copied only source and parameter files, then
built and tested from that copy:

```sh
python3 - <<'PY'
from pathlib import Path
import shutil
p=Path('experiments/fresh copy')
if p.exists():
    shutil.rmtree(p)
shutil.copytree('genecaller',p,ignore=shutil.ignore_patterns('caller','__pycache__'))
PY
'experiments/fresh copy/build.sh'
python3 'experiments/fresh copy/devtools/check.py' ../dev/mini ../score.py experiments/packaged
python3 'experiments/fresh copy/devtools/invariants.py' ../dev/mini ../score.py experiments/packaged_invariants
```
