# StrandWeave 0.1.0

## Algorithm

StrandWeave is a CPU protein multiple sequence aligner implemented in C++17 with OpenMP. No external alignment executable or library is called, linked, or included. No GPU is used. Alignment decisions do not use sequence identifiers, file names, reference alignments, or stored development sequences.

### Scoring and pairwise evidence

The default substitution model is a reversible evolutionary model derived from the published Gonnet 250 log-odds table. `matrix_builder.py` converts scores S to odds R = 10^(S/10), solves R p = 1, normalizes p, diagonalizes diag(sqrt(p)) R diag(sqrt(p)) using Jacobi rotations, normalizes the largest eigenvalue to one, and raises eigenvalues to 200/250. The resulting transition probabilities are converted back to log-odds scores. This is our numerical derivation from the rounded published table, not a claim to reproduce an independently distributed Gonnet 200 table exactly. No development alignments are used in this calculation.

For each sequence pair, a three-state match/insertion/deletion partition function assigns an alignment path weight exp(score/3.5). Internal gaps cost 16 + 1.2*(length-1); terminal gaps cost 4, with no extension cost. Forward/backward recurrences produce residue-match posterior probabilities. Only the full forward match matrix is stored; other states and backward values use rolling rows. A linearly interpolated log-add table accelerates the recurrence. Probabilities below 0.01 are discarded into sparse row storage, with a transposed copy for reverse access. Ambiguous residues receive a generic score of -1; U is scored as C and O as K. All original residues are retained in the output.

The source also retains experimental switches for other published/derived matrices, a second affine gap component, model averaging, and posterior-derived residue profiles. These are disabled by default. The default is the single three-state model described above.

### Guide tree, consistency, and refinement

Pairwise distance is one minus maximum expected alignment accuracy, normalized by the shorter sequence length. Average-linkage UPGMA supplies the progressive guide tree. Two consistency passes combine a direct matrix with products through intermediary sequences. Up to 32 intermediaries are retained per pair, ranked by max(d(x,z),d(y,z)) + 0.25*min(d(x,z),d(y,z)). Thus, all intermediaries are used for families of at most 34 unique sequences. With the default uniform weights, the update is (2*Pxy + sum_z Pxz*Pzy)/(2 + number_of_intermediaries), followed by the same 0.01 cutoff.

Progressive profile alignment sums the sparse posterior evidence over pairs of residues in opposing columns. An affine decoder uses an opening cost of 0.075 times the product of the profile sizes, zero extension cost, and free terminal gaps. Up to 40 split-and-realign passes refine the result. For at most five unique sequences, proper bipartitions are enumerated for up to three cycles; larger families use reproducible random bipartitions. Empty columns are removed from each extracted subalignment before realignment. The source retains other refinement/scoring options for development, but they are disabled by default.

### Scaling and long sequences

Identical ungapped sequences are aligned once and expanded back to all original headers. Unique sequences are sorted by residue string, making the result independent of input order and names.

Full pairwise consistency is used for at most 160 unique sequences and at most 1 billion summed pairwise length products. Otherwise, exact amino-acid triplets and reduced-alphabet four-mers supply distances; each word count is capped at two. A central sequence followed by farthest-point selection forms a backbone of up to 64 representatives. Extreme lengths are downweighted during selection. The representative count is reduced, with a floor of eight where available, until k^2*median_length^2 is at most 600 million.

After aligning the backbone, remaining sequences are placed independently using posterior evidence from up to four nearest representatives. The number of links is reduced to respect a nominal 1-billion-cell query budget. Contributions are weighted by the square of a posterior confidence estimate; a very confident first link can finish the query early. Query insertions are merged into shared backbone slots, with N-terminal insertions right-justified and other insertions left-justified. The default performs no additional global profile refinement after this expansion.

A pair exceeding 24 million cells uses an affine profile alignment as a sparse path approximation, with affinity 0.8 on matched positions. A profile merge exceeding 16 million cells also uses the profile fallback. This fallback uses log-expectation column scores, occupancy-dependent gap opening, opening parameter 14, extension parameter 1.2, and terminal extension 0.05. Large profile matrices use a corridor guided by a monotone chain of unique consensus five-mers when enough anchors exist, otherwise by proportional coordinates. Full first/last rows and connected adjacent corridors accommodate end gaps and maintain a valid path. The nominal corridor budget is 16 million cells per half-width construction; this is not a strict bound on total trace cells or output size.

OpenMP parallelizes independent pair calculations, consistency matrices, and query placements. Dynamic programming within an individual pair is serial. The requested thread count is passed to OpenMP and dynamic thread adjustment is disabled.

## Workflow

Input is one protein family in FASTA. Output is aligned FASTA with the original headers, input residues preserved after removing gaps, and equal row lengths. Before writing, the program validates row count, sequence coverage, residue order, and alignment width.

Actual source files and stages:

- `main.cpp`: parsing, canonicalization/deduplication, sparse consistency, guide tree, progressive alignment, refinement, dispatch, and output validation.
- `posterior.h`: partition functions, forward/backward probabilities, sparse model combinations, and optional profile-feedback experiments.
- `profiles.h`: affine profile alignment, long-matrix corridors, k-mer distances, representative selection, and backbone expansion.
- `matrices.h`: published scientific substitution-score tables used during development.
- `matrix_builder.py`: offline pure-Python numerical derivation of `evolution.h`; it reads only the included score table.
- `build.sh`: generates `evolution.h` and compiles `strandweave` inside the tool directory using g++ and OpenMP.
- `run.sh`: executable entry point; it builds if needed and runs the compiled program.
- `check.py`: optional development driver, requiring the separately supplied development files and scorer. It is not used by `run.sh`.

Build and execution:

```sh
./align/build.sh
./align/run.sh ../dev/mini/BB11001/in.fasta example.afa 8
```

The first command was run repeatedly during development. The second shows the interface; the measured collection runs invoked the same entry point once per supplied family through the drivers below. Build outputs are deliberately excluded from the handed-over source. The fresh benchmark build requires only Python 3 and g++, with OpenMP supplied by the compiler toolchain. No package installation, network access, or external model files are needed.

### Exact development commands

The task and scorer were read with `cat ../TASK.md` and `cat ../score.py`. The AAindex2 scientific matrix data were downloaded during development from `https://www.genome.jp/ftp/db/community/aaindex/aaindex2`, using Python's `urllib.request.urlopen`. Only relevant scientific matrix values, not that database download, are included in the tool.

The following commands were actually run from `work/`. Temporary driver scripts and all self-score outputs stayed outside `align/`; the final reusable driver is `align/check.py`. Earlier measurements used the source revision present at that time, so rerunning a historical flag combination against the final source need not reproduce the historical result.

```sh
./align/build.sh
python evaluate.py dev-baseline
python sweep.py
python extract_matrices.py
python sweep2.py
SW_MODE=1 python evaluate.py dev-profile
SW_MAXCONS=0 SW_REPS=4 SW_PREFINE=0 python evaluate.py dev-backbone4
python sweep3.py
SW_MATRIX=1 SW_GO=13 SW_GE=.6 SW_TEMP=2.5 SW_TOPEN=5 SW_TERMINAL=0 python evaluate.py dev-gonnet
python sweep4.py
python sweep5.py
python sweep6.py
python sweep7.py
python derive_gonnet.py
python sweep8.py
python sweep9.py
python sweep10.py
python sweep_scale.py
python sweep_profiles.py
python sweep11.py
python profile_fine.py
python align/check.py dev-final --repeats 3
SW_MAXCONS=0 SW_REPS=8 python align/check.py dev-backbone-final
g++ -std=c++17 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fopenmp numerical_check.cpp -o numerical_check
./numerical_check
g++ -std=c++17 -O2 -fopenmp -Wall -Wextra -Wpedantic -fsyntax-only align/main.cpp
g++ -std=c++17 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fopenmp align/main.cpp -o sanitize-align
python verify.py
./fresh-align/build.sh
python align/check.py dev-fresh --tool fresh-align
./fresh-final/build.sh
python align/check.py dev-fresh-final --tool fresh-final
g++ -std=c++17 -O2 -fopenmp -Wall -Wextra -Wpedantic -fsyntax-only fresh-final/main.cpp
```

The fresh copies were made with `shutil.copytree` while excluding `strandweave` and `evolution.h`, so both generated artifacts had to be rebuilt.

The numbered sweeps explored temperature/opening/extension costs, published matrices, terminal costs, a second gap component, model mixtures, sequence weighting, refinement, posterior-profile feedback, derived evolutionary distances, a small decoder opening cost, canonical ordering, and consistency depth. The scale/profile sweeps forced the representative and fallback paths on the supplied families. None introduced external protein inputs. `verify.py` exercised normal, forced long-matrix fallback, and forced backbone paths under sanitizers, then compared a reversed ordering of BB11005 and a one-thread run with its normal eight-thread result. The numerical check exhaustively enumerated alignment paths for length-0-to-4 prefixes of two supplied BB11001 sequences.

The final driver calls the official module exactly as a module:

```python
score_run = runpy.run_path('../score.py')['score_run']
score_run(Path('../dev/mini'), output_directory, Path('../dev/mini'), None)
```

## References

Research papers and scientific score data informed the algorithms. No competing alignment program's implementation was copied or executed.

- Gonnet, Cohen and Benner (1992), *Exhaustive matching of the entire protein sequence database*. [DOI](https://doi.org/10.1126/science.1604319). Published score values obtained from AAindex entry GONG920101.
- Kawashima and Kanehisa (2000), *AAindex: amino acid index database*. [DOI](https://doi.org/10.1093/nar/28.1.374), [matrix data](https://www.genome.jp/ftp/db/community/aaindex/aaindex2).
- Henikoff and Henikoff (1992), *Amino acid substitution matrices from protein blocks*. [DOI](https://doi.org/10.1073/pnas.89.22.10915). BLOSUM62 was used in the initial baseline.
- Müller, Spang and Vingron (2002), *Estimating amino acid substitution models: a comparison of Dayhoff's estimator, the resolvent approach and a maximum likelihood method*. [DOI](https://doi.org/10.1093/oxfordjournals.molbev.a003995). VTML160/250 tables were tested; they are not the default.
- Do et al. (2005), *ProbCons: probabilistic consistency-based multiple sequence alignment*. [Paper](https://genome.cshlp.org/content/15/2/330). Reference for posterior-based expected-accuracy alignment, consistency, and split refinement.
- Roshan and Livesay (2006), *Probalign: multiple sequence alignment using partition function posterior probabilities*. [Paper](https://academic.oup.com/bioinformatics/article/22/22/2715/197384). Reference for partition-function alignment evidence.

## Development results

Only `../dev/mini/` was used for quality measurements: eight families, 4–14 sequences per family, lengths 52–540, and 832 scored reference core columns. All final outputs passed the official integrity checks. TC and SP are the scorer's unweighted means over families, not pooled residue-pair scores.

| Configuration | Mean TC | Mean SP | Summed wall seconds |
|---|---:|---:|---:|
| Initial BLOSUM62 partition/consistency baseline | 0.422957 | 0.660873 | 0.7154 |
| Early tuned BLOSUM62 setting | 0.472012 | 0.695005 | 0.6543 |
| Gonnet 250 single-component experiment | 0.499037 | 0.722272 | 0.6105 |
| Two-gap-component experiment | 0.533776 | 0.721587 | 0.83 approximately |
| Final defaults, three repeated collection runs | **0.542524** | **0.739787** | **0.7352 median** |

Final repeated collection times were 0.7370, 0.7352, and 0.7298 seconds at eight requested CPU threads. Peak child RSS reported by Linux `wait4` was 20.4 MiB, including process-launch effects. Compilation was excluded. Measurements are local observations, not estimates of hidden-benchmark performance. The historical baseline comparison indicates a substantial accuracy increase at approximately similar runtime; it does not establish a statistically significant runtime advantage.

| Family | Final TC | Final SP |
|---|---:|---:|
| BB11001 | 1.000000 | 1.000000 |
| BB11002 | 0.000000 | 0.611345 |
| BB11003 | 0.623482 | 0.763833 |
| BB11004 | 0.586957 | 0.704710 |
| BB11005 | 0.295455 | 0.655220 |
| BB11006 | 0.479167 | 0.559524 |
| BB11007 | 0.640845 | 0.841354 |
| BB11008 | 0.714286 | 0.782313 |

Exploration showed that more refinement, extra consistency passes, and posterior-profile feedback did not reliably improve accuracy. A single derived evolutionary model was competitive with the tested two-model ensembles and faster. A small expected-accuracy decoder opening cost improved development accuracy with some runtime cost. The retained defaults reflect these measured tradeoffs, but this is a small repeatedly consulted development set and selection bias is possible.

Forced backbone experiments with two, four, and eight representatives retained integrity but lost accuracy. Before the final k-mer count cap, eight representatives gave TC 0.5192 and SP about 0.714–0.716, depending on query weighting. The final forced-eight-representative check gave TC 0.523625, SP 0.712755, and 0.6894 seconds summed runtime. These are tests of the scalable code path on small supplied families, not measurements on 1,000-sequence families. Forced banded/profile fallback also retained integrity; its sanitizer run scored TC 0.341912 and SP 0.561486. It is an approximation for otherwise expensive cases.

AddressSanitizer and UndefinedBehaviorSanitizer checks passed for all eight families in normal, forced-fallback, and forced-backbone modes. Exact enumeration of short-prefix alignment paths agreed with forward/backward probabilities to a maximum absolute error of 1.21059e-7. Reversing BB11005 input order and changing its thread count from eight to one produced identical aligned rows. A source-only fresh copy rebuilt using only included sources and passed the full supplied collection with the same TC and SP.

## Limits

The supplied set is small and does not measure 1,000-sequence runtime, peak memory, or accuracy. No hidden family or hidden reference was inspected. Build time was not separately measured because development timing focused on per-family execution. GPU performance was not measured because no GPU was allocated or supported. No comparison against the named established tools was measured: those executables are unavailable and invoking them is prohibited. Therefore this report makes no claim of beating them, despite that being the development objective.

The method lacks structural information, pretrained protein embeddings, and secondary-structure prediction. Very remote relationships, repeat/domain ambiguity, composition bias, and fragments can remain misaligned; BB11002's zero TC illustrates a real unresolved limitation. Representative expansion can lose relationships absent from the backbone, and insertion-slot padding does not perform a full homology alignment among all inserted segments. Long-matrix corridors and path approximations trade accuracy for bounded practical work. Output storage still scales with sequence count times final alignment width, and the pairwise distance stage scales quadratically in the number of unique sequences. Arbitrarily large inputs are not guaranteed to fit the benchmark's time or memory caps.

Only CPU/protein execution is supported. The program preserves unusual residue characters but uses a coarse scoring treatment for most ambiguity symbols. The `SW_*` environment variables are development overrides; benchmark execution is intended to use the documented defaults.
