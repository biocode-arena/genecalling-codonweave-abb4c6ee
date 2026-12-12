# CodonWeave 0.1.0

CodonWeave is an original C++17 CPU implementation for genomic DNA. The delivered runtime needs only the compiled executable, `prior.txt`, and the shell entry point. No annotation, sequence-search, or existing gene-finding program is called or linked.

## Algorithm

### Candidates and coding statistics

The caller encodes both strands and scans all six reading frames. It enumerates maximal stop-delimited ORFs and candidate ATG, GTG and TTG starts. ATA, ATC, ATT and CTG starts receive much lower initiation priors and require at least 150 nt. Other complete candidates require 90 nt. A contig-edge ORF may start without an initiation codon. Coordinates are internally half-open and strand-oriented; emitted GFF3 coordinates are 1-based, inclusive, on the supplied contig. Terminating stop codons are included. Edge fragments are trimmed to complete codons. Ambiguous triplets break ORFs; ORFs ending at internal ambiguity are used for competition but are not emitted as stopped CDSs.

Initialization selects long, compatible ORFs using length and a small codon-enrichment prior. The initial training threshold is 600 nt. Subsequent training uses selected ORFs of at least 180 nt. When fewer than 3,000 coding nucleotides are available, selected 180–599 nt ORFs supply an additional training contribution. The first coding codon and, for longer genes, another 15 nt at each end are excluded from training.

The coding model is a first-order Markov chain over codons, equivalent to an in-frame dicodon model. Positive counts come from the selected coding frame. Background counts come from the two forward shifted frames and all three reverse-complement frames, each weighted 0.2. This compares a prospective CDS with the statistical patterns of overlapping and opposite-strand ORFs.

Single-codon probabilities receive a 1,500-codon prior, adapted to the input's background composition. Conditional dicodon probabilities are smoothed with 128 observations distributed according to those single-codon probabilities. Each internal coding codon contributes

`0.8 * log(P(codon | previous codon) / Q(codon | previous codon)) + 0.2 * log(P(codon) / Q(codon))`.

Here P is coding and Q is background. Prefix sums make alternative-start scoring constant-time after scanning a strand.

`prior.txt` contains only 64 numeric codon-enrichment coefficients. `fit_prior.py` fitted them exclusively from the five supplied mini items' CDS annotations. Each item's coding/background log ratios contribute equally; an individual gene's counting weight is capped at the equivalent of 900 nt. Ratios are bounded to 0.05–8, and the three potentially terminating codons receive a neutral generic coefficient. There are no embedded genome sequences, proteins, gene coordinates, or external database parameters. The input itself supplies the much larger runtime training counts. Most other constants are heuristics checked or adjusted on these same development inputs.

### Initiation and gene arrangement

The start model estimates initiation-codon preference relative to the coding frequency of each possible start. It uses a 30-start regularizer, with priors 0.90 for ATG, 0.055 for GTG, 0.035 for TTG and 0.0025 for each of the four rare starts.

An upstream motif score recognizes AGGAGG and shorter AGGAG/GGAGG/GGAG/GAGG/AGGA/AGG/GGA matches. Motif ends are searched 3–14 nt before the start, with a spacing penalty around a seven-nucleotide gap. Its influence is learned from enrichment at selected starts compared with internal potential starts; the multiplier ranges from 0.1 to 2. This reduces reliance on Shine–Dalgarno motifs in inputs with little evidence for them. Motif scores and triplets are cached once per input.

A candidate's score is coding evidence plus initiation evidence minus a gene cost of 10. Bonuses of 5 and 3 apply to missing 5-prime and 3-prime ends, respectively. The main graph keeps the six highest-scoring start alternatives per ORF. A dynamic program chooses a monotone path through genomic intervals. It allows overlaps up to 90 nt and charges 0.15 per overlapping nucleotide beyond four. Co-directed one- and four-base stop/start overlaps receive a bonus of two; very short co-directed gaps receive a smaller bonus. Contained genes are considered separately.

For inputs totaling at most 250 kb, a supplementary model can recover small or overlapping CDSs with initiation signals. It combines motif strength, stop-free ORF survival under the learned background, local strand agreement, and coding evidence. Competing starts within 15 nt are suppressed. Very short, fully embedded candidates need stronger motifs, and weak candidates on the locally opposite strand are rejected. If fewer than 15 training starts are available, recovery additionally requires a downstream boundary within 15 nt of an already selected stopped gene. This is a statistical overlap heuristic, not a protein similarity search.

### Heterogeneous inputs and genetic codes

For sufficiently heterogeneous multi-contig input, coding counts are pooled into GC strata centered every five percentage points. Adjacent strata contribute weight 0.35. Sparse strata receive global counts until their effective training amount reaches 15 kb. This supplies training data for short contigs while avoiding a single coding distribution for the entire mixed file. The models are GC pools, not inferred species identities.

Three hypotheses are independently trained: stops `{TAA,TAG,TGA}`, `{TAA,TAG}`, and `{TAA,TGA}`. The second covers the CDS-boundary consequences of both codes 4 and 25; it does not distinguish tryptophan from glycine. The third allows TAG reassignment. A nonstandard hypothesis must exceed the standard model's total path score by 2 percent plus 30, and the highest qualifying score wins. The selected stop set applies to the whole input file. The GFF3 `stop_set` attribute is the internal index 0, 1 or 2 in the order above, not an NCBI translation-table number.

Self-training runs at least two and at most four coding-model iterations. It stops when the symmetric change in selected stop identities is at most the larger of two or one percent of the current gene count. Training is included in every measured invocation.

All work runs on the CPU. OpenMP handles independent code hypotheses for inputs with fewer than four contigs, and contig processing/training accumulation for larger assemblies. Nested teams are explicitly disabled. The thread argument bounds the number of active worker threads. No GPU code, CUDA library, network request, external model download, or persistent input-trained cache is used.

## Workflow

From the directory containing this tool:

```sh
./genecaller/build.sh
./genecaller/run.sh genome.fna out.gff3 8
```

`build.sh` compiles `caller.cpp` with `g++ -O3 -std=c++17 -fopenmp -DNDEBUG`, writing `caller` inside the tool directory. `run.sh` locates its files independently of the caller's working directory. It also builds if the executable is absent. The benchmark's explicit build step avoids including that fallback compilation in timed runs. No prebuilt binary is included in the submission.

The stages are FASTA parsing, strand/triplet/motif caching, ORF enumeration, model initialization, iterative coding-model fitting and interval selection under three stop sets, code selection, compact-genome overlap recovery, and GFF3 writing. `caller.cpp` implements all of them. The only runtime parameter file is `prior.txt`; `tool.json` declares the CPU/DNA profile. Diagnostic model selection information goes to stderr. The requested output file receives the GFF3 records.

`fit_prior.py` is a development-only numeric fitting script. Files under `development/` are development generators, scoring helpers, parameter sweeps and validation scripts. Neither the build nor the runtime invokes them, imports the scorer, or reads truth annotations. Run these helpers from the workspace containing `genecaller/`; their temporary inputs and outputs are written outside the tool directory.

### Development commands

The task and official scorer were read from `../TASK.md` and `../score.py`. The numeric prior was fitted with exactly:

```sh
python3 genecaller/fit_prior.py ../dev/mini genecaller/prior.txt
```

The executable was rebuilt with `./genecaller/build.sh` after source changes. Representative historical measurement commands below were run while the helpers lived at the workspace root; copies of those helpers are now in `genecaller/development/`. Their labels denote the implementation at that point, rather than separate runtime modes in the final source.

```sh
./genecaller/run.sh ../dev/mini/i01/genome.fna first.gff3 8
python3 evaluate.py baseline
CW_COST=10 python3 evaluate.py cost10
CW_PRIOR=128 CW_TRAINMIN=300 python3 evaluate.py prior128_train300
CW_COST=8 CW_PRIOR=512 CW_TRAINMIN=300 python3 evaluate.py cost8_prior512
CW_COST=8 CW_PRIOR=2048 CW_TRAINMIN=300 python3 evaluate.py cost8_prior2048
python3 evaluate.py generic
CW_GMIX=6 python3 evaluate.py mix6
CW_RBS=2 python3 evaluate.py rbs2
CW_RBS=0.5 python3 evaluate.py rbs_half
CW_RBS=0 python3 evaluate.py rbs_none
python3 evaluate.py adaptive_init
python3 evaluate.py rescued
CW_STARTADAPT=0 python3 evaluate.py fixed_start
CW_COST=10 python3 evaluate.py cost10_rescue
CW_OVERLAP=.15 python3 evaluate.py context15
CW_OVERLAP=.10 python3 evaluate.py context10
CW_OVERLAP=.25 python3 evaluate.py context25
python3 evaluate.py optimized
python3 grid_dev.py
python3 evaluate.py convergence
python3 evaluate.py limited
python3 evaluate.py guarded
CW_KEEP=12 python3 evaluate.py keep12
```

The grid tested dicodon pseudocounts 32, 128, 512 and 2,048, later-training minimum lengths 180, 300 and 450, and two or three iterations. It did not search or retrieve any other genome. Development generation and additional checks used:

```sh
python3 fragment_dev.py
python3 evaluate_derived.py generic
CW_P5=6 CW_P3=3 python3 evaluate_derived.py partial6
CW_P5=5 CW_P3=3 python3 evaluate_derived.py stratified
python3 stress_dev.py
python3 fragment_stress.py
python3 code_stress.py
python3 tga_stress.py
CW_P5=7 python3 evaluate_derived.py partial7
CW_P5=9 python3 evaluate_derived.py partial9
python3 evaluate_derived.py convergence
python3 diagnose.py baseline
python3 diagnose.py rescued
```

Final repeated measurements and verification used exactly:

```sh
python3 genecaller/development/measure.py --output results/final --repeats 5 --threads 8
./fresh_check/genecaller/build.sh
python3 genecaller/development/measure.py --tool fresh_check/genecaller/run.sh --output results/fresh --repeats 1 --threads 8
python3 genecaller/development/verify.py
python3 genecaller/development/loo_dev.py
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer genecaller/caller.cpp -o sanitize_caller
CW_PRIORFILE=genecaller/prior.txt ASAN_OPTIONS=detect_leaks=0 ./sanitize_caller results/verification/ambiguous.fna results/verification/ambiguous.gff3 8
CW_PRIORFILE=genecaller/prior.txt ASAN_OPTIONS=detect_leaks=0 ./sanitize_caller ../dev/mini/i03/genome.fna results/verification/sanitized_i03.gff3 8
```

For the fresh-build check, Python `shutil.copytree` copied only `genecaller/` into `fresh_check/genecaller`, excluding `caller` and `__pycache__`, before the shown build command. The 20.47 Mb scale check used an inline Python script to repeat the supplied i01, i02 and i04 contigs 15 times with unique identifiers, then ran:

```sh
./genecaller/run.sh results/scale/genome.fna results/scale/out.gff3 8
```

The scale and final measurement wrappers used `time.perf_counter` and `os.wait4`. The parameter sweep and final validation helpers contain their exact subprocess arguments. Diagnostic candidate dumps used the optional `CW_DUMP` environment setting; no candidate dumps, predictions, annotations, synthetic genomes or benchmark inputs are shipped in this directory.

## References

No external research references or existing gene-finder implementations were consulted during this implementation. The supplied task specification and official scorer defined the input, coordinate and scoring conventions. All fitted numeric parameters and all accuracy checks used the permitted mini development data, or explicitly described transformations of those data. No other public genome, sequence database, protein family, annotation collection or hidden evaluation truth was accessed.

## Development results

These are development results, after tuning on the supplied mini items. They are not independent estimates of hidden-test accuracy, and no superiority over the comparison programs has been measured.

### Final official mini scoring

Each timing is the median of five separate `run.sh` calls with eight requested threads. FASTA reading, input training, code inference and GFF3 output are included. Compilation and scorer execution are excluded. RSS is the largest child-process `ru_maxrss` reported by `wait4` across those calls, including launch overhead; it is not an allocator-only memory measurement.

| Item | Precision | Recall | F1 | Start accuracy | Wall seconds | Peak RSS MiB |
|---|---:|---:|---:|---:|---:|---:|
| i01 | 0.982044 | 0.982044 | 0.982044 | 0.925457 | 0.139954 | 51.87 |
| i02 | 0.993103 | 0.998267 | 0.995678 | 0.895833 | 0.111200 | 50.19 |
| i03 | 0.984064 | 0.980159 | 0.982107 | 0.888664 | 0.142123 | 48.09 |
| i04 | 1.000000 | 0.964286 | 0.981818 | 0.944444 | 0.027750 | 21.60 |
| i05 | 1.000000 | 0.875000 | 0.933333 | 0.857143 | 0.018240 | 21.60 |

Mean item F1: **0.974996**. Sum of the five median wall times: **0.439268 seconds**. There were 1,904 emitted CDS rows in total and zero invalid rows. Some emitted rows are excluded by the official scorer's ignore/open-end rules, so row counts do not equal precision denominators. The selected code was standard for i01, i02, i04 and i05, and TGA-sense for i03.

A fresh build from the copied source reproduced all five items' coordinates and scores. One-thread and eight-thread runs had identical coordinates. Validation found no duplicate contig/strand/stop keys, invalid coordinates or internal stop codons under the selected stop set. AddressSanitizer and UndefinedBehaviorSanitizer reported no errors on i03 or on the small, lowercase/ambiguous/short-contig fixture derived from i04. These checks do not establish correctness for every possible input.

Each item was also excluded in turn while fitting the 64-coefficient development prior. The final caller's per-item F1 was unchanged in all five runs. This is a held-out check of that prior only: the algorithm's heuristics were still developed using all five items.

### Measured tradeoffs and derived checks

The first runnable length/dicodon implementation had mean F1 0.920382 and summed single-run wall time 0.996965 seconds. Increasing the gene cost improved precision on the larger items but reduced initial phage recall. Start-context adaptation, small-overlap recovery, and coding-model smoothing improved that tradeoff. Triplet/motif caching and pooled parallel count accumulation reduced an intermediate five-item time from 1.236578 to 0.430737 seconds while preserving its CDS calls and F1. Final extra overlap recovery improved the 5 kb item from F1 0.857143 to 0.933333. These historical timings were single measurements, unlike the final five-repeat medians.

Keeping 12 rather than six starts per ORF did not change mini F1. In the two GC-modified stress sequences it also did not improve F1 and took longer. Keeping 24 recovered one additional end in one such sequence, but was slower; six was retained. Raising the missing-5-prime bonus from five to seven or nine increased short-fragment recall but generally reduced precision, so five was retained.

Fragments were generated deterministically from i01/i02/i04 as a standard-code mixture and from i03 separately, with random orientation. Their annotations were clipped from supplied annotations; genes losing their stop became ignored, and qualifying genes losing only their start became `cds5p`. With the final coding/layout settings, measured F1 was:

| Derived input | F1 |
|---|---:|
| Standard mixture, 1–30 kb contigs | 0.983667 |
| i03, 1–30 kb contigs | 0.980000 |
| Standard mixture, 300–1,500 nt contigs | 0.968094 |
| i03, 300–1,500 nt contigs | 0.964286 |

The latest checks on GC-modified versions of i01, at approximately 58.3 and 68.1 percent GC, gave F1 0.957463 and 0.953921 with the default six starts. These artificial mutations do not reproduce natural high-GC codon usage. They were used for stress testing, not prior fitting. Additional mixed-GC fragment tests were run during development, but they are not measurements on real high-GC genomes.

Replacing internal TGA with TAG in supplied i03 CDSs and changing conflicting terminal TAGs exercised TAG reassignment: the TAG-sense model was selected and an earlier development version scored F1 0.973799 on the resulting valid clipped reference set. This is not a Crassvirales accuracy measurement. Synonymous TGA-to-TGG substitutions retaining roughly 25, 50 or 75 percent of i03's internal TGAs exposed a code-selection failure in the initial 12-percent score-margin rule. The final 2-percent-plus-30 rule selected TGA-sense in all three and scored F1 0.982107, 0.981095 and 0.981095, respectively.

A throughput check repeated only supplied standard-code development contigs: **20,469,345 bases in 75 contigs**, **1.207699 seconds**, **6.683776 CPU seconds**, and **431,400 KiB (421.29 MiB) reported peak RSS**, at eight threads. This was one run, included all runtime training, and was a repeated-data scale check; no new-genome accuracy claim is attached to it.

## Limits

* Only CPU genomic-DNA execution is supported. GPU performance was not measured because no GPU was allocated and there is no GPU implementation.
* One stop set is chosen per file. A mixture containing genuinely different genetic codes can be miscalled even though differing GC contents are modeled separately.
* No homology, protein-domain evidence, RNA evidence, pseudogene model, programmed-frameshift model or circular-origin joining is used. CDSs shorter than 90 nt are not recovered, and the supported rare starts have a 150-nt minimum. Some nested and unusually composed genes remain undetected; i05 still misses one counted reference end.
* The initiation model is approximate. Leaderless initiation, unusual motifs, alternative starts and overlapping annotation conventions can reduce start accuracy. Experimentally verified-start accuracy was not measured because no `starts.tsv` set was supplied.
* GC pooling cannot separate every species or coding composition, especially on very short contigs. Six retained start variants and the bounded main-path overlaps are approximations.
* Accuracy on natural high-GC complete genomes, natural code-25 genomes, native TAG-reassigned phages, the hidden contig mixtures and the hidden test sets was not measured: those labeled inputs were not provided. Derived mutation/fragment tests do not substitute for those evaluations.
* Direct accuracy and speed comparisons with the named established tools were not measured. They were not installed, called, copied or linked; the independent harness performs those comparisons. Reported times and memory are specific to this development environment and should not be extrapolated as measured hidden-set performance.
