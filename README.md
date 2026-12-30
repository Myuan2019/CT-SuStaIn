# CT-SuStaIn in R

[中文说明](README.zh-CN.md) · [Example visits](data/visits.csv) · [Stage durations](example_output/sojourn.csv) · [Checks](tests/check.R)

Estimate **one subtype per subject**, **a stage at each visit** and **mean sojourn times by subtype and stage** from irregularly spaced measurements. This standalone example uses standard R, with no package installation or network calls. All 200 subjects and 1,278 visits are synthetic. No ADNI records, dates or schedules are distributed.

![Fitted timelines of the two synthetic subtypes](example_output/timelines.png)

Each dot represents a threshold event. Horizontal gaps show mean times between events. Each line starts at its own first event, so the two spans have different endpoints. They do not directly compare speeds between matched anatomical events.

## Quick start

From the repository root, run with Rscript (tested with R 4.4.3 and PNG support).

```sh
Rscript --vanilla run_example.R
Rscript --vanilla validate_example.R
```

The first command estimates the model from **data/visits.csv alone** and writes results to `results/refit/`. It took about 36 seconds on the development machine. The optional second command reads the simulation truth **after fitting** and adds two validation tables. Reruns replace the matching files in that directory.

To explore the results immediately, reuse the included fit instead. This computes posteriors and tables without repeating the parameter search.

```sh
Rscript --vanilla run_example.R --quick
Rscript --vanilla validate_example.R results/quick
```

In R or RStudio, set the working directory to the repository root, then run:

```r
source("R/ct_sustain.R")
x <- read_visits("data/visits.csv")
fit <- fit_ct(x)                    # or readRDS("example_fit.rds")
out <- summarize_ct(x, fit)
out$subtypes
head(out$subjects)
subset(out$visits, subject_id == "SYN001", select = 1:9)
out$sojourn[, c("subtype", "stage", "next_event", "mean_years", "expected_exits")]
```

## What the files mean

See [example_output](example_output) for a reference run. The numeric labels 1 and 2 are exchangeable.

| File | One row per | Interpretation |
| --- | --- | --- |
| [subjects.csv](example_output/subjects.csv) | Subject | Posterior probabilities of both subtypes given the full history. The maximum a posteriori (MAP) subtype is constant across visits. |
| [visits.csv](example_output/visits.csv) | Visit | MAP stage, its probability, posterior mean and probabilities of stages 0–9 conditional on the MAP subtype. The two marginal fields average the stage distributions over subtype uncertainty before taking the mode or mean. |
| [sojourn.csv](example_output/sojourn.csv) | Subtype × transient stage | Rate per year, mean duration in years, next event, expected exits and exposure. Sparse exits signal weak information. |
| [subtypes.csv](example_output/subtypes.csv) | Subtype | Estimated mixture fraction, number of MAP assignments, event order and first-to-last span in years. Fractions need not equal the proportions of hard assignments. |
| [initial_stage.csv](example_output/initial_stage.csv) | Stage | Fitted probability at the first observed visit, shared across subtypes. |
| fit.rds, session.txt | Run | Fitted parameters and diagnostics, and the local R environment. The included reference fit is [example_fit.rds](example_fit.rds). |
| [recovery.csv](example_output/recovery.csv), [metrics.csv](example_output/metrics.csv) | Stage or metric | Comparison with the known synthetic truth after resolving label permutations. |

**Reading one row.** For SYN001 at year 0, the saved fit assigns subtype 2 and stage 1. The stage probability is about 0.43 and the conditional mean is 1.49. A confident subtype can still leave substantial stage uncertainty. These are smoothed retrospective assignments using all supplied visits, including later ones. Visit-wise modes are not a Viterbi path or prospective forecasts.

## Model and time convention

- The example fixes the subtype count at two. Four random starts search over admissible sequences, mixture weights and transition rates. The fit calibrates the baseline stage distribution using first visits, then refines the orders and penalized rates. Neither truth nor hard-coded event orders enter the search.
- H, T and O stand for hippocampus, temporal cortex and other cortex. Suffixes 1, 2 and 3 denote ordered z-score thresholds. Stage means use linear interpolation between event positions, with endpoints 0 and 5 and independent Gaussian noise of unit variance.
- Stages 0–9 count events already reached. Stage 0 precedes the first event and is distinct from a subject's first observed visit. The chain can only advance by one event at a time, but multiple events can occur between visits. Transition probabilities use the actual time gaps.
- For stage k in 0–8, the mean waiting time to k+1 is **1 / rate[k]**. The absorbing stage 9 has no finite exit time and no row in the sojourn table. The span from event 1 to event 9 sums stages **1–8**, excluding stage 0. In R these are columns 2:9 of `fit$rates`. These are model-based population means within a subtype, not observed durations for a particular subject.
- [R/ct_engine.R](R/ct_engine.R) contains the estimation core adapted from the project's CT-SuStaIn R implementation. [R/ct_sustain.R](R/ct_sustain.R) supplies the interface, smoothing and summaries. This example does not select the number of subtypes, calculate confidence intervals or reproduce the paper's empirical results.

## Use your own data

Supply one row per visit with the following columns, as in [the CSV](data/visits.csv). Use de-identified local inputs. Keep private files outside the repository.

| Column | Required value |
| --- | --- |
| subject_id | A stable, nonempty identifier. |
| time_years | Nonnegative time in **years**, unique within subject. Rows are sorted on input. Only gaps within a subject matter. |
| hippocampus, temporal, other_cortical | Complete numeric z scores on a common reference scale, oriented so higher values mean greater abnormality. Do not supply raw MRI volumes. |

The model is specialized to these three markers and thresholds. Repeated visits are needed to estimate rates. A single visit may be scored under an existing fit. Duplicate times and missing marker values are rejected. Supply a new output directory.

```sh
Rscript --vanilla run_example.R path/to/visits.csv results/my_fit
```

To score a new set of visits without estimating another model, use the same marker definitions and reference scaling as the training set.

```r
source("R/ct_sustain.R")
fit <- readRDS("results/my_fit/fit.rds")
scored <- score_ct(read_visits("path/to/new_visits.csv"), fit)
head(scored$subjects)
head(scored$visits)
```

## Reproducibility

`Rscript --vanilla generate_data.R` rebuilds and overwrites only the bundled CSV inputs and truth with seed 18632. Each subject has 5–8 visits with gaps of 3–18 months. The generator samples a starting stage, simulates exponential waiting times, then observes noisy marker values. Fitting uses seed 41827. The [latent states](data/truth/latent_states.csv) and [parameters](data/truth/parameters.csv) are for evaluation only.

`Rscript --vanilla tests/check.R` checks the reference fit, posterior normalization, a direct two-visit likelihood calculation, equal rates, a single visit, invalid input and the time convention. Run the validation script only on the bundled simulation. It aligns the two subtype labels by minimizing total absolute differences in event positions.

In this **single in-sample example**, the search recovered both event orders. Subtype accuracy was 199/200, exact stage accuracy was 48.8% across visits and mean absolute stage error was 0.60 stages. Mean absolute duration error was 0.21 years across stages 0–8 and 0.16 years across stages 1–8. The data were generated under the assumed model with distinct sequences. These values do not measure clinical accuracy, out-of-sample performance or identifiability when only rates differ. Results can vary with numerical environment and local optima.

## Related manuscript

Yilin Gao, Yaning Yang, Xu Steven Xu and Min Yuan. *CT-SuStaIn: Modeling heterogeneity in the order and pace of disease progression from irregular longitudinal data.* Manuscript. Research example only.
