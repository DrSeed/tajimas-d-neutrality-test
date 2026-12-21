# Tajima's D Neutrality Test

> A significantly negative D means your locus is not neutral *and the population has been constant in size*. Nobody's population has been constant in size.

## Demo Output

![Demo](figures/demo.png)

Produced from coalescent simulations by `demo.py`: the null distribution of D under neutrality, D under five histories against that null, and the site frequency spectra that drive it.

## Why This Exists

Tajima's D compares two estimates of the same parameter. θπ, the mean pairwise difference, weights variants by how common they are. θW, from the number of segregating sites, counts every site equally however rare. Under a neutral constant-size population both estimate 4Nₑμ, so their difference is zero on average. Anything that skews the frequency spectrum moves them apart. This repo simulates the histories that do it — a sweep, an expansion, a bottleneck, population structure — and measures how distinguishable they actually are.

## How It Works

| Function | What it does |
|----------|--------------|
| `_coalesce` | Kingman's coalescent with a piecewise-constant population size; the waiting time is drawn once and spent epoch by epoch, so the rate can change mid-wait |
| `coalescent_haplotypes` | Places Poisson mutations on each branch and returns a haplotype matrix |
| `theta_pi` | Mean pairwise differences |
| `theta_watterson` | S / a₁ |
| `tajimas_d` | Their difference, divided by its standard deviation under neutrality |
| `site_frequency_spectrum` | Derived allele counts, the thing D is really summarising |

## Results

20 sequences, θ = 10, 1,500 simulations per scenario. The neutral 95% interval is [-1.66, 1.77].

| History | mean D | sd | mean S | % outside the neutral interval | % with too few sites to test |
|---------|--------|----|--------|-------------------------------|------------------------------|
| neutral          | -0.07 | 0.88 | 35.4 | 5.1%  | 0.0% |
| recent expansion | -0.83 | 0.53 | 19.6 | 4.3%  | 0.0% |
| bottleneck       | -1.42 | 0.62 | 5.2  | 41.0% | 5.5% |
| selective sweep  | -2.23 | 0.13 | 10.0 | 99.7% | 0.1% |
| structure        | +1.25 | 0.36 | 96.8 | 7.7%  | 0.0% |

(The neutral row is 5.1% by construction — the interval was taken from those same simulations. It is there as a check that the rest of the pipeline is calibrated, not as a result.)

Three things in that table are worth more than the headline.

**The test is weak.** The neutral interval is 3.4 units wide. A 20-fold population expansion shifts the mean D to -0.83 and is called non-neutral 4.3% of the time — which is to say, never. Structure shifts it to +1.25 and is caught 7.7% of the time. Only the sweep, which makes every lineage coalesce at one point, is reliably detected.

**Demography imitates selection.** A bottleneck and a sweep both produce negative D, and 23.9% of bottleneck simulations fall inside the sweep's own 95% range. A scan that flags negative-D windows as "candidate sweeps" is flagging candidate anything.

**The spectra explain it.** After a sweep, every variant is new, so essentially all segregating sites are singletons (right panel, orange). Under structure, variants that distinguish the two clades sit at exactly 50%, giving the spike at count 10 (green). D is a one-number summary of the difference between those curves and the neutral one — which is why two different causes give you the same number.

## When NOT to Use This

- **Small samples or little variation.** With few segregating sites the variance term dominates, and 5.5% of bottleneck simulations had too few sites to test at all. D is undefined, not zero.
- **As a genome-wide scan on its own.** Compare windows against the rest of *your* genome, not against zero, because demography shifts the whole distribution.
- **With recombination inside the locus.** This simulation uses none. Real loci recombine, which makes the effective sample of genealogies larger and the variance smaller than this code assumes.
- **To identify what happened.** Use D with other summaries — the haplotype statistics, the length of the affected region, cross-population comparison — and fit a demographic model before calling selection.

## The Uncomfortable Truth

Tajima's D is a test of a *compound* hypothesis: neutral evolution **and** constant population size **and** no structure **and** no recombination. Rejecting it tells you one of those is false. Almost every real population violates the second one, so the test is best read as a description of the frequency spectrum rather than as evidence about selection. "Significantly negative D" is a measurement. "Evidence of a sweep" is a different claim, and it needs different evidence.

## Further Reading

- Watterson G. A. "On the number of segregating sites in genetical models without recombination." Theoretical Population Biology (1975).
- Kingman J. F. C. "The coalescent." Stochastic Processes and their Applications (1982).
- Tajima F. "Statistical method for testing the neutral mutation hypothesis by DNA polymorphism." Genetics (1989).
- Hudson R. R. "Generating samples under a Wright-Fisher neutral model of genetic variation." Bioinformatics (2002).
- Nielsen R. "Molecular signatures of natural selection." Annual Review of Genetics (2005).
