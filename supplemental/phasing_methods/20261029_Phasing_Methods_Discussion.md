# Phase Distance Measures

***By William D. Chettleburgh, October 29, 2026***

The `phase` process in [IRMA-Core](https://github.com/CDCgov/irma-core)
calculates pairwise distances between minority variants and assigns phase
groups. It computes all four distance measures discussed in [IRMA
documentation](https://wonder.cdc.gov/controller/pdf/Updated_Phasing_Methods.pdf).
Each distance is calculated once per variant pair, then uses connected
components of pairs whose EXPENRD distance is at most the configured threshold.
Only selected distance matrices are written.

Here we will redefine the distance measures with simplified syntax and offer
some new intuition regarding them.

## Notation

Consider two minority variants of interest with the goal of determining whether
they are phased or not. We denote the occurance of each variant as $A$ and $B$
respectively and name the sites where the variants occur as $\mathrm{I}$ and
$\mathrm{II}$. Informally, the distance measures rely on $P(A)$, $P(B)$, and
$P(A\cap B)$ where $P(A)$ is the probability of $A$, $P(B)$ is the probability
of $B$, and $P(A\cap B)$ is the probability of both co-occurring. However, since
not all reads contain both sites, we must take care when defining and estimating
these quantities.

Intuitively, we could limit our read pool to only reads containing both sites
$\mathrm{I}$ and $\mathrm{II}$, and then estimate $P(A)$, $P(B)$, and $P(A\cap
B)$ as the proportion of reads within this pool containing the given variants.
However, we could also more generally measure $P(A)$ using all reads covering
site $\mathrm{I}$, regardless of whether they cover site $\mathrm{II}$, and
similarly for $P(B)$. These other estimates may be less sensitive to noise but
may be less directly comparable to $P(A\cap B)$.

The approach taken by IRMA is to use both, and pick whichever is the most
conservative with each use. Let $P^-(A)$ be the minimum of the two methods and
$P^+(A)$ be the maximum of the two methods (and similarly for $B$).

## Definitions

Using this simplified notation, the formulas used in `phase` are:

- **MUTUALD**:

$$
M = 1-\frac{P(A\cap B)^2}{P^+(A)\times P^+(B)} \approx 1-\frac{P(A\cap B)^2}{P(A)\times P(B)}
$$

- **JACCARD**:

$$
J = 1 - \frac{P(A\cap B)}{P^+(A)+P^+(B)-P(A\cap B)}\approx 1-\frac{P(A\cap B)}{P(A\cup B)}
$$

- **NJOINTP**:

$$
N = 1-2\times P(A\cap B)
$$

- **EXPENRD** (original formulation, no longer reported by `phase`):

$$
E_0 = 1-\frac{P(A\cap B)\times \min(P^-(A),P^-(B))}{P^+(A)\times P^+(B)}
$$

- **EXPENRD** (new formulation, combining old formulation with Jaccard):

$$
E = \begin{cases}
E_0,&n(\mathrm{I}\cap\mathrm{II})\leq20\\
&\quad\text{or }P(A\cap B)^2=P^+(A)\times P^+(B)\\
&\quad\text{or }2\times P(A\cap B)=P^+(A)+P^+(B)\\
J,&\text{otherwise}
\end{cases}
$$

where $n(\mathrm{I}\cap\mathrm{II})$ denotes the number of reads covering both
sites and $P(A\cup B)$ is the probability of $A$ or $B$.

## Commonalities and Comparisons for MUTUALD, JACCARD, and Original EXPENRD

The above measures were chosen primarily via empirical tests. However, some
analysis can reveal interesting relationships and intuitions for the measures.
Here we show that MUTUALD, JACCARD, and the original EXPENRD are roughly
measuring the same thing using different styles of normalization.

We first note that the choice of $P^-(\star)$ against $P^+(\star)$ is to make
the final measure as conservative as possible (reducing false positives for
phasing). In the original EXPENRD formula, the smaller marginal estimate,
$\min(P^-(A),P^-(B))$, appears in the numerator, while the larger estimates,
$P^+(A)$ and $P^+(B)$, appear in the denominator. MUTUALD and JACCARD also use
$P^+$ marginal estimates in their denominators. In all three formulas, $P(A\cap
B)$ is the joint probability.

Next note that for each distance measure of the form $1-\star$ we can omit the
$1-$ term from each expression to work with the $\star$ term and deal with
*similarities* rather than *distances*. Since we use these similarities only to
compare how strongly variants are associated, we can apply any [strictly
increasing function](https://mathworld.wolfram.com/IncreasingFunction.html) to
them and preserve their ordering. For threshold-based phasing, transforming the
threshold along with the similarities preserves the resulting clusters.

MUTUALD was defined as the "non-log mutual dependency distance" (mutual
dependency without the logarithm, and then subtracted from 1 to create a
distance). To gain more intuition, we can take the square root of the quantity
to get $\frac{P(A\cap B)}{\sqrt{P(A)P(B)}}$, which is the joint probability
normalized by the geometric mean of the marginal probabilities. When viewed
using sets instead of probabilities, this is named the [Otsuka–Ochiai similarity
coefficient](https://en.wikipedia.org/wiki/Cosine_similarity#Otsuka%E2%80%93Ochiai_coefficient).

JACCARD is the Jaccard Index, which is well-known. However, by transforming the
Jaccard similarity (removing $1-$ from $J$) via $f(x)=\frac{2x}{x+1}$, we arrive
at $\frac{P(A\cap B)}{(P(A)+P(B))/2}$, which is the joint probability normalized
by the arithmetic mean of the marginal probabilities. When using sets, this is
named the [Dice
coefficient](https://en.wikipedia.org/wiki/Dice-S%C3%B8rensen_coefficient).

EXPENRD is the "experimental association (originally _enrichment_) distance", which was introduced for
IRMA specifically. Recognizing that $P(A)\times P(B) = \min(P(A),
P(B))\times\max(P(A),P(B))$, we can simplify the similarity to $\frac{P(A\cap
B)}{\max(P(A),P(B))}$, which is the joint probability normalized by the maximum
of the marginal probabilities. [The Encyclopedia of Distances by Deza and
Deza](https://doi.org/10.1007/978-3-662-52844-0) calls this the "Braun-Blanquet
similarity".

So, all of MUTUALD, JACCARD, and EXPENRD rely directly on the joint probability
normalized by a mean of the marginal probabilities (the power or Hölder mean
encompasses the arithmetic mean, the geometric mean, and the maximum operator as
specific examples, with different values of $p$). This allows us to compare the
three more directly:

- MUTUALD (geometric mean normalization, $p=0$) is more tolerant when phasing a
  frequent variant with a rare variant. The geometric mean dampens the larger
  probability, allowing for higher similarities to be reported. As the ratio
  between the frequent and infrequent variant grows, the similarity decays
  sub-linearly according to $r^{-1/2}$.
- JACCARD (arithmetic mean normalization, $p=1$) has intermediate tolerance. The
  arithmetic mean is pulled towards the larger probability, causing smaller
  similarities. As the ratio between the frequent and infrequent variant grows,
  the similarity decays sub-linearly according to $2/(r+1)$.
- EXPENRD (maximum normalization, $p\rightarrow\infty$) has the least tolerance.
  The joint probability (approximately equal to the probability of the *lesser*
  variant if it always co-occurs with the common variant) is normalized by the
  *greater* variant's probability. Large similarities are only achieved when the
  variants have similar marginal probabilities. As the ratio between the
  frequent and infrequent variant grows, the similarity decays sub-linearly
  according to $r^{-1}$.

## Why NJOINTP is Different

NJOINTP is just the joint probability, scaled to be a distance in $(0,1]$ for
minority variants, without any normalization applied. It does not measure the
same thing as the others. It only has a high similarity (or low distance) when
the two variants co-occur *and* have frequencies close to 50% each. As a result,
this is not a good measure for phasing, but can convey other useful information
about raw frequency.

## Caveats in EXPENRD Computation

The original EXPENRD has one additional caveat with the way it is currently
computed: four probabilities are estimated using $P^-$ in the numerator and
$P^+$ in the denominator, whereas using the simplified "normalize-by-maximum"
formulation would involve two probabilities being estimated. As a result, the
current formulation is excessively conservative, and testing would be required
to determine if this is beneficial.

## Intuition (and Caveats) for Newer EXPENRD Measure

When 20 or fewer reads cover both sites, the newer EXPENRD uses the original
EXPENRD distance, which is less tolerant of differences in variant frequencies
and is intended to reduce false-positive phasing. At higher joint coverage, it
uses the Jaccard distance which is more tolerant of frequency differences at
higher coverage.

The old EXPENRD measure is also used when either MUTUALD or JACCARD report a
distance of zero (the last two conditions in the piecewise equation). Normally
this would imply that the sites are perfectly phased and that both distances
would be 0 anyways, but this may not hold if $P^-$ estimates are lower (related
to [this section](#caveats-in-expenrd-computation)). By including these cases,
we possibly add penalization when the $P^-$ estimates differ from each other
even when the $P^+$ estimates suggest perfect phasing.
