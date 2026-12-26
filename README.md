# The Bukh–Conlon conjecture for trees whose non-roots form a linear forest

Bernardo Quintero · 26 December 2026

[Article](powers.pdf) · [Main LaTeX file](powers.tex) · [Finite checks](checks/)

## Result

Let $T$ be a finite tree with a nonempty independent root set $R$ and
nonempty interior $I=V(T)\setminus R$. Write $\rho=e(T)/|I|$.
Assume that every $U\subseteq I$ meets at least $\rho|U|$ edges.
The graph $T_R^k$ consists of $k$ copies sharing their corresponding
roots, with every other vertex distinct.

When $T-R$ is a disjoint union of paths, including isolated vertices,
Theorem 1 gives, for each fixed positive integer $k$,

$$
\mathrm{ex}(n,T_R^k)=O_{T,k}(n^{2-1/\rho}).
$$

In a bipartite host either correspondence of the two classes can be
prescribed. In the ordinary problem the order is sharp for sufficiently
large fixed $k$, by the lower bound of Bukh and Conlon and the elementary
case $\rho=1$.

In particular Corollary 2 applies to every original tree $T_{a,b}$ of
[Bukh and Conlon, Definition 1.5](https://arxiv.org/abs/1506.06406v2)
with integers $b>a\ge 1$. The exponent is $2-a/b$. The point here is
the specified graph. The existence of some graph for each rational
exponent was proved by [Conlon et al.](https://arxiv.org/abs/2610.18713).
The conjecture for general balanced rooted trees remains open.

## Guide to the proof

* Sections 2 and 3 give the reduction to one component and the proof
  at density two. They use the registration argument of
  [Liu and Dai](https://arxiv.org/abs/2612.34985) and the earlier
  [one-neighbour theorem](https://doi.org/10.5281/zenodo.25655428).
* Sections 4 and 5 handle long stretches without root neighbours.
* Sections 6–8 study the isolated positions without root neighbours
  when the density lies strictly between 3/2 and 2.
* Section 9 changes the distribution of two labels and derives the
  two counting estimates. Table 1 guides the choices in Sections 10 and 11.

The proof is mathematical and does not depend on the programs below.
There is no formal proof in this package.

## Reproduction

From the directory containing this file, use Python 3.10 or later
with the standard library. A complete run compares each output with
the corresponding JSON file. The second run disables Python assertions.

```sh
sha256sum --strict -c SHA256SUMS
python3 -B verify.py
python3 -BO verify.py
```

* [boundaries.py](checks/boundaries.py) tests all increasing parent
  lists through eight positions for the low-density conditions and
  through seven positions for the density-two orientation and matching.
  It also tests the arithmetic for joining a pendant path up to maximum
  length 100. Different lists can describe isomorphic trees.
* [spacings.py](checks/spacings.py) enumerates all allowed rounding
  choices for the tested ratios $Q=m/H$. For nonintegral $Q$ the
  ranges are $2\le H\le12$ with $2<Q<6$ and $13\le H\le20$ with
  $2<Q<3$. For $Q=3$ it uses $2\le H\le11$, and for integral
  $4\le Q\le8$ it uses $2\le H\le8$. The tests cover 5,234 gap lists
  and 319,802 candidate intervals, with 602,598 suffix estimates.
  They check disjointness, comparison directions, available denominators
  and the exponents of both small and large factors. They include the
  two separate cut estimates for $7/3<Q<5/2$.
* [walks.py](checks/walks.py) uses exact fractions on all 7,343 labelled
  bipartite graphs on two prescribed classes of size four with minimum
  degree at least two. It checks the part-size bounds in Section 3 and
  the posterior law of Section 9 in both orientations. Using a uniform
  draw in place of inverse-degree weights gives an incorrect marginal
  in 46,800 cases counted by host, orientation and starting vertex.

The expected counts are in [boundaries.json](checks/boundaries.json),
[spacings.json](checks/spacings.json) and [walks.json](checks/walks.json).
These are finite checks of selected steps. They do not verify the
asymptotic arguments.

To rebuild the article, use pdfLaTeX with the packages listed at the
start of `powers.tex`, including TikZ and Latin Modern. Write build
products to a separate directory to preserve the distributed files.

```sh
mkdir -p build
for pass in 1 2 3
do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build powers.tex || exit 1
done
```

AI assisted with the research, writing and computational checks.

[Apache License 2.0](LICENSE) · [Citation metadata](CITATION.cff)
