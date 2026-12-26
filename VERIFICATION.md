# Numerical checks for interval fragmentation with choice

The [paper](paper.pdf) gives analytic proofs. The calculations here test normalizations, the fixed-count covariance, and examples of the effect of the upper support endpoint. They are finite numerical diagnostics. There is no proof-assistant verification.

## Reproduction

Run the following command in this directory. It uses the Node.js standard library, reads no data files, and prints JSON to standard output.

~~~console
node checks.cjs
~~~

The [recorded output](results.json) was produced with Node.js 24.22.3. The [source](checks.cjs) fixes the seed at 610800177. It uses an explicitly specified 32-bit linear congruential sequence and double precision. Last digits of elementary functions may differ by platform. The Monte Carlo results use a single pseudorandom stream and provide no error certificate.

The [standalone manuscript source](paper.tex) requires XeLaTeX, Times New Roman and TeX Gyre Termes Math. From this directory run the following command twice to resolve cross-references.

~~~console
xelatex -interaction=nonstopmode -halt-on-error paper.tex
~~~

## Uniform spacings and the clock correction

Section 6.1 computes the variance of the limiting ordinary empirical distribution at a fixed argument $x$. For one initial interval, the $n$ uniform spacings have the Dirichlet law with all parameters equal to one. For $2x<n$, the probability that a particular gap exceeds $x/n$ is $p=(1-x/n)^{n-1}$ and the probability for two specified gaps is $q=(1-2x/n)^{n-1}$. The exact variance of $\sqrt n\,G_n(x)$ is therefore

$$
p(1-p)+(n-1)(q-p^2).
$$

The script evaluates $q/p^2$ using the identity $(1-2x/n)/(1-x/n)^2=1-(x/(n-x))^2$. It checks the limiting variance $e^{-x}-(1+x^2)e^{-2x}$ at $x=0.25,1,2,5$. For $x=1$ the formula gives 0.09720422 at $n=4096$ and 0.09720887 in the limit. The corresponding empirical variance is 0.09548603.

## Profile and extreme statistics

For max-2, Section 1 gives $F'=xf$ and $(\log f)'=-2F$. Classical fourth-order Runge–Kutta integration starts from $F(0)=0,\ f(0)=1$ and stops at $x=16$. If the unnormalized terminal mass is $m$, the normalization is $F_*(x)=F(x/m)/m$ and $f_*(x)=f(x/m)/m^3$. The grid sizes 0.001 and 0.0005 give the same first eight decimal places for the estimate of $A=\lim e^{2x}f_*(x)$, about 13.14228529. The mean of the limiting shifted Gumbel law in Theorem 1.3 is $\log(A/2)+\gamma$, about 2.45990, with Euler's constant $\gamma$.

Each simulation starts from a single interval and ends at $n=512$ or $4096$ intervals. The script uses 1,024 replicas for each of the three labels $k=1,2,-2$, denoting uniform, max-2 and min-2. The lengths in a binary tree are sampled by mass, with replacement. The chosen interval is cut at an independent uniform fraction in the simulated model. For uniform and max-2 the extreme statistic is $knM_n-\log n$. For min-2 it is $\sqrt n\,M_n$. The script reports its mean, standard deviation, empirical quantiles at 0.1, 0.5 and 0.9, and correlation with $\sqrt n\,G_n(1)$. Centering the latter by a deterministic number leaves the empirical variance and correlation unchanged. Uniqueness of the limiting distribution for min-2 remains open in the paper.

## An atomic choice law

For the deterministic rank $b=3/8$, the script follows one path for 1,024 intervals. At thresholds $z=2^{-3},\ldots,2^{-9}$ it records the first interval count at which the size-biased mass $D(z)$ reaches $b$. It checks $D(z)\le b+2z$ and verifies that the full list of longer intervals stays unchanged for the remaining simulated steps. At $z=2^{-9}$ their total length is approximately 0.62498528, compared with the limiting permanent length $1-b=0.625$ from Theorem 1.1.
