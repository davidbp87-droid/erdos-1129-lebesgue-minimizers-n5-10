# Erdős Problem #1129 — certified canonical Lebesgue minimizers for 5–10 nodes

**Status: finite partial / explicit finite-case certification. This is not a
complete solution of a new open problem, and it is not prize-eligible.**
The characterisation asked for in #1129 is already solved (see Prior work).
What is new here, as far as the searches recorded below could determine, is a
rigorous interval certification of the canonical minimising node sets and
minimal Lebesgue constants for 5, 6, 7, 8, 9 and 10 nodes, beyond the explicit
cases \(n\le 4\) recorded in the sources consulted. A reviewer may reasonably
classify this as exposition/computation rather than a research advance; it is
submitted in that spirit, with the exact claim below and no larger claim.

## Problem

For nodes \(x_1<\dots<x_n\) in \([-1,1]\) with Lagrange basis polynomials
\(l_k\), the Lebesgue function is \(\lambda(x)=\sum_k |l_k(x)|\) and the
Lebesgue constant is \(\Lambda(x_1,\dots,x_n)=\max_{x\in[-1,1]}\lambda(x)\).
Erdős Problem #1129 (Bernstein–Erdős) asks which nodes minimise \(\Lambda\).
A node set is *canonical* if \(x_1=-1\) and \(x_n=1\).

## Prior work (declared)

- Bernstein (1931) and Erdős conjectured equioscillation of the Lebesgue
  function for the minimisers.
- Kilgore (1977, 1978) and de Boor–Pinkus (1978) proved that for canonical
  node sets there is a unique minimiser, it is symmetric about 0, and its
  Lebesgue function attains the same maximum on each interval between
  successive nodes (Bernstein–Erdős theorems). Conversely, a canonical node
  set whose gap maxima are all equal is the canonical minimiser.
- Rack–Vajda (2015) describe the non-uniqueness without the canonical
  hypothesis and give the explicit cases: \(n=3\), nodes \(-1,0,1\),
  \(\Lambda=5/4\); \(n=4\), nodes \(-1,-t,t,1\) with \(t\approx0.4178\) the
  unique positive root of \(25t^6+17t^4+2t^2-1\),
  \(\Lambda=(1+t^2)/(1-t^2)\approx1.4229\).
- Numerical minimal constants to about four decimals are in standard tables
  (e.g. Wolfram MathWorld, "Lebesgue Constants", by polynomial degree:
  degree 4 \(\approx1.5595\), degree 5 \(\approx1.6722\), degree 6
  \(\approx1.7681\), degree 7 \(\approx1.8516\)). The values below agree with
  those tables; the tables were not used as proof.
- Erdős Problem a Day lists #1129 as "Proved (Lean)" and cites a Lean
  formalisation (Ren26) of the characterisation. No Erdős Problem a Day
  reader submission giving certified 5–10 node minimisers was located.
- A TheoremDB packet (2026-08-01) on the optimal symmetric five-node
  interpolation asked for intervals of width at most \(10^{-12}\) with a
  replayable interval-arithmetic certificate and reported the rigorously
  enclosed optimum as not located.

## Exact claim

For each \(n\in\{5,6,7,8,9,10\}\), the unique canonical minimiser is symmetric,
\(-1<-p_m<\dots<-p_1<0<p_1<\dots<p_m<1\) (with the central node \(0\) present
iff \(n\) is odd; \(m=(n-3)/2\) for odd \(n\), \(m=n/2-1\) for even \(n\)), and
the parameters \(p_i\), the gap-maximum locations \(u_j\) on \([0,1]\), and the
minimal constant \(\Lambda^*\) lie in the intervals of width \(<10^{-25}\)
(parameter intervals have width \(2\cdot10^{-32}\); the \(\Lambda^*\) interval
has width \(2\cdot10^{-30}\)) stored in `certificate1129.json`. Midpoints
(40 digits; the certificate intervals are the claim, not these decimals):

| nodes \(n\) | positive interior nodes \(p_1,\dots,p_m\) | \(\Lambda^*\) |
|---:|---|---:|
| 5 | 0.6209113046899120406827827981289988910623 | 1.559490209875555264802592503975069995428 |
| 6 | 0.2689070447719729432165763114686882035535, 0.7341266671891752823378290382840949728441 | 1.672210365022630789541316077101953597466 |
| 7 | 0.4461215299911068395506323483876221254306, 0.8034402382691066736793501541719123509206 | 1.768134580845058485847399310747296444874 |
| 8 | 0.1992877299056662367652848898548296967640, 0.5674306027472533174284338623461966621658, 0.8488719610366559020746555324635416620549 | 1.851599390652190378688542135425142704149 |
| 9 | 0.3477879716116666031327679615783902338129, 0.6535334790799029400267946084943223201033, 0.8802308527184539897136500809087518194779 | 1.925457621001312992806605751882561026855 |
| 10 | 0.1585652886576400337390613903592527414146, 0.4601498259228994024884724066915384675744, 0.7166138606253079141462329610587840758353, 0.9027709752917724070631591052176931858736 | 1.991684986597453146139819135269710503873 |

No closed form or minimal polynomial is claimed.

## Method and verification

`compute1129.py` (mpmath, 80 digits) solves, for each \(n\), the square system
\(\lambda_j'(u_j)=0\) on each gap \(j\) of \([0,1]\) (for even \(n\) the central
gap maximum is at \(u_0=0\) by symmetry) together with equality of consecutive
gap maxima \(\lambda_j(u_j)=\lambda_{j+1}(u_{j+1})\), where on each gap
\(\lambda\) is the signed sum \(\sum_k s_{jk} l_k\) with the sign pattern
\(s_{jk}\) constant on the gap interior. It writes `certificate1129.json`
(parameter/\(u\)/\(\Lambda\) intervals, sign patterns, and a matrix \(Y\)
approximating the inverse Jacobian).

`verify1129.py` is an independent verifier. It does not trust the numeric
solve. Using interval arithmetic with directed rounding (`mpmath.iv`, 60
digits) and second-order automatic differentiation implemented in the file, it
checks for each \(n\):

1. Parameter ordering \(0<p_1<\dots<p_m<1\) and \(u_j\) strictly inside gap \(j\).
2. Krawczyk inclusion \(K(X)\subset\operatorname{int}X\) for the system above
   on the certified box \(X\), proving existence and uniqueness of a zero
   (parameters and critical points) in the box.
3. The claimed \(\Lambda\) interval contains \(\lambda_0(u_0)\) over the box.
4. Concavity: \(\lambda_j''(x)<0\) on a superset of each gap (adaptive
   subdivision, interval polynomial coefficients), so each \(u_j\) is the
   unique critical point and gives the gap maximum; endpoint/node values are
   \(\lambda=1<\Lambda^*\). For even \(n\), the central gap is handled by
   evenness of \(\lambda\) plus concavity on \([0,p_1]\).
5. Negative controls: a parameter box shifted by \(10^{-20}\), a tampered
   \(\Lambda\) interval, and a flipped sign in a sign pattern are all rejected.

By symmetry all gaps (including those on \([-1,0]\)) then have the same maximum
\(\Lambda^*\), so by Kilgore / de Boor–Pinkus the certified node set is the
unique canonical minimiser. This last step cites the classical theorem; it is
not reproved here.

Run (Python 3, mpmath):

```sh
python3 compute1129.py    # regenerates certificate1129.json (optional)
python3 verify1129.py     # must end with PASS
```

The verifier took about 75 seconds on the author's machine (2026-12-26).

## Novelty searches (2026-12-26)

Searched on 2026-12-26: Erdős Problem a Day problem page for #1129 and
submission search; Zenodo/DataCite via web search for December 2026 claims on
#1129 (including the Yi Yu survey "Partial Results on Erdős Problems, Part V"
covering problems 1056–1209, in which no #1129 Lebesgue-minimiser entry was
located); OEIS by the decimal values above (no sequence entry located);
general web search for "canonical minimizer" Lebesgue nodes with the decimal
values 0.620911 / 0.268907 / 1.55949020987. These searches located the prior
work declared above and no certified enclosures for \(n\ge5\). Absence of a
located source is not proof of priority; if an earlier certified table exists,
this package should be read as an independent confirmation.

## Caveats

- The characterisation of minimisers is classical and solved; nothing here
  advances the general theory.
- The identification "equioscillating canonical \(\Rightarrow\) unique
  canonical minimiser" is cited, not reproved.
- Interval proof relies on `mpmath.iv` directed rounding as implemented.
- Not peer reviewed. AI-generated; see `SUBMISSION.md`.
