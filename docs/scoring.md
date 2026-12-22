# How the two rankings work

This specification describes [the pilot](../src/search.py) at c192106, run b939bfd127ee. The [candidate](../src/search_candidate.py) changes edge eligibility, conflict resolution, the mask and the choice among equal maxima. The pilot tables are immutable.

## From pixels to a pair weight

Find maxima in a Gaussian-smoothed image (width 1.3 pixels), above the sampled median plus 4.5 robust noise units. Require a maximum in a 7 × 7 square, 12 pixels of edge clearance and a valid 9 × 9 patch. Refine using the positive excess centroid in a 7 × 7 square. See [detect](../src/fields.py). Enumerate neighbors 0.2–5 arcsec apart at 0.03 arcsec/pixel.

Translate each centroid to the center of a 21 × 21 bilinearly sampled square. There is no rotation or scale fit. For radius r, discard a pixel if any other detection within 24 pixels of this source lies within max(4,r) pixels of that sample. Require a usable center and at least 20 usable samples with r > 8 inside the square. Subtract their median. Set local noise s to 1.4826 times their median absolute deviation, floored at 1e−12. The pilot samples mask values by nearest neighbor. The candidate requires every contributing pixel to be usable.

Use the intersection of both masks inside r ≤ 7, with N ≥ 30. For each sky-subtracted stamp a, define pixel mass m = max(a − s, 0), F = max(sum m, 1e−12), radius R = sqrt(sum(m r²)/F), and orientation P = atan2(sum(2xy m), sum((x²−y²)m))/2. Coordinates are relative to the stamp center. Then

- c is the normalized dot product of the two mean-centered vectors, with norm product floored at 1e−20 and c clipped to [−1,1].
- q = min(F₁,F₂)/max(F₁,F₂), d = |R₁−R₂| in pixels, and p is the acute orientation difference in radians modulo π.
- e = sqrt(mean((a₁−a₂)²)/(s₁²+s₂²)), using the sky-subtracted vectors before mean centering.
- U = 0.25 when min(F₁/s₁,F₂/s₂)/sqrt(N) < 6 or min(R₁,R₂) < 1.5 px. Otherwise U = 1.
- The similarity weight is **w = U max(0,c) sqrt(q) exp(−d/3 − p/4) / [1 + max(0,e−1)/4]**.
- The diagnostic partial flag is q < 0.55 or (c > 0.4 and e > 3). It has no additional penalty in the main search. The simulator uses a separate partial label based on source position and size. Invalid comparisons get zero pilot weight.

These empirical constants reproduce the implementation. There is no independent demonstration that they are optimal. Correlated pixel errors make e and the signal proxy unsuitable for interpreting statistical significance.

## From pairs to paths

The pair direction defines a candidate line normal modulo 180°. Round to the nearest 2° bin, visit that bin and three neighbors each way. For pair midpoint M relative to the window center and separation D in arcsec, accept offsets b spaced by 0.12 arcsec with |M · normal − b| ≤ 0.09 + D/2. The angular rounding can add up to 1° of slack to voting.

In each bin, no source can be reused. Pilot A greedily accepts edges in input order, including invalid stamps, for one point each. Pilot B greedily accepts positive edges in descending weight order, breaking ties by input row. Both keep the first highest-scoring bin. This couples score and traversal. The separate prototype solves maximum-weight matching on an undirected general graph with unit costs for A and positive w for B. Invalid edges are excluded from both. It orders edges by geometry, minimizes mean angular then absolute midpoint residual among maximum bins, then uses grid order. Equal objective matchings within a bin follow the deterministic insertion order and pinned solver. It records the tied-bin count and maximizing offsets at the chosen angle.

The frozen pilot alarms when (1 + number of simulated control scores ≥ observed score)/1000 ≤ 0.05. A simulated path must also have a normal within 6° modulo 180°, a sign-consistent offset within 0.6 arcsec and at least two correct selected pairs, each matching distinct nearest detections within three pixels. See [assess](../src/inject.py). This tolerates incomplete paths. The score cutoff is never applied to the prototype.
