# Beat the slime mould — entry

Practice score: ~70.2 average (own scorer; Berlin 46.7, Madrid 61.3, Seoul 58.5, Vienna 67.5, Warsaw 116.8)
Recipe: Greedily add the attached track segment that newly covers the most people per kilometre over a peak-spanning backbone until about 76% of people are within 1 km, splitting segments at crossings so junctions are free. Then add best-value shortcut/cycle segments until detour and cut-off targets are met, prune anything removable, and keep the shortest feasible build across twelve grid placements.
Change that saved the most track: replacing the dense population grid mesh with greedy coverage-per-kilometre segment selection (held entry ~121.6 average to ~70.2).
Where it will fail: a final city whose real railway already covers well over 76% of people, or has detour under 1.31 / cut-off under 0.04, would cap that city at 150; sparse-real-network cities like Warsaw also score poorly because the safety targets overbuild there.

`entry.py` designs a railway from population cells and population peaks only:
people in, railway out. No stored networks, no place lists, no internet,
deterministic, pure Python plus optional NumPy (with a pure-Python fallback).

## Recipe

1. Seed a peak backbone: minimum spanning tree over the peaks plus each
   peak's nearest-peak link.
2. Greedily add the candidate segment (between peaks and dense grid points)
   that newly covers the most people per kilometre — only segments attached
   to the existing network, since loose track serves nobody — until about
   76% of people live within 1 km of track.
3. Split segments where they cross, so crossings become junctions for free.
4. Repair: repeatedly add the segment with the best detour-plus-cut-off
   improvement per kilometre until mean peak detour and cut-off share meet
   their targets.
5. Prune any segment whose removal keeps all targets and strands no track.
6. Repeat the build on twelve grid placements/spacings/targets and keep the
   shortest network clearing a common safety bar (coverage ≥ 0.75, detour
   ≤ 1.315, cut-off ≤ 0.043), chosen from the input city alone.

The bar leaves a margin against every practice city's real railway
(coverage ≤ 0.749, detour ≥ 1.359, cut-off ≥ 0.050), because the final
cities and which peaks count are unknown.

## Practice results (own scorer, kit not run)

| City | Score | Track km (real) | People near (real) | Detour (real) | Cut off (real) |
|---|---|---|---|---|---|
| Berlin | 46.7 | 431 (922) | 0.764 (0.642) | 1.313 (1.368) | 0.020 (0.058) |
| Madrid | 61.3 | 440 (717) | 0.765 (0.749) | 1.265 (1.369) | 0.042 (0.127) |
| Seoul | 58.5 | 644 (1101) | 0.760 (0.725) | 1.312 (1.359) | 0.037 (0.050) |
| Vienna | 67.5 | 418 (619) | 0.765 (0.681) | 1.302 (1.526) | 0.037 (0.275) |
| Warsaw | 116.8 | 497 (425) | 0.772 (0.509) | 1.277 (1.493) | 0.010 (0.382) |

Average ≈ **70.2**, against the slime mould's 129.5 and the maker's best
own recipe at 55.6. Runtime ≈ 1–2.5 minutes per city locally (limit 10).

Scores were computed with an independent reimplementation of the three
tests from the brief/README, counting only the connected network joining
the counted peaks — not by running the kit's scorer. Small differences
from the official run are possible, which is why the targets carry margins.
