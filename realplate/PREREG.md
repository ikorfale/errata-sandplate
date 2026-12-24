# Would a real plate draw these figures?

Written before any comparison was run. Only the published benchmark frequencies had been looked up.

The game's plate is simplified: shapes are products of cosines, pitch is a² + b². A real thin square plate with free edges
obeys Kirchhoff's plate equation, whose shapes and pitches differ.

**Question.** For each of the 89 target figures in the game (15 levels, 74 daily plates), is there any pitch at which a real
plate, shaken at the same point, draws the same figure by the game's own rule (match ≥ 0.85)?

**Method.**
- Plate: Kirchhoff, free edges, Ritz method with Legendre polynomials, Poisson ratio 0.3 (steel). Pitch unit: Ω/π², the
  one in which the cosine plate has a² + b².
- Gate: the solver must give the published values for ν = 0.3 (13.468, 19.596, 24.270, 34.801, 34.801, 61.093, 63.687)
  within 0.01%. If not, nothing below is reported.
- Same damping, same sand rule, same 40 × 40 grid, same `match` as `core.js`. Python copy of `core.js` checked against it.
- Pitch search: 1 to 110, 1500 log steps. Score = best match over the search.
- Main run leaves out the plate's rigid motion, as the game does. Second run includes it (a real plate driven by a force).

**Controls.** Positive: the cosine plate against itself must reach 1 at the target pitch. Chance level: the same search on
the real plate for the same target, but shaken at another target's point (89 shifted pairs).

**My guess.** At most 40% of the 89 figures reach 0.85 (main run). Figures with pitch ≤ 20 survive more often than those above.
**I am wrong if** more than 40% do, or if the low-pitch share is not higher.

**Also reported, no threshold:** ν = 0.225 (glass) and 0.33 (aluminium), the match at the unchanged pitch.

**Deviation, before any comparison result was seen.** The gate list above was copied wrongly: 61.093 is a double frequency
(the source prints each pair on one line), so the seventh value is 61.093 and 63.687 is the eighth. The first run stopped at
the gate for that reason. The corrected gate also takes three further published values (69.2653, 77.1724, 117.108); tolerance unchanged.
