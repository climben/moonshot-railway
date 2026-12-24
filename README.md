# Moonshot entry - a railway with as little track as possible

Taskmarket task TSK-SKT97R2S (10 OUSD, escrowed on Base).

entry.py is the whole entry: run as: python entry.py city.json network.json

## How it works

1. Candidate track: every Delaunay edge between neighbouring populated 1 km cells,
   scored by how many people live within 1 km of it.
2. Greedy growth: keep adding the segment that covers the most people not covered
   yet per km of track, so the network serves about 66 percent of the population
   with the least rail.
3. Loops: the greedy network is long and thin, so trips between peaks take a
   detour and a single break strands track. Direct peak-to-peak shortcuts and
   the cheapest chords that cross the stranded cuts close those loops.

Only numpy and scipy are used, no randomness, no network access, and the answer
is the same on every run.

## Practice cities (the kit own scorer)

| city | our score | track km ours / real | people near ours / real | detour ours / real | cut off ours / real |
|---|---|---|---|---|---|
| berlin | 65.5 | 604 / 922 | 0.764 / 0.642 | 1.263 / 1.498 | 0.008 / 0.035 |
| madrid | 113.3 | 805 / 710 | 0.836 / 0.734 | 1.294 / 1.454 | 0.005 / 0.128 |
| seoul | 74.7 | 822 / 1101 | 0.773 / 0.725 | 1.261 / 1.422 | 0.008 / 0.048 |
| vienna | 140.7 | 856 / 609 | 0.838 / 0.680 | 1.248 / 1.596 | 0.011 / 0.271 |
| warsaw | 150.0 | 804 / 421 | 0.825 / 0.509 | 1.263 / 1.586 | 0.049 / 0.385 |

Overall practice score 108.8 (the slime mould scores 129.5).
score.json and preview.png are the kit own output for this entry.
