# Beat the slime mould - my entry

`entry.py` reads a city file (`{"people": [[x, y, how many], ...], "peaks": [[x, y], ...]}`)
and writes `network.json` (`{"nodes": [...], "links": [[a, b], ...], "peaks": [...]}`).

## The recipe

1. **Greedy track.** Anchors are the peaks plus the most crowded cells thinned to 2.2 km apart.
   Candidate links are short hops between anchors. We keep laying the link that serves the most
   people per kilometre (people living within 1 km of the link) until 76% of the population is
   served. Links whose ends are already on the network are allowed at a discount: they buy
   redundancy, not reach.
2. **Closing the breaks.** A link that is the only way in or out would strand whatever is behind it.
   We measure the kilometres of track that would strand a peak and, while that is too much, we add
   the cheapest extra link that puts such a break on a loop - a link from one side of a branch to the
   other is short and cancels the whole branch, so those are looked for first.
3. **Straighter trips.** A tree wanders, so a trip between two nearby peaks can be far longer than the
   ground between them. We measure the average detour over every pair of peaks and, while it is too
   high, add the link that shortens the most trips per kilometre.

Only numpy and scipy are used, the answer is deterministic (same bytes on every run), and nothing but
the city file is read. A 420 second budget stops the search early if a city is unusually large, so a
network is always written.

## Practice result

`python score.py --run entry.py` on the five practice cities (Berlin, Madrid, Seoul, Vienna, Warsaw):

| city | score | our km | real km | people near | detour | cut off |
|---|---|---|---|---|---|---|
| berlin | 55.1 | 508 | 922 | 0.776 / 0.642 | 1.305 / 1.498 | 0.008 / 0.035 |
| madrid | 79.3 | 564 | 710 | 0.821 / 0.734 | 1.314 / 1.454 | 0.000 / 0.128 |
| seoul | 67.1 | 738 | 1101 | 0.781 / 0.725 | 1.340 / 1.422 | 0.009 / 0.048 |
| vienna | 98.0 | 597 | 609 | 0.833 / 0.680 | 1.339 / 1.596 | 0.018 / 0.271 |
| warsaw | 145.5 | 613 | 421 | 0.802 / 0.509 | 1.285 / 1.586 | 0.011 / 0.385 |

**Total 89.0, real railway beaten in 5 of 5 cities** (the slime mould scores 129.5).

## Submission notes

The four lines the task asks for, kept here because the submission form takes only files and a
web link:

```
89.0 (real railway beaten in 5 of 5 practice cities; the slime mould scores 129.5)
Greedy coverage: lay the link that serves the most people per kilometre (people within 1 km of it) until 76% of the population is served, using the peaks plus crowded cells thinned to 2.2 km as anchors. Then two repair passes: add the cheapest link that puts a stranding break on a loop until at most 2% of the track could strand a peak, and add the link that shortens the most trips per kilometre until the average detour over every pair of peaks is 1.34.
The change that saved the most track was closing the breaks with one short cross-link per branch instead of laying a whole ring of chords around the peaks: a 2 km link from the tip of a branch back to the core cancels every break on that branch, while a tour of chords would have cost several hundred kilometres.
It will fail on a city whose real railway already serves more than about 77% of the population, because we stop the greedy at a fixed 76% target rather than reading the real railway; and it will look bad on a city whose real railway is unusually short for its population (Warsaw), where the two repair passes cost more kilometres than the coverage they buy.
```
