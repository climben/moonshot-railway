# Beat the slime mould - railway entry

`entry.py` designs a city railway from where the people live, for the
"Beat the slime mould" task (TSK-SKT97R2S).  Run it as the kit does:

```
python entry.py city.json network.json
```

It reads `{"people": [[x, y, people], ...], "peaks": [[x, y], ...]}` and writes
`{"nodes": ..., "links": ..., "peaks": ...}`.  Nothing else is read, nothing
else is written, there is no clock and no random number, so the same city always
gives the same network.  Only `numpy`, `scipy` and `networkx` are used, and
the file is 11 KB.

## The recipe

A city scores `min(150, 100 x your_km / its_km)` - but only if you beat the
real railway on all three tests: **more people within 1 km of track**, **lower
mean detour**, **lower cut-off share**.  Miss one and the city scores 150.  So
the network has to do three jobs at once, and length is what is left over.

**1. A core through the peaks.**  Start from the cheapest tree through the 50
peaks.  Every edge of a tree is a break that can strand a peak, so close the
breaks: repeatedly add the straight link that puts the most breakable
kilometres onto a loop per kilometre of new track.  Then cut the mean detour
between the peaks with more straight chords until the mean stretch is under the
target.  The core ends up with no bridge in it at all, so the cut-off share is
exactly 0.000 - it beats any real railway whose cut-off is above zero.

**2. Tendrils for the people.**  The core only passes the crowded places, so
hang branches off it: again and again lay the link (from the Delaunay mesh of
every populated cell) that puts the most *new* people within 1 km of track per
kilometre, until the target share of the population is served.  A tendril holds
no peak, so a break in it strands nobody: tendrils cost length and nothing
else.

One sentence: **the core buys the tests, the tendrils buy the people.**  The
change that saved the most track was splitting the network this way instead of
growing one tree and repairing it afterwards.

## Practice score

From the kit's own `score.py` on the five practice cities:

```
                         track, km     people near          detour         cut off
city         SCORE    yours   real    yours   real    yours   real    yours   real   secs
berlin        52.5      484    922    0.770  0.642    1.239  1.498    0.000  0.035      4
madrid        66.7      474    710    0.772  0.734    1.220  1.454    0.000  0.128      3
seoul         64.1      706   1101    0.770  0.725    1.244  1.422    0.000  0.048      4
vienna        78.2      476    609    0.771  0.680    1.234  1.596    0.000  0.271      3
warsaw       132.6      558    421    0.770  0.509    1.230  1.586    0.000  0.385      2

SCORE 78.8   real railway beaten in 5 of 5 cities.
```

The slime mould that has to be beaten scores 129.5; the kit quotes 55.6 as the
best recipe from its own tests.  `score.json` holds the same run, and
`preview.png` is the picture the kit drew.

## Where it will fail

The people test is the one that can fail.  The recipe cannot see the real
railway, so it has to guess how much of the population the real railway serves;
the practice railways serve 51-73 % of the people and the recipe targets 77 %,
leaving about 4 points of margin over the worst one it has seen.  A hidden
city whose real railway serves more than 77 % of its people would fail that
test and score 150 instead of ~60.  Warsaw is the other soft spot: its real
railway is unusually efficient (421 km for 51 % coverage), so a recipe that has
to beat 51 % cannot get below ~110 there.

See `NOTES.md` for the full experiment log.
