# What facts actually occur in the failed work?

[How to reconstruct the two traces](README.md) ·
[Data](../search-results/representation/) ·
[Earlier survivor counts](../ROADMAP.md#1-keep-breadth-layers-and-bounded-probes)

## A different population from the queue

Take the 40-row lookahead of **every** recorded 24-row trial in
the two late B36/S245 3c/8 even-20 families. Include the failed
subtrees and ancestors inside probes that eventually succeeded.
A frame is a prefix at which the solver has a list of next rows.
Each attempted row costs one choice, whether or not it opens a
child. Direct row failures have no child. Keep the two families
separate. There is no restriction on matching depths within one
family.

| Counting unit | A | B |
|---|---:|---:|
| Probe roots | 2,993,096 | 3,506,360 |
| Choices | 119,515,058 | 78,441,614 |
| Frames | 79,350,339 | 51,858,336 |
| Fully failed frames without lower bound | 78,134,192 | 51,254,424 |
| Frames with one visited child | 46,208,686 | 29,627,490 |
| Frames with at least two visited children | 11,472,650 | 7,033,523 |
| Distinct row lists | 5,426,436 | 3,976,460 |

A single visited child can be the first one to succeed or the one
that hits budget. It does not imply a unique legal choice.

Sort the full 160-bit windows, most recent row first. Count visits
beyond the first within each class for several suffix lengths.
The last two columns credit the entire work under a later match
once, charging nothing for the lookup. A repeated ancestor and its
repeated descendants cannot both earn credit.

| Recent rows | Later visits A | Later visits B | Choices covered A | Choices covered B |
|---:|---:|---:|---:|---:|
| 3 | 34,402,439 | 22,280,395 | 115,869,836 | 74,694,385 |
| 4 | 13,009,771 | 9,456,189 | 106,157,240 | 68,425,996 |
| 5 | 23,564 | 1,724 | 1,172,237 | 65,264 |
| 6 | 1,807 | 38 | 41,773 | 554 |
| 8 | 30 | 0 | 118 | 0 |
| 9 | 8 | 0 | 44 | 0 |
| 10–16 | 0 | 0 | 0 | 0 |

This rules out caching literal rolling windows within these two
replays, even across depth. It leaves cross-family effects, different
rules and cyclic workloads open. The shorter rows of the table
measure collisions. Replacing an entire history by four rows would
lose the very next target, five rows back. Equally, having no
observed collision is insufficient to justify a short key elsewhere.

## Recording sufficient reasons for failure

Use one variable per row and one per stored restriction. Write t
for the cut, with t[0] the next decision x. The physical equation is

```text
F(t[j−16], t[j−8], t[j]) = t[j−5].
```

The incoming domains D0 through D4 already restrict the first five
rows. For the purpose of deriving a necessary condition we may
forget those five defining equations and keep only membership of
each row in its list. All subsequent equations read known rows
only in **t[−11] through t[−1]**. This also gives a sufficient
operational key for the chronological Standard solver here, together
with the residual bound and requested horizon. Neither key repeated.

The [instrumented derivation](deduction.hpp) labels a conclusion with
a mask of its sufficient premises. Eleven bits name literal old rows,
five name restrictions to D0…D4, and a temporary bit denotes x.
For example, suppose no y in D3 can satisfy
`F(t[−8], x, U) = y` for any U. The three facts t[−8], x and D3
suffice. In a different frame t[−8] and x must agree, while its
permitted D3 can be any **subset** of that D3.

* A new domain M is formed by intersecting the inverse producing x
  from t[−11], t[−3] with the images from t[−6] and D2. When the
  complete inverse already suffices, omit the image premises.
* A support test reducing a list needs its incoming list, the
  previous restriction on the target and the physical inputs of
  the link. If the list stays unchanged, keep its earlier reason.
* In the lower join, remember whether rejected pairs actually
  needed the deeper test using Y. For a reduced M or Z list only
  include Y when at least one of its removals needed that test.
* A child contradiction refers to its own five domains and recent
  rows. Substitute the reasons for those restrictions and shift
  references to literal rows. Resolve the x cases by taking their
  union of premises and the condition x in D0. If a case proves a
  contradiction independently of x, its reason suffices immediately.

This is a proof by induction on support filtering and case splits.
A retained restriction is an upper bound for any genuine continuation
satisfying its premises. The choice of which check to perform may
depend on accidental list sizes. The physical necessity of the
checked equations does not. A failed frame rules out an infinite
continuation, hence a finite ship returning to a blank self-loop.
It can use equations beyond the nominal 40th row. Do not interpret
it as a refutation of a shorter physical cylinder. A bound-dependent
failure or budget stop never supplies a whole-frame proof here.

The [proof pass](prove.cpp) reproduced every attempted branch,
checked each entering child's five ordered lists, and classified
every failure in both tapes. Its role is to measure sufficient
guards. It uses the engine's low-level rule tables, so it is not
an independent test of their implementation.

## How quickly the guards fill up

| Choices below a failed frame | Mean facts A | Mean facts B |
|---|---:|---:|
| 1 | 10.485 | 10.467 |
| 2–3 | 13.417 | 13.369 |
| 4–7 | 15.389 | 15.370 |
| 8–15 | 15.920 | 15.916 |
| 16–31 | 15.993 | 15.993 |
| 1,024–2,047 | 16.000 | 16.000 |

The derivation produced only **24 premise shapes** in each family.
In A every one of 44,947 failed frames costing at least 1,024
choices used all 16 facts. In B all but three of 24,998 did.
These are sufficient explanations from one method. A different
proof can be much smaller.

Immediate contradictions most often came from requiring common
lower rows in the extra join. It accounted for 38,286,777 and
26,200,739 choices. Another 125,072 and 117,289 failed in the
subsequent propagation. By contrast the first check of successors
failed 988,956 and 905,919 times. The new M domain was never empty
immediately after generation, consistent with forward support on
the incoming link.

An independent case could stop the remaining siblings in 13,590
and 9,372 fully failed frames. Accounting for nesting saved
23,335 and 13,720 choices, below 0.02% each. The first diagnostic
incorrectly assumed that a retained frame could never contain such
a proof. Two A frames ended at budget despite an independent
contradiction among their children. No recorded successful witness
had this issue. The diagnostic now counts budget stops separately
and conservatively credits no saving in those two frames.

## What if lookup were free?

The [catalogue](subsumption.cpp) considers every complete proof
from an earlier disjoint subtree in the same family. Compare **all**
24 premise shapes at every later frame, even those which turn out
to have a different shape of their own. Require agreement on the
specified rows and check every specified list. Earlier proofs are
available even if a real pruning policy might have skipped their
construction. Count nested hits once.

| Test | Choices covered A | Choices covered B | A / B fraction of work |
|---|---:|---:|---:|
| Literal rows only, unsafe | 117,879,081 | 76,863,872 | 98.63% / 97.99% |
| Rows and equal lists | 910,237 | 696,764 | 0.76% / 0.89% |
| Rows and list containment | 1,124,504 | 852,346 | 0.94% / 1.09% |

Ignoring the lists would also hit the recorded witness in 30,298 of
30,303 successful A probes and 15,042 of 15,054 successful B probes
at the outermost match. With the guards, there were zero such hits.
The guarded matches include three and seven maximal subtrees ending
at budget. They need not be complete probe roots.

The frequent mask 60845 is instructive. It uses seven literal rows
and D0, D2, D3, D4. In A, 22,471,265 later frames matched its literal
rows somewhere in the prior catalogue. **None** satisfied the list
restrictions for that mask. A lookup that recovers a familiar local
configuration can be almost completely uninformative without its
context. The smaller mask 44453, which omits t[−8] and D3, produced
516,445 valid hits. Of these 509,676 cost at most two choices.

This measures exactly the stated catalogue. It leaves open different
proofs, combining several certificates into a new one, finer
premises, and pricing failure during individual checks within a row.

[Frame data A](../search-results/representation/A.windows.csv) ·
[Frame data B](../search-results/representation/B.windows.csv) ·
[Proof sizes A](../search-results/representation/A.sizes.csv) ·
[Proof sizes B](../search-results/representation/B.sizes.csv) ·
[Catalogue A](../search-results/representation/A.catalog.csv) ·
[Catalogue B](../search-results/representation/B.catalog.csv)
