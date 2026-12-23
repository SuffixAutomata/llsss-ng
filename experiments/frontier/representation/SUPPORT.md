# Can a solution be represented by a smaller live support?

Consider a radical incomplete strategy. Find a dense candidate, then
remove unnecessary live cells or separate it into smaller moving parts.
The [seven archived ships](../ships/) give an unusually sharp check of
the premise.

**For each of the seven, the only valid subsets of its live spacetime
sites are the empty pattern and the whole ship.** This holds even when
the mirror symmetry is removed. Any different nonempty ship in these
coordinates must add at least one previously dead site. The statement
covers subsets in *every phase simultaneously*. A subset of just the
initial image can generate new cells later and falls outside this test.

All computations here are deductions on given configurations. Nothing
is grown from an alternative seed.

## Two kinds of connectivity

Use the period quotient with translation, so a site is a particular
cell in a particular phase. Join two live sites when they occur
together in the same update equation, including its output. An entire
connected component can be kept on its own. At any equation it either
keeps all the live sites or makes the whole equation blank. Both are
legal under the rules here, which have no birth at zero.

This observation can justify a limited exact reduction. If the
objective accepts a smaller translated return, there exists a
connected witness whenever a witness exists. For a mirror search
take components on independent sites, including all their mirror
images when lifting. In a partial search an isolated component is
finished only once **every** equation touching its sites is settled
and no new site can link to it. Retest the component with a blank
exterior. Required width, exact period, fixed initial data, relative
positions and other preferences may prevent extracting a witness
this way. A temporary gap within an unfinished pattern is insufficient.

Alternatively, draw a directed edge from each live output to each
live input in its generating neighborhood. Every site has at least
one such input. Each directed cycle winds through a multiple of the
period. Follow the edges until reaching a strongly connected component
with no outgoing edge, called a core below. Such a core has all its
live parents inside. By itself it can cause unwanted births elsewhere.
The two Life cases with **two** cores illustrate why selecting a single
core can miss the activity that makes a return legal.

| Case, unfolded | Live sites | Directed components | Largest | Cores | Sites in cores |
|---|---:|---:|---:|---:|---:|
| B36/S125 c/6 odd 15 | 893 | 36 | 858 | 1 | 858 |
| B36/S125 c/6 even 16 | 1,100 | 59 | 1,042 | 1 | 1,042 |
| B36/S245 2c/5 odd 19 | 2,259 | 27 | 2,079 | 1 | 2,079 |
| B36/S245 3c/8 even 20 | 11,320 | 302 | 7,486 | 1 | 7,486 |
| Life 3c/7 odd 29 | 5,111 | 485 | 1,469 | 2 | 146 |
| Life c/5 width 11 | 1,227 | 44 | 739 | 1 | 122 |
| Life c/6 width 12 | 2,578 | 101 | 1,063 | 2 | 524 |

Every undirected graph above has one component. The counts concern
live occurrences summed over time, so they differ from starting
populations.

## Proving what can be deleted

Attach a Boolean variable to each live site, keeping every other
site zero. For each output, including dead sites and the halo, keep
the local table of selections obeying the rule. The all-zero and
all-one selections occur in every table. There are at most ten
variables per table. Two tests use different specifications.

* **Subset** requires just the selected pattern to satisfy the rule.
* **Split** requires both the selected and the unselected pattern
  to satisfy it independently. This specification is more restrictive.
  A proof against deletion in the first test settles the second.

A single-site implication i ⇒ j holds whenever all local assignments
keeping i also keep j. Consequences may be composed even if obtained
from different tables. On a directed cycle of implications, all
variables must agree. Replace them by one variable and reconsider
the tables with repeated occurrences identified. This can activate
new implications.

One can also assume a single site kept and propagate until quiescence.
Whenever every currently feasible row of a table agrees on another
variable, it is forced. Because the original whole pattern is valid,
all consequences of this assumption are keeps. Assuming the site
deleted instead produces only deletions. A site forced in both tests
in the same direction as the assumption is equivalent to the pivot.
Neither test needs branching or a guess about unforced sites.

[One checker](obligations.py) works directly on time frames regenerated
from each starting RLE by the [existing step function](../ships.py).
The final phase uses the observed physical displacement back to the
first. This checker contracts implication cycles first and adds
single-site tests as needed. The [complete contraction sequences](../search-results/representation/obligations.csv)
are short.

| Case | Groups after binary implications | Additional pivots tried | Final groups |
|---|---:|---:|---:|
| c/6 odd 15 | 40 | 3 | 1 |
| c/6 even 16 | 1 | 0 | 1 |
| 2c/5 odd 19 | 801 | 3 | 1 |
| 3c/8 even 20 | 5,192 | 19 | 1 |
| 3c/7 odd 29 | 1 | 0 | 1 |
| Life c/5 width 11 | 23 | 8 | 1 |
| Life c/6 width 12 | 3 | 1 | 1 |

The pivot count is the work of this particular procedure. It is
neither a minimum nor a number of free cells. On the split test
binary implications alone contract all seven patterns to one group.

[A second checker](support.py) uses the flattened lattice. It builds
all minimal local implications from sets of kept sites, and all
analogous implications for deletions. One bit per singleton assumption
allows simultaneous propagation of every singleton. For a rule
requiring several premises, intersect their bitsets, then union that
result into the conclusion. Combine the keep implications with the
contrapositives of the deletion implications and close the result
under transitivity. Repeat until stable. Contract equivalences and
rebuild the equations. Omitting transitivity in an early check failed
an internal equivalence-class consistency test. The reported results
include that closure.

The [second calculation](../search-results/representation/support.csv)
also ends at one variable in every case. The 'bg' rows use the full
plane, including both sides of a symmetric pattern. 'classes' is
before substitution, 'after_substitution' is after convergence.
For example on the unfolded 3c/8 ship the final implication relation
contains all 128,142,400 ordered pairs. The folded version ties all
5,660 independent live sites. On Life 3c/7 and c/6 respectively the
first implication calculation leaves two and three classes. Rebuilding
with those equivalences closes the remaining gap.

## Implications for an incomplete engine

The strong connectivity statement above is about *deletion variables*
conditional on knowing the full support. It offers a certificate for a
proposed split and a way to simplify a bounded repair between actual
witnesses. One cannot infer from it that general solutions have few
unknowns before their support is known. An allowed repair needs room
for births outside the current support. A representation that follows
only subconfigurations of a promising reference could exclude every
other solution in these examples. Nor is a solver entitled to reject
an unfinished branch because the implication test did not prove its
minimality.
